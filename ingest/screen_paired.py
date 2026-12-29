"""Find public proteomics depositions with a within-individual paired design.

Screens PRIDE for datasets where the same individual appears under two or more
conditions, so a within-patient contrast is possible at all. Every verdict
carries the evidence that produced it, because a column varying inside an
individual is a candidate axis, not a design: it can equally be a replicate, a
fraction or an acquisition setting.

Compute-light by construction. Only project metadata, the file listing and the
SDRF are fetched -- never raw or search-result files. An SDRF is kilobytes, so
a few hundred datasets cost a few megabytes and no CPU.

Usage, from anywhere:

    python -I screen_paired.py search --keyword immunopeptidome --keyword relapse
    python -I screen_paired.py screen --from-search
    python -I screen_paired.py screen PXD068731 PXD038691
    python -I screen_paired.py screen --from-search --min-score 4 --out shortlist.tsv

State lives under --workdir (default: ./paired_screen) and every HTTP response
is cached there, so re-runs are free and the archive is queried once.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

PRIDE = "https://www.ebi.ac.uk/pride/ws/archive/v3"

# A generic client name. The archive asks automated clients to identify
# themselves; it has no claim on who is running this.
USER_AGENT = "paired-omics-screen/1.0 (python-urllib)"

SDRF_NAME = re.compile(r"\.sdrf\.(tsv|csv)$", re.I)

# Columns that vary within an individual for reasons that are not a design.
BORING_COLUMN = re.compile(
    r"(replicate|fraction|technical|precursor|file|uri|data file|"
    r"instrument|tolerance|mass analyzer|charge|\bmz\b|label|modification|"
    r"cleavage|dissociation|acquisition|sdrf|template|version|"
    r"\bassay name\b|collision|gradient|\brun\b|scan|spectra|search|"
    r"position|well|plate|batch|depth|pooled)",
    re.I,
)

# The three axes are kept apart on purpose. Lumping them together once flagged
# tumour-versus-normal datasets as timepoint candidates, which manufactures
# cohort members that do not exist.
AXIS_VALUE = {
    "timepoint": re.compile(
        r"(relapse|relapsed|diagnos\w*|remission|refractory|progress\w*|"
        r"recurren\w*|\bpre\b|\bpost\b|baseline|screening|follow[\s_-]?up|"
        r"\bt0\b|\bt1\b|\bt2\b|\bv1\b|\bv2\b|before|after|"
        r"\d+\s?h\b|\d+\s?hr\b|\d+\s?day|\d+\s?week|\d+\s?month)",
        re.I,
    ),
    "treatment_arm": re.compile(
        r"(untreated|treated|\bcontrol\b|\bctrl\b|vehicle|dmso|mock|"
        r"ifn|interferon|stimulat\w*|unstimulat\w*|"
        r"decitabine|azacitidine|cytarabine|arac|venetoclax|trametinib|"
        r"dexamethasone|bortezomib|rituximab|imatinib|tazemetostat|"
        r"chemotherap\w*|inhibitor|knockout|\bko\b|parental|"
        r"naive|resistan\w*|sensitiv\w*)",
        re.I,
    ),
    "tissue": re.compile(
        r"(malignant|benign|\bnormal\b|adjacent|healthy|tumou?r|metasta\w*|"
        r"\bnmt\b|ascites|primary|blast|bone marrow|peripheral blood)",
        re.I,
    ),
}

# Values meaning "this field was left blank".
EMPTY_VALUE = {
    "",
    "na",
    "n/a",
    "nan",
    "none",
    "null",
    "not available",
    "not applicable",
    "unknown",
    "undefined",
}

# An individual id embedded in a free-text source name.
SOURCE_ID = re.compile(
    r"\b((?:UPN|PT|PAT|P|D|DO|S|SUBJ|SUBJECT|CASE|AML|MM|CLL|GBM)[\s_-]?\d{1,4})\b",
    re.I,
)


# ----------------------------------------------------------------- transport


class Fetcher:
    """Cached, retrying HTTP GET. One cache file per URL."""

    def __init__(self, cache_dir: Path, pause: float = 0.34) -> None:
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.pause = pause
        self._last_call = 0.0

    def _cache_path(self, url: str, suffix: str) -> Path:
        digest = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        return self.cache_dir / (digest + suffix)

    def get_bytes(self, url: str, suffix: str = ".bin", retries: int = 4) -> bytes | None:
        """Return the body, or None if the server never served it.

        None is a real answer here -- a deposition can simply lack the file --
        so it is returned rather than raised, and the caller records it.
        """
        path = self._cache_path(url, suffix)
        if path.is_file():
            return path.read_bytes()

        delay = 2.0
        for attempt in range(1, retries + 1):
            elapsed = time.monotonic() - self._last_call
            if elapsed < self.pause:
                time.sleep(self.pause - elapsed)
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            try:
                with urllib.request.urlopen(request, timeout=120) as response:
                    body = response.read()
                self._last_call = time.monotonic()
                path.write_bytes(body)
                return body
            except urllib.error.HTTPError as error:
                self._last_call = time.monotonic()
                if error.code == 404:
                    return None
                # 500 from PRIDE v3 has been transient before; 429 is backoff.
                if error.code in (429, 500, 502, 503, 504) and attempt < retries:
                    sys.stderr.write(
                        "  HTTP %d on attempt %d, retrying in %.0fs\n"
                        % (error.code, attempt, delay)
                    )
                    time.sleep(delay)
                    delay *= 2
                    continue
                sys.stderr.write("  HTTP %d (gave up): %s\n" % (error.code, url))
                return None
            except (urllib.error.URLError, TimeoutError, OSError) as error:
                self._last_call = time.monotonic()
                if attempt < retries:
                    sys.stderr.write(
                        "  %s on attempt %d, retrying in %.0fs\n"
                        % (type(error).__name__, attempt, delay)
                    )
                    time.sleep(delay)
                    delay *= 2
                    continue
                sys.stderr.write("  %s (gave up): %s\n" % (type(error).__name__, url))
                return None
        return None

    def get_json(self, url: str):
        body = self.get_bytes(url, ".json")
        if body is None:
            return None
        try:
            return json.loads(body.decode("utf-8", errors="replace"))
        except json.JSONDecodeError:
            # v2 answered 200 with an empty body; treat any unparseable 200
            # the same way rather than trusting it.
            sys.stderr.write("  unparseable JSON: %s\n" % url)
            return None


# ------------------------------------------------------------------- search


def search_projects(fetcher: Fetcher, keywords: list[str], limit: int) -> list[dict]:
    """Union of /search/projects over each keyword, de-duplicated."""
    found: dict[str, dict] = {}
    for keyword in keywords:
        page = 0
        taken = 0
        while taken < limit:
            size = min(100, limit - taken)
            url = "%s/search/projects?%s" % (
                PRIDE,
                urllib.parse.urlencode(
                    {"keyword": keyword, "pageSize": size, "page": page}
                ),
            )
            batch = fetcher.get_json(url)
            if not batch:
                break
            if isinstance(batch, dict):
                batch = batch.get("_embedded", {}).get("projects") or batch.get(
                    "content", []
                )
            if not batch:
                break
            for project in batch:
                accession = str(project.get("accession") or "")
                if accession:
                    found.setdefault(accession, project)
            taken += len(batch)
            page += 1
            if len(batch) < size:
                break
        sys.stderr.write("  %-28s cumulative unique: %d\n" % (keyword, len(found)))
    return [found[a] for a in sorted(found)]


# -------------------------------------------------------------------- files


def project_files(fetcher: Fetcher, accession: str) -> list[dict]:
    files: list[dict] = []
    page = 0
    while True:
        url = "%s/projects/%s/files?pageSize=100&page=%d" % (PRIDE, accession, page)
        batch = fetcher.get_json(url)
        if not batch:
            break
        if isinstance(batch, dict):
            batch = batch.get("_embedded", {}).get("files") or batch.get("content", [])
        if not batch:
            break
        files += batch
        if len(batch) < 100:
            break
        page += 1
        if page > 200:
            sys.stderr.write("  %s: stopping at 20000 files\n" % accession)
            break
    return files


def https_location(entry: dict) -> str:
    """The download URL, taken from the record -- never constructed.

    The archive path carries a YYYY/MM that cannot be derived from the
    accession, so building the URL by hand silently 404s.
    """
    for location in entry.get("publicFileLocations") or []:
        value = str(location.get("value") or "")
        if value.startswith("ftp://"):
            return "https://" + value[len("ftp://") :]
        if value.startswith("https://"):
            return value
    return ""


def category(entry: dict) -> str:
    field = entry.get("fileCategory") or {}
    return str(field.get("value") or field.get("name") or "").upper()


# --------------------------------------------------------------------- SDRF


def parse_sdrf(body: bytes, filename: str) -> list[dict[str, str]]:
    delimiter = "," if filename.lower().endswith(".csv") else "\t"
    text = body.decode("utf-8", errors="replace")
    rows = list(csv.DictReader(text.splitlines(), delimiter=delimiter))
    return [r for r in rows if any((v or "").strip() for v in r.values())]


def individual_of(row: dict[str, str], column: str) -> str:
    if column:
        value = (row.get(column) or "").strip()
        if value.lower() not in EMPTY_VALUE:
            return value.upper()
    source = str(row.get("source name") or row.get("sample name") or "")
    match = SOURCE_ID.search(source)
    if match:
        return re.sub(r"[\s_-]", "", match.group(1)).upper()
    # Last resort: a leading alphanumeric token, which pairs same-prefix rows.
    match = re.match(r"^([A-Za-z]{1,6}\d{1,4})", source.strip())
    return match.group(1).upper() if match else ""


def analyse_sdrf(rows: list[dict[str, str]]) -> dict[str, object]:
    columns = [c for c in (rows[0] if rows else {}) if c]
    individual_column = next(
        (c for c in columns if "individual" in c.lower()), ""
    ) or next((c for c in columns if "patient" in c.lower()), "")

    groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        key = individual_of(row, individual_column)
        if key:
            groups[key].append(row)
    repeated = {k: v for k, v in groups.items() if len(v) > 1}

    axis_hits: dict[str, list[str]] = defaultdict(list)
    paired_individuals: dict[str, set[str]] = defaultdict(set)

    for column in columns:
        if BORING_COLUMN.search(column):
            continue
        # Classified per individual, never over the pooled column. Pooling
        # lets one patient's "relapse" label the column for the whole cohort:
        # on PXD038691 that turned 2 genuinely paired patients into 43.
        evidence: set[str] = set()
        column_axes: set[str] = set()
        for key, rowset in repeated.items():
            seen = {
                (r.get(column) or "").strip()
                for r in rowset
                if (r.get(column) or "").strip().lower() not in EMPTY_VALUE
            }
            if len(seen) < 2:
                continue
            for axis, pattern in AXIS_VALUE.items():
                states: set[str] = set()
                for value in seen:
                    match = pattern.search(value)
                    # An unlabelled sibling is a state, not a gap: Nelde writes
                    # the pair as UPN12_classI vs UPN12_relapse_classI, so the
                    # baseline arm carries no token at all. It only counts as a
                    # state once some sibling does carry one, which is why the
                    # placeholder is added inside this loop and not before it.
                    states.add(match.group(0).lower() if match else "(unlabelled)")
                # Two states of one axis within one individual is the contrast;
                # one state is a label.
                if len(states) > 1 and states != {"(unlabelled)"}:
                    paired_individuals[axis].add(key)
                    column_axes.add(axis)
            evidence |= seen
        if not evidence:
            continue
        label = "+".join(sorted(column_axes)) if column_axes else "unclassified"
        axis_hits[label].append(
            "%s{%s}" % (column, "|".join(sorted(evidence)[:4])[:70])
        )

    typing_column = next(
        (c for c in columns if "mhc typing" in c.lower() or "hla" in c.lower()), ""
    )
    typed = 0
    if typing_column:
        typed = sum(
            1
            for r in rows
            if (r.get(typing_column) or "").strip().lower() not in EMPTY_VALUE
        )

    return {
        "individual_column": individual_column or "(from source name)",
        "n_individuals": len(groups),
        "n_individuals_repeated": len(repeated),
        "paired_timepoint": sorted(paired_individuals.get("timepoint", ())),
        "paired_treatment_arm": sorted(paired_individuals.get("treatment_arm", ())),
        "paired_tissue": sorted(paired_individuals.get("tissue", ())),
        "axis_evidence": axis_hits,
        "mhc_typing_column": typing_column,
        "mhc_typing_rows": typed,
    }


def pairing_from_filenames(filenames: list[str]) -> dict[str, set[str]]:
    """Fallback when there is no SDRF: group run names by embedded subject id.

    Only reports an axis when one subject's files carry two different states of
    that axis. This finds designs written into filenames and nothing else; a
    dataset whose filenames are plate wells is invisible here, which is why the
    SDRF route is tried first.
    """
    per_subject: dict[str, set[str]] = defaultdict(set)
    for name in filenames:
        stem = re.sub(r"\.[A-Za-z0-9.]+$", "", name)
        match = SOURCE_ID.search(stem)
        if not match:
            continue
        subject = re.sub(r"[\s_-]", "", match.group(1)).upper()
        for axis, pattern in AXIS_VALUE.items():
            hit = pattern.search(stem)
            if hit:
                per_subject[subject].add("%s=%s" % (axis, hit.group(0).lower()))
    return {k: v for k, v in per_subject.items() if len(v) > 1}


# ------------------------------------------------------------------- screen


def screen_one(fetcher: Fetcher, accession: str) -> dict[str, object]:
    record: dict[str, object] = {"accession": accession}

    project = fetcher.get_json("%s/projects/%s" % (PRIDE, accession))
    if not project:
        record["verdict"] = "no_project_metadata"
        record["score"] = 0
        return record

    def names(key: str) -> str:
        return "|".join(
            str(e.get("name") or "") for e in (project.get(key) or []) if isinstance(e, dict)
        )

    record["title"] = str(project.get("title") or "").replace("\t", " ")[:110]
    record["organism"] = names("organisms")[:60]
    record["disease"] = names("diseases")[:70]
    record["instrument"] = names("instruments")[:50]
    record["keywords"] = "|".join(str(k) for k in (project.get("keywords") or []))[:90]
    record["submission_type"] = str(project.get("submissionType") or "")
    record["publication_date"] = str(project.get("publicationDate") or "")
    record["doi"] = str(project.get("doi") or "")

    files = project_files(fetcher, accession)
    record["n_files"] = len(files)
    categories = [category(f) for f in files]
    n_search = sum(1 for c in categories if c == "SEARCH")
    n_raw = sum(1 for c in categories if c == "RAW")
    record["n_search_files"] = n_search
    record["n_raw_files"] = n_raw
    record["raw_gib"] = round(
        sum(
            int(f.get("fileSizeBytes") or 0)
            for f, c in zip(files, categories)
            if c == "RAW"
        )
        / 2**30,
        1,
    )
    record["has_search_output"] = "yes" if n_search else "no"

    sdrf_entry = next(
        (f for f in files if SDRF_NAME.search(str(f.get("fileName") or ""))), None
    )
    record["sdrf_file"] = str(sdrf_entry.get("fileName")) if sdrf_entry else ""

    analysis: dict[str, object] = {}
    if sdrf_entry:
        url = https_location(sdrf_entry)
        body = fetcher.get_bytes(url, ".sdrf") if url else None
        if body:
            rows = parse_sdrf(body, str(sdrf_entry.get("fileName")))
            if rows:
                analysis = analyse_sdrf(rows)
                record["sdrf_rows"] = len(rows)

    if analysis:
        record["individual_column"] = analysis["individual_column"]
        record["n_individuals"] = analysis["n_individuals"]
        record["n_individuals_repeated"] = analysis["n_individuals_repeated"]
        for axis in ("timepoint", "treatment_arm", "tissue"):
            paired = analysis["paired_%s" % axis]
            record["n_paired_%s" % axis] = len(paired)
            record["paired_%s" % axis] = ";".join(paired[:10])
        record["mhc_typing"] = (
            "%s:%d_rows" % (analysis["mhc_typing_column"], analysis["mhc_typing_rows"])
            if analysis["mhc_typing_column"]
            else "no_column"
        )
        record["axis_evidence"] = " ;; ".join(
            "%s=%s" % (label, ",".join(cols[:3]))
            for label, cols in sorted(analysis["axis_evidence"].items())
        )[:300]
        record["pairing_source"] = "sdrf"
    else:
        filename_pairs = pairing_from_filenames(
            [str(f.get("fileName") or "") for f in files]
        )
        for axis in ("timepoint", "treatment_arm", "tissue"):
            hits = sorted(
                s for s, v in filename_pairs.items()
                if sum(1 for t in v if t.startswith(axis + "=")) > 1
            )
            record["n_paired_%s" % axis] = len(hits)
            record["paired_%s" % axis] = ";".join(hits[:10])
        record["n_individuals"] = len(filename_pairs)
        record["n_individuals_repeated"] = len(filename_pairs)
        record["individual_column"] = "(filenames)"
        record["mhc_typing"] = "no_sdrf"
        record["axis_evidence"] = ";".join(
            "%s:%s" % (s, ",".join(sorted(v))) for s, v in list(filename_pairs.items())[:4]
        )[:300]
        record["pairing_source"] = "filenames" if filename_pairs else "none"

    n_time = int(record.get("n_paired_timepoint") or 0)
    n_arm = int(record.get("n_paired_treatment_arm") or 0)
    n_tissue = int(record.get("n_paired_tissue") or 0)

    score = 0
    if n_time:
        score += 3
    if n_arm:
        score += 3
    if n_tissue and not (n_time or n_arm):
        score += 1
    if max(n_time, n_arm) >= 3:
        score += 1
    if n_search:
        score += 2
    if record["pairing_source"] == "sdrf":
        score += 1
    if str(record.get("mhc_typing", "")).endswith("_rows"):
        score += 1
    record["score"] = score

    if n_time or n_arm:
        axes = [a for a, n in (("timepoint", n_time), ("treatment_arm", n_arm)) if n]
        record["verdict"] = "PAIRED:" + "+".join(axes) + (
            "" if n_search else " (raw_only)"
        )
    elif n_tissue:
        record["verdict"] = "paired_tissue_only"
    elif int(record.get("n_individuals_repeated") or 0):
        record["verdict"] = "repeats_but_no_axis"
    else:
        record["verdict"] = "no_within_individual_repeat"
    return record


FIELDS = [
    "accession",
    "score",
    "verdict",
    "has_search_output",
    "pairing_source",
    "n_paired_timepoint",
    "n_paired_treatment_arm",
    "n_paired_tissue",
    "mhc_typing",
    "n_individuals",
    "n_individuals_repeated",
    "individual_column",
    "n_files",
    "n_search_files",
    "n_raw_files",
    "raw_gib",
    "sdrf_file",
    "sdrf_rows",
    "organism",
    "disease",
    "instrument",
    "submission_type",
    "publication_date",
    "doi",
    "title",
    "keywords",
    "paired_timepoint",
    "paired_treatment_arm",
    "paired_tissue",
    "axis_evidence",
]


# --------------------------------------------------------------------- main


def cmd_search(args: argparse.Namespace) -> int:
    workdir = Path(args.workdir).resolve()
    fetcher = Fetcher(workdir / "cache")
    sys.stderr.write("searching PRIDE for %d keyword(s)\n" % len(args.keyword))
    projects = search_projects(fetcher, args.keyword, args.limit)
    out = workdir / "search_hits.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["accession", "title"])
        for project in projects:
            writer.writerow(
                [
                    project.get("accession", ""),
                    str(project.get("title") or "").replace("\t", " ")[:140],
                ]
            )
    print("%d unique accessions -> %s" % (len(projects), out))
    return 0


def cmd_screen(args: argparse.Namespace) -> int:
    workdir = Path(args.workdir).resolve()
    fetcher = Fetcher(workdir / "cache")

    accessions = list(args.accession)
    if args.from_search:
        hits = workdir / "search_hits.tsv"
        if not hits.is_file():
            sys.stderr.write("no %s -- run the search command first\n" % hits)
            return 2
        with hits.open(encoding="utf-8", newline="") as handle:
            accessions += [
                r["accession"] for r in csv.DictReader(handle, delimiter="\t")
            ]
    accessions = sorted(dict.fromkeys(a.strip() for a in accessions if a.strip()))
    if not accessions:
        sys.stderr.write("nothing to screen\n")
        return 2

    sys.stderr.write("screening %d accession(s)\n" % len(accessions))
    results = []
    for index, accession in enumerate(accessions, 1):
        record = screen_one(fetcher, accession)
        results.append(record)
        sys.stderr.write(
            "  [%3d/%d] %-12s score=%-2s %-34s search=%-3s t=%s a=%s\n"
            % (
                index,
                len(accessions),
                accession,
                record.get("score", 0),
                str(record.get("verdict"))[:34],
                record.get("has_search_output", "?"),
                record.get("n_paired_timepoint", 0),
                record.get("n_paired_treatment_arm", 0),
            )
        )

    results.sort(key=lambda r: (-int(r.get("score") or 0), str(r["accession"])))
    kept = [r for r in results if int(r.get("score") or 0) >= args.min_score]

    out = Path(args.out).resolve() if args.out else workdir / "screen.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for record in kept:
            writer.writerow({k: record.get(k, "") for k in FIELDS})

    print()
    print("--- verdicts ---")
    counts: dict[str, int] = defaultdict(int)
    for record in results:
        counts[str(record["verdict"])] += 1
    for verdict, count in sorted(counts.items(), key=lambda kv: -kv[1]):
        print("  %-44s %d" % (verdict, count))

    print()
    print("--- shortlist (score >= %d) ---" % args.min_score)
    for record in kept[:40]:
        print(
            "  %-12s %2s  %-30s %-9s %s"
            % (
                record["accession"],
                record["score"],
                str(record["verdict"])[:30],
                "SEARCH" if record.get("has_search_output") == "yes" else "raw-only",
                str(record.get("title", ""))[:64],
            )
        )
    print()
    print("%d of %d kept -> %s" % (len(kept), len(results), out))
    return 0


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        description="Screen PRIDE for within-individual paired designs."
    )
    parser.add_argument(
        "--workdir",
        default="paired_screen",
        help="cache and output directory (default: ./paired_screen)",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    search = sub.add_parser("search", help="find candidate accessions by keyword")
    search.add_argument(
        "--keyword",
        action="append",
        required=True,
        help="repeatable; results are unioned",
    )
    search.add_argument(
        "--limit", type=int, default=300, help="max hits per keyword (default 300)"
    )
    search.set_defaults(func=cmd_search)

    screen = sub.add_parser("screen", help="gate accessions for paired design")
    screen.add_argument("accession", nargs="*", help="explicit accessions")
    screen.add_argument(
        "--from-search",
        action="store_true",
        help="also screen everything in <workdir>/search_hits.tsv",
    )
    screen.add_argument(
        "--min-score", type=int, default=0, help="drop rows below this score"
    )
    screen.add_argument("--out", default="", help="output TSV path")
    screen.set_defaults(func=cmd_screen)

    args = parser.parse_args(argv)
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
