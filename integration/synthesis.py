"""Cross-axis evidence ledger: what each perturbation can actually support.

The thesis asks how therapeutic perturbations of antigen processing and
tumour-cell stress reshape the presented repertoire. Four accessions in this
repository carry such a perturbation:

    trimming     PXD054491, PXD054494   ERAP1 inhibitor and knockout, ligands
    trimming     PXD060572              ERAP1 arms, source proteome
    NMD          PXD066995              SMG1 inhibition, ligands
    IFN/chromatin PXD061731             IFN-gamma in K27M parental and KO

A combination hypothesis pairs two axes, so it inherits the weaker one. This
builds the ledger from the tables the adapters and tests actually produced,
reads the replication each design holds, and marks a pairing as supportable
only when both of its axes can carry an inference on their own.

The ledger is deliberately built from file contents rather than from a
written-down design, so that an accession whose table is missing shows up as
missing instead of as a claim.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from integration import schema
from integration.power import min_attainable_p, units_needed

REPO = Path(__file__).resolve().parents[1]
REPORTS = REPO / "reports"
PROCESSED = REPO / "data" / "processed"

ALPHA = 0.05

AXES = (
    ("trimming", "ERAP1", "PXD054491", "peptide", "stage7"),
    ("trimming", "ERAP1", "PXD054494", "peptide", "stage7"),
    ("trimming", "ERAP1", "PXD060572", "source_protein", "sample_map"),
    ("NMD", "SMG1", "PXD066995", "peptide", "differential"),
    ("IFN_chromatin", "IFNG_K27M", "PXD061731", "peptide", "canonical"),
    ("IFN_gamma", "IFNG", "PXD054417", "peptide", "differential"),
    ("hypoxia_autophagy", "HYPOXIA_x_BAFA1", "PXD055207", "peptide", "factorial"),
)

LEDGER_FIELDS = (
    "axis", "perturbation", "accession", "evidence_layer",
    "n_biological_units", "unit_definition", "paired_test_available",
    "min_attainable_p", "reaches_alpha", "n_peptides_or_proteins",
    "source", "limit",
)


def _rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=schema.TAB))


def from_stage7(accession):
    """Stage 7's own differential table: 2 WT-vehicle vs 2 treated cultures."""
    path = REPORTS / "stage7" / "ERAP1_all_accession_differential_elution.tsv"
    if not path.exists():
        return None
    rows = [r for r in _rows(path) if r.get("accession") == accession]
    if not rows:
        return None
    return {
        "n_biological_units": 2,
        "unit_definition": "biological sample (2 per arm, 3 technical acquisitions each)",
        "paired_test_available": "no; arms are independent cultures, not matched pairs",
        "n_peptides_or_proteins": len({r["peptide"] for r in rows if r.get("peptide")}) or len(rows),
        "source": str(path.relative_to(REPO)).replace(chr(92), "/"),
        "limit": "two cultures per arm; Stage 7 reports 0 rows at BH q<0.05",
    }


def from_sample_map(accession):
    path = PROCESSED / accession / "{}_sample_map.tsv".format(accession)
    if not path.exists():
        return None
    rows = _rows(path)
    arms = {}
    for row in rows:
        arms.setdefault(row["treatment_arm"], []).append(row)
    smallest = min(len(v) for v in arms.values())
    protein = PROCESSED / accession / "{}_protein_group_long.tsv".format(accession)
    n_features = 0
    if protein.exists():
        n_features = len({r["protein_group"] for r in _rows(protein)})
    return {
        "n_biological_units": smallest,
        "unit_definition": "biological sample ({} arms, {} acquisitions)".format(
            len(arms), sum(int(r["n_technical_acquisitions"]) for r in rows)),
        "paired_test_available": "no; arms are unpaired and this layer is proteome, not pMHC",
        "n_peptides_or_proteins": n_features,
        "source": str(path.relative_to(REPO)).replace(chr(92), "/"),
        "limit": "tryptic whole proteome; HLA ligands are largely non-tryptic, "
                 "so this is source-protein context and not a ligand measurement",
    }


def from_differential(accession):
    paths = sorted(REPORTS.glob("differential/{}*_differential.tsv".format(accession)))
    if not paths:
        return None
    units, peptides = 0, 0
    for path in paths:
        rows = _rows(path)
        peptides += len(rows)
        for row in rows:
            units = max(units, int(row["n_units_compared"] or 0))
    return {
        "n_biological_units": units,
        "unit_definition": "cell culture, each contributing a control and a treated arm",
        "paired_test_available": "yes; exact McNemar within culture",
        "n_peptides_or_proteins": peptides,
        "source": ", ".join(str(p.relative_to(REPO)).replace(chr(92), "/") for p in paths),
        "limit": depth_asymmetry(paths),
    }


def depth_asymmetry(paths, threshold=1.5):
    """Whether one arm was simply sampled deeper than the other.

    A detection contrast counts peptides, so an arm with more peptides
    detected per sample gains peptides for that reason alone. Where the
    two arms are not sampled to comparable depth, the gained-versus-lost
    split is a statement about depth before it is one about treatment,
    and saying so is the difference between a finding and an artifact.
    """
    detected = {"control": [], "treated": []}
    for path in paths:
        depth = path.with_name(path.stem + "_sampling_depth.tsv")
        if not depth.exists():
            continue
        for row in _rows(depth):
            arm = row.get("condition", "")
            if arm in detected:
                detected[arm].append(int(row["peptides_detected"]))
    if not detected["control"] or not detected["treated"]:
        return ""
    control = sum(detected["control"]) / len(detected["control"])
    treated = sum(detected["treated"]) / len(detected["treated"])
    if min(control, treated) <= 0:
        return ""
    ratio = max(control, treated) / min(control, treated)
    if ratio < threshold:
        return ""
    deeper = "treated" if treated > control else "control"
    return (
        "the {} arm is sampled {:.1f}x deeper ({:.0f} vs {:.0f} peptides per "
        "sample); the detection contrast reflects depth before treatment"
    ).format(deeper, ratio, max(control, treated), min(control, treated))


def from_canonical(accession):
    path = PROCESSED / accession / "{}_canonical.tsv".format(accession)
    if not path.exists():
        return None
    rows = _rows(path)
    units = {r["biological_unit"] for r in rows}
    arms = {}
    for row in rows:
        arms.setdefault(row["biological_unit"], set()).add(row["condition"])
    paired = [u for u, c in arms.items() if len(c) > 1]
    return {
        "n_biological_units": 0 if not paired else len(paired),
        "unit_definition": "cell line x genotype x treatment; fractions are technical",
        "paired_test_available": "no; each unit holds one arm only, so no pair exists",
        "n_peptides_or_proteins": len({r["peptide_sequence"] for r in rows}),
        "source": str(path.relative_to(REPO)).replace(chr(92), "/"),
        "limit": "one culture per condition; the arms differ by genotype and "
                 "treatment but have no within-unit comparison",
    }


def from_factorial(accession):
    """A 2x2 on a continuous measurement, which the exact-test floor does not bind.

    Every other axis here is a two-arm comparison scored by an exact test on
    discordant pairs, so its smallest attainable p is 2 / 2**n. A factorial
    fitted on log2 abundance is bounded by its residual degrees of freedom
    instead, so this axis reports what it actually attained rather than a
    floor it does not have.
    """
    paths = sorted(REPORTS.glob("factorial/{}*.tsv".format(accession)))
    if not paths:
        return None
    rows = _rows(paths[0])
    if not rows:
        return None
    units = 0
    for row in rows:
        units = max(units, sum(int(row["n_" + c.replace("+", "_")])
                               for c in ("NORM+VEH", "NORM+BAF",
                                         "HYPO+VEH", "HYPO+BAF")))
    hits = sum(1 for r in rows if float(r["q_interaction"]) < ALPHA)
    smallest = min(float(r["p_interaction"]) for r in rows)
    return {
        "n_biological_units": units,
        "unit_definition": "specimen, one per 2x2 cell position; re-injections averaged first",
        "paired_test_available": "no; crossed factorial, not a paired design",
        "min_attainable_p": "{:.6g}".format(smallest),
        "reaches_alpha": "yes" if hits else "no",
        "n_peptides_or_proteins": len(rows),
        "source": str(paths[0].relative_to(REPO)).replace(chr(92), "/"),
        "limit": "replicate type undocumented in the deposit; exploratory",
    }


READERS = {
    "stage7": from_stage7,
    "sample_map": from_sample_map,
    "differential": from_differential,
    "canonical": from_canonical,
    "factorial": from_factorial,
}


def build_ledger():
    rows, missing = [], []
    for axis, perturbation, accession, layer, reader in AXES:
        found = READERS[reader](accession)
        if found is None:
            missing.append((accession, reader))
            continue
        n = found["n_biological_units"]
        floor = min_attainable_p(n) if n else 1.0
        rows.append({
            "axis": axis,
            "perturbation": perturbation,
            "accession": accession,
            "evidence_layer": layer,
            "min_attainable_p": "{:.6g}".format(floor),
            "reaches_alpha": "yes" if floor < ALPHA else "no",
            **found,
        })
    return rows, missing


def pairings(ledger):
    """Every two-axis combination, inheriting the weaker axis."""
    by_axis = {}
    for row in ledger:
        best = by_axis.get(row["axis"])
        if best is None or int(row["n_biological_units"]) > int(best["n_biological_units"]):
            by_axis[row["axis"]] = row

    names = sorted(by_axis)
    out = []
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            a, b = by_axis[left], by_axis[right]
            weaker = a if int(a["n_biological_units"]) <= int(b["n_biological_units"]) else b
            n = int(weaker["n_biological_units"])
            # Adequacy is whether an axis's own design can reach alpha, not
            # whether it is paired. A paired exact test needs n >= 6; a
            # factorial on a continuous measurement is bounded by its
            # residual degrees of freedom instead, so it is asked the same
            # question in its own terms.
            supportable = all(row["reaches_alpha"].startswith("yes")
                              for row in (a, b))
            out.append({
                "hypothesis": "{} x {}".format(left, right),
                "axis_a": left,
                "axis_b": right,
                "accession_a": a["accession"],
                "accession_b": b["accession"],
                "limiting_axis": weaker["axis"],
                "limiting_n": n,
                "statistically_supportable": "yes" if supportable else "no",
                "reason": "" if supportable else
                          "the {} axis (n={}) cannot reach p<{}; its smallest "
                          "attainable p is {}, and a paired exact test needs "
                          "n>={}".format(weaker["axis"], n, ALPHA,
                                         weaker["min_attainable_p"],
                                         units_needed(ALPHA)),
            })
    return out


def write(rows, path, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".partial")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(schema.TAB.join(fields) + chr(10))
        for row in rows:
            fh.write(schema.TAB.join(str(row.get(f, "")) for f in fields) + chr(10))
    tmp.replace(path)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(REPORTS / "synthesis"))
    args = parser.parse_args()
    out_dir = Path(args.out)

    ledger, missing = build_ledger()
    if not ledger:
        print("BLOCKED: no axis produced a table.")
        print("  unblock by running the adapters in integration/adapters/")
        return 2

    path = write(ledger, out_dir / "perturbation_axis_ledger.tsv", LEDGER_FIELDS)
    print("{}: {} accession-layers across {} axes".format(
        path.name, len(ledger), len({r["axis"] for r in ledger})))
    for row in ledger:
        print("  {:<14} {} {:<15} n={} floor={} reaches p<0.05: {}".format(
            row["axis"], row["accession"], row["evidence_layer"],
            row["n_biological_units"], row["min_attainable_p"], row["reaches_alpha"]))

    for accession, reader in missing:
        print("  MISSING: {} has no {} table; excluded rather than assumed".format(
            accession, reader))

    combos = pairings(ledger)
    path = write(combos, out_dir / "combination_hypotheses.tsv",
                 ("hypothesis", "axis_a", "axis_b", "accession_a", "accession_b",
                  "limiting_axis", "limiting_n", "statistically_supportable", "reason"))
    supportable = [c for c in combos if c["statistically_supportable"] == "yes"]
    print("{}: {} pairings, {} statistically supportable".format(
        path.name, len(combos), len(supportable)))
    print("  A paired exact McNemar needs n>={} units to reach p<{}.".format(
        units_needed(ALPHA), ALPHA))
    print("  The deepest axis here carries n={}.".format(
        max(int(r["n_biological_units"]) for r in ledger)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
