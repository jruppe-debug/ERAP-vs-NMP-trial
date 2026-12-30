"""Compare a regenerated table against the preserved historical one.

Byte equality is the wrong test here and would fail for reasons that carry no
scientific meaning: float repr, column order, line endings, the order pandas
happens to emit rows in. The criterion the execution contract sets instead is
agreement on what a result means:

    exact      - identifiers, categorical values, integer counts, the key set
    tolerance  - floating-point columns, within a stated relative tolerance
    reported   - every row present in one table and not the other, and every
                 column that exists in one and not the other

Nothing is dropped quietly. A column that cannot be compared (mixed types,
unparseable) is listed as such rather than skipped.

Rows are matched on a key, not on position, so a reordering is not a
difference. Where no key is given, the comparison falls back to position and
says so.

Run:
    python tools/compare_tables.py --original <dir> --candidate <dir> --key peptide_sequence,accession,contrast
    python tools/compare_tables.py --original a.tsv --candidate b.tsv --json out.json

Exit code 0 when every file agrees, 1 when any does not. Reads only.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pandas as pd

DEFAULT_RTOL = 1e-9
DEFAULT_ATOL = 1e-12


def read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[""])


def as_float(series: pd.Series) -> pd.Series | None:
    """Return the series as floats, or None when it is not numeric."""
    converted = pd.to_numeric(series, errors="coerce")
    nonblank = series.notna()
    # Numeric only if every non-blank value parsed. A single unparseable value
    # means this is a text column that happens to hold digits in most rows.
    if nonblank.sum() and converted[nonblank].isna().any():
        return None
    return converted


def close(a: float, b: float, rtol: float, atol: float) -> bool:
    if math.isnan(a) and math.isnan(b):
        return True
    return math.isclose(a, b, rel_tol=rtol, abs_tol=atol)


def compare_frames(
    original: pd.DataFrame,
    candidate: pd.DataFrame,
    key: list[str],
    rtol: float,
    atol: float,
) -> dict[str, object]:
    report: dict[str, object] = {
        "original_rows": int(len(original)),
        "candidate_rows": int(len(candidate)),
        "columns_only_in_original": sorted(set(original.columns) - set(candidate.columns)),
        "columns_only_in_candidate": sorted(set(candidate.columns) - set(original.columns)),
        "key": key,
    }

    usable_key = [c for c in key if c in original.columns and c in candidate.columns]
    report["key_used"] = usable_key
    report["key_mode"] = "key" if usable_key else "position"

    if usable_key:
        orig = original.set_index(usable_key, drop=False)
        cand = candidate.set_index(usable_key, drop=False)
        if orig.index.has_duplicates or cand.index.has_duplicates:
            report["key_not_unique"] = True
            report["key_mode"] = "position"
            orig, cand = original.reset_index(drop=True), candidate.reset_index(drop=True)
            shared_index = orig.index.intersection(cand.index)
            report["rows_only_in_original"] = int(len(orig) - len(shared_index))
            report["rows_only_in_candidate"] = int(len(cand) - len(shared_index))
        else:
            shared_index = orig.index.intersection(cand.index)
            report["rows_only_in_original"] = sorted(
                str(k) for k in orig.index.difference(cand.index)
            )[:50]
            report["rows_only_in_candidate"] = sorted(
                str(k) for k in cand.index.difference(orig.index)
            )[:50]
            report["n_rows_only_in_original"] = int(len(orig.index.difference(cand.index)))
            report["n_rows_only_in_candidate"] = int(len(cand.index.difference(orig.index)))
    else:
        orig, cand = original.reset_index(drop=True), candidate.reset_index(drop=True)
        shared_index = orig.index.intersection(cand.index)
        report["rows_only_in_original"] = int(len(orig) - len(shared_index))
        report["rows_only_in_candidate"] = int(len(cand) - len(shared_index))

    orig = orig.loc[shared_index]
    cand = cand.loc[shared_index]
    report["rows_compared"] = int(len(shared_index))

    exact_cols: list[str] = []
    numeric_cols: list[str] = []
    mismatches: dict[str, dict[str, object]] = {}

    for col in [c for c in original.columns if c in candidate.columns]:
        left, right = orig[col], cand[col]
        lf, rf = as_float(left), as_float(right)
        if lf is not None and rf is not None:
            numeric_cols.append(col)
            bad = [
                i
                for i, (a, b) in enumerate(zip(lf.to_numpy(), rf.to_numpy()))
                if not close(float(a), float(b), rtol, atol)
            ]
            if bad:
                worst = max(
                    bad,
                    key=lambda i: abs(float(lf.iloc[i]) - float(rf.iloc[i]))
                    if not (math.isnan(float(lf.iloc[i])) or math.isnan(float(rf.iloc[i])))
                    else 0.0,
                )
                mismatches[col] = {
                    "kind": "numeric",
                    "n_differing": len(bad),
                    "example_key": str(orig.index[worst]),
                    "original": str(left.iloc[worst]),
                    "candidate": str(right.iloc[worst]),
                }
        else:
            exact_cols.append(col)
            differ = left.fillna("<NA>").ne(right.fillna("<NA>"))
            n = int(differ.sum())
            if n:
                first = int(differ.to_numpy().nonzero()[0][0])
                mismatches[col] = {
                    "kind": "exact",
                    "n_differing": n,
                    "example_key": str(orig.index[first]),
                    "original": str(left.iloc[first]),
                    "candidate": str(right.iloc[first]),
                }

    report["columns_compared_exact"] = exact_cols
    report["columns_compared_numeric"] = numeric_cols
    report["mismatched_columns"] = mismatches
    unmatched = [
        report.get("n_rows_only_in_original", report.get("rows_only_in_original")),
        report.get("n_rows_only_in_candidate", report.get("rows_only_in_candidate")),
    ]
    report["agrees"] = (
        not mismatches
        and not report["columns_only_in_original"]
        and not report["columns_only_in_candidate"]
        and all(u in (0, []) for u in unmatched)
    )
    return report


def compare_path(
    original: Path, candidate: Path, key: list[str], rtol: float, atol: float
) -> dict[str, object]:
    if not candidate.exists():
        return {"agrees": False, "error": "candidate missing"}
    if not original.exists():
        return {"agrees": False, "error": "original missing"}
    return compare_frames(read_table(original), read_table(candidate), key, rtol, atol)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--key", default="", help="comma-separated key columns")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    parser.add_argument("--json", default="")
    parser.add_argument("--glob", default="*.tsv")
    args = parser.parse_args()

    key = [c for c in args.key.split(",") if c]
    original, candidate = Path(args.original), Path(args.candidate)

    results: dict[str, dict[str, object]] = {}
    if original.is_dir():
        for path in sorted(original.glob(args.glob)):
            results[path.name] = compare_path(path, candidate / path.name, key, args.rtol, args.atol)
        for path in sorted(candidate.glob(args.glob)):
            if path.name not in results:
                results[path.name] = {"agrees": False, "error": "no original to compare against"}
    else:
        results[original.name] = compare_path(original, candidate, key, args.rtol, args.atol)

    failed = [name for name, r in results.items() if not r.get("agrees")]
    for name, r in results.items():
        mark = "OK  " if r.get("agrees") else "DIFF"
        if "error" in r:
            print(f"{mark} {name}: {r['error']}")
            continue
        detail = ""
        if r.get("mismatched_columns"):
            detail = " cols=" + ",".join(sorted(r["mismatched_columns"]))
        print(
            f"{mark} {name}: rows {r['original_rows']}->{r['candidate_rows']}, "
            f"compared {r['rows_compared']}{detail}"
        )

    if args.json:
        Path(args.json).write_text(json.dumps(results, indent=2), encoding="utf-8")
        print(f"wrote {args.json}")

    print(f"{len(results) - len(failed)}/{len(results)} tables agree")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
