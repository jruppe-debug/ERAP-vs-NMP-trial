#!/usr/bin/env python3
"""Summarize Stage 3 file profiling, especially parsing errors and skipped files."""
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROFILE = ROOT / "reports/integration/downloaded_file_profiles.tsv"
DEFAULT_OUT = ROOT / "reports/integration/profile_error_triage.tsv"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profiles", default=str(DEFAULT_PROFILE))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    p = Path(args.profiles)
    if not p.exists():
        raise SystemExit(f"Profile report not found: {p}")
    df = pd.read_csv(p, sep="\t", dtype=str).fillna("")
    if "status" not in df.columns:
        raise SystemExit("Profile report has no 'status' column")
    print("PROFILE STATUS COUNTS")
    print(df.status.value_counts(dropna=False).to_string())
    cols = [c for c in ["accession", "file_name", "path", "size_bytes", "status", "error"] if c in df]
    triage = df[df.status.isin(["PROFILE_ERROR", "SKIPPED_NON_TABLE"])][cols].copy()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    triage.to_csv(out, sep="\t", index=False)
    print(f"\nWrote {out} ({len(triage)} rows)")
    errors = df[df.status == "PROFILE_ERROR"]
    if not errors.empty:
        print("\nPROFILE ERRORS (investigate; do not silently skip):")
        for _, r in errors.iterrows():
            print(f"- {r.get('accession','')} | {r.get('file_name','')} | {r.get('error','')}")

if __name__ == "__main__":
    main()
