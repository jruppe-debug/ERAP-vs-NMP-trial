#!/usr/bin/env python3
"""Exploratory PXD066995 CV-stratified peptide detection/abundance summaries.

CV -50 and CV -65 are analyzed independently. CVs are not counted as
independent biological replicates. The bioN label is retained but no paired
inference is performed. This script produces descriptive/exploratory outputs;
it does not establish NMD causality, T-cell immunogenicity, or drug synergy.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = ROOT / "data/processed/PXD066995/sample_resolved"
DEFAULT_OUT = ROOT / "reports/integration/PXD066995_exploratory"


def bh_adjust(pvalues: pd.Series) -> pd.Series:
    p = pd.to_numeric(pvalues, errors="coerce")
    out = pd.Series(np.nan, index=p.index, dtype=float)
    valid = p.notna()
    if not valid.any():
        return out
    vals = p.loc[valid].to_numpy(dtype=float)
    order = np.argsort(vals)
    ranked = vals[order]
    n = len(ranked)
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    restored = np.empty(n, dtype=float)
    restored[order] = q
    out.loc[valid] = restored
    return out


def summarize(long_df: pd.DataFrame, q_cutoff: float = 0.01) -> tuple[pd.DataFrame, pd.DataFrame]:
    required = {"cv", "sample_id", "treatment_group", "peptide_sequence", "q_value", "total_quantity"}
    missing = required - set(long_df.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")

    d = long_df.copy()
    d["q_value"] = pd.to_numeric(d["q_value"], errors="coerce")
    d["total_quantity"] = pd.to_numeric(d["total_quantity"], errors="coerce")
    d = d[d["peptide_sequence"].astype(str).str.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", na=False)]
    # Collapse repeated precursor/protein rows within one peptide/sample using the
    # most confident q-value and maximum quantity. This avoids row-level pseudoreplication.
    sample_pep = (d.groupby(["cv", "peptide_sequence", "sample_id", "treatment_group"], as_index=False)
                    .agg(q_value=("q_value", "min"), total_quantity=("total_quantity", "max")))
    sample_pep["detected"] = sample_pep["q_value"].le(q_cutoff) & sample_pep["total_quantity"].gt(0)

    results = []
    sample_summary = []
    for cv, cdf in sample_pep.groupby("cv"):
        controls = sorted(cdf.loc[cdf.treatment_group.eq("control"), "sample_id"].unique())
        treated = sorted(cdf.loc[cdf.treatment_group.eq("SMG1i"), "sample_id"].unique())
        all_peps = sorted(cdf.peptide_sequence.unique())
        sample_summary.append({
            "cv": cv, "control_samples": len(controls), "SMG1i_samples": len(treated),
            "control_sample_ids": ";".join(controls), "SMG1i_sample_ids": ";".join(treated),
            "peptides_evaluated": len(all_peps),
            "control_detected_peptides_total": int(cdf.loc[cdf.treatment_group.eq("control") & cdf.detected].groupby("sample_id")["peptide_sequence"].nunique().sum()),
            "SMG1i_detected_peptides_total": int(cdf.loc[cdf.treatment_group.eq("SMG1i") & cdf.detected].groupby("sample_id")["peptide_sequence"].nunique().sum()),
            "interpretation": "CV-specific exploratory summary; samples are the units, not peptide rows; no pairing assumed."
        })
        for pep in all_peps:
            x = cdf[cdf.peptide_sequence.eq(pep)]
            c = x[x.treatment_group.eq("control")]
            t = x[x.treatment_group.eq("SMG1i")]
            if len(c) == 0 or len(t) == 0:
                continue
            cdet = c.detected.astype(bool).to_numpy()
            tdet = t.detected.astype(bool).to_numpy()
            a = int(tdet.sum()); b = int((~tdet).sum()); cc = int(cdet.sum()); dd = int((~cdet).sum())
            # Two-sided exact test; small n is explicitly retained and adjusted.
            pval = fisher_exact([[a, b], [cc, dd]], alternative="two-sided").pvalue
            cvals = np.log2(c.loc[c.detected & c.total_quantity.gt(0), "total_quantity"].astype(float) + 1)
            tvals = np.log2(t.loc[t.detected & t.total_quantity.gt(0), "total_quantity"].astype(float) + 1)
            cmed = float(cvals.median()) if len(cvals) else np.nan
            tmed = float(tvals.median()) if len(tvals) else np.nan
            results.append({
                "cv": cv, "peptide_sequence": pep,
                "n_control": len(c), "n_SMG1i": len(t),
                "control_detected_n": cc, "SMG1i_detected_n": a,
                "control_detection_fraction": cc / len(c), "SMG1i_detection_fraction": a / len(t),
                "delta_detection_fraction_SMG1i_minus_control": a / len(t) - cc / len(c),
                "control_median_log2_quantity_plus1_detected": cmed,
                "SMG1i_median_log2_quantity_plus1_detected": tmed,
                "delta_median_log2_quantity_plus1": tmed - cmed if np.isfinite(cmed) and np.isfinite(tmed) else np.nan,
                "fisher_detection_p": pval,
                "statistical_unit": "sample",
                "design_status": "unpaired_exploratory_only; pairing not established by bioN token",
            })
    effects = pd.DataFrame(results)
    if len(effects):
        effects["fisher_detection_q_within_CV"] = effects.groupby("cv")["fisher_detection_p"].transform(bh_adjust)
    return effects, pd.DataFrame(sample_summary)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", default=str(DEFAULT_INPUT))
    ap.add_argument("--outdir", default=str(DEFAULT_OUT))
    ap.add_argument("--q-cutoff", type=float, default=0.01)
    args = ap.parse_args()
    inp, out = Path(args.input_dir), Path(args.outdir)
    paths = sorted(inp.glob("PXD066995_*_sample_resolved.tsv"))
    if not paths:
        raise SystemExit(f"No sample-resolved TSVs found in {inp}. Run build_pxd066995_long.py first.")
    frames = [pd.read_csv(p, sep="\t", low_memory=False) for p in paths]
    long_df = pd.concat(frames, ignore_index=True)
    effects, sample_summary = summarize(long_df, args.q_cutoff)
    out.mkdir(parents=True, exist_ok=True)
    effects.to_csv(out / "PXD066995_cv_specific_peptide_effects.tsv", sep="\t", index=False)
    sample_summary.to_csv(out / "PXD066995_cv_sample_summary.tsv", sep="\t", index=False)
    # Cross-CV concordance only for peptides measured in both settings.
    if len(effects):
        piv = effects.pivot_table(index="peptide_sequence", columns="cv", values="delta_detection_fraction_SMG1i_minus_control", aggfunc="first")
        cols = list(piv.columns)
        if len(cols) >= 2:
            c1, c2 = cols[:2]
            comp = piv[[c1, c2]].dropna().reset_index()
            comp["same_direction"] = np.sign(comp[c1]) == np.sign(comp[c2])
            comp.to_csv(out / "PXD066995_cross_CV_direction_concordance.tsv", sep="\t", index=False)
    print(f"Wrote {len(effects):,} peptide-by-CV exploratory effects to {out}")
    print("Do not interpret these as paired tests or combination-synergy evidence.")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
