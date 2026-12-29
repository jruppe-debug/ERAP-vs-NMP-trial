#!/usr/bin/env python3
"""Create a curated, non-downloading shortlist from Stage 2 PRIDE inventories.

The script does not select files for download. It classifies likely useful files,
labels their intended evidence role, and preserves the original manifest fields.
"""
from __future__ import annotations
import argparse
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_REVIEW = ROOT / "reports/integration/search_file_review.tsv"
DEFAULT_OUT = ROOT / "reports/integration/first_wave_file_shortlist.tsv"

# These are study families / intended analytical roles, not claims of independence.
FAMILY = {
    "PXD054097": ("melanoma_MAPKi_pSILAC_2024", "quantitative_immunopeptidomics"),
    "PXD054417": ("Panc1_DIA_low_input_2025", "DIA_immunopeptidomics_and_assay_depth"),
    "PXD054491": ("Stratikos_ERAP1_2025", "ERAP1_immunopeptidomics_part_I"),
    "PXD054494": ("Stratikos_ERAP1_2025", "ERAP1_immunopeptidomics_part_II"),
    "PXD055207": ("HT29_hypoxia_autophagy_2025", "factorial_immunopeptidomics"),
    "PXD060572": ("Stratikos_ERAP1_2025", "orthogonal_whole_proteome_not_pMHC"),
    "PXD061731": ("DMG_H3K27M_2026", "H3K27M_glioma_immunopeptidomics"),
    "PXD066995": ("SCLC_NMD_SM G1i_2026".replace(" ", ""), "NMD_inhibition_immunopeptidomics"),
}


def classify(acc: str, name: str, category: str, local_cache: Path) -> dict | None:
    n = name.lower()
    cache = False
    role = "manual_review"
    action = "inspect_before_selection"
    use = "Review file contents and sample linkage before download."
    design = "Do not infer independent replicates from file count."
    priority = "P1"

    if acc == "PXD054097":
        if n.endswith(".pep.annotated.csv.gz") or n.endswith(".pep.annotated.csv"):
            role = "peptide_identification_and_quantification"
            action = "candidate_download"
            use = "Per-experiment annotated HLA peptide results; retain isotope ratios and original annotations."
            design = "pSILAC pooled treatment/control design; parse cell line, inhibitor, resistance state and timepoint; do not count T1/T2 as biological n until sample_info confirms."
        elif n in {"sample_info.xlsx", "results_tab.xlsx"}:
            role = "sample_design_and_analysis_metadata"
            action = "candidate_download"
            use = "Required to map annotated peptide files to experimental conditions and reported contrasts."
            design = "Use with SDRF; workbook is authoritative supplementary context, not a biological replicate."
        elif n.endswith(".fasta"):
            role = "search_reference_fasta"
            action = "optional_reference"
            use = "Reference sequence database for peptide-source reconciliation."
            design = "Preserve exact FASTA version per model/experiment."
        else:
            return None

    elif acc == "PXD054417":
        if "diann_main_report" in n or n.endswith("main_report.tsv"):
            role = "diann_precursor_report"
            action = "candidate_download"
            use = "Primary DIA-NN result table; inspect precursor-level quantities, q-values and run columns."
            design = "Separate IFN/cytokine condition, time, cell-input amount and technical replicate; do not pool low-input levels."
        elif "spectral_library" in n:
            role = "diann_spectral_library"
            action = "companion_optional"
            use = "Companion library for peptide/precursor annotation; not an independent sample matrix."
            design = "Use as annotation evidence only."
        else:
            return None

    elif acc in {"PXD054491", "PXD054494"}:
        if "peptide_list" in n or ("spectronaut" in n and n.endswith(".sne")):
            role = "published_erap1_immunopeptidome_result"
            action = "candidate_download"
            use = "Primary published ERAP1 HLA-I peptide result; inspect peptide list and Spectronaut output together."
            design = "Same Stratikos 2025 study family across Part I/II; treat as one publication family, not two independent studies."
        elif n.endswith(".sdrf.tsv") or n.endswith(".sdrf.csv"):
            role = "sample_design_metadata"
            action = "already_in_inventory"
            use = "Map sample identifiers, perturbation arms and technical runs."
            design = "Resolve sample-to-run hierarchy before inference."
        else:
            return None

    elif acc == "PXD055207":
        if n == "ht29_autophagy_ipp_peptides.csv":
            role = "published_immunopeptidome_peptide_table"
            action = "candidate_download"
            use = "Primary HT29 HLA-I peptide table for hypoxia × BafA1 analysis."
            design = "Preserve four-arm factorial structure: normoxia, normoxia+BafA1, hypoxia, hypoxia+BafA1. Test interaction only if biological replication and quantitative data support it."
        elif "autophagy_ipp_progenesis_output" in n and n.endswith((".mgf", ".mzxml")):
            role = "peak_or_spectrum_file"
            action = "raw_reprocessing_only"
            use = "Peak/spectrum input for independent search reprocessing, not a finalized peptide table."
            design = "Do not parse as peptide-level abundance data."
        else:
            return None

    elif acc == "PXD060572":
        if "matrix" in n or n.endswith(".xic.parquet") or n.endswith(".xlsx"):
            role = "whole_proteome_or_intermediate_quantification"
            action = "orthogonal_proteome_candidate"
            use = "A375 whole-proteome / XIC evidence; useful to contextualize source-protein abundance, not HLA peptide presentation."
            design = "Same Stratikos 2025 ERAP1 study family; pair with PXD054491/494 but never count as an immunopeptidome accession."
        else:
            return None
        priority = "P2"

    elif acc == "PXD061731":
        if n in {"db.peptides.csv", "db.psms.csv", "db.proteins.csv", "db.modifiedpeptide.csv", "db.protein-peptides.csv"}:
            role = "peaks_identification_output"
            action = "use_existing_cache_first"
            use = "Published PEAKS result table; use local cache if current and provenance-matched."
            design = "Map B/K/T/P/U model codes and H3K27M status/perturbation from SDRF and submission form; preserve sample/model structure."
            cache_path = local_cache / "cache" / "pxd061731_peaks" / name
            cache = cache_path.exists()
        elif n == "ms_sample_submission_form_v1.xlsx":
            role = "sample_design_metadata"
            action = "candidate_download"
            use = "Map raw/peak acquisition names to model and condition metadata."
            design = "Use alongside SDRF; do not infer condition from file-name tokens alone."
        else:
            return None

    elif acc == "PXD066995":
        if "report_immunopeptidomics_v2_pivot" in n:
            role = "directdia_peptide_pivot_report"
            action = "candidate_download"
            use = "Primary peptide-level DirectDIA report for the H1048 SMG1i contrasts."
            design = "Keep CV -50 and CV -65 analyses separate; no-rep3 in filenames is a replication/QC warning."
        elif "report_immunopeptidomics_fragments_v2_normal" in n:
            role = "directdia_fragment_evidence"
            action = "companion_candidate"
            use = "Fragment-level support/QC for peptide report; not an independent peptide-level sample table."
            design = "Use for identification confidence, not as another biological replicate."
        elif n in {"conditionsetup.tsv", "file_sample_matching.csv"}:
            role = "sample_design_and_file_matching"
            action = "candidate_download"
            use = "Required to map DirectDIA runs to treatment and sample conditions."
            design = "Resolve treatment, replicate and input/run hierarchy before statistics."
        elif "optiprm" in n or "prm" in n:
            role = "targeted_validation_assay"
            action = "separate_validation_layer"
            use = "PRM validation evidence; keep separate from discovery DIA dataset."
            design = "Do not combine PRM validation rows with discovery runs as independent replicates."
        elif n.endswith(".fasta"):
            role = "search_reference_fasta"
            action = "optional_reference"
            use = "Reference sequence set for neoantigen/source mapping."
            design = "Preserve version and provenance."
        else:
            return None

    if action == "use_existing_cache_first" and cache:
        action = "already_cached_verify_provenance"
    return {
        "accession": acc,
        "study_family": FAMILY.get(acc, ("unknown", "unknown"))[0],
        "analysis_role": FAMILY.get(acc, ("unknown", "unknown"))[1],
        "file_category": category,
        "file_name": name,
        "suggested_role_v2": role,
        "recommended_action": action,
        "already_cached": "YES" if cache else "NO",
        "use_in_workflow": use,
        "design_warning": design,
        "selection": "NO",
        "selection_reason": "",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--review", default=str(DEFAULT_REVIEW))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    inp = Path(args.review)
    if not inp.exists():
        raise SystemExit(f"Cannot find {inp}. Run build_review_manifests.py first.")
    df = pd.read_csv(inp, sep="\t", dtype=str).fillna("")
    rows = []
    for _, r in df.iterrows():
        item = classify(str(r.get("accession", "")), str(r.get("file_name", "")),
                        str(r.get("file_category", "")), ROOT)
        if item:
            # preserve exact source URL, size and file metadata for the later approved downloader
            for col in ("project_title", "study_doi", "organism", "disease", "file_extension",
                        "size_bytes", "size_mb", "download_url", "local_path", "download_status"):
                item[col] = r.get(col, "")
            rows.append(item)
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys()) if rows else ["accession", "file_name", "recommended_action"]
    pd.DataFrame(rows, columns=cols).sort_values(["accession", "recommended_action", "file_name"]).to_csv(out, sep="\t", index=False)
    present = sorted(set(df.accession.astype(str)))
    print(f"Wrote {out} ({len(rows)} curated file candidates)")
    print("First-wave accession inventories present:", ", ".join(a for a in FAMILY if a in present))
    print("No selection flags changed; all rows remain selection=NO.")

if __name__ == "__main__":
    main()
