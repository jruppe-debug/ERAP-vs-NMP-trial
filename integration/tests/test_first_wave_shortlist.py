from integration.staging.build_first_wave_shortlist import classify
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def test_pxd054097_pep_annotated_is_candidate():
    x = classify("PXD054097", "MaMel63a_Ctrl_T1.csv.gz.pep.annotated.csv.gz", "SEARCH", ROOT)
    assert x["suggested_role_v2"] == "peptide_identification_and_quantification"
    assert x["recommended_action"] == "candidate_download"

def test_pxd054417_diann_report_is_primary():
    x = classify("PXD054417", "Panc1_HLAp_Small_DIA_DIANN_main_Report.tsv", "SEARCH", ROOT)
    assert x["suggested_role_v2"] == "diann_precursor_report"

def test_pxd060572_not_pmhc():
    x = classify("PXD060572", "Stratikos_30431_181224_report.pr_matrix.tsv", "SEARCH", ROOT)
    assert x["analysis_role"] == "orthogonal_whole_proteome_not_pMHC"

def test_pxd061731_reuses_local_cache_when_present():
    x = classify("PXD061731", "db.peptides.csv", "SEARCH", ROOT)
    assert x["suggested_role_v2"] == "peaks_identification_output"
    assert x["recommended_action"] in {"use_existing_cache_first", "already_cached_verify_provenance"}

def test_pxd066995_separates_prm_validation():
    x = classify("PXD066995", "results_optiPRM_lPRM.csv", "SEARCH", ROOT)
    assert x["recommended_action"] == "separate_validation_layer"

