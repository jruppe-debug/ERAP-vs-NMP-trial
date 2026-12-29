from integration.staging.build_stage3_download_manifest import choose

def test_raw_spectra_not_selected():
    assert choose("PXD055207", "HT29_Autophagy_IPP_Progenesis_Output.mgf", "", "")[0] == "DEFER"

def test_pxd054097_treatment_tables_selected():
    assert choose("PXD054097", "MaMel63a_IFNg_T1.csv.gz.pep.annotated.csv.gz", "", "")[0] == "DOWNLOAD"

def test_ambiguous_ipm114_held():
    assert choose("PXD054097", "IPM114_SKMel28_1.csv.gz.pep.annotated.csv.gz", "", "")[0] == "HOLD"

def test_pxd061731_cached_outputs_not_re_downloaded():
    assert choose("PXD061731", "db.peptides.csv", "", "")[0] == "CACHE"

def test_prm_stays_separate():
    assert choose("PXD066995", "results_optiPRM_lPRM.csv", "", "")[0] == "DEFER"

def test_prefixed_conditionsetup_included():
    assert choose("PXD066995", "H1048_SMG1i_directDIA_CV_-65_no-rep3_ConditionSetup.tsv", "", "")[0] == "DOWNLOAD"
