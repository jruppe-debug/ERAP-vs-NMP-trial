import importlib.util
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('qc',ROOT/'integration/analysis/paired_depth_qc.py')
qc=importlib.util.module_from_spec(spec); spec.loader.exec_module(qc)


def test_pair_validator_rejects_multiple_biological_samples_per_arm():
    d=pd.DataFrame([
      {'sample_id':'C1a','pair_id':'P1','condition':'control'},
      {'sample_id':'C1b','pair_id':'P1','condition':'control'},
      {'sample_id':'T1','pair_id':'P1','condition':'treated'},
      {'sample_id':'C2','pair_id':'P2','condition':'control'},
      {'sample_id':'T2','pair_id':'P2','condition':'treated'},
    ])
    try:
        qc.validate_pair_design(d)
    except ValueError as e:
        assert 'multiple biological sample_ids' in str(e)
    else:
        raise AssertionError('multiple biological samples per pair/arm need a hierarchical model or prespecified aggregation')


def test_keratin_and_high_kr_are_flagged_not_discarded():
    d=pd.DataFrame([
      {'run_id':'R1','sample_id':'S1','peptide':'AAAAAAAK','source_gene':'KRT8','psm_count':'10'},
      {'run_id':'R1','sample_id':'S1','peptide':'SLYNTVATL','source_gene':'GENE1','psm_count':'2'},
      {'run_id':'R1','sample_id':'S1','peptide':'PEPTIDER','source_gene':'GENE2','psm_count':'8'},
    ])
    q=qc.make_run_qc(d).iloc[0]
    assert q.keratin_detected_flag
    assert q.high_KR_tail_flag
    assert q.psm_total==20


def test_rarefaction_returns_detection_frequencies():
    d=pd.DataFrame([
      {'peptide':'AAAAAAAAA','source_gene':'G1','psm_count':8},
      {'peptide':'CCCCCCCCC','source_gene':'G2','psm_count':2},
    ])
    out=qc.rarefy_sample(d,target=5,draws=200,rng=__import__('numpy').random.default_rng(1))
    assert out.detection_frequency.between(0,1).all()
    assert (out.rarefaction_target==5).all()
    assert len(out)==2
