import importlib.util
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('wf',ROOT/'integration/run_workflow.py')
wf=importlib.util.module_from_spec(spec); spec.loader.exec_module(wf)

def test_normalization_and_validation():
    d=pd.DataFrame([
      {'sample_id':'C1','pair_id':'P1','condition':'control','peptide':'slYNTVATL','source_gene':'GENE1'},
      {'sample_id':'T1','pair_id':'P1','condition':'treated','peptide':'SLYNTVATL','source_gene':'GENE1'},
    ])
    out=wf.normalize_frame(d)
    assert out.peptide.iloc[0]=='SLYNTVATL'
    assert out.peptide_length.iloc[0]==9

def test_exact_mcnemar():
    assert wf.mcnemar_exact(4,0)==0.125
    assert wf.mcnemar_exact(0,0)==1.0

def test_bh_monotonic():
    q=wf.bh([0.001,0.02,0.5])
    assert all(0<=x<=1 for x in q)
    assert q[0] <= q[1] <= q[2]

def test_pathway_gmt_present():
    p=ROOT/'integration/config/pathways.gmt'
    assert p.exists() and 'COSTIMULATION' in p.read_text()

def test_partial_pair_ids_are_rejected(tmp_path):
    wf.PROC=tmp_path/'processed'
    raw=pd.DataFrame([
      {'sample_id':'C1','pair_id':'P1','condition':'control','peptide':'SLYNTVATL','source_gene':'GENE1'},
      {'sample_id':'T1','pair_id':'P1','condition':'treated','peptide':'SLYNTVATL','source_gene':'GENE1'},
      {'sample_id':'C2','pair_id':'','condition':'control','peptide':'GILGFVFTL','source_gene':'GENE2'},
    ])
    d=wf.normalize_frame(raw)
    wf.write_table(d, wf.PROC/'X'/'peptide_observations')
    try:
        wf.analyze('X')
    except ValueError as e:
        assert 'silently drop' in str(e)
    else:
        raise AssertionError('partial pair IDs should fail closed')


def test_blank_sample_id_rejected():
    raw=pd.DataFrame([{'sample_id':'','pair_id':'P1','condition':'control','peptide':'SLYNTVATL','source_gene':'GENE1'}])
    try:
        wf.normalize_frame(raw)
    except ValueError as e:
        assert 'sample_id cannot be blank' in str(e)
    else:
        raise AssertionError('blank sample_id should fail')


def test_rarefaction_input_requires_explicit_threshold(tmp_path):
    wf.PROC=tmp_path/'processed'
    raw=pd.DataFrame([
      {'sample_id':'C1','pair_id':'P1','condition':'control','peptide':'SLYNTVATL','source_gene':'GENE1','detection_frequency':0.8},
      {'sample_id':'T1','pair_id':'P1','condition':'treated','peptide':'SLYNTVATL','source_gene':'GENE1','detection_frequency':0.8},
      {'sample_id':'C2','pair_id':'P2','condition':'control','peptide':'SLYNTVATL','source_gene':'GENE1','detection_frequency':0.8},
      {'sample_id':'T2','pair_id':'P2','condition':'treated','peptide':'SLYNTVATL','source_gene':'GENE1','detection_frequency':0.8},
    ])
    wf.write_table(raw, wf.PROC/'X'/'peptide_observations')
    try:
        wf.analyze('X')
    except ValueError as e:
        assert 'supply --detection-threshold' in str(e)
    else:
        raise AssertionError('rarefaction-frequency inputs must require an explicit threshold')
