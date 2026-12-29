import pandas as pd

from integration.ingest.build_pxd066995_long import load_sample_metadata, pivot_to_long
from integration.analysis.summarize_pxd066995 import summarize


def test_sample_map_joins_condition_setup_to_file_matching(tmp_path):
    setup = tmp_path / 'setup.tsv'
    matching = tmp_path / 'matching.csv'
    pd.DataFrame([
        {'Run Label':'H1048_ctrl_CV_-50_bio1','Condition':'H1048_ctrl_CV_-50','Replicate':'1','File Name':'OE2-1_DIA'},
        {'Run Label':'H1048_SMG1i_CV_-50_bio1','Condition':'H1048_SMG1i_CV_-50','Replicate':'1','File Name':'OE2-2_DIA'},
    ]).to_csv(setup, sep='\t', index=False)
    pd.DataFrame([
        {'file name':'OE2-1_DIA','sample name':'H1048_ctrl_CV_-50_bio1','method':'DIA'},
        {'file name':'OE2-2_DIA','sample name':'H1048_SMG1i_CV_-50_bio1','method':'DIA'},
    ]).to_csv(matching, index=False)
    got = load_sample_metadata(setup, matching, 'CV_-50')
    assert len(got) == 2
    assert set(got.sample_mapping_status) == {'matched_exact'}
    assert set(got.treatment_group) == {'control','SMG1i'}
    assert set(got.run_id) == {'OE2-1_DIA','OE2-2_DIA'}


def test_wide_directdia_pivot_converts_to_sample_long_and_retains_metrics():
    sample_labels = ['H1048_ctrl_CV_-50_bio1','H1048_SMG1i_CV_-50_bio1']
    sm = pd.DataFrame([
        {'accession':'PXD066995','cv':'CV_-50','sample_label':sample_labels[0],'run_id':'run1','condition_raw':'ctrl','treatment_group':'control','setup_replicate_ordinal':'1','replicate_tag':'bio1','sample_mapping_status':'matched_exact','pairing_status':'candidate_replicate_tag_only_not_confirmed'},
        {'accession':'PXD066995','cv':'CV_-50','sample_label':sample_labels[1],'run_id':'run2','condition_raw':'SMG1i','treatment_group':'SMG1i','setup_replicate_ordinal':'1','replicate_tag':'bio1','sample_mapping_status':'matched_exact','pairing_status':'candidate_replicate_tag_only_not_confirmed'},
    ])
    row = {'_source_row_number':'2','EG.IntModifiedPeptide':'_PEPTIDC[+57]E_','EG.PrecursorId':'prec1','PG.Genes':'GENE1','PG.ProteinGroups':'P12345','PG.FASTAHeader':'header','PG.FastaFiles':'human'}
    for i, label in enumerate(sample_labels, 1):
        row[f'[{i}] {label}.EG.Qvalue'] = 0.001
        row[f'[{i}] {label}.EG.MeanApexRT'] = 10 + i
        row[f'[{i}] {label}.EG.TotalQuantity (Settings)'] = 100 + i
    long_df, audit = pivot_to_long(pd.DataFrame([row]), sm, 'CV_-50', 'pivot.tsv')
    assert len(long_df) == 2
    assert set(long_df.peptide_sequence) == {'PEPTIDCE'}
    assert long_df.sequence_valid.all()
    assert long_df.total_quantity.tolist() == [101.0,102.0]
    assert audit['all_pivot_samples_exactly_joined'] is True


def test_stage5_does_not_assign_biological_pairs_from_bion_token():
    labels = ['H1048_ctrl_CV_-50_bio1','H1048_SMG1i_CV_-50_bio1']
    sm = pd.DataFrame([
        {'accession':'PXD066995','cv':'CV_-50','sample_label':labels[0],'run_id':'r1','condition_raw':'ctrl','treatment_group':'control','setup_replicate_ordinal':'1','replicate_tag':'bio1','sample_mapping_status':'matched_exact','pairing_status':'candidate_replicate_tag_only_not_confirmed'},
        {'accession':'PXD066995','cv':'CV_-50','sample_label':labels[1],'run_id':'r2','condition_raw':'SMG1i','treatment_group':'SMG1i','setup_replicate_ordinal':'1','replicate_tag':'bio1','sample_mapping_status':'matched_exact','pairing_status':'candidate_replicate_tag_only_not_confirmed'},
    ])
    row={'EG.IntModifiedPeptide':'_PEPTIDE_','EG.PrecursorId':'p1','PG.Genes':'G','PG.ProteinGroups':'P'}
    for i,label in enumerate(labels,1):
        row[f'[{i}] {label}.EG.Qvalue']=0.001
        row[f'[{i}] {label}.EG.MeanApexRT']=10
        row[f'[{i}] {label}.EG.TotalQuantity (Settings)']=100*i
    long_df,_=pivot_to_long(pd.DataFrame([row]),sm,'CV_-50','pivot.tsv')
    assert set(long_df.pairing_status)=={'candidate_replicate_tag_only_not_confirmed'}


def test_exploratory_summary_stratifies_cvs_and_adjusts_pvalues():
    rows=[]
    for cv in ['CV_-50','CV_-65']:
        for i in range(3):
            for group in ['control','SMG1i']:
                rows.append({'cv':cv,'sample_id':f'{cv}_{group}_{i}','treatment_group':group,'peptide_sequence':'PEPTIDE','q_value':0.001 if group=='SMG1i' else 0.5,'total_quantity':100 if group=='SMG1i' else 0})
    effects, summary=summarize(pd.DataFrame(rows),0.01)
    assert set(effects.cv)=={'CV_-50','CV_-65'}
    assert effects.groupby('cv').size().to_dict()=={'CV_-50':1,'CV_-65':1}
    assert effects['fisher_detection_q_within_CV'].notna().all()
    assert set(summary.control_samples)=={3}
    assert set(effects.design_status)=={'unpaired_exploratory_only; pairing not established by bioN token'}
