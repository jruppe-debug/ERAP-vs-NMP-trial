"""The loading titration must not be read as biological replication.

PXD054417 is one cell line acquired at three input amounts with three
replicates each. Counting any of those as independent biology would turn a
three-unit design into an eighteen-unit one and move every p-value with it.
"""

from __future__ import annotations

import pytest

from integration.adapters import diann_long_adapter as adapter


def test_the_design_is_read_from_the_run_name():
    amount, replicate, condition, arm = adapter.design_of(
        "20230422_RD_Panc1_IFNg_HLA_Small_7600_Nano_ZSW_72h_5e6_r2.wiff"
    )
    assert (amount, replicate, condition, arm) == ("5e6", "r2", "treated", "IFN_gamma_72h")


def test_the_untreated_timepoint_is_the_control_arm():
    assert adapter.design_of("x_0h_1e6_r1.wiff")[2] == "control"


def test_a_run_name_without_the_design_is_refused():
    with pytest.raises(ValueError):
        adapter.design_of("20230422_Panc1_something_else.wiff")


def test_replicates_do_not_become_units():
    units = {
        adapter.design_of("x_0h_1e6_" + r + ".wiff")[0] for r in ("r1", "r2", "r3")
    }
    assert units == {"1e6"}


def test_input_levels_stay_separate():
    amounts = {adapter.design_of("x_0h_" + a + "_r1.wiff")[0] for a in adapter.INPUTS}
    assert amounts == {"1e6", "5e6", "1e7"}


def test_precursors_of_one_sequence_collapse_within_a_run(tmp_path):
    """Two charge states of one peptide are one measurement, and a precursor
    above DIA-NN's own q-value cutoff is not an identification here."""
    report = tmp_path / "report.tsv"
    header = ["Run", "Stripped.Sequence", "Modified.Sequence", "Genes",
              "Protein.Ids", "Q.Value", "Precursor.Normalised"]
    rows = [
        ["x_0h_1e6_r1.wiff", "SIINFEKL", "SIINFEKL", "OVA", "P01012", "0.001", "10"],
        ["x_0h_1e6_r1.wiff", "SIINFEKL", "SIINFEKL", "OVA", "P01012", "0.004", "15"],
        ["x_0h_1e6_r1.wiff", "DROPPED", "DROPPED", "OVA", "P01012", "0.5", "99"],
    ]
    text = chr(9).join(header) + chr(10)
    for row in rows:
        text += chr(9).join(row) + chr(10)
    report.write_text(text, encoding="utf-8")

    peptides = adapter.collapse(report)
    assert set(peptides) == {("x_0h_1e6_r1.wiff", "SIINFEKL")}
    entry = peptides[("x_0h_1e6_r1.wiff", "SIINFEKL")]
    assert entry["quantity"] == 25.0
    assert entry["precursors"] == 2
    assert entry["q_value"] == 0.001


def test_a_peptide_seen_in_both_arms_shares_one_unit():
    rows = adapter.convert(
        {
            ("x_0h_1e6_r1.wiff", "SIINFEKL"): {
                "quantity": 10.0, "q_value": 0.001, "precursors": 2,
                "modified": {"SIINFEKL"}, "genes": "OVA", "proteins": "P01012",
            },
            ("x_72h_1e6_r1.wiff", "SIINFEKL"): {
                "quantity": 20.0, "q_value": 0.001, "precursors": 2,
                "modified": {"SIINFEKL"}, "genes": "OVA", "proteins": "P01012",
            },
        }
    )
    assert {r["biological_unit"] for r in rows} == {"Panc1_1e6"}
    assert {r["condition"] for r in rows} == {"control", "treated"}
