"""An arm sampled deeper gains peptides for that reason alone.

A detection contrast counts peptides. If one arm is sampled deeper, the
gained-versus-lost split measures depth before it measures treatment, and
the ledger has to say so or the artifact reads as the finding.
"""

from __future__ import annotations

from integration.synthesis import depth_asymmetry

HEADER = chr(9).join(("sample_id", "condition", "biological_unit", "peptides_detected"))


def write(tmp_path, pairs):
    table = tmp_path / "X_differential.tsv"
    table.write_text("placeholder" + chr(10), encoding="utf-8")
    depth = tmp_path / "X_differential_sampling_depth.tsv"
    text = HEADER + chr(10)
    for i, (arm, n) in enumerate(pairs):
        text += chr(9).join(("s" + str(i), arm, "u" + str(i), str(n))) + chr(10)
    depth.write_text(text, encoding="utf-8")
    return [table]


def test_balanced_depth_adds_no_caveat(tmp_path):
    paths = write(tmp_path, [("control", 1000), ("treated", 1010)])
    assert depth_asymmetry(paths) == ""


def test_a_deeper_treated_arm_is_named(tmp_path):
    paths = write(tmp_path, [("control", 1000), ("treated", 3000)])
    message = depth_asymmetry(paths)
    assert "treated arm is sampled 3.0x deeper" in message


def test_a_deeper_control_arm_is_named_too(tmp_path):
    paths = write(tmp_path, [("control", 3000), ("treated", 1000)])
    assert "control arm is sampled 3.0x deeper" in depth_asymmetry(paths)


def test_a_missing_depth_table_is_not_a_clean_bill(tmp_path):
    table = tmp_path / "X_differential.tsv"
    table.write_text("placeholder" + chr(10), encoding="utf-8")
    assert depth_asymmetry([table]) == ""


def test_one_armed_depth_is_not_a_ratio(tmp_path):
    paths = write(tmp_path, [("treated", 1000), ("treated", 2000)])
    assert depth_asymmetry(paths) == ""
