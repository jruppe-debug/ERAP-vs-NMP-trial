"""Tests for the historical-vs-regenerated table comparison.

C4 rebuilds a generator whose source code is gone, and its only acceptance
evidence is this comparator. A comparator that reports agreement too easily
would let a wrong reconstruction pass, so each test below is a way the
comparison could be wrong in the permissive direction.
"""

from __future__ import annotations

import pandas as pd
import pytest

from tools.compare_tables import compare_frames

KEY = ["peptide"]


def frame(**cols: list[object]) -> pd.DataFrame:
    return pd.DataFrame(cols).astype(str)


def test_identical_frames_agree():
    a = frame(peptide=["AAA", "BBB"], status=["gained", "lost"], log2fc=[1.5, -2.25])
    assert compare_frames(a, a.copy(), KEY, 1e-9, 1e-12)["agrees"]


def test_row_order_is_not_a_difference():
    a = frame(peptide=["AAA", "BBB"], status=["gained", "lost"])
    b = a.iloc[::-1].reset_index(drop=True)
    assert compare_frames(a, b, KEY, 1e-9, 1e-12)["agrees"]


def test_float_within_tolerance_agrees():
    a = frame(peptide=["AAA"], log2fc=["1.2345678901234"])
    b = frame(peptide=["AAA"], log2fc=["1.2345678901235"])
    assert compare_frames(a, b, KEY, 1e-9, 1e-12)["agrees"]


def test_float_beyond_tolerance_is_reported():
    a = frame(peptide=["AAA"], log2fc=["1.0"])
    b = frame(peptide=["AAA"], log2fc=["1.001"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["mismatched_columns"]["log2fc"]["kind"] == "numeric"


def test_categorical_change_is_exact_not_tolerant():
    a = frame(peptide=["AAA"], status=["gained"])
    b = frame(peptide=["AAA"], status=["retained"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["mismatched_columns"]["status"]["kind"] == "exact"


def test_integer_count_change_is_reported():
    a = frame(peptide=["AAA"], n_detected=["3"])
    b = frame(peptide=["AAA"], n_detected=["4"])
    assert not compare_frames(a, b, KEY, 1e-9, 1e-12)["agrees"]


def test_missing_row_is_reported_not_skipped():
    a = frame(peptide=["AAA", "BBB"], status=["gained", "lost"])
    b = frame(peptide=["AAA"], status=["gained"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["n_rows_only_in_original"] == 1


def test_extra_row_is_reported():
    a = frame(peptide=["AAA"], status=["gained"])
    b = frame(peptide=["AAA", "CCC"], status=["gained", "lost"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["n_rows_only_in_candidate"] == 1


def test_dropped_column_is_reported():
    a = frame(peptide=["AAA"], status=["gained"], note=["x"])
    b = frame(peptide=["AAA"], status=["gained"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["columns_only_in_original"] == ["note"]


def test_text_column_of_mostly_digits_is_compared_exactly():
    # A column that parses as numeric in all but one row must not be silently
    # coerced, or a changed label would pass under the float tolerance.
    a = frame(peptide=["AAA", "BBB"], code=["1", "not_measured"])
    b = frame(peptide=["AAA", "BBB"], code=["1.0", "not_measured"])
    report = compare_frames(a, b, KEY, 1e-9, 1e-12)
    assert not report["agrees"]
    assert report["mismatched_columns"]["code"]["kind"] == "exact"


def test_nan_matches_nan():
    a = frame(peptide=["AAA", "BBB"], log2fc=["1.0", ""])
    b = frame(peptide=["AAA", "BBB"], log2fc=["1.0", ""])
    assert compare_frames(a, b, KEY, 1e-9, 1e-12)["agrees"]


def test_missing_value_against_a_number_is_reported():
    a = frame(peptide=["AAA"], log2fc=[""])
    b = frame(peptide=["AAA"], log2fc=["0"])
    assert not compare_frames(a, b, KEY, 1e-9, 1e-12)["agrees"]


def test_duplicate_keys_fall_back_to_position_and_say_so():
    a = frame(peptide=["AAA", "AAA"], status=["gained", "lost"])
    report = compare_frames(a, a.copy(), KEY, 1e-9, 1e-12)
    assert report["key_not_unique"]
    assert report["key_mode"] == "position"


@pytest.mark.parametrize("key", [[], ["absent_column"]])
def test_unusable_key_falls_back_to_position(key):
    a = frame(peptide=["AAA"], status=["gained"])
    report = compare_frames(a, a.copy(), key, 1e-9, 1e-12)
    assert report["key_mode"] == "position"
    assert report["agrees"]
