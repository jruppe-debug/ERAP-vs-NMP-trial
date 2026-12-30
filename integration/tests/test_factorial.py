"""The 2x2 interaction is the only significant result this project has.

Everything else sits under the exact-test power floor, so these check the
arithmetic against effects worked out by hand rather than against the
module's own output, and check the two rules that would quietly inflate it:
a cell thinner than MIN_PER_CELL must be skipped rather than fitted, and the
three effect families must be corrected separately.
"""

import math

from integration.factorial import CELLS, MIN_PER_CELL, analyze, bh, fit

TAB = chr(9)

# Cells of two, each +/-1 around its mean, so the residual variance is 2 and
# every standard error is a whole number:
#   NORM+VEH 0, NORM+BAF 2, HYPO+VEH 4, HYPO+BAF 10
#   hypoxia     ((4 + 10) - (0 + 2)) / 2 = 6, se 1, t 6
#   bafilomycin ((2 + 10) - (0 + 4)) / 2 = 4, se 1, t 4
#   interaction (10 - 4) - (2 - 0)      = 4, se 2, t 2
HAND = {
    "NORM+VEH": [-1.0, 1.0],
    "NORM+BAF": [1.0, 3.0],
    "HYPO+VEH": [3.0, 5.0],
    "HYPO+BAF": [9.0, 11.0],
}


def test_effects_match_hand_computation():
    effects, ps, df, counts, means = fit(HAND)
    assert means == [0.0, 2.0, 4.0, 10.0]
    assert counts == [2, 2, 2, 2]
    assert df == 4
    assert effects == (6.0, 4.0, 4.0)
    # Larger t gives the smaller p; the ordering is what the table is read for.
    assert ps[0] < ps[1] < ps[2]


def test_interaction_is_not_halved():
    # A main effect averages over the other factor; the interaction is a
    # difference of two simple effects and carries no 1/2. Halving it would
    # understate every combination result in the project.
    effects, _, _, _, _ = fit(HAND)
    assert effects[2] == (10.0 - 4.0) - (2.0 - 0.0)


def test_a_thin_cell_is_skipped_not_fitted():
    thin = dict(HAND)
    thin["HYPO+BAF"] = [9.0]
    assert len(thin["HYPO+BAF"]) < MIN_PER_CELL
    assert fit(thin) is None


def test_a_cell_with_no_spread_is_refused():
    # Zero residual variance makes every t infinite. That is a degenerate
    # fixture, not a perfect result.
    flat = {c: [1.0, 1.0] for c in CELLS}
    assert fit(flat) is None


def test_bh_is_monotone_and_ends_at_the_largest_p():
    ps = [0.01, 0.4, 0.03, 0.9]
    qs = bh(ps)
    assert max(qs) == 0.9
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    ranked = [qs[i] for i in order]
    assert ranked == sorted(ranked)


def _fixture(path):
    header = ["peptide_sequence", "source_gene", "treatment_arm",
              "biological_unit", "detection_state", "abundance"]
    # Written as abundances because the module takes log2 on the way in.
    designs = {
        "PEPTIDEONE": {"NORM+VEH": 0.0, "NORM+BAF": 2.0,
                       "HYPO+VEH": 4.0, "HYPO+BAF": 10.0},
        "PEPTIDETWO": {"NORM+VEH": 0.0, "NORM+BAF": 2.0,
                       "HYPO+VEH": 6.0, "HYPO+BAF": 8.0},
    }
    lines = [TAB.join(header)]
    for peptide, cells in designs.items():
        for cell, centre in cells.items():
            for offset, specimen in ((-1.0, "a"), (1.0, "b")):
                lines.append(TAB.join([
                    peptide, "GENE", cell,
                    cell + "_" + specimen, "detected_quantified",
                    repr(2.0 ** (centre + offset)),
                ]))
    path.write_text(chr(10).join(lines) + chr(10), encoding="utf-8")
    return designs


def test_the_three_families_are_corrected_separately(tmp_path):
    # PEPTIDETWO has a zero interaction, so its interaction p is 1.0 while
    # both hypoxia p-values are small. Benjamini-Hochberg sets the largest q
    # in a family to the largest p in that family, so the largest q_hypoxia
    # is the larger hypoxia p if the families are separate, and 1.0 if they
    # were pooled into one family of six.
    source = tmp_path / "canonical.tsv"
    _fixture(source)
    out = tmp_path / "factorial.tsv"
    rows = analyze(source, "TEST", out)
    assert len(rows) == 2

    p_hypoxia = [float(r["p_hypoxia"]) for r in rows]
    q_hypoxia = [float(r["q_hypoxia"]) for r in rows]
    p_interaction = [float(r["p_interaction"]) for r in rows]

    assert math.isclose(max(p_interaction), 1.0)
    assert math.isclose(max(q_hypoxia), max(p_hypoxia))
    assert max(q_hypoxia) < 0.5
