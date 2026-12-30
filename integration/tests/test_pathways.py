"""The enrichment must not report an uncallable set as a negative."""

import csv
from pathlib import Path

import pytest

from integration import pathways

TAB = chr(9)


def write_factorial(path, rows):
    header = ["peptide_sequence", "source_gene"] + ["q_" + f for f in pathways.FAMILIES]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter=TAB, lineterminator=chr(10))
        writer.writerow(header)
        for gene, qs in rows:
            writer.writerow(["PEPTIDE" + gene, gene] + [str(q) for q in qs])


@pytest.fixture
def factorial(tmp_path):
    """Twenty genes; the first four changed in the interaction family."""
    rows = []
    for i in range(20):
        q = 0.001 if i < 4 else 0.9
        rows.append(("G%02d" % i, [0.9, 0.9, q]))
    path = tmp_path / "factorial.tsv"
    write_factorial(path, rows)
    return path


def run(factorial, modules, tmp_path):
    out = tmp_path / "enrichment.tsv"
    rows = pathways.analyze(factorial, modules, "TEST", out)
    return {(r["family"], r["module"]): r for r in rows}


def test_a_module_with_no_gene_in_the_universe_is_skipped(factorial, tmp_path):
    modules = [
        ("ABSENT", "curated", {"NOT_MEASURED_A", "NOT_MEASURED_B"}),
        ("PRESENT", "curated", {"G00", "G01"}),
    ]
    rows = run(factorial, modules, tmp_path)
    assert not any(module == "ABSENT" for _, module in rows)
    assert ("interaction", "PRESENT") in rows


def test_a_two_gene_module_is_not_callable_when_most_genes_changed(tmp_path):
    """Half of twenty selected: a two-gene set lands fully inside at p = 0.474.

    Both tails count: at a selected fraction of one half the mirror table, the
    set landing fully outside, is equally likely, so the two-sided p is twice
    the one-tail 45/190.

    The floor is a property of the set size and the selected fraction together,
    not of the set size alone. This is the regime the real PXD055207 main-effect
    families are in, where most of the measured universe changed.
    """
    rows = [("G%02d" % i, [0.9, 0.9, 0.001 if i < 10 else 0.9]) for i in range(20)]
    path = tmp_path / "half.tsv"
    write_factorial(path, rows)
    modules = [("PAIR", "curated", {"G00", "G01"})]
    row = run(path, modules, tmp_path)[("interaction", "PAIR")]
    assert row["module_genes_selected"] == 2
    assert row["callable_at_alpha"] == "no"
    assert float(row["min_attainable_p"]) == pytest.approx(90.0 / 190.0, rel=1e-6)


def test_a_small_module_is_callable_when_few_genes_changed(factorial, tmp_path):
    """Four of twenty selected: the same two-gene set can reach p = 0.032."""
    modules = [("PAIR", "curated", {"G00", "G01"})]
    row = run(factorial, modules, tmp_path)[("interaction", "PAIR")]
    assert row["callable_at_alpha"] == "yes"
    assert float(row["min_attainable_p"]) == pytest.approx(6.0 / 190.0, rel=1e-6)


def test_a_callable_module_that_is_enriched_is_reported(tmp_path):
    """Sixty genes, thirty changed, a ten-gene module entirely inside them."""
    rows = []
    for i in range(60):
        q = 0.001 if i < 30 else 0.9
        rows.append(("G%02d" % i, [0.9, 0.9, q]))
    path = tmp_path / "wide.tsv"
    write_factorial(path, rows)
    modules = [("BIG", "curated", {"G%02d" % i for i in range(10)})]
    row = run(path, modules, tmp_path)[("interaction", "BIG")]
    assert row["callable_at_alpha"] == "yes"
    assert float(row["fisher_q_bh"]) < pathways.ALPHA
    assert float(row["fold_enrichment"]) > 1.0


def test_an_ambiguous_source_gene_is_dropped_from_both_sides(tmp_path):
    path = tmp_path / "ambiguous.tsv"
    write_factorial(path, [("AAA;BBB", [0.9, 0.9, 0.001]), ("CCC", [0.9, 0.9, 0.9])])
    universe, selected = pathways.gene_sets(path, "interaction")
    assert universe == {"CCC"}
    assert selected == set()


def test_the_universe_is_the_measured_genes_not_the_module_genes(factorial, tmp_path):
    modules = [("HALF", "curated", {"G00", "G01", "NOT_MEASURED"})]
    row = run(factorial, modules, tmp_path)[("interaction", "HALF")]
    assert row["universe_genes"] == 20
    assert row["module_genes_in_universe"] == 2
