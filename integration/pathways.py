"""Over-representation of curated mechanism modules among changed peptides.

The universe is the set of source genes whose peptides were actually
measurable in all four cells of the design, not the genome and not the
annotated proteome. A gene that could never have been detected cannot be
depleted, and counting it as such is how an enrichment appears out of the
detection limit rather than out of biology.

The curated modules in integration/config/pathways.gmt are small, two to
nine genes. Whether such a set can reach q < 0.05 at all depends on the
selected fraction as well as its size: a two-gene module landing entirely
inside a short selected list is callable, while the same module is not when
half the universe changed, because then the mirror table is equally likely
and both tails count. So each row carries the smallest p its own size and
this family's selected fraction could jointly have produced, and a set that
could not have been called is reported as such and not as a negative.
"""

import csv
import sys
from pathlib import Path

from scipy import stats

REPO = Path(__file__).resolve().parents[1]
GMT = REPO / "integration" / "config" / "pathways.gmt"
FACTORIAL = REPO / "reports" / "factorial" / "PXD055207_hypoxia_x_autophagy.tsv"
OUT = REPO / "reports" / "pathways" / "PXD055207_module_enrichment.tsv"
ALPHA = 0.05
FAMILIES = ("hypoxia", "bafilomycin", "interaction")
TAB = chr(9)

OUT_FIELDS = (
    "accession", "family", "module", "module_description",
    "module_genes_in_universe", "module_genes_selected",
    "universe_genes", "selected_genes",
    "expected_selected", "fold_enrichment",
    "fisher_p", "fisher_q_bh",
    "min_attainable_p", "callable_at_alpha", "evidence_label",
)


def bh(pvalues):
    n = len(pvalues)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvalues[i])
    out = [0.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * n / rank)
        out[i] = running
    return out


def read_modules(path):
    modules = []
    with open(path, newline="", encoding="utf-8") as handle:
        for parts in csv.reader(handle, delimiter=TAB):
            if len(parts) < 3:
                continue
            genes = {g.strip() for g in parts[2:] if g.strip()}
            modules.append((parts[0], parts[1], genes))
    return modules


def gene_sets(path, family):
    """Universe and selected gene sets for one effect family.

    A peptide with an ambiguous source gene is dropped from both sides
    rather than from one, so ambiguity cannot create an imbalance.
    """
    universe = set()
    selected = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter=TAB):
            gene = row.get("source_gene", "").strip()
            if not gene or any(c in gene for c in ";,|"):
                continue
            universe.add(gene)
            if float(row["q_" + family]) < ALPHA:
                selected.add(gene)
    return universe, selected


def floor_p(module_size, n_universe, n_selected):
    """Smallest two-sided Fisher p this set size could have produced.

    Reached when every gene of the module lands in the selected list.
    """
    best = min(module_size, n_selected)
    if best == 0:
        return 1.0
    table = [
        [best, module_size - best],
        [n_selected - best, n_universe - module_size - (n_selected - best)],
    ]
    if table[1][0] < 0 or table[1][1] < 0:
        return 1.0
    return float(stats.fisher_exact(table)[1])


def analyze(factorial_path, modules, accession, out_path):
    rows = []
    for family in FAMILIES:
        universe, selected = gene_sets(factorial_path, family)
        n_u = len(universe)
        n_s = len(selected)
        family_rows = []
        for name, description, genes in modules:
            in_u = genes & universe
            in_s = genes & selected
            a = len(in_s)
            b = len(in_u) - a
            c = n_s - a
            d = n_u - n_s - b
            if not in_u:
                continue
            p = float(stats.fisher_exact([[a, b], [c, d]])[1])
            expected = len(in_u) * n_s / n_u if n_u else 0.0
            fold = (a / expected) if expected > 0 else 0.0
            floor = floor_p(len(in_u), n_u, n_s)
            family_rows.append({
                "accession": accession,
                "family": family,
                "module": name,
                "module_description": description,
                "module_genes_in_universe": len(in_u),
                "module_genes_selected": a,
                "universe_genes": n_u,
                "selected_genes": n_s,
                "expected_selected": repr(round(expected, 4)),
                "fold_enrichment": repr(round(fold, 4)),
                "fisher_p": repr(p),
                "fisher_q_bh": "",
                "min_attainable_p": repr(floor),
                "callable_at_alpha": "yes" if floor < ALPHA else "no",
                "evidence_label": "exploratory_replicate_type_undocumented",
            })
        qs = bh([float(r["fisher_p"]) for r in family_rows])
        for row, q in zip(family_rows, qs):
            row["fisher_q_bh"] = repr(q)
        rows.extend(family_rows)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    partial = out_path.with_suffix(out_path.suffix + ".partial")
    with open(partial, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(OUT_FIELDS),
                                delimiter=TAB, lineterminator=chr(10))
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(out_path)
    return rows


def main():
    if not FACTORIAL.exists():
        print("BLOCKED: " + str(FACTORIAL) + " is absent.")
        print("  unblock: python integration/factorial.py")
        return 2
    modules = read_modules(GMT)
    rows = analyze(FACTORIAL, modules, "PXD055207", OUT)
    print(OUT.name + ": " + str(len(rows)) + " module x family tests")
    for family in FAMILIES:
        fam = [r for r in rows if r["family"] == family]
        if not fam:
            continue
        hits = [r for r in fam if float(r["fisher_q_bh"]) < ALPHA]
        callable_sets = [r for r in fam if r["callable_at_alpha"] == "yes"]
        print("  " + family.ljust(12) + " modules tested: " + str(len(fam))
              + "   q<0.05: " + str(len(hits))
              + "   sets that could have been called: "
              + str(len(callable_sets)) + "/" + str(len(fam)))
        for r in sorted(hits, key=lambda x: float(x["fisher_q_bh"])):
            print("    " + r["module"] + "  fold "
                  + r["fold_enrichment"] + "  q " + r["fisher_q_bh"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
