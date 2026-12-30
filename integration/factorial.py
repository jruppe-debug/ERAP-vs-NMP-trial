"""A 2x2 factorial on presented-peptide abundance: oxygen crossed with drug.

Everything else in this project is a two-arm comparison, and every one of
them sits under the exact-test power floor in integration/power.py. A 2x2 is
different in kind. It asks whether the effect of one perturbation depends on
the other, which is the question a combination hypothesis actually poses, and
because it is a test on a continuous measurement rather than on discordant
pairs it is not bounded by 2 / 2**n.

The estimand per peptide, on log2 normalized abundance:

    interaction = (HYPO.BAF - HYPO.VEH) - (NORM.BAF - NORM.VEH)

with the two main effects estimated beside it from the same residual
variance. Technical re-injections are averaged to one value per specimen
before anything is fitted, so no peptide is counted twice as evidence.

What this cannot do: the deposit never states that its runs are separate
cultures. The result is therefore labelled exploratory throughout, and the
module writes that label into the table rather than into a comment.
"""

import csv
import math
import sys
from pathlib import Path

from scipy import stats

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

DETECTED = ("detected_quantified", "detected_no_quant", "detected_below_threshold")
MIN_PER_CELL = 2
ALPHA = 0.05
CELLS = ("NORM+VEH", "NORM+BAF", "HYPO+VEH", "HYPO+BAF")

OUT_FIELDS = (
    "accession",
    "peptide_sequence",
    "source_gene",
    "n_NORM_VEH",
    "n_NORM_BAF",
    "n_HYPO_VEH",
    "n_HYPO_BAF",
    "mean_NORM_VEH",
    "mean_NORM_BAF",
    "mean_HYPO_VEH",
    "mean_HYPO_BAF",
    "effect_hypoxia",
    "p_hypoxia",
    "q_hypoxia",
    "effect_bafilomycin",
    "p_bafilomycin",
    "q_bafilomycin",
    "effect_interaction",
    "p_interaction",
    "q_interaction",
    "residual_df",
    "evidence_label",
)


def bh(pvalues):
    """Benjamini-Hochberg step-up, returning q in the input order."""
    pairs = sorted((p, i) for i, p in enumerate(pvalues))
    n = len(pairs)
    out = [1.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        p, i = pairs[rank - 1]
        running = min(running, p * n / rank)
        out[i] = running
    return out


def read_canonical(path):
    """peptide -> {cell -> {specimen -> [log2 values]}}, plus gene lookup."""
    table = {}
    genes = {}
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=chr(9))
        for row in reader:
            if row["detection_state"] not in DETECTED:
                continue
            value = row["abundance"].strip()
            if not value:
                continue
            number = float(value)
            if number <= 0.0:
                continue
            peptide = row["peptide_sequence"]
            cell = row["treatment_arm"]
            specimen = row["biological_unit"]
            table.setdefault(peptide, {}).setdefault(cell, {}).setdefault(
                specimen, []
            ).append(math.log(number, 2.0))
            genes.setdefault(peptide, row.get("source_gene", ""))
    return table, genes


def specimen_means(by_specimen):
    """One value per specimen: technical re-injections averaged first."""
    return [sum(v) / len(v) for v in by_specimen.values()]


def fit(cell_values):
    """Main effects and interaction from four cells of unequal size.

    Returns (effects, p_values, residual_df) or None when a cell is too thin.
    """
    counts = [len(cell_values[c]) for c in CELLS]
    if min(counts) < MIN_PER_CELL:
        return None
    total = sum(counts)
    df = total - 4
    if df < 1:
        return None
    means = [sum(cell_values[c]) / len(cell_values[c]) for c in CELLS]
    ss = 0.0
    for c, m in zip(CELLS, means):
        for v in cell_values[c]:
            ss += (v - m) * (v - m)
    variance = ss / df
    if variance <= 0.0:
        return None
    inverse_n = sum(1.0 / n for n in counts)
    nv, nb, hv, hb = means

    # Main effects are averaged over the other factor; the interaction is the
    # difference of the two simple effects, so it carries no 1/2.
    effects = (
        ((hv + hb) - (nv + nb)) / 2.0,
        ((nb + hb) - (nv + hv)) / 2.0,
        (hb - hv) - (nb - nv),
    )
    se_main = math.sqrt(variance * inverse_n) / 2.0
    se_inter = math.sqrt(variance * inverse_n)
    ses = (se_main, se_main, se_inter)
    ps = []
    for effect, se in zip(effects, ses):
        t = effect / se
        ps.append(float(2.0 * stats.t.sf(abs(t), df)))
    return effects, ps, df, counts, means


def analyze(canonical, accession, out_path):
    table, genes = read_canonical(canonical)
    records = []
    for peptide in sorted(table):
        cells = table[peptide]
        if any(c not in cells for c in CELLS):
            continue
        values = {c: specimen_means(cells[c]) for c in CELLS}
        fitted = fit(values)
        if fitted is None:
            continue
        effects, ps, df, counts, means = fitted
        records.append((peptide, effects, ps, df, counts, means))

    if not records:
        raise ValueError("no peptide was measurable in all four cells")

    qs = {}
    for index, name in enumerate(("hypoxia", "bafilomycin", "interaction")):
        qs[name] = bh([r[2][index] for r in records])

    rows = []
    for i, (peptide, effects, ps, df, counts, means) in enumerate(records):
        row = {
            "accession": accession,
            "peptide_sequence": peptide,
            "source_gene": genes.get(peptide, ""),
            "n_NORM_VEH": counts[0],
            "n_NORM_BAF": counts[1],
            "n_HYPO_VEH": counts[2],
            "n_HYPO_BAF": counts[3],
            "mean_NORM_VEH": repr(round(means[0], 6)),
            "mean_NORM_BAF": repr(round(means[1], 6)),
            "mean_HYPO_VEH": repr(round(means[2], 6)),
            "mean_HYPO_BAF": repr(round(means[3], 6)),
            "effect_hypoxia": repr(round(effects[0], 6)),
            "p_hypoxia": repr(ps[0]),
            "q_hypoxia": repr(qs["hypoxia"][i]),
            "effect_bafilomycin": repr(round(effects[1], 6)),
            "p_bafilomycin": repr(ps[1]),
            "q_bafilomycin": repr(qs["bafilomycin"][i]),
            "effect_interaction": repr(round(effects[2], 6)),
            "p_interaction": repr(ps[2]),
            "q_interaction": repr(qs["interaction"][i]),
            "residual_df": df,
            # The deposit does not document replicate type. Said once per row
            # so the label travels with the number into any downstream table.
            "evidence_label": "exploratory_replicate_type_undocumented",
        }
        rows.append(row)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    partial = out_path.with_suffix(".partial")
    with open(partial, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(OUT_FIELDS), delimiter=chr(9), lineterminator=chr(10)
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    partial.replace(out_path)
    return rows


def main():
    canonical = REPO / "data" / "processed" / "PXD055207" / "PXD055207_canonical.tsv"
    if not canonical.exists():
        print("BLOCKED: " + str(canonical) + " is absent.")
        print("  unblock: python integration/adapters/progenesis_adapter.py")
        return 2
    out = REPO / "reports" / "factorial" / "PXD055207_hypoxia_x_autophagy.tsv"
    rows = analyze(canonical, "PXD055207", out)
    print(out.name + ": " + str(len(rows)) + " peptides testable in all four cells")
    print("  residual df: " + str(rows[0]["residual_df"]))
    for name in ("hypoxia", "bafilomycin", "interaction"):
        n = sum(1 for r in rows if float(r["q_" + name]) < ALPHA)
        best = min(float(r["p_" + name]) for r in rows)
        print(
            "  "
            + name.ljust(12)
            + " q<0.05: "
            + str(n).rjust(5)
            + "   smallest p: "
            + ("%.3g" % best)
        )
    print("  label: " + rows[0]["evidence_label"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
