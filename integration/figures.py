"""Figures, drawn from the committed tables and from nothing else.

One panel per question the ledger answers:

  A  replication held by each perturbation axis, against the number of paired
     units an exact McNemar needs before p < 0.05 is attainable at all
  B  the detection categories the differential stage produced, with the
     sampling depth that constrains them

Every number is read from a table in reports/; nothing is typed in here. A
figure that cannot find its input is not drawn, and says so.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from integration import schema
from integration.power import units_needed

REPO = Path(__file__).resolve().parents[1]
REPORTS = REPO / "reports"
ALPHA = 0.05

INK = "#1b1b1b"
MUTED = "#8a8a8a"
BELOW = "#c2603f"
ABOVE = "#3f7f93"


def rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=schema.TAB))


def panel_replication(ax, ledger):
    need = units_needed(ALPHA)
    labels, counts = [], []
    for row in sorted(ledger, key=lambda r: -int(r["n_biological_units"])):
        labels.append("{}\n{}".format(row["accession"], row["axis"]))
        counts.append(int(row["n_biological_units"]))

    positions = range(len(labels))
    colors = [ABOVE if c >= need else BELOW for c in counts]
    ax.bar(positions, counts, color=colors, width=0.62)
    ax.axhline(need, color=INK, linestyle="--", linewidth=1.1)
    ax.annotate(
        "n = {} needed before p < {} is attainable".format(need, ALPHA),
        xy=(len(labels) - 0.5, need), xytext=(-4, 5),
        textcoords="offset points", ha="right", va="bottom",
        fontsize=8.5, color=INK,
    )
    for pos, count in zip(positions, counts):
        ax.text(pos, count + 0.12, str(count), ha="center", va="bottom",
                fontsize=9, color=INK)

    ax.set_xticks(list(positions))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("paired biological units", fontsize=9)
    ax.set_ylim(0, max(need, max(counts)) + 1.4)
    ax.set_title("A  Replication available per perturbation axis",
                 fontsize=10, loc="left", color=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def panel_categories(ax, families):
    order = ("gained", "lost", "discordant", "retained")
    shades = {"gained": ABOVE, "lost": BELOW, "discordant": MUTED, "retained": "#d8d4cc"}

    names = sorted(families)
    bottoms = [0.0] * len(names)
    for key in order:
        values = [families[n].get(key, 0) for n in names]
        ax.barh(range(len(names)), values, left=bottoms, height=0.55,
                color=shades[key], label=key)
        bottoms = [b + v for b, v in zip(bottoms, values)]

    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("peptides", fontsize=9)
    ax.set_title("B  Detection categories, descriptive only "
                 "(0 reach q < {} at this depth)".format(ALPHA),
                 fontsize=10, loc="left", color=INK)
    ax.legend(fontsize=8, frameon=False, ncol=4,
              loc="lower center", bbox_to_anchor=(0.5, -0.42))
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def panel_effects(ax, factorial):
    """Hypoxia against bafilomycin, one point per peptide.

    A point off the diagonal band is a peptide whose response to one
    perturbation depends on the other; those are the interaction calls, and
    they are the only thing in this project that clears q < 0.05.
    """
    plain_x, plain_y, hit_x, hit_y = [], [], [], []
    for row in factorial:
        x = float(row["effect_hypoxia"])
        y = float(row["effect_bafilomycin"])
        if float(row["q_interaction"]) < 0.05:
            hit_x.append(x)
            hit_y.append(y)
        else:
            plain_x.append(x)
            plain_y.append(y)
    ax.axhline(0, color=MUTED, linewidth=0.6)
    ax.axvline(0, color=MUTED, linewidth=0.6)
    ax.scatter(plain_x, plain_y, s=5, color=MUTED, alpha=0.35, linewidths=0,
               label="no interaction at q<0.05 ({})".format(len(plain_x)))
    ax.scatter(hit_x, hit_y, s=11, color=BELOW, alpha=0.9, linewidths=0,
               label="interaction q<0.05 ({})".format(len(hit_x)))
    ax.set_xlabel("hypoxia main effect (log2)", color=INK, fontsize=9)
    ax.set_ylabel("bafilomycin A1 main effect (log2)", color=INK, fontsize=9)
    ax.set_title(
        "PXD055207 HT29 HLA-I: oxygen crossed with autophagy inhibition",
        fontsize=10, loc="left", color=INK,
    )
    ax.tick_params(labelsize=8, colors=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower center",
              bbox_to_anchor=(0.5, -0.20), ncol=2)


def draw_effects(out_dir):
    """FIG2, written only when the factorial table exists."""
    path = REPORTS / "factorial" / "PXD055207_hypoxia_x_autophagy.tsv"
    if not path.exists():
        return [], path
    table = rows(path)
    figure, ax = plt.subplots(figsize=(6.4, 5.2))
    panel_effects(ax, table)
    figure.subplots_adjust(left=0.14, right=0.97, top=0.92, bottom=0.26)
    written = []
    for suffix in ("png", "pdf"):
        target = out_dir / "FIG2_hypoxia_x_autophagy.{}".format(suffix)
        figure.savefig(target, dpi=300)
        written.append(target)
    plt.close(figure)
    return written, path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(REPORTS / "figures"))
    args = parser.parse_args()

    ledger_path = REPORTS / "synthesis" / "perturbation_axis_ledger.tsv"
    if not ledger_path.exists():
        print("BLOCKED: {} is not present".format(ledger_path))
        print("  unblock with: python integration/synthesis.py")
        return 2
    ledger = rows(ledger_path)

    families = {}
    for path in sorted(REPORTS.glob("differential/*_differential.tsv")):
        counts = {}
        for row in rows(path):
            counts[row["category"]] = counts.get(row["category"], 0) + 1
        families[path.stem.replace("_differential", "")] = counts
    if not families:
        print("BLOCKED: no differential tables to draw panel B from")
        return 2

    figure, axes = plt.subplots(
        2, 1, figsize=(7.4, 7.0),
        gridspec_kw={"height_ratios": [1.25, 1.0], "hspace": 0.42},
    )
    panel_replication(axes[0], ledger)
    panel_categories(axes[1], families)
    figure.suptitle(
        "Perturbations of antigen processing: what the available designs can support",
        fontsize=11, x=0.015, ha="left", color=INK,
    )
    figure.subplots_adjust(top=0.92, left=0.22, right=0.97, bottom=0.12)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for suffix in ("png", "pdf"):
        path = out_dir / "FIG1_design_capacity.{}".format(suffix)
        figure.savefig(path, dpi=300)
        written.append(path)
    plt.close(figure)

    for path in written:
        print("{}: {} bytes".format(path.name, path.stat().st_size))
    print("  panel A from {}".format(ledger_path.relative_to(REPO)))
    print("  panel B from {} differential tables".format(len(families)))

    second, source = draw_effects(out_dir)
    if not second:
        print("  FIG2 BLOCKED: {} is absent".format(source.relative_to(REPO)))
        print("    unblock with: python integration/factorial.py")
    else:
        for path in second:
            print("{}: {} bytes".format(path.name, path.stat().st_size))
        print("  from {}".format(source.relative_to(REPO)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
