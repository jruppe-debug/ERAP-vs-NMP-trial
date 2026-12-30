"""Differential peptide presentation on canonical rows.

Paired within biological_unit: the same culture or patient contributes a
control and a treated observation, so the unit of inference is the unit, not
the acquisition and not the peptide row.

Categories are descriptive. gained means detected in treated and not in
control across the units where both were measured; it is not a significance
call, and the exact McNemar p-value is reported beside it rather than folded
into it. Sampling depth travels with the table because a peptide can look
gained purely because the treated run went deeper.
"""

import argparse
import csv
import sys
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from integration import schema

DETECTED = {"detected_quantified", "detected_no_quant", "detected_below_threshold"}

OUT_FIELDS = (
    "accession",
    "peptide_sequence",
    "source_gene",
    "n_units_compared",
    "n_treated_only",
    "n_control_only",
    "n_both",
    "n_neither",
    "category",
    "mcnemar_p",
    "mcnemar_q_bh",
)


def mcnemar_exact(b, c):
    """Two-sided exact McNemar on the discordant pairs."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(comb(n, i) for i in range(0, k + 1)) / (2 ** n)
    return min(1.0, 2.0 * tail)


def bh(pvalues):
    """Benjamini-Hochberg within one result family."""
    indexed = sorted(enumerate(pvalues), key=lambda pair: pair[1])
    n = len(pvalues)
    out = [1.0] * n
    running = 1.0
    for rank, (i, p) in enumerate(reversed(indexed), start=1):
        position = n - rank + 1
        running = min(running, p * n / position)
        out[i] = running
    return out


def read_canonical(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=schema.TAB))


def depth_by_sample(rows):
    """Peptides detected per sample: the confound the categories cannot see."""
    depth = {}
    for row in rows:
        if row["detection_state"] in DETECTED:
            key = (row["sample_id"], row["condition"], row["biological_unit"])
            depth.setdefault(key, set()).add(row["peptide_sequence"])
    return {k: len(v) for k, v in sorted(depth.items())}


def compare(rows, accession):
    """One row per peptide, paired within biological_unit."""
    # peptide -> unit -> condition -> detected
    seen = {}
    genes = {}
    units_with_both = set()
    unit_conditions = {}
    for row in rows:
        unit = row["biological_unit"]
        unit_conditions.setdefault(unit, set()).add(row["condition"])
    for unit, conditions in unit_conditions.items():
        if {"control", "treated"} <= conditions:
            units_with_both.add(unit)

    if not units_with_both:
        raise schema.SchemaError(
            "no biological unit has both a control and a treated observation, "
            "so nothing here is paired. Refusing to fall back to an unpaired "
            "test silently."
        )

    for row in rows:
        unit = row["biological_unit"]
        if unit not in units_with_both:
            continue
        peptide = row["peptide_sequence"]
        detected = row["detection_state"] in DETECTED
        bucket = seen.setdefault(peptide, {}).setdefault(unit, {"control": False, "treated": False})
        if detected:
            bucket[row["condition"]] = True
        if row["source_gene"] and peptide not in genes:
            genes[peptide] = row["source_gene"]

    results = []
    for peptide, units in sorted(seen.items()):
        treated_only = control_only = both = neither = 0
        for unit in units_with_both:
            state = units.get(unit, {"control": False, "treated": False})
            t, c = state["treated"], state["control"]
            if t and c:
                both += 1
            elif t:
                treated_only += 1
            elif c:
                control_only += 1
            else:
                neither += 1

        if treated_only and not control_only:
            category = "gained"
        elif control_only and not treated_only:
            category = "lost"
        elif both and not treated_only and not control_only:
            category = "retained"
        elif treated_only and control_only:
            category = "discordant"
        else:
            category = "not_detected"

        results.append({
            "accession": accession,
            "peptide_sequence": peptide,
            "source_gene": genes.get(peptide, ""),
            "n_units_compared": str(len(units_with_both)),
            "n_treated_only": str(treated_only),
            "n_control_only": str(control_only),
            "n_both": str(both),
            "n_neither": str(neither),
            "category": category,
            "mcnemar_p": "{:.6g}".format(mcnemar_exact(treated_only, control_only)),
            "mcnemar_q_bh": "",
        })

    qs = bh([float(r["mcnemar_p"]) for r in results])
    for row, q in zip(results, qs):
        row["mcnemar_q_bh"] = "{:.6g}".format(q)
    return results


def write(rows, path, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".partial")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(schema.TAB.join(fields) + chr(10))
        for row in rows:
            fh.write(schema.TAB.join(str(row.get(f, "")) for f in fields) + chr(10))
    tmp.replace(path)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", required=True, help="canonical TSV from an adapter")
    parser.add_argument("--out", required=True)
    parser.add_argument("--accession", required=True)
    args = parser.parse_args()

    source = Path(args.canonical)
    if not source.exists():
        print("BLOCKED: {} does not exist".format(source))
        print("  unblock by running the adapter that writes it")
        return 2

    rows = read_canonical(source)
    results = compare(rows, args.accession)
    out = write(results, Path(args.out), OUT_FIELDS)

    depth = depth_by_sample(rows)
    depth_rows = [
        {"sample_id": k[0], "condition": k[1], "biological_unit": k[2], "peptides_detected": v}
        for k, v in depth.items()
    ]
    depth_out = out.with_name(out.stem + "_sampling_depth.tsv")
    write(depth_rows, depth_out, ("sample_id", "condition", "biological_unit", "peptides_detected"))

    counts = {}
    for row in results:
        counts[row["category"]] = counts.get(row["category"], 0) + 1
    significant = sum(1 for r in results if float(r["mcnemar_q_bh"]) < 0.05)

    print("{}: {} peptides across {} paired units".format(
        out.name, len(results), results[0]["n_units_compared"] if results else 0))
    print("  categories: {}".format(counts))
    print("  BH q<0.05:  {}".format(significant))
    print("  depth per sample: {}".format(
        {k[0]: v for k, v in depth.items()}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
