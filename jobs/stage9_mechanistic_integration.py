
#!/usr/bin/env python3
"""
AACR Stage 9: Mechanistic integration and researcher-validation package.

Project scope:
- Preserve the canonical 34-accession manifest and five evidence groups.
- Integrate existing Stage 7 ERAP1 contrasts and source-protein annotations.
- Extend ERAP1 KO peptide source annotation by exact sequence matching.
- Process PXD066995 CV -50 and CV -65 independently.
- Separate detection prevalence from conditional peptide intensity.
- Preserve source-gene/protein annotation separately from measured
  source-protein abundance.
- Profile PXD060572 protein abundance and create a condition-map template.
- Generate a researcher-facing validation brief and conference workstream gates.

Conservative evidence rules:
- No raw instrument data are processed.
- No sample conditions are guessed.
- No biological replicate is inferred from a technical acquisition.
- No inferential p-values are calculated from small exploratory groups.
- No NMD mechanism is assigned without transcript/splicing evidence.
- Cross-study comparisons remain exploratory.

Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


# ---------------------------------------------------------------------
# CONFIGURATION
# ---------------------------------------------------------------------

GROUPS = {
    "A": {
        "name": "Antigen-processing mechanism",
        "accessions": [
            "PXD060572", "PXD054491", "PXD054494",
            "PXD069965", "PXD068540", "PXD056426", "PXD085470"
        ],
    },
    "B": {
        "name": "Immune activation and treatment response",
        "accessions": [
            "PXD054097", "PXD060684", "PXD061731",
            "PXD068731", "PXD054417"
        ],
    },
    "C": {
        "name": "Alternative antigen-presentation mechanisms",
        "accessions": [
            "PXD061196", "PXD066995", "PXD055207", "PXD070941"
        ],
    },
    "D": {
        "name": "Immune recognition and antigen validation",
        "accessions": [
            "PXD061178", "PXD078553", "PXD079436", "PXD006939"
        ],
    },
    "E": {
        "name": "Contextual or exploratory datasets",
        "accessions": ["PXD058775", "PXD062352"],
    },
}

FDR_CUTOFF = 0.01

OUT_DIR_NAME = "reports/stage9"


# ---------------------------------------------------------------------
# GENERAL HELPERS
# ---------------------------------------------------------------------

def now_utc():
    return datetime.now(timezone.utc).isoformat()


def norm(value):
    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(value or "").strip().lower()
    ).strip("_")


def clean(value):
    return str(value or "").strip()


def number(value):
    """Return finite float or None."""
    try:
        result = float(str(value).strip())
        if math.isfinite(result):
            return result
    except (TypeError, ValueError):
        pass
    return None


def truth(value):
    return clean(value).lower() in {
        "true", "1", "yes", "y", "pass"
    }


def median(values):
    values = [float(x) for x in values if x is not None]
    return statistics.median(values) if values else None


def log2_positive(value):
    if value is None or value <= 0:
        return None
    return math.log(value, 2)


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return "{:.8g}".format(value)
    return str(value)


def read_table(path, delimiter="\t", max_rows=None):
    if not path.exists():
        return [], []

    rows = []

    try:
        with path.open(
            "r",
            encoding="utf-8-sig",
            errors="replace",
            newline=""
        ) as handle:
            reader = csv.DictReader(
                handle,
                delimiter=delimiter
            )
            fields = list(reader.fieldnames or [])

            for i, row in enumerate(reader):
                if max_rows is not None and i >= max_rows:
                    break
                rows.append(dict(row))

        return rows, fields

    except Exception as exc:
        print(
            "WARNING: failed to read {}: {}".format(path, exc),
            file=sys.stderr
        )
        return [], []


def write_table(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)

    if fields is None:
        fields = []
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)

    if not fields:
        fields = ["status"]

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()

        for row in rows:
            writer.writerow({
                field: fmt(row.get(field, ""))
                for field in fields
            })


def write_text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def get_col(fields, aliases):
    lookup = {norm(x): x for x in fields}

    for alias in aliases:
        key = norm(alias)
        if key in lookup:
            return lookup[key]

    return ""


def get_value(row, column):
    return row.get(column, "") if column else ""


def accession_from(value):
    match = re.search(
        r"PXD\d{6}",
        str(value or ""),
        flags=re.IGNORECASE
    )
    return match.group(0).upper() if match else ""


def peptide_key(value):
    return re.sub(
        r"[^A-Z]",
        "",
        str(value or "").upper()
    )


def split_multi(value):
    """
    Split semicolon-delimited protein/gene annotations.
    Retain unique nonempty values in original order.
    """
    result = []
    for item in re.split(r"[;|]", str(value or "")):
        item = item.strip()
        if item and item not in result:
            result.append(item)
    return result


# ---------------------------------------------------------------------
# 1. STAGE 7 ERAP1: KO SOURCE-ANNOTATION EXTENSION
# ---------------------------------------------------------------------

def stage7_erap1_ko_annotation(root, out):
    stage7 = root / "reports" / "stage7"

    bridge_path = (
        stage7 / "ERAP1_peptide_source_proteome_link.tsv"
    )
    differential_path = (
        stage7 / "ERAP1_all_accession_differential_elution.tsv"
    )

    bridge, bridge_fields = read_table(bridge_path)
    differential, differential_fields = read_table(
        differential_path
    )

    b_accession = get_col(
        bridge_fields, ["accession", "pxd", "dataset"]
    )
    b_peptide = get_col(
        bridge_fields,
        ["peptide_sequence", "sequence", "stripped_sequence"]
    )
    b_gene = get_col(
        bridge_fields, ["source_gene", "gene", "genes"]
    )
    b_protein = get_col(
        bridge_fields,
        ["source_protein", "protein", "protein_group"]
    )
    b_status = get_col(
        bridge_fields,
        ["exact_sequence_match_status", "sequence_match_status"]
    )

    d_accession = get_col(
        differential_fields, ["accession", "pxd", "dataset"]
    )
    d_peptide = get_col(
        differential_fields,
        ["peptide_sequence", "sequence", "stripped_sequence"]
    )
    d_contrast = get_col(
        differential_fields,
        ["contrast", "comparison", "condition_contrast"]
    )
    d_status = get_col(
        differential_fields,
        ["status", "detection_status", "presentation_status"]
    )
    d_intensity = get_col(
        differential_fields,
        [
            "median_centered_log2fc",
            "conditional_intensity_log2fc",
            "peptide_log2fc",
            "intensity_log2fc",
        ]
    )

    # Sequence-to-source annotation index from the existing inhibitor bridge.
    # This transfers annotation only, never the inhibitor's quantitative effect.
    annotation_index = defaultdict(lambda: {
        "genes": set(),
        "proteins": set(),
        "match_status": set(),
    })

    for row in bridge:
        accession = clean(get_value(row, b_accession)).upper()
        sequence = peptide_key(get_value(row, b_peptide))

        if not accession or not sequence:
            continue

        key = (accession, sequence)

        for gene in split_multi(get_value(row, b_gene)):
            annotation_index[key]["genes"].add(gene)

        for protein in split_multi(get_value(row, b_protein)):
            annotation_index[key]["proteins"].add(protein)

        status = clean(get_value(row, b_status))
        if status:
            annotation_index[key]["match_status"].add(status)

    output_rows = []
    ko_rows = []

    for row in differential:
        accession = clean(get_value(row, d_accession)).upper()
        contrast = clean(get_value(row, d_contrast))
        sequence = peptide_key(get_value(row, d_peptide))

        if "ko" not in contrast.lower():
            continue

        key = (accession, sequence)
        annotation = annotation_index.get(key)

        genes = sorted(annotation["genes"]) if annotation else []
        proteins = sorted(annotation["proteins"]) if annotation else []

        status = (
            "exact_same_accession_sequence_annotation_transferred"
            if genes or proteins else
            "no_exact_inhibitor_bridge_sequence_match"
        )

        result = {
            "accession": accession,
            "contrast": contrast,
            "peptide_sequence": get_value(row, d_peptide),
            "detection_status": get_value(row, d_status),
            "conditional_intensity_effect": get_value(row, d_intensity),
            "source_gene_annotation": ";".join(genes),
            "source_protein_annotation": ";".join(proteins),
            "sequence_annotation_status": status,
            "source_protein_abundance_effect": "",
            "source_adjusted_peptide_effect": "",
            "interpretation": (
                "Sequence annotation transferred from the same accession's "
                "inhibitor bridge. This is not a KO source-protein measurement "
                "or a KO source-adjusted effect."
            ),
        }

        output_rows.append(result)
        ko_rows.append(result)

    write_table(
        out / "ERAP1_KO_sequence_annotation_bridge.tsv",
        output_rows
    )

    coverage = []

    grouped = defaultdict(list)
    for row in output_rows:
        grouped[row["accession"]].append(row)

    for accession, rows in sorted(grouped.items()):
        matched = sum(
            1 for row in rows
            if row["source_gene_annotation"]
            or row["source_protein_annotation"]
        )

        coverage.append({
            "accession": accession,
            "KO_differential_rows": len(rows),
            "rows_with_sequence_source_annotation": matched,
            "rows_without_sequence_source_annotation": len(rows) - matched,
            "annotation_coverage": (
                matched / len(rows) if rows else ""
            ),
            "scope": (
                "Annotation transfer only; quantitative source effect "
                "remains unmeasured for KO in this bridge."
            ),
        })

    write_table(
        out / "ERAP1_KO_annotation_coverage.tsv",
        coverage
    )

    return {
        "stage7_bridge_rows": len(bridge),
        "stage7_differential_rows": len(differential),
        "ko_rows": len(output_rows),
        "ko_rows_with_source_annotation": sum(
            1 for row in output_rows
            if row["source_gene_annotation"]
            or row["source_protein_annotation"]
        ),
    }


# ---------------------------------------------------------------------
# 2. PXD060572: WHOLE-PROTEOME MATRIX AND SAMPLE MAP
# ---------------------------------------------------------------------

def process_pxd060572(root, out):
    path = (
        root / "data" / "downloads" / "PXD060572" /
        "Stratikos_30431_181224_report.pg_matrix.tsv"
    )

    if not path.exists():
        return {
            "status": "protein_group_matrix_missing",
            "samples": 0,
            "protein_groups": 0,
        }

    # Read matrix header and identify the 3 technical runs belonging
    # to each apparent biological sample identifier.
    with path.open(
        "r",
        encoding="utf-8-sig",
        errors="replace",
        newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])

        run_to_sample = {}
        sample_to_runs = defaultdict(list)

        for field in fields:
            match = re.search(
                r"(\d+)_([123])\.raw$",
                str(field),
                flags=re.IGNORECASE
            )
            if match:
                sample_id = match.group(1)
                run_to_sample[field] = sample_id
                sample_to_runs[sample_id].append(field)

        if not sample_to_runs:
            return {
                "status": "no_raw_run_columns_recognized",
                "samples": 0,
                "protein_groups": 0,
            }

        # Build a sample-map template once. Never overwrite user edits.
        map_path = out / "PXD060572_sample_map.tsv"

        if not map_path.exists():
            map_rows = []

            for sample_id in sorted(
                sample_to_runs,
                key=lambda x: int(x)
            ):
                map_rows.append({
                    "sample_id": sample_id,
                    "technical_run_columns": ";".join(
                        sample_to_runs[sample_id]
                    ),
                    "condition_label": "",
                    "biological_replicate_id": "",
                    "mapping_source": "",
                    "mapping_confirmed": "no",
                })

            write_table(
                map_path,
                map_rows,
                [
                    "sample_id",
                    "technical_run_columns",
                    "condition_label",
                    "biological_replicate_id",
                    "mapping_source",
                    "mapping_confirmed",
                ]
            )

        map_rows, map_fields = read_table(map_path)
        map_by_sample = {
            clean(row.get("sample_id")): row
            for row in map_rows
        }

        mapping_complete = bool(sample_to_runs)

        for sample_id in sample_to_runs:
            map_row = map_by_sample.get(sample_id, {})
            if (
                not clean(map_row.get("condition_label"))
                or not truth(map_row.get("mapping_confirmed"))
            ):
                mapping_complete = False

        # First pass: retain protein rows and log2 values by technical run.
        run_log_values = defaultdict(list)
        protein_rows = []

        pg_col = get_col(fields, ["Protein.Group"])
        names_col = get_col(fields, ["Protein.Names"])
        genes_col = get_col(fields, ["Genes"])
        description_col = get_col(
            fields, ["First.Protein.Description"]
        )

        for row in reader:
            run_logs = {}

            for run_col in run_to_sample:
                value = number(row.get(run_col))

                if value is not None and value > 0:
                    log_value = math.log(value, 2)
                    run_logs[run_col] = log_value
                    run_log_values[run_col].append(log_value)
                else:
                    run_logs[run_col] = None

            protein_rows.append({
                "protein_group": clean(row.get(pg_col)),
                "protein_names": clean(row.get(names_col)),
                "genes": clean(row.get(genes_col)),
                "description": clean(row.get(description_col)),
                "run_logs": run_logs,
            })

    # Median-center log2 values within each technical run.
    # This is a transparent exploratory normalization, not a substitute
    # for reviewing the original DIA normalization method.
    run_centers = {
        run: median(values)
        for run, values in run_log_values.items()
    }

    sample_abundance = []
    gene_to_groups = defaultdict(set)

    for row in protein_rows:
        genes = split_multi(row["genes"])

        for gene in genes:
            gene_to_groups[gene].add(row["protein_group"])

        for sample_id, runs in sample_to_runs.items():
            raw_values = []
            normalized_values = []

            for run in runs:
                value = row["run_logs"].get(run)

                if value is None:
                    continue

                raw_values.append(2 ** value)

                center = run_centers.get(run)
                if center is not None:
                    normalized_values.append(value - center)

            if not raw_values:
                continue

            map_row = map_by_sample.get(sample_id, {})

            sample_abundance.append({
                "accession": "PXD060572",
                "protein_group": row["protein_group"],
                "protein_names": row["protein_names"],
                "genes": row["genes"],
                "description": row["description"],
                "sample_id": sample_id,
                "condition_label": clean(
                    map_row.get("condition_label")
                ),
                "raw_median_abundance": median(raw_values),
                "median_centered_log2_abundance": median(
                    normalized_values
                ),
                "technical_runs_observed": len(raw_values),
                "measurement_type": "whole_proteome_protein_group",
                "evidence_origin": "MS protein-group matrix",
                "sample_condition_mapping_confirmed": (
                    "yes" if truth(
                        map_row.get("mapping_confirmed")
                    ) else "no"
                ),
            })

    write_table(
        out / "PXD060572_protein_abundance_by_sample.tsv",
        sample_abundance
    )

    # Build a descriptive gene-to-protein-group dictionary.
    gene_rows = []

    for gene, protein_groups in sorted(gene_to_groups.items()):
        gene_rows.append({
            "gene": gene,
            "protein_group_count": len(protein_groups),
            "protein_groups": ";".join(sorted(protein_groups)),
            "mapping_status": (
                "one_protein_group" if len(protein_groups) == 1
                else "multiple_protein_groups"
            ),
        })

    write_table(
        out / "PXD060572_gene_protein_group_map.tsv",
        gene_rows
    )

    # If the user has verified and filled the sample map, calculate
    # descriptive whole-proteome group contrasts.
    effect_rows = []

    if mapping_complete:
        by_protein_condition = defaultdict(list)

        for row in sample_abundance:
            if row["median_centered_log2_abundance"] == "":
                continue

            by_protein_condition[
                (row["protein_group"], row["condition_label"])
            ].append(
                float(row["median_centered_log2_abundance"])
            )

        proteins = sorted({
            row["protein_group"]
            for row in sample_abundance
        })

        conditions = sorted({
            clean(row.get("condition_label"))
            for row in map_rows
            if clean(row.get("condition_label"))
        })

        for protein in proteins:
            for condition_a, condition_b in itertools.combinations(
                conditions, 2
            ):
                values_a = by_protein_condition.get(
                    (protein, condition_a), []
                )
                values_b = by_protein_condition.get(
                    (protein, condition_b), []
                )

                if not values_a or not values_b:
                    continue

                effect_rows.append({
                    "accession": "PXD060572",
                    "protein_group": protein,
                    "condition_A": condition_a,
                    "condition_B": condition_b,
                    "n_biological_samples_A": len(values_a),
                    "n_biological_samples_B": len(values_b),
                    "median_centered_log2_A": median(values_a),
                    "median_centered_log2_B": median(values_b),
                    "log2_effect_B_minus_A": (
                        median(values_b) - median(values_a)
                    ),
                    "status": (
                        "descriptive_exploratory_whole_proteome_effect"
                    ),
                    "pairing_to_ligandome": (
                        "not established; do not treat as paired"
                    ),
                })

    write_table(
        out / "PXD060572_protein_group_condition_effects_EXPLORATORY.tsv",
        effect_rows
    )

    return {
        "status": (
            "sample_map_confirmed"
            if mapping_complete
            else "sample_condition_mapping_required"
        ),
        "samples": len(sample_to_runs),
        "protein_groups": len(protein_rows),
        "sample_abundance_rows": len(sample_abundance),
        "condition_effect_rows": len(effect_rows),
        "sample_map_path": str(map_path),
    }


# ---------------------------------------------------------------------
# 3. PXD066995: SAMPLE-RESOLVED PEPTIDE INTEGRATION
# ---------------------------------------------------------------------

def process_one_nmd_cv(root, out, cv, suffix):
    base = (
        root / "data" / "processed" / "PXD066995" /
        "sample_resolved"
    )

    resolved_path = base / (
        "PXD066995_{}_sample_resolved.tsv".format(suffix)
    )
    map_path = base / (
        "PXD066995_{}_sample_map.tsv".format(suffix)
    )

    rows, fields = read_table(resolved_path)
    map_rows, map_fields = read_table(map_path)

    if not rows:
        return {
            "status": "sample_resolved_file_missing_or_empty",
            "cv": cv,
            "samples": 0,
            "peptides": 0,
            "comparisons": [],
        }

    columns = {
        "cv": get_col(fields, ["cv"]),
        "sample": get_col(fields, ["sample_id"]),
        "run": get_col(fields, ["run_id"]),
        "condition": get_col(fields, ["treatment_group"]),
        "condition_raw": get_col(fields, ["condition_raw"]),
        "sequence": get_col(fields, ["peptide_sequence"]),
        "modified": get_col(fields, ["modified_sequence"]),
        "sequence_valid": get_col(fields, ["sequence_valid"]),
        "gene": get_col(fields, ["source_gene"]),
        "protein": get_col(fields, ["source_protein"]),
        "q": get_col(fields, ["q_value"]),
        "quantity": get_col(fields, ["total_quantity"]),
        "fdr": get_col(
            fields,
            ["identification_fdr_cutoff_0_01_flag"]
        ),
        "measurement": get_col(fields, ["measurement_type"]),
        "mapping": get_col(fields, ["sample_mapping_status"]),
        "pairing": get_col(fields, ["pairing_status"]),
    }

    # Sample-map lookup: prefer the explicit setup-to-file map.
    map_by_sample = {}

    map_sample_col = get_col(
        map_fields, ["sample_label", "sample_id"]
    )
    map_group_col = get_col(
        map_fields, ["treatment_group", "condition"]
    )
    map_run_col = get_col(map_fields, ["run_id"])
    map_pair_col = get_col(map_fields, ["pairing_status"])
    map_status_col = get_col(
        map_fields, ["sample_mapping_status", "mapping_status"]
    )

    for row in map_rows:
        sample = clean(get_value(row, map_sample_col))
        if not sample:
            continue

        map_by_sample[sample] = {
            "group": clean(get_value(row, map_group_col)),
            "run": clean(get_value(row, map_run_col)),
            "pairing": clean(get_value(row, map_pair_col)),
            "mapping": clean(get_value(row, map_status_col)),
        }

    # Build biological sample design from the sample map and resolved table.
    sample_design = {}

    for row in map_rows:
        sample = clean(get_value(row, map_sample_col))
        if not sample:
            continue

        entry = map_by_sample.get(sample, {})
        sample_design[sample] = {
            "sample_id": sample,
            "condition": entry.get("group", ""),
            "run_id": entry.get("run", ""),
            "pairing_status": entry.get("pairing", ""),
            "mapping_status": entry.get("mapping", ""),
            "cv": cv,
        }

    # Fallback to resolved records if a sample map row is absent.
    for row in rows:
        sample = clean(get_value(row, columns["sample"]))
        if not sample:
            continue

        if sample not in sample_design:
            sample_design[sample] = {
                "sample_id": sample,
                "condition": clean(
                    get_value(row, columns["condition"])
                ),
                "run_id": clean(get_value(row, columns["run"])),
                "pairing_status": clean(
                    get_value(row, columns["pairing"])
                ),
                "mapping_status": clean(
                    get_value(row, columns["mapping"])
                ),
                "cv": cv,
            }

    # key = (sample, peptide); one biological sample is one observation.
    # Multiple precursor rows are collapsed by median quantity, not summed.
    sample_peptides = defaultdict(lambda: {
        "qualified_quantities": [],
        "q_values": [],
        "genes": set(),
        "proteins": set(),
        "modified_sequences": set(),
        "precursors": 0,
        "valid_rows": 0,
    })

    peptide_set = set()

    for row in rows:
        row_cv = clean(get_value(row, columns["cv"]))
        if row_cv and row_cv != cv:
            continue

        sample = clean(get_value(row, columns["sample"]))
        sequence = peptide_key(
            get_value(row, columns["sequence"])
        )

        if not sample or not sequence:
            continue

        if columns["sequence_valid"]:
            if not truth(get_value(row, columns["sequence_valid"])):
                continue

        peptide_set.add(sequence)
        item = sample_peptides[(sample, sequence)]
        item["valid_rows"] += 1

        q_value = number(get_value(row, columns["q"]))
        quantity = number(get_value(row, columns["quantity"]))
        fdr_pass = truth(get_value(row, columns["fdr"]))

        qualifies = (
            fdr_pass
            and q_value is not None
            and q_value <= FDR_CUTOFF
            and quantity is not None
            and quantity > 0
        )

        if qualifies:
            item["qualified_quantities"].append(quantity)
            item["q_values"].append(q_value)

            for gene in split_multi(
                get_value(row, columns["gene"])
            ):
                item["genes"].add(gene)

            for protein in split_multi(
                get_value(row, columns["protein"])
            ):
                item["proteins"].add(protein)

            modified = clean(
                get_value(row, columns["modified"])
            )
            if modified:
                item["modified_sequences"].add(modified)

        item["precursors"] += 1

    # One record per observed peptide per biological sample.
    sample_level_rows = []

    for (sample, sequence), item in sample_peptides.items():
        quantities = item["qualified_quantities"]

        if not quantities:
            continue

        design = sample_design.get(sample, {})
        abundance = median(quantities)

        sample_level_rows.append({
            "accession": "PXD066995",
            "cv": cv,
            "sample_id": sample,
            "condition": design.get("condition", ""),
            "run_id": design.get("run_id", ""),
            "peptide_sequence": sequence,
            "detected": "yes",
            "qualified_precursor_rows": len(quantities),
            "source_gene": ";".join(sorted(item["genes"])),
            "source_protein": ";".join(sorted(item["proteins"])),
            "modified_sequences": ";".join(
                sorted(item["modified_sequences"])
            ),
            "median_total_quantity_across_qualified_precursors": abundance,
            "conditional_log2_quantity": log2_positive(abundance),
            "minimum_q_value": min(item["q_values"]),
            "measurement_type": "DirectDIA_precursor_pivot",
            "source_abundance_status": (
                "source annotation only; no matched whole-proteome "
                "abundance supplied in this table"
            ),
        })

    write_table(
        out / "PXD066995_{}_sample_peptide_observations.tsv".format(
            suffix
        ),
        sample_level_rows
    )

    # Sample design audit.
    design_rows = []
    groups = defaultdict(list)

    for sample, entry in sample_design.items():
        condition = entry.get("condition") or "UNRESOLVED"
        groups[condition].append(sample)

        design_rows.append({
            "cv": cv,
            "sample_id": sample,
            "condition": condition,
            "run_id": entry.get("run_id", ""),
            "mapping_status": entry.get("mapping_status", ""),
            "pairing_status": entry.get("pairing_status", ""),
            "biological_n_unit": "sample_id",
            "technical_runs_are_not_biological_replicates": "yes",
        })

    write_table(
        out / "PXD066995_{}_sample_design.tsv".format(suffix),
        design_rows
    )

    # Determine control group, if a recognizable control exists.
    condition_names = sorted(groups)
    control_names = [
        group for group in condition_names
        if any(
            token in group.lower()
            for token in ["control", "ctrl", "vehicle", "dmso"]
        )
    ]

    comparisons = []

    if control_names:
        control = control_names[0]
        treatment_groups = [
            group for group in condition_names
            if group != control and group != "UNRESOLVED"
        ]
    else:
        control = ""
        treatment_groups = []

    detected_lookup = {
        (row["sample_id"], row["peptide_sequence"]): row
        for row in sample_level_rows
    }

    comparison_rows = []

    for treatment in treatment_groups:
        control_samples = groups[control]
        treatment_samples = groups[treatment]

        for peptide in sorted(peptide_set):
            control_detected = [
                detected_lookup[(sample, peptide)]
                for sample in control_samples
                if (sample, peptide) in detected_lookup
            ]

            treatment_detected = [
                detected_lookup[(sample, peptide)]
                for sample in treatment_samples
                if (sample, peptide) in detected_lookup
            ]

            control_n = len(control_samples)
            treatment_n = len(treatment_samples)

            control_prevalence = (
                len(control_detected) / control_n
                if control_n else None
            )
            treatment_prevalence = (
                len(treatment_detected) / treatment_n
                if treatment_n else None
            )

            control_log = [
                row["conditional_log2_quantity"]
                for row in control_detected
                if row["conditional_log2_quantity"] != ""
            ]
            treatment_log = [
                row["conditional_log2_quantity"]
                for row in treatment_detected
                if row["conditional_log2_quantity"] != ""
            ]

            control_median = median(control_log)
            treatment_median = median(treatment_log)

            intensity_effect = (
                treatment_median - control_median
                if control_median is not None
                and treatment_median is not None
                else None
            )

            gene_set = set()
            protein_set = set()

            for obs in control_detected + treatment_detected:
                gene_set.update(
                    split_multi(obs.get("source_gene"))
                )
                protein_set.update(
                    split_multi(obs.get("source_protein"))
                )

            detection_delta = (
                treatment_prevalence - control_prevalence
                if treatment_prevalence is not None
                and control_prevalence is not None
                else None
            )

            # Deliberately descriptive. No p-values with these small,
            # unconfirmed sample/pairing structures.
            if (
                control_n >= 2
                and treatment_n >= 2
                and detection_delta is not None
                and abs(detection_delta) >= 0.5
            ):
                screening_flag = "prioritize_for_validation"
            else:
                screening_flag = "descriptive_only"

            comparison_rows.append({
                "accession": "PXD066995",
                "cv": cv,
                "contrast": "{}_vs_{}".format(treatment, control),
                "peptide_sequence": peptide,
                "n_control_biological_samples": control_n,
                "n_treatment_biological_samples": treatment_n,
                "control_detected_samples": len(control_detected),
                "treatment_detected_samples": len(treatment_detected),
                "control_detection_prevalence": control_prevalence,
                "treatment_detection_prevalence": treatment_prevalence,
                "detection_prevalence_difference_treatment_minus_control": (
                    detection_delta
                ),
                "control_conditional_median_log2_quantity": control_median,
                "treatment_conditional_median_log2_quantity": treatment_median,
                "conditional_intensity_difference_log2": intensity_effect,
                "source_gene_annotation": ";".join(sorted(gene_set)),
                "source_protein_annotation": ";".join(
                    sorted(protein_set)
                ),
                "source_gene_assignment": (
                    "no_source_gene_annotation" if not gene_set
                    else "single_gene" if len(gene_set) == 1
                    else "multiple_gene_assignments"
                ),
                "source_protein_abundance_effect": "",
                "NMD_transcript_or_splice_evidence": (
                    "not supplied; validation required"
                ),
                "TCR_or_functional_recognition_evidence": (
                    "not supplied; validation required"
                ),
                "screening_priority": screening_flag,
                "statistical_status": (
                    "descriptive_screen_only; no inferential p-value"
                ),
                "interpretation": (
                    "Detection prevalence and conditional intensity are "
                    "separate endpoints. A source annotation does not prove "
                    "NMD-dependent origin or source-protein abundance change."
                ),
            })

    write_table(
        out / "PXD066995_{}_peptide_condition_comparisons.tsv".format(
            suffix
        ),
        comparison_rows
    )

    # Gene-level source landscape: descriptive counts of observed ligands.
    gene_peptides = defaultdict(set)

    for obs in sample_level_rows:
        for gene in split_multi(obs.get("source_gene")):
            gene_peptides[gene].add(obs["peptide_sequence"])

    gene_rows = []

    for gene, peptides in sorted(gene_peptides.items()):
        gene_rows.append({
            "accession": "PXD066995",
            "cv": cv,
            "source_gene": gene,
            "observed_unique_peptide_count": len(peptides),
            "peptide_sequences": ";".join(sorted(peptides)),
            "interpretation": (
                "Reference FASTA source annotation only. Does not establish "
                "NMD-sensitive transcript, frameshift, PTC, or noncanonical ORF."
            ),
        })

    write_table(
        out / "PXD066995_{}_source_gene_landscape.tsv".format(suffix),
        gene_rows
    )

    return {
        "status": "processed",
        "cv": cv,
        "samples": len(sample_design),
        "conditions": {
            key: len(value) for key, value in sorted(groups.items())
        },
        "peptide_sequences": len(peptide_set),
        "sample_peptide_observations": len(sample_level_rows),
        "comparisons": comparison_rows,
        "source_genes": len(gene_rows),
        "control_group": control,
        "pairing_warning": (
            "The sample maps label pairing as candidate replicate-tag only; "
            "paired analysis is not justified from this alone."
        ),
    }


def process_pxd066995(root, out):
    cv50 = process_one_nmd_cv(
        root, out, "CV_-50", "minus50"
    )
    cv65 = process_one_nmd_cv(
        root, out, "CV_-65", "minus65"
    )

    return {
        "CV_-50": cv50,
        "CV_-65": cv65,
    }


# ---------------------------------------------------------------------
# 4. CONNECT KO SOURCE GENES TO THE PXD060572 PROTEOME INVENTORY
# ---------------------------------------------------------------------

def connect_ko_genes_to_proteome(root, out):
    ko_path = out / "ERAP1_KO_sequence_annotation_bridge.tsv"
    gene_map_path = out / "PXD060572_gene_protein_group_map.tsv"

    ko_rows, _ = read_table(ko_path)
    gene_rows, _ = read_table(gene_map_path)

    proteome_genes = {
        clean(row.get("gene")): row
        for row in gene_rows
        if clean(row.get("gene"))
    }

    output = []

    for row in ko_rows:
        genes = split_multi(row.get("source_gene_annotation"))

        if not genes:
            output.append({
                "accession": row.get("accession"),
                "contrast": row.get("contrast"),
                "peptide_sequence": row.get("peptide_sequence"),
                "source_gene": "",
                "PXD060572_protein_group_match": "not_available",
                "protein_groups": "",
                "source_abundance_effect": "",
                "condition_assignment": "not_yet_verified",
                "interpretation": (
                    "No source gene in the transferred sequence annotation."
                ),
            })
            continue

        for gene in genes:
            match = proteome_genes.get(gene)

            output.append({
                "accession": row.get("accession"),
                "contrast": row.get("contrast"),
                "peptide_sequence": row.get("peptide_sequence"),
                "source_gene": gene,
                "PXD060572_protein_group_match": (
                    "gene_present_in_proteome_matrix"
                    if match else
                    "gene_not_found_in_proteome_gene_column"
                ),
                "protein_groups": (
                    match.get("protein_groups", "") if match else ""
                ),
                "source_abundance_effect": "",
                "condition_assignment": "not_yet_verified",
                "interpretation": (
                    "Gene-level cross-dataset link only. No quantitative "
                    "KO source effect inferred; sample condition mapping "
                    "and assay compatibility remain unresolved."
                ),
            })

    write_table(
        out / "ERAP1_KO_to_PXD060572_gene_link_candidates.tsv",
        output
    )

    return {
        "gene_link_rows": len(output),
        "gene_links_found": sum(
            1 for row in output
            if row["PXD060572_protein_group_match"]
            == "gene_present_in_proteome_matrix"
        ),
    }


# ---------------------------------------------------------------------
# 5. RESEARCHER VALIDATION PACKET
# ---------------------------------------------------------------------

def build_researcher_brief(root, out, erap, proteome, nmd, gene_links):
    cv_lines = []

    for cv_name in ["CV_-50", "CV_-65"]:
        info = nmd.get(cv_name, {})
        conditions = info.get("conditions", {})

        cv_lines.append(
            "- **{}:** {} biological sample labels; {} peptide sequences; "
            "{} sample-level peptide observations; condition counts: {}."
            .format(
                cv_name,
                info.get("samples", 0),
                info.get("peptide_sequences", 0),
                info.get("sample_peptide_observations", 0),
                conditions,
            )
        )

    ko_coverage = (
        erap.get("ko_rows_with_source_annotation", 0)
        / erap.get("ko_rows", 1)
        if erap.get("ko_rows", 0) else 0
    )

    lines = [
        "# Researcher validation brief — AACR cross-accession project",
        "",
        "Generated: {}".format(now_utc()),
        "",
        "## Project premise",
        "",
        "This project is a phase-based integration of immunopeptidomics "
        "datasets, not an ERAP1-only analysis. Its organizing structure "
        "remains the canonical 34-accession manifest and the five evidence "
        "groups: antigen processing, treatment/immune activation, "
        "alternative antigen-presentation mechanisms, immune recognition, "
        "and contextual datasets.",
        "",
        "The central analytical idea is to decompose an observed peptide "
        "change into distinct evidence layers:",
        "",
        "1. Detection prevalence across biological samples.",
        "2. Conditional peptide intensity among detected samples.",
        "3. Independently measured source-protein abundance.",
        "4. A source-adjusted peptide effect, calculated only when the "
        "measurement design supports a valid adjustment.",
        "",
        "This framework avoids treating every peptide increase as increased "
        "antigen presentation and avoids interpreting missing source-protein "
        "measurements as zero.",
        "",
        "## Current computational status",
        "",
        "- Stage 7 generated the ERAP1 differential peptide tables and "
        "an inhibitor-contrast source bridge.",
        "- Stage 8 verified the 34-accession manifest and audited the "
        "source-bridge coverage.",
        "- Stage 9 extends exact-sequence source annotation to ERAP1 KO "
        "peptides without transferring inhibitor abundance effects.",
        "- Stage 9 processes the PXD066995 CV -50 and CV -65 sample-resolved "
        "tables separately.",
        "- Stage 9 profiles PXD060572 whole-proteome protein groups and "
        "prepares a condition mapping template for its 12 apparent "
        "biological sample identifiers.",
        "",
        "### ERAP1 preliminary audit",
        "",
        "- Stage 7 source bridge rows: {}.".format(
            erap.get("stage7_bridge_rows", 0)
        ),
        "- Stage 7 differential rows: {}.".format(
            erap.get("stage7_differential_rows", 0)
        ),
        "- ERAP1 KO differential rows: {}.".format(
            erap.get("ko_rows", 0)
        ),
        "- KO rows receiving same-accession exact-sequence source "
        "annotation: {} ({:.1%}).".format(
            erap.get("ko_rows_with_source_annotation", 0),
            ko_coverage,
        ),
        "",
        "The KO sequence bridge transfers source annotation only. It does "
        "not provide KO source-protein abundance or a source-adjusted KO "
        "peptide effect.",
        "",
        "### PXD060572 whole-proteome companion",
        "",
        "- Status: {}.".format(proteome.get("status", "not processed")),
        "- Apparent biological sample identifiers: {}.".format(
            proteome.get("samples", 0)
        ),
        "- Protein-group rows: {}.".format(
            proteome.get("protein_groups", 0)
        ),
        "- Sample-level abundance rows: {}.".format(
            proteome.get("sample_abundance_rows", 0)
        ),
        "- Descriptive condition effect rows: {}.".format(
            proteome.get("condition_effect_rows", 0)
        ),
        "",
        "The raw-file headers identify technical acquisitions but do not "
        "establish treatment labels. The sample map must be checked against "
        "the study's actual metadata before any condition effect is used. "
        "Even after mapping, PXD060572 is not automatically sample-paired "
        "to the PXD054491/PXD054494 ligandome experiments.",
        "",
        "### PXD066995 SMG1/NMD exploratory screen",
        "",
    ]

    lines.extend(cv_lines)

    lines.extend([
        "",
        "The CV experiments are analyzed independently. The script uses "
        "the sample-resolved table's FDR flag, q-value <= 0.01, valid "
        "sequence flag, and positive quantity to define an observed "
        "sample-level peptide record. Multiple qualified precursor rows "
        "for the same peptide/sample are summarized by their median "
        "quantity rather than summed.",
        "",
        "The sample map's pairing label is not confirmed pairing. "
        "No paired statistical test or inferential p-value is reported. "
        "The output is a descriptive screen for validation priorities.",
        "",
        "A source_gene/source_protein value in the DirectDIA peptide table "
        "is a reference FASTA annotation. It is not an independent source-"
        "protein abundance measurement and does not prove NMD-dependent "
        "translation.",
        "",
        "## Research novelty and testable hypotheses",
        "",
        "### 1. A mechanism-aware peptide presentation decomposition",
        "",
        "Test whether treatment-associated HLA ligand changes can be "
        "separated into detection, conditional intensity, and source-protein "
        "abundance components, and whether a residual peptide effect "
        "remains after a design-valid source adjustment.",
        "",
        "### 2. NMD-associated antigen substrate generation",
        "",
        "Test whether SMG1 inhibition is associated with reproducible "
        "changes in the observed HLA ligandome, and whether candidate "
        "peptides can be traced to NMD-sensitive transcripts, premature "
        "termination codons, altered splice products, or noncanonical ORFs.",
        "",
        "The current peptide tables alone cannot establish this mechanism. "
        "RNA/splicing evidence, transcript mapping, and independent "
        "validation are required.",
        "",
        "### 3. Processing versus substrate supply",
        "",
        "Compare the ERAP1 processing module with the SMG1/NMD substrate "
        "generation module. The scientific question is whether changes in "
        "peptide supply and changes in antigen processing create distinguishable "
        "ligandome signatures. Cross-study comparisons remain exploratory "
        "unless study design and measurement compatibility are demonstrated.",
        "",
        "## Questions for Notre Dame and external researchers",
        "",
        "1. Are the PXD060572 raw-file triplicates correctly grouped as "
        "technical runs nested within the 12 biological samples?",
        "2. What authoritative metadata map assigns the 15476–15487 samples "
        "to WT vehicle, inhibitor, and ERAP1 knockout conditions?",
        "3. Does the PXD066995 0.01 FDR flag represent precursor-level "
        "identification confidence for each sample, and is the median "
        "across qualified precursors the right primary aggregation?",
        "4. Are the CV -50 and CV -65 experiments technically independent "
        "screening conditions, and what is the appropriate replicate model?",
        "5. Which RNA-seq or long-read transcript data can verify NMD-sensitive "
        "splice/PTC events and map them to the observed peptide sequences?",
        "6. What HLA typing, binding, immunopeptidomics replication, and "
        "T-cell functional evidence would be needed before promoting a "
        "candidate to an AACR abstract?",
        "7. Which analyses are sufficiently supported for an AACR submission, "
        "and which are better separated into a methods/data-resource "
        "side project?",
        "",
        "## Recommended validation sequence",
        "",
        "1. Confirm source metadata and biological sample mapping.",
        "2. Lock the peptide-level FDR and detection definitions.",
        "3. Re-run condition contrasts with a statistician's review of "
        "replicate structure and missingness.",
        "4. Join transcript/splicing evidence to the PXD066995 source genes.",
        "5. Verify candidate peptide identity, HLA restriction, and "
        "normal-tissue context.",
        "6. Seek independent dataset replication and, where feasible, "
        "T-cell or targeted MS validation.",
        "",
        "## Submission readiness",
        "",
        "This is a researcher-validation package, not a claim that the "
        "project is AACR-submission ready. The strongest immediate "
        "deliverable is a transparent computational methods and "
        "hypothesis-generation workflow. A biological abstract should "
        "follow only after sample mapping, replication, transcript/source "
        "validation, and candidate-level evidence have been reviewed.",
        "",
        "## AML downstream application",
        "",
        "The AML-specific two-tier model remains a separate downstream "
        "application: IFN-gamma–IFNGR–JAK–STAT1–IRF1–NLRC5 relay attenuation "
        "and PRC2/H3K27me3 repression of ligand-source genes. The cross-"
        "accession project should inform that model without imposing AML "
        "mechanisms on unrelated tumor types.",
    ])

    write_text(
        out / "RESEARCHER_VALIDATION_BRIEF.md",
        "\n".join(lines) + "\n"
    )


def write_workstream_gates(out):
    rows = [
        {
            "workstream": "ERAP1 trimming versus knockout",
            "evidence_group": "A",
            "current_computational_status": (
                "inhibitor differential analysis exists; KO source annotation "
                "extended by exact sequence; KO source abundance incomplete"
            ),
            "key_validation_gate": (
                "verified PXD060572 sample-condition map; compatible source "
                "protein measurements; independent review of normalization"
            ),
            "possible_output": (
                "mechanistic immunopeptidomics analysis / AACR abstract "
                "if quantitative validation supports it"
            ),
            "current_submission_status": "not_submission_ready",
        },
        {
            "workstream": "SMG1 inhibition and NMD-associated ligand supply",
            "evidence_group": "C",
            "current_computational_status": (
                "CV -50 and CV -65 sample-resolved peptide screens generated"
            ),
            "key_validation_gate": (
                "confirm biological replicate model; transcript/splice/PTC "
                "mapping; confirm peptide and HLA evidence"
            ),
            "possible_output": (
                "focused NMD-immunopeptidomics AACR abstract or "
                "transcript-to-ligand side project"
            ),
            "current_submission_status": "hypothesis_generation_only",
        },
        {
            "workstream": "Cross-accession measurement decomposition",
            "evidence_group": "A-E",
            "current_computational_status": (
                "common schema and endpoint decomposition established; "
                "multiple adapters remain to be completed"
            ),
            "key_validation_gate": (
                "benchmark adapters across compatible datasets; "
                "validate normalization, missingness, and provenance"
            ),
            "possible_output": (
                "methods/resource side project and reusable "
                "immunopeptidomics integration workflow"
            ),
            "current_submission_status": "methods_development",
        },
        {
            "workstream": "AML two-tier antigen-presentation model",
            "evidence_group": "B and AML-specific evidence",
            "current_computational_status": (
                "separate downstream thesis framing; AML cohort inputs "
                "and independent validations still required"
            ),
            "key_validation_gate": (
                "paired AML sample verification, IFN relay evidence, "
                "H3K27me3 source-locus evidence, and independent replication"
            ),
            "possible_output": (
                "AML-focused AACR abstract or thesis project"
            ),
            "current_submission_status": "separate_validation_track",
        },
    ]

    write_table(
        out / "CONFERENCE_AND_SIDE_PROJECT_GATES.tsv",
        rows
    )


# ---------------------------------------------------------------------
# 6. RUN SUMMARY
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Stage 9 AACR mechanistic integration"
    )
    parser.add_argument(
        "--repo",
        default=".",
        help="Repository root containing data/ and reports/"
    )
    args = parser.parse_args()

    root = Path(args.repo).resolve()

    if not root.exists():
        raise SystemExit(
            "Repository does not exist: {}".format(root)
        )

    out = root / OUT_DIR_NAME
    out.mkdir(parents=True, exist_ok=True)

    print("\nAACR Stage 9 — mechanistic integration")
    print("Repository: {}".format(root))
    print("Output:     {}".format(out))

    # A. ERAP1 KO sequence annotation extension.
    print("\n[1/5] Extending ERAP1 KO source annotations...")
    erap = stage7_erap1_ko_annotation(root, out)
    print(json.dumps(erap, indent=2))

    # B. PXD060572 whole-proteome sample-level profile.
    print("\n[2/5] Profiling PXD060572 whole-proteome matrix...")
    proteome = process_pxd060572(root, out)
    print(json.dumps(proteome, indent=2))

    # C. PXD066995 separate CV screens.
    print("\n[3/5] Processing PXD066995 CV -50 and CV -65...")
    nmd = process_pxd066995(root, out)

    for cv_name, info in nmd.items():
        print(
            "{}: status={}, samples={}, peptides={}, observations={}"
            .format(
                cv_name,
                info.get("status"),
                info.get("samples"),
                info.get("peptide_sequences"),
                info.get("sample_peptide_observations"),
            )
        )

    # D. KO source genes to whole-proteome gene inventory.
    print("\n[4/5] Linking KO source genes to PXD060572 gene inventory...")
    gene_links = connect_ko_genes_to_proteome(root, out)
    print(json.dumps(gene_links, indent=2))

    # E. Researcher-facing validation package.
    print("\n[5/5] Writing researcher-validation package...")
    build_researcher_brief(
        root, out, erap, proteome, nmd, gene_links
    )
    write_workstream_gates(out)

    summary = {
        "generated_utc": now_utc(),
        "repository": str(root),
        "project_scope": (
            "canonical 34-accession, phase-based cross-accession project"
        ),
        "evidence_groups": {
            key: value["name"]
            for key, value in GROUPS.items()
        },
        "ERAP1": erap,
        "PXD060572": proteome,
        "PXD066995": {
            cv: {
                "status": info.get("status"),
                "samples": info.get("samples"),
                "conditions": info.get("conditions", {}),
                "peptides": info.get("peptide_sequences"),
                "sample_peptide_observations": info.get(
                    "sample_peptide_observations"
                ),
                "source_genes": info.get("source_genes"),
            }
            for cv, info in nmd.items()
        },
        "KO_to_proteome_gene_link": gene_links,
        "outputs": OUT_DIR_NAME,
        "limitations": [
            "No raw instrument files processed.",
            "No new files downloaded.",
            "PXD060572 sample conditions are not guessed.",
            "PXD060572 is not assumed to be sample-paired to the ligandome.",
            "PXD066995 CV -50 and CV -65 remain separate.",
            "No paired inference from candidate replicate tags.",
            "No inferential p-values calculated for small exploratory groups.",
            "Reference FASTA gene/protein annotation is not source abundance.",
            "NMD causality requires transcript/splicing evidence.",
            "Cross-study comparisons remain exploratory.",
            "Researcher validation is required before AACR submission claims.",
        ],
    }

    write_text(
        out / "STAGE9_RUN_SUMMARY.json",
        json.dumps(summary, indent=2) + "\n"
    )

    print("\nSTAGE 9 COMPLETED")
    print("Reports: {}".format(out))
    print("Start with: {}".format(
        out / "RESEARCHER_VALIDATION_BRIEF.md"
    ))
    print("Next inspect: {}".format(
        out / "PXD060572_sample_map.tsv"
    ))
    print("\nNo existing Stage 7 or Stage 8 outputs were overwritten.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
