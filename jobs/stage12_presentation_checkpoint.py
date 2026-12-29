
#!/usr/bin/env python3
"""
AACR Stage 12 — Final pre-presentation validation and integration checkpoint.

This is a non-destructive consolidation pass over the existing Stage 7-11
outputs. It also independently reconstructs PXD066995 peptide-level
detection and conditional-intensity summaries from Stage 9 sample-resolved
observations.

It does NOT:
- invent biological replicate pairing;
- claim NMD causality from FASTA annotation;
- treat an unpaired companion proteome as matched;
- treat categorical Stage 7 gained/lost labels as measured prevalence changes;
- infer HLA restriction or T-cell recognition;
- claim that separate NMD and ERAP1 experiments demonstrate an interaction.

Output:
  reports/stage12_presentation_checkpoint/

Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


OUT_REL = Path("reports") / "stage12_presentation_checkpoint"

DETECTION_THRESHOLD = 0.50
INTENSITY_THRESHOLD_LOG2 = 0.50
Q_THRESHOLD = 0.05

GROUPS = {
    "A": {
        "name": "Antigen-processing mechanism",
        "anchors": [
            "PXD060572", "PXD054491", "PXD054494",
            "PXD069965", "PXD068540", "PXD056426", "PXD085470",
        ],
    },
    "B": {
        "name": "Immune activation and treatment response",
        "anchors": [
            "PXD054097", "PXD060684", "PXD061731",
            "PXD068731", "PXD054417",
        ],
    },
    "C": {
        "name": "Alternative antigen-presentation mechanisms",
        "anchors": [
            "PXD061196", "PXD066995", "PXD055207", "PXD070941",
        ],
    },
    "D": {
        "name": "Immune recognition and antigen validation",
        "anchors": [
            "PXD061178", "PXD078553", "PXD079436", "PXD006939",
        ],
    },
    "E": {
        "name": "Contextual or exploratory datasets",
        "anchors": ["PXD058775", "PXD062352"],
    },
}

MODULES = {
    "antigen_processing_presentation": {
        "ERAP1", "ERAP2", "TAP1", "TAP2", "TAPBP", "TAPBPR",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "PSMB8", "PSMB9",
        "PSMB10", "NLRC5", "CALR", "CANX", "PDIA3",
    },
    "interferon_inflammatory_signaling": {
        "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1", "IRF1",
        "NLRC5", "CXCL9", "CXCL10", "CXCL11", "GBP1", "ISG15",
        "MX1", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    },
    "costimulation_T_cell_activation": {
        "CD80", "CD86", "CD28", "CD40", "CD40LG", "TNFRSF9",
        "TNFRSF4", "ICOS", "CD70", "CD3D", "CD3E", "CD4",
        "CD8A", "CD8B", "IL2", "IL2RA", "IL7R", "IL15",
    },
    "immune_suppression_evasion": {
        "CD274", "PDCD1LG2", "PDCD1", "CTLA4", "LAG3",
        "HAVCR2", "TIGIT", "FOXP3", "TGFB1", "IDO1", "IL10",
        "ENTPD1", "NT5E", "ADORA2A", "VSIR", "BTLA",
    },
    "protein_modification_NMD_proteasome_autophagy": {
        "SUMO1", "SUMO2", "SUMO3", "SAE1", "UBA2", "UBE2I",
        "UPF1", "UPF2", "UPF3A", "UPF3B", "SMG1", "SMG5",
        "SMG6", "SMG7", "SMG8", "SMG9", "RBM8A", "MAGOH",
        "EIF4A3", "DHX34", "RNPS1", "PSMB8", "PSMB9",
        "PSMB10", "BECN1", "ATG5", "ATG7", "ULK1",
        "MAP1LC3A", "MAP1LC3B", "SQSTM1", "LAMP1", "LAMP2",
    },
    "tumor_stress_treatment_emergent_pathology": {
        "TP53", "ATM", "ATR", "CHEK1", "CHEK2", "BRCA1",
        "BRCA2", "RAD51", "GADD45A", "H2AFX", "CDKN1A",
        "CDKN2A", "RB1", "GLB1", "LMNB1", "HIF1A",
        "EPAS1", "VEGFA", "SLC2A1", "LDHA", "CA9",
        "XBP1", "ATF4", "DDIT3", "HSPA5", "EIF2AK3",
        "ERN1", "ATF6", "BAX", "BCL2", "BBC3", "CASP3",
        "CASP8", "CASP9", "JUN", "FOS", "HMOX1", "NQO1",
    },
}


# ---------------------------------------------------------------------
# BASIC HELPERS
# ---------------------------------------------------------------------

def timestamp():
    return datetime.now(timezone.utc).isoformat()


def norm(value):
    return re.sub(
        r"[^a-z0-9]+", "_", str(value or "").strip().lower()
    ).strip("_")


def clean(value):
    return str(value or "").strip()


def numeric(value):
    try:
        result = float(str(value).strip())
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def median(values):
    values = [float(x) for x in values if x is not None]
    return statistics.median(values) if values else None


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return "{:.10g}".format(value)
    return str(value)


def split_genes(value):
    result = []
    for item in re.split(r"[;|]", str(value or "")):
        gene = item.strip().upper()
        if gene and gene not in result:
            result.append(gene)
    return result


def sequence_key(value):
    return re.sub(r"[^A-Z]", "", str(value or "").upper())


def yes(value):
    return clean(value).lower() in {
        "yes", "true", "1", "confirmed"
    }


def read_tsv(path):
    if not path.exists():
        return [], []

    try:
        with path.open(
            "r", encoding="utf-8-sig", errors="replace", newline=""
        ) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = list(reader.fieldnames or [])
            return [dict(row) for row in reader], fields
    except Exception as exc:
        print("WARNING reading {}: {}".format(path, exc), file=sys.stderr)
        return [], []


def write_tsv(path, rows, fields=None):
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
            extrasaction="ignore",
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


def find_col(fields, aliases):
    lookup = {norm(field): field for field in fields}
    for alias in aliases:
        if norm(alias) in lookup:
            return lookup[norm(alias)]
    return ""


def get(row, column):
    return row.get(column, "") if column else ""


def module_for_gene(gene):
    gene = clean(gene).upper()
    return ";".join(
        name for name, members in MODULES.items()
        if gene in members
    )


def all_modules():
    return sorted(MODULES)


def audit_input(path, label):
    rows, fields = read_tsv(path)
    return {
        "input": label,
        "path": str(path),
        "exists": "yes" if path.exists() else "no",
        "rows": len(rows),
        "columns": len(fields),
    }


def peptide_length(sequence):
    return len(sequence_key(sequence))


# ---------------------------------------------------------------------
# PHASE / ACCESSION CHECKPOINT
# ---------------------------------------------------------------------

def accession_checkpoint(root, out):
    manifest_path = root / "data" / "manifests" / "accession_manifest.tsv"
    registry_path = (
        root / "reports" / "stage8" / "master_accession_registry.tsv"
    )
    stage8_rows, stage8_fields = read_tsv(registry_path)
    manifest_rows, manifest_fields = read_tsv(manifest_path)

    # Recover canonical manifest accession IDs without replacing the manifest.
    accession_ids = []
    for row in manifest_rows:
        found = ""
        for value in row.values():
            match = re.search(r"PXD\d{6}", str(value), re.I)
            if match:
                found = match.group(0).upper()
                break
        if found and found not in accession_ids:
            accession_ids.append(found)

    if not accession_ids:
        for row in stage8_rows:
            accession = clean(row.get("accession")).upper()
            if accession and accession not in accession_ids:
                accession_ids.append(accession)

    registry_by_id = {
        clean(row.get("accession")).upper(): row
        for row in stage8_rows
    }

    group_lookup = {}
    for group, info in GROUPS.items():
        for accession in info["anchors"]:
            group_lookup[accession] = group

    diff_path = (
        root / "reports" / "stage7" /
        "ERAP1_all_accession_differential_elution.tsv"
    )
    differential, diff_fields = read_tsv(diff_path)
    diff_accessions = sorted({
        clean(row.get(find_col(diff_fields, ["accession"]))).upper()
        for row in differential
        if clean(row.get(find_col(diff_fields, ["accession"])))
    })

    local_download = root / "data" / "downloads"
    local_processed = root / "data" / "processed"

    rows = []

    for accession in accession_ids:
        group = group_lookup.get(accession, "UNASSIGNED")
        prior = registry_by_id.get(accession, {})

        downloaded = (
            local_download / accession
        ).exists()
        processed = (
            local_processed / accession
        ).exists()

        rows.append({
            "accession": accession,
            "canonical_manifest_member": "yes",
            "evidence_group": group,
            "evidence_group_name": (
                GROUPS[group]["name"] if group in GROUPS
                else "Needs evidence-group review"
            ),
            "stage8_local_metadata_file_count": prior.get(
                "local_metadata_file_count", ""
            ),
            "download_directory_exists": "yes" if downloaded else "no",
            "processed_directory_exists": "yes" if processed else "no",
            "stage7_differential_accession": (
                "yes" if accession in diff_accessions else "no"
            ),
            "next_action": (
                "Review quantitative table, SDRF, sample design, and adapter"
                if downloaded or processed else
                "Retrieve metadata, SDRF, and published quantitative outputs"
            ),
        })

    write_tsv(out / "34_ACCESSION_CHECKPOINT.tsv", rows)

    # Keep phase claims conservative.
    phase_rows = [
        {
            "phase": 1,
            "name": "34-accession discovery and registry",
            "status": "registry established; accession metadata reconciliation ongoing",
            "evidence": "data/manifests/accession_manifest.tsv; reports/stage8/",
            "remaining": "Verify metadata, SDRF, and unresolved 34-vs-37 entries",
        },
        {
            "phase": 2,
            "name": "Dataset-specific file and design harmonization",
            "status": "partial; first-wave sample maps exist",
            "evidence": "reports/stage7/; reports/stage9/",
            "remaining": "Confirm biological n, technical nesting, conditions, HLA type, and pairing",
        },
        {
            "phase": 3,
            "name": "Published-output retrieval",
            "status": "partial",
            "evidence": "data/downloads/",
            "remaining": "Retrieve missing quantitative tables, SDRFs, HLA typing, and relevant RNA data",
        },
        {
            "phase": 4,
            "name": "Format-specific ingestion",
            "status": "prototype across several formats",
            "evidence": "data/processed/; reports/stage3/ through reports/stage9/",
            "remaining": "Complete tested adapters across priority accessions and document schemas",
        },
        {
            "phase": 5,
            "name": "Differential peptide analysis",
            "status": "initial ERAP1 and PXD066995 analyses completed",
            "evidence": "reports/stage7/; reports/stage9/; reports/stage10_v2/",
            "remaining": "Expand validated detection/intensity analyses to other compatible accessions",
        },
        {
            "phase": 6,
            "name": "Pathway and mechanistic integration",
            "status": "initial prototype completed; major evidence gaps remain",
            "evidence": "reports/stage10_v2/; reports/step4_stratification/",
            "remaining": "Matched source proteome, transcript/splicing, HLA, and candidate validation",
        },
        {
            "phase": 7,
            "name": "Cross-dataset replication",
            "status": "exploratory comparisons only",
            "evidence": "reports/stage10_v2/; reports/step4_stratification/",
            "remaining": "Compare compatible contrasts and independent studies; account for heterogeneity",
        },
        {
            "phase": 8,
            "name": "Combination-mechanism hypotheses",
            "status": "hypothesis generated; interaction not tested",
            "evidence": "joint NMD-ERAP1 shared-source-gene analysis",
            "remaining": "Same-model factorial experiment and independent replication",
        },
        {
            "phase": 9,
            "name": "AACR figures and poster outputs",
            "status": "researcher brief and draft evidence tables available",
            "evidence": "reports/stage9/; reports/stage10_v2/; reports/step4_stratification/",
            "remaining": "Finalize figures, workbook, methods, candidate evidence, and submission-ready claims",
        },
    ]

    write_tsv(out / "PHASE_COMPLETION_CHECKPOINT.tsv", phase_rows)

    return {
        "manifest_accession_count": len(accession_ids),
        "stage8_registry_rows": len(stage8_rows),
        "stage7_differential_accessions": diff_accessions,
        "accession_rows": rows,
        "phase_rows": phase_rows,
    }


# ---------------------------------------------------------------------
# INDEPENDENT PXD066995 PEPTIDE RECONSTRUCTION
# ---------------------------------------------------------------------

def load_stage10_qvalues(root, suffix):
    path = (
        root / "reports" / "stage10_v2" /
        "PXD066995_{}_peptide_tests.tsv".format(suffix)
    )
    rows, fields = read_tsv(path)

    entity_col = find_col(fields, ["entity", "peptide_sequence"])
    contrast_col = find_col(fields, ["contrast"])
    detection_q_col = find_col(fields, ["unpaired_detection_fisher_q"])
    intensity_q_col = find_col(
        fields, ["unpaired_intensity_mannwhitney_q"]
    )
    paired_detection_q_col = find_col(
        fields, ["paired_detection_mcnemar_q"]
    )
    paired_intensity_q_col = find_col(
        fields, ["paired_intensity_wilcoxon_q"]
    )

    index = {}

    for row in rows:
        peptide = sequence_key(get(row, entity_col))
        contrast = norm(get(row, contrast_col))
        if peptide:
            index[(peptide, contrast)] = {
                "detection_q": numeric(get(row, detection_q_col)),
                "intensity_q": numeric(get(row, intensity_q_col)),
                "paired_detection_q": numeric(
                    get(row, paired_detection_q_col)
                ),
                "paired_intensity_q": numeric(
                    get(row, paired_intensity_q_col)
                ),
            }

    return index


def reconstruct_nmd_cv(root, out, suffix, cv):
    observation_path = (
        root / "reports" / "stage9" /
        "PXD066995_{}_sample_peptide_observations.tsv".format(suffix)
    )
    design_path = (
        root / "reports" / "stage9" /
        "PXD066995_{}_sample_design.tsv".format(suffix)
    )

    observations, obs_fields = read_tsv(observation_path)
    design, design_fields = read_tsv(design_path)

    if not observations or not design:
        return {
            "status": "missing_stage9_inputs",
            "rows": [],
            "sample_count": 0,
            "contrast": "",
        }

    sample_col = find_col(design_fields, ["sample_id"])
    condition_col = find_col(design_fields, ["condition"])
    mapping_col = find_col(design_fields, ["mapping_status"])
    pairing_col = find_col(design_fields, ["pairing_status"])

    conditions = {}
    design_audit = []

    for row in design:
        sample = clean(get(row, sample_col))
        condition = clean(get(row, condition_col))
        if sample:
            conditions[sample] = condition

        design_audit.append({
            "experiment": "PXD066995_" + cv,
            "sample_id": sample,
            "condition": condition,
            "mapping_status": get(row, mapping_col),
            "pairing_status": get(row, pairing_col),
            "confirmed_pairing": "no",
            "note": "Pairing has not been confirmed from the original design.",
        })

    unique_conditions = sorted(set(conditions.values()))
    controls = [
        x for x in unique_conditions
        if any(token in x.lower() for token in [
            "control", "ctrl", "vehicle", "dmso"
        ])
    ]

    if controls:
        control = controls[0]
        treatments = [x for x in unique_conditions if x != control]
    elif len(unique_conditions) == 2:
        control, treatment = unique_conditions
        treatments = [treatment]
    else:
        return {
            "status": "condition_labels_not_resolvable",
            "rows": [],
            "sample_count": len(conditions),
            "contrast": "",
        }

    sample_col_obs = find_col(obs_fields, ["sample_id"])
    peptide_col = find_col(obs_fields, ["peptide_sequence"])
    quantity_col = find_col(obs_fields, ["conditional_log2_quantity"])
    gene_col = find_col(obs_fields, ["source_gene"])
    protein_col = find_col(obs_fields, ["source_protein"])
    modified_col = find_col(obs_fields, ["modified_sequences"])

    # One abundance value for each peptide within each biological sample.
    values = defaultdict(list)
    peptide_genes = defaultdict(set)
    peptide_proteins = defaultdict(set)
    peptide_modified = defaultdict(set)

    for row in observations:
        sample = clean(get(row, sample_col_obs))
        peptide = sequence_key(get(row, peptide_col))
        quantity = numeric(get(row, quantity_col))

        if not sample or not peptide or sample not in conditions:
            continue

        if quantity is not None:
            values[(sample, peptide)].append(quantity)

        for gene in split_genes(get(row, gene_col)):
            peptide_genes[peptide].add(gene)

        for protein in split_genes(get(row, protein_col)):
            peptide_proteins[peptide].add(protein)

        modified = clean(get(row, modified_col))
        if modified:
            peptide_modified[peptide].add(modified)

    sample_peptide = {
        key: median(vals)
        for key, vals in values.items()
        if vals
    }

    peptides = sorted({peptide for _, peptide in sample_peptide})
    qvalues = load_stage10_qvalues(root, suffix)
    output = []
    contrast_names = []

    for treatment in treatments:
        contrast = norm("{}_vs_{}".format(treatment, control))
        contrast_names.append("{}_vs_{}".format(treatment, control))
        samples_control = sorted(
            s for s, c in conditions.items() if c == control
        )
        samples_treatment = sorted(
            s for s, c in conditions.items() if c == treatment
        )

        for peptide in peptides:
            detected_control = [
                sample_peptide[(s, peptide)]
                for s in samples_control
                if (s, peptide) in sample_peptide
            ]
            detected_treatment = [
                sample_peptide[(s, peptide)]
                for s in samples_treatment
                if (s, peptide) in sample_peptide
            ]

            prevalence_control = (
                len(detected_control) / len(samples_control)
                if samples_control else None
            )
            prevalence_treatment = (
                len(detected_treatment) / len(samples_treatment)
                if samples_treatment else None
            )

            detection_delta = (
                prevalence_treatment - prevalence_control
                if prevalence_control is not None
                and prevalence_treatment is not None else None
            )

            intensity_control = median(detected_control)
            intensity_treatment = median(detected_treatment)

            intensity_delta = (
                intensity_treatment - intensity_control
                if intensity_control is not None
                and intensity_treatment is not None else None
            )

            # Exact sequence may have multiple gene assignments.
            genes = sorted(peptide_genes[peptide])
            proteins = sorted(peptide_proteins[peptide])

            gene_status = (
                "single_gene"
                if len(genes) == 1 else
                "multiple_gene_assignments"
                if len(genes) > 1 else
                "no_source_gene_annotation"
            )

            q = qvalues.get((peptide, contrast), {})

            g1 = (
                detection_delta is not None
                and abs(detection_delta) >= DETECTION_THRESHOLD
            )
            g2 = (
                intensity_delta is not None
                and abs(intensity_delta) >= INTENSITY_THRESHOLD_LOG2
            )

            if g1 and g2:
                group = "G1_plus_G2_mixed"
            elif g1:
                group = "G1_detection_driven"
            elif g2:
                group = "G2_conditional_intensity_driven"
            else:
                group = "no_large_effect_at_thresholds"

            q_values = [
                q.get("detection_q"),
                q.get("intensity_q"),
            ]
            available_q = [x for x in q_values if x is not None]
            min_q = min(available_q) if available_q else None

            if g1 or g2:
                if min_q is not None and min_q < Q_THRESHOLD:
                    tier = "Tier_A_effect_and_adjusted_q_support"
                elif min_q is None:
                    tier = "Tier_B_effect_q_unavailable"
                else:
                    tier = "Tier_B_effect_not_FDR_supported"
            else:
                tier = "Tier_C_or_background"

            length = peptide_length(peptide)

            output.append({
                "accession": "PXD066995",
                "cv": cv,
                "contrast": "{}_vs_{}".format(treatment, control),
                "peptide_sequence": peptide,
                "peptide_length": length,
                "length_band": (
                    "8_to_14_aa_common_class_I_range_not_allele_assignment"
                    if 8 <= length <= 14 else
                    "other_length_requires_HLA_class_context"
                ),
                "n_control_samples": len(samples_control),
                "n_treatment_samples": len(samples_treatment),
                "control_detected_samples": len(detected_control),
                "treatment_detected_samples": len(detected_treatment),
                "control_detection_prevalence": prevalence_control,
                "treatment_detection_prevalence": prevalence_treatment,
                "detection_prevalence_delta": detection_delta,
                "control_conditional_median_log2_quantity": intensity_control,
                "treatment_conditional_median_log2_quantity": intensity_treatment,
                "conditional_intensity_delta_log2": intensity_delta,
                "detection_q_from_stage10": q.get("detection_q"),
                "intensity_q_from_stage10": q.get("intensity_q"),
                "paired_detection_q": q.get("paired_detection_q"),
                "paired_intensity_q": q.get("paired_intensity_q"),
                "source_genes": ";".join(genes),
                "source_gene_assignment": gene_status,
                "source_proteins": ";".join(proteins),
                "modified_sequences": ";".join(
                    sorted(peptide_modified[peptide])
                ),
                "hla_allele": "",
                "transcript_splice_PTC_evidence": "not_assessed",
                "source_protein_abundance_effect": "",
                "matched_source_protein": "no",
                "effect_group": group,
                "candidate_tier": tier,
                "candidate_module": (
                    ";".join(sorted({
                        module
                        for gene in genes
                        for module in [module_for_gene(gene).strip()]
                        if module
                    }))
                ),
                "interpretation": (
                    "Reconstructed from sample-resolved observations. "
                    "Detection and conditional intensity are separate. "
                    "No confirmed paired analysis."
                ),
            })

    write_tsv(
        out / "PXD066995_{}_PEPTIDE_EFFECT_RECONSTRUCTION.tsv".format(suffix),
        output,
    )
    write_tsv(
        out / "PXD066995_{}_DESIGN_AUDIT.tsv".format(suffix),
        design_audit,
    )

    return {
        "status": "reconstructed",
        "rows": output,
        "sample_count": len(conditions),
        "conditions": unique_conditions,
        "contrasts": contrast_names,
        "design_audit": design_audit,
    }


# ---------------------------------------------------------------------
# ERAP1 AUDIT — CATEGORICAL DETECTION IS NOT PREVALENCE
# ---------------------------------------------------------------------

def audit_erap1(root, out):
    path = (
        root / "reports" / "stage7" /
        "ERAP1_all_accession_differential_elution.tsv"
    )
    rows, fields = read_tsv(path)

    accession_col = find_col(fields, ["accession"])
    contrast_col = find_col(fields, ["contrast"])
    peptide_col = find_col(fields, ["peptide_sequence", "sequence"])
    status_col = find_col(fields, ["status", "detection_status"])
    intensity_col = find_col(
        fields,
        [
            "median_centered_log2fc",
            "conditional_intensity_log2fc",
            "peptide_log2fc",
            "intensity_log2fc",
            "log2fc",
        ],
    )

    output = []

    for row in rows:
        accession = clean(get(row, accession_col)).upper()
        contrast = clean(get(row, contrast_col))
        peptide = sequence_key(get(row, peptide_col))
        if not peptide:
            continue

        status = clean(get(row, status_col)).lower()
        intensity = numeric(get(row, intensity_col))

        if status in {"gained", "lost"}:
            detection_change = status
        elif status in {"retained", "unchanged", "not_changed"}:
            detection_change = "retained"
        else:
            detection_change = "unresolved"

        intensity_active = (
            intensity is not None
            and abs(intensity) >= INTENSITY_THRESHOLD_LOG2
        )

        if detection_change in {"gained", "lost"} and intensity_active:
            group = "categorical_detection_plus_intensity"
        elif detection_change in {"gained", "lost"}:
            group = "categorical_detection_change"
        elif intensity_active:
            group = "conditional_intensity_change"
        else:
            group = "no_large_intensity_effect_or_unresolved"

        output.append({
            "accession": accession,
            "contrast": contrast,
            "peptide_sequence": peptide,
            "peptide_length": len(peptide),
            "stage7_detection_status": status,
            "detection_interpretation": (
                "categorical Stage 7 status; not a measured prevalence delta"
            ),
            "conditional_intensity_effect": intensity,
            "effect_group": group,
            "source_protein_adjustment": (
                "Stage 7 bridge is incomplete for KO and condition-level/unpaired"
            ),
            "G3_G4_status": "not_assessable_without_matched_source_proteome",
        })

    write_tsv(out / "ERAP1_EFFECTS_WITH_DETECTION_CAVEAT.tsv", output)
    return output


# ---------------------------------------------------------------------
# SOURCE-GENE OVERLAP AND EVIDENCE QUALITY
# ---------------------------------------------------------------------

def gene_overlap_audit(root, out):
    nmd_gene_peptides = defaultdict(set)
    nmd_ambiguous = defaultdict(set)

    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        path = (
            root / "reports" / "stage9" /
            "PXD066995_{}_sample_peptide_observations.tsv".format(suffix)
        )
        rows, fields = read_tsv(path)
        peptide_col = find_col(fields, ["peptide_sequence"])
        gene_col = find_col(fields, ["source_gene"])

        for row in rows:
            peptide = sequence_key(get(row, peptide_col))
            genes = split_genes(get(row, gene_col))

            if not peptide:
                continue

            if len(genes) == 1:
                nmd_gene_peptides[genes[0]].add(
                    "PXD066995_{}:{}".format(cv, peptide)
                )
            elif len(genes) > 1:
                for gene in genes:
                    nmd_ambiguous[gene].add(
                        "PXD066995_{}:{}".format(cv, peptide)
                    )

    erap_gene_peptides = defaultdict(set)
    erap_path = (
        root / "reports" / "stage7" /
        "ERAP1_peptide_source_proteome_link.tsv"
    )
    rows, fields = read_tsv(erap_path)
    peptide_col = find_col(fields, ["peptide_sequence", "sequence"])
    gene_col = find_col(fields, ["source_gene", "gene", "genes"])
    accession_col = find_col(fields, ["accession"])

    for row in rows:
        peptide = sequence_key(get(row, peptide_col))
        accession = clean(get(row, accession_col)).upper()
        genes = split_genes(get(row, gene_col))

        if peptide and accession:
            for gene in genes:
                erap_gene_peptides[gene].add(
                    "{}:{}".format(accession, peptide)
                )

    ko_path = (
        root / "reports" / "stage9" /
        "ERAP1_KO_sequence_annotation_bridge.tsv"
    )
    ko_rows, ko_fields = read_tsv(ko_path)
    peptide_col = find_col(ko_fields, ["peptide_sequence"])
    gene_col = find_col(ko_fields, ["source_gene_annotation"])
    accession_col = find_col(ko_fields, ["accession"])

    for row in ko_rows:
        peptide = sequence_key(get(row, peptide_col))
        accession = clean(get(row, accession_col)).upper()
        for gene in split_genes(get(row, gene_col)):
            if peptide and accession:
                erap_gene_peptides[gene].add(
                    "{}:{}".format(accession, peptide)
                )

    nmd_genes = set(nmd_gene_peptides) | set(nmd_ambiguous)
    erap_genes = set(erap_gene_peptides)

    shared = sorted(nmd_genes & erap_genes)
    shared_single = sorted(
        set(nmd_gene_peptides) & erap_genes
    )

    output = []

    for gene in sorted(nmd_genes | erap_genes):
        in_nmd_single = gene in nmd_gene_peptides
        in_nmd_ambiguous = gene in nmd_ambiguous
        in_erap = gene in erap_gene_peptides
        is_shared = gene in shared

        if is_shared and in_nmd_single:
            status = "shared_with_single_gene_NMD_assignment"
        elif is_shared:
            status = "shared_only_through_ambiguous_NMD_assignment"
        elif in_nmd_single:
            status = "NMD_only_single_gene_assignment"
        elif in_nmd_ambiguous:
            status = "NMD_only_ambiguous_assignment"
        else:
            status = "ERAP_only"

        output.append({
            "source_gene": gene,
            "present_in_NMD_single_gene_set": "yes" if in_nmd_single else "no",
            "present_in_NMD_ambiguous_set": "yes" if in_nmd_ambiguous else "no",
            "present_in_ERAP_source_bridge": "yes" if in_erap else "no",
            "NMD_observation_count": len(
                nmd_gene_peptides.get(gene, set())
                | nmd_ambiguous.get(gene, set())
            ),
            "ERAP_observation_count": len(
                erap_gene_peptides.get(gene, set())
            ),
            "mechanistic_module": module_for_gene(gene),
            "overlap_status": status,
            "causal_interpretation": (
                "shared source-gene hypothesis across separate datasets only"
                if is_shared else
                "not shared in currently mapped data"
            ),
        })

    write_tsv(out / "NMD_ERAP1_SOURCE_GENE_OVERLAP_AUDIT.tsv", output)

    return {
        "nmd_gene_count_any_assignment": len(nmd_genes),
        "nmd_gene_count_single_assignment": len(nmd_gene_peptides),
        "erap_gene_count": len(erap_genes),
        "shared_gene_count_any_assignment": len(shared),
        "shared_gene_count_single_NMD_assignment": len(shared_single),
        "shared_genes": shared,
        "shared_single_genes": shared_single,
    }


# ---------------------------------------------------------------------
# SOURCE PROTEIN, HLA, TRANSCRIPT AND PAIRED-TEST AUDITS
# ---------------------------------------------------------------------

def evidence_gap_audit(root, out, nmd_reconstructions):
    gaps = []
    evidence_rows = []

    def add_gap(priority, component, current_status, missing, proposed_test):
        gaps.append({
            "priority": priority,
            "component": component,
            "current_status": current_status,
            "missing_evidence": missing,
            "next_test": proposed_test,
        })

    for suffix, result in nmd_reconstructions.items():
        if result.get("status") != "reconstructed":
            continue

        path = (
            root / "reports" / "stage9" /
            "PXD066995_{}_sample_resolved.tsv".format(suffix)
        )
        rows, fields = read_tsv(path)

        hla_fields = [
            field for field in fields
            if "hla" in field.lower() or "allele" in field.lower()
        ]
        transcript_fields = [
            field for field in fields
            if any(token in field.lower() for token in [
                "transcript", "splice", "junction", "exon",
                "ptc", "orf", "rna",
            ])
        ]

        hla_nonblank = 0
        transcript_nonblank = 0

        for row in rows:
            if any(clean(row.get(f)) for f in hla_fields):
                hla_nonblank += 1
            if any(clean(row.get(f)) for f in transcript_fields):
                transcript_nonblank += 1

        evidence_rows.append({
            "experiment": "PXD066995_" + suffix,
            "sample_resolved_rows": len(rows),
            "hla_related_columns": ";".join(hla_fields),
            "rows_with_hla_annotation": hla_nonblank,
            "transcript_related_columns": ";".join(transcript_fields),
            "rows_with_transcript_annotation": transcript_nonblank,
            "source_gene_annotation_is_not_transcript_evidence": "yes",
        })

    write_tsv(out / "HLA_TRANSCRIPT_EVIDENCE_AUDIT.tsv", evidence_rows)

    # PXD060572 map state.
    pxd_map = (
        root / "reports" / "stage9" / "PXD060572_sample_map.tsv"
    )
    map_rows, map_fields = read_tsv(pxd_map)
    condition_col = find_col(map_fields, ["condition_label"])
    confirmed_col = find_col(map_fields, ["mapping_confirmed"])

    mapped = sum(
        1 for row in map_rows
        if clean(get(row, condition_col)) and yes(get(row, confirmed_col))
    )

    # Pairing audits.
    paired_total = 0
    paired_available = 0
    for suffix in ["minus50", "minus65"]:
        path = (
            root / "reports" / "stage10_v2" /
            "PXD066995_{}_pairing_audit.tsv".format(suffix)
        )
        rows, fields = read_tsv(path)
        pair_col = find_col(fields, ["explicitly_confirmed_pairs"])
        if not pair_col:
            pair_col = find_col(fields, ["confirmed_pair_count"])
        for row in rows:
            paired_total += 1
            count = numeric(get(row, pair_col))
            if count is not None and count > 0:
                paired_available += 1

    # Source universe and source effects.
    universe_path = (
        root / "data" / "reference" /
        "detectable_source_protein_universe.tsv"
    )
    universe_rows, universe_fields = read_tsv(universe_path)

    matched_universe_count = 0
    if universe_rows:
        matched_col = find_col(
            universe_fields, ["matched_experiment", "matched"]
        )
        matched_universe_count = sum(
            1 for row in universe_rows if yes(get(row, matched_col))
        )

    matched_effect_path = (
        root / "data" / "reference" /
        "matched_source_protein_effects.tsv"
    )
    matched_effect_rows, matched_effect_fields = read_tsv(
        matched_effect_path
    )
    matched_confirmed_col = find_col(
        matched_effect_fields, ["matched_design_confirmed"]
    )
    matched_effect_count = sum(
        1 for row in matched_effect_rows
        if yes(get(row, matched_confirmed_col))
    )

    add_gap(
        "P1",
        "PXD060572 treatment mapping",
        "{}/{} sample labels mapped and confirmed".format(
            mapped, len(map_rows)
        ),
        "Authoritative assignments of the 12 apparent biological samples to WT vehicle, WT inhibitor, and KO",
        "Verify study metadata and complete PXD060572_sample_map.tsv; rerun Stage 9 after confirmation",
    )
    add_gap(
        "P1",
        "PXD066995 paired design",
        "{}/{} design rows with confirmed pair information".format(
            paired_available, paired_total
        ),
        "Original study evidence establishing which control and SMG1i samples are genuinely paired",
        "Review the original design; only then complete pairing_overrides.tsv and rerun Stage 10 v2",
    )
    add_gap(
        "P1",
        "NMD transcript and splice origin",
        "No transcript-level validation established by this audit",
        "RNA-seq, splice junction, premature termination codon, transcript isoform, or noncanonical ORF evidence",
        "Retrieve matched RNA/transcript data; map candidate peptide source loci and verify treatment-dependent transcript changes",
    )
    add_gap(
        "P1",
        "Matched detectable source-protein universe",
        "{} matched rows in the source-protein universe file".format(
            matched_universe_count
        ),
        "Experimentally detectable source-protein background matched to PXD066995 and the relevant contrast",
        "Obtain a source proteome from the same model/design and populate detectable_source_protein_universe.tsv",
    )
    add_gap(
        "P1",
        "Matched source-protein effects",
        "{} explicitly confirmed matched source-protein effect rows".format(
            matched_effect_count
        ),
        "Compatible sample-level source-protein measurements for G3/G4 stratification",
        "Populate matched_source_protein_effects.tsv only after confirming sample and contrast compatibility",
    )
    add_gap(
        "P2",
        "HLA typing and allele restriction",
        "HLA-related fields detected in the sample-resolved tables: {}".format(
            sum(1 for row in evidence_rows if row["hla_related_columns"])
        ),
        "Verified HLA genotype/allotype for the cell model and peptide-to-allele restriction evidence",
        "Retrieve authoritative cell-line HLA typing; run an allele-aware binding analysis as annotation, not proof of presentation",
    )
    add_gap(
        "P2",
        "HLA peptide validation",
        "Mass-spectrometry evidence exists; T-cell validation not established",
        "Orthogonal targeted MS or T-cell functional evidence for prioritized peptides",
        "Select a small candidate set after source and HLA review; propose PRM or T-cell validation",
    )
    add_gap(
        "P2",
        "Independent replication",
        "Current CV settings and related ERAP1 accessions are not independent publication-level replications",
        "Independent study/model replication under compatible design and measurement",
        "Compare other priority accessions only after harmonizing assay, contrast, and biological replicate structure",
    )
    add_gap(
        "P3",
        "Normal-tissue specificity",
        "Not established in current Stage 7-11 outputs",
        "Expression and peptide evidence in relevant normal tissues",
        "Add normal-tissue expression/proteome and HLA ligandome context before calling tumor-specific candidates",
    )
    add_gap(
        "P3",
        "Joint NMD x ERAP1 interaction",
        "Separate studies only; interaction not tested",
        "Same-model factorial perturbation with NMD and ERAP1 factors",
        "Propose a 2x2 design with biological replicates and separate detection/intensity models",
    )

    write_tsv(out / "MISSING_EVIDENCE_AND_VALIDATION_GAPS.tsv", gaps)

    return {
        "gaps": gaps,
        "PXD060572_mapped_samples": mapped,
        "PXD060572_total_samples": len(map_rows),
        "paired_audit_rows": paired_total,
        "paired_audit_rows_with_pairs": paired_available,
        "matched_universe_rows": matched_universe_count,
        "matched_source_effect_rows": matched_effect_count,
    }


# ---------------------------------------------------------------------
# STAGE 10 / 11 STATISTICAL AUDIT
# ---------------------------------------------------------------------

def statistical_audit(root, out):
    outputs = []

    for suffix in ["minus50", "minus65"]:
        for level in ["peptide", "gene"]:
            path = (
                root / "reports" / "stage10_v2" /
                "PXD066995_{}_{}_tests.tsv".format(suffix, level)
            )
            rows, fields = read_tsv(path)

            for endpoint, p_aliases, q_aliases in [
                (
                    "unpaired_detection",
                    ["unpaired_detection_fisher_p"],
                    ["unpaired_detection_fisher_q"],
                ),
                (
                    "unpaired_conditional_intensity",
                    ["unpaired_intensity_mannwhitney_p"],
                    ["unpaired_intensity_mannwhitney_q"],
                ),
                (
                    "paired_detection",
                    ["paired_detection_mcnemar_p"],
                    ["paired_detection_mcnemar_q"],
                ),
                (
                    "paired_conditional_intensity",
                    ["paired_intensity_wilcoxon_p"],
                    ["paired_intensity_wilcoxon_q"],
                ),
            ]:
                p_col = find_col(fields, p_aliases)
                q_col = find_col(fields, q_aliases)

                p_values = [
                    numeric(get(row, p_col))
                    for row in rows
                ] if p_col else []
                q_values = [
                    numeric(get(row, q_col))
                    for row in rows
                ] if q_col else []

                available_p = [x for x in p_values if x is not None]
                available_q = [x for x in q_values if x is not None]

                outputs.append({
                    "experiment": "PXD066995_" + suffix,
                    "effect_level": level,
                    "endpoint": endpoint,
                    "input_rows": len(rows),
                    "p_values_available": len(available_p),
                    "q_values_available": len(available_q),
                    "q_below_0_05": sum(1 for x in available_q if x < 0.05),
                    "q_below_0_01": sum(1 for x in available_q if x < 0.01),
                    "status": (
                        "available" if available_p else
                        "not_run_or_no_eligible_pairs"
                    ),
                    "interpretation": (
                        "Statistical tests are exploratory until sample "
                        "design, replicate units, and missingness are reviewed."
                    ),
                })

    write_tsv(out / "STATISTICAL_TEST_COVERAGE_AUDIT.tsv", outputs)

    # Pathway enrichment audit.
    pathway_rows = []
    for filename, label in [
        ("pathway_ora_FISHER_STRICT.tsv", "strict_source_proteome_ORA"),
        ("pathway_ora_FISHER_PROXY_EXPLORATORY.tsv", "proxy_ORA"),
        ("pathway_preranked_GSEA_STYLE.tsv", "GSEA_style"),
    ]:
        path = root / "reports" / "stage10_v2" / filename
        rows, fields = read_tsv(path)
        status_col = find_col(fields, ["test_status"])
        p_col = find_col(fields, ["fisher_p", "permutation_p"])
        q_col = find_col(fields, ["fisher_q", "permutation_q"])

        pathway_rows.append({
            "analysis": label,
            "rows": len(rows),
            "test_statuses": ";".join(sorted({
                clean(get(row, status_col))
                for row in rows if get(row, status_col)
            })),
            "p_values_available": sum(
                1 for row in rows
                if numeric(get(row, p_col)) is not None
            ) if p_col else 0,
            "q_values_available": sum(
                1 for row in rows
                if numeric(get(row, q_col)) is not None
            ) if q_col else 0,
            "interpretation": (
                "Check the background universe and pathway family before "
                "presenting enrichment as confirmatory."
            ),
        })

    write_tsv(out / "PATHWAY_ENRICHMENT_AUDIT.tsv", pathway_rows)

    # Stage 11 score audit.
    stage11_path = (
        root / "reports" / "step4_stratification" /
        "effect_stratification_all.tsv"
    )
    stage11_rows, stage11_fields = read_tsv(stage11_path)
    stage11_summary = defaultdict(int)
    basis_counts = defaultdict(int)

    for row in stage11_rows:
        stage11_summary[clean(row.get("primary_effect_stratum"))] += 1
        basis_counts[clean(row.get("detection_basis"))] += 1

    score_rows = [{
        "audit_type": "primary_effect_stratum",
        "category": key,
        "count": value,
    } for key, value in sorted(stage11_summary.items())]

    score_rows += [{
        "audit_type": "detection_basis",
        "category": key or "blank",
        "count": value,
    } for key, value in sorted(basis_counts.items())]

    write_tsv(out / "STAGE11_EFFECT_SCORE_CAVEAT_AUDIT.tsv", score_rows)

    return {
        "test_coverage": outputs,
        "pathway_audit": pathway_rows,
        "stage11_row_count": len(stage11_rows),
        "stage11_strata": dict(stage11_summary),
        "stage11_detection_basis": dict(basis_counts),
    }


# ---------------------------------------------------------------------
# CANDIDATE QUEUE AND PRESENTATION DATA
# ---------------------------------------------------------------------

def make_nmd_candidate_queue(reconstructions):
    all_rows = []

    for cv, result in reconstructions.items():
        if result.get("status") != "reconstructed":
            continue

        for row in result["rows"]:
            if row["candidate_tier"] == "Tier_C_or_background":
                continue

            score_components = []

            detection = numeric(row.get("detection_prevalence_delta"))
            intensity = numeric(row.get("conditional_intensity_delta_log2"))

            if detection is not None:
                score_components.append(min(1.0, abs(detection)))

            if intensity is not None:
                score_components.append(min(1.0, abs(intensity) / 2.0))

            row["descriptive_effect_magnitude"] = (
                statistics.mean(score_components)
                if score_components else None
            )
            row["research_priority_note"] = (
                "Review peptide identity, gene ambiguity, transcript origin, "
                "HLA restriction, and independent validation before promotion."
            )
            all_rows.append(row)

    all_rows.sort(
        key=lambda row: (
            row.get("candidate_tier") == "Tier_A_effect_and_adjusted_q_support",
            row.get("descriptive_effect_magnitude") or 0,
        ),
        reverse=True,
    )

    return all_rows


def build_presentation_figure_data(
    accession_result,
    nmd_reconstructions,
    nmd_candidates,
    overlap,
    gaps,
    stats,
):
    rows = []

    rows.append({
        "figure_id": "F1",
        "figure_title": "34-accession project coverage",
        "panel": "A",
        "category": "canonical_manifest",
        "value": accession_result["manifest_accession_count"],
        "unit": "accessions",
        "interpretation": "Size of canonical registry, not number of completed analyses.",
    })

    for cv, result in nmd_reconstructions.items():
        if result.get("status") != "reconstructed":
            continue

        cv_rows = result["rows"]
        for group in [
            "G1_detection_driven",
            "G2_conditional_intensity_driven",
            "G1_plus_G2_mixed",
            "no_large_effect_at_thresholds",
        ]:
            count = sum(1 for row in cv_rows if row["effect_group"] == group)
            rows.append({
                "figure_id": "F2",
                "figure_title": "NMD peptide-level effect classes",
                "panel": cv,
                "category": group,
                "value": count,
                "unit": "peptides",
                "interpretation": "Sample-resolved descriptive classification; not a significance count.",
            })

        length_counts = defaultdict(int)
        for row in cv_rows:
            length_counts[row["peptide_length"]] += 1

        for length, count in sorted(length_counts.items()):
            rows.append({
                "figure_id": "F3",
                "figure_title": "NMD observed peptide length distribution",
                "panel": cv,
                "category": str(length),
                "value": count,
                "unit": "peptides",
                "interpretation": "Length distribution; HLA class/allotype not assigned here.",
            })

    rows.extend([
        {
            "figure_id": "F4",
            "figure_title": "NMD and ERAP1 shared source genes",
            "panel": "A",
            "category": "any_gene_assignment",
            "value": overlap["shared_gene_count_any_assignment"],
            "unit": "genes",
            "interpretation": "Cross-study overlap; ambiguous gene assignments may contribute.",
        },
        {
            "figure_id": "F4",
            "figure_title": "NMD and ERAP1 shared source genes",
            "panel": "B",
            "category": "single_gene_NMD_assignment",
            "value": overlap["shared_gene_count_single_NMD_assignment"],
            "unit": "genes",
            "interpretation": "More conservative overlap restricted to single-gene NMD assignments.",
        },
        {
            "figure_id": "F5",
            "figure_title": "Validation gaps",
            "panel": "A",
            "category": "P1_gaps",
            "value": sum(1 for row in gaps if row["priority"] == "P1"),
            "unit": "items",
            "interpretation": "High-priority validation requirements.",
        },
        {
            "figure_id": "F5",
            "figure_title": "Validation gaps",
            "panel": "B",
            "category": "P2_gaps",
            "value": sum(1 for row in gaps if row["priority"] == "P2"),
            "unit": "items",
            "interpretation": "Next-tier validation requirements.",
        },
    ])

    return rows


# ---------------------------------------------------------------------
# RESEARCHER PRESENTATION DOCUMENTS
# ---------------------------------------------------------------------

def write_slide_outline(out, summary):
    lines = [
        "# Initial Notre Dame researcher presentation — slide outline",
        "",
        "## Slide 1 — Scientific question",
        "",
        "**How do treatment and cellular mechanisms reshape the HLA-presented peptide repertoire?**",
        "",
        "Frame the project as a 34-accession, phase-based integration effort.",
        "",
        "## Slide 2 — Project architecture",
        "",
        "Show the five evidence groups and the nine-phase workflow. Emphasize "
        "that the 34-accession registry is not 34 completed experiments.",
        "",
        "## Slide 3 — Analytical framework",
        "",
        "Explain the four distinct outcomes: detection prevalence, conditional "
        "intensity, source-protein abundance, and residual peptide effect.",
        "",
        "Explain that G3/G4 require matched source-protein measurements.",
        "",
        "## Slide 4 — ERAP1 case study",
        "",
        "Show the PXD054491/PXD054494 inhibitor and knockout contrasts. "
        "Present the existing source-bridge coverage and explain that KO "
        "quantitative source-protein linkage remains incomplete.",
        "",
        "Do not convert categorical gained/lost labels into measured "
        "prevalence differences.",
        "",
        "## Slide 5 — SMG1/NMD case study",
        "",
        "Show CV -50 and CV -65 separately. Report sample-resolved peptide "
        "observations, detection prevalence, conditional intensity, source-gene "
        "assignment quality, and the pairing limitation.",
        "",
        "Do not label source FASTA annotations as proof of NMD-dependent origin.",
        "",
        "## Slide 6 — Joint NMD–ERAP1 hypothesis",
        "",
        "Present the 59-gene overlap as a cross-study hypothesis-generating "
        "result. Show the proposed 2x2 factorial experiment as the test of "
        "the interaction.",
        "",
        "## Slide 7 — What is missing",
        "",
        "Sample mapping, matched source proteome, transcript/splicing/PTC "
        "evidence, HLA typing, allele restriction, functional validation, "
        "and independent replication.",
        "",
        "## Slide 8 — Proposed collaboration and next experiments",
        "",
        "Ask for design verification, transcript evidence, statistical review, "
        "and HLA/T-cell validation. Separate immediate computational work "
        "from the longer-term factorial experiment.",
        "",
        "## Recommended opening claim",
        "",
        "We have built an initial cross-accession workflow and two mechanistic "
        "case studies to investigate whether altered antigen supply and "
        "altered peptide processing can be distinguished in observed HLA "
        "ligandomes. The current results nominate hypotheses and validation "
        "targets; the interaction and clinical relevance remain to be tested.",
    ]

    write_text(out / "INITIAL_RESEARCHER_SLIDE_OUTLINE.md", "\n".join(lines))


def write_checkpoint_report(
    out,
    accession_result,
    nmd_reconstructions,
    candidate_rows,
    overlap,
    gaps,
    stats,
    stage11_audit,
    erap_rows,
):
    lines = [
        "# Stage 12 — initial research presentation checkpoint",
        "",
        "Generated: {}".format(timestamp()),
        "",
        "## Overall checkpoint",
        "",
        "The original 34-accession registry is preserved. The project has "
        "completed an initial ERAP1 differential module, an initial "
        "PXD066995 sample-resolved NMD module, initial pathway analyses, "
        "and a first mechanistic evidence-stratification prototype.",
        "",
        "This is a valid researcher-discussion checkpoint, not completion "
        "of all 34 accessions or final AACR submission readiness.",
        "",
        "## Project coverage",
        "",
        "- Canonical accession count: {}.".format(
            accession_result["manifest_accession_count"]
        ),
        "- Stage 7 differential accessions: {}.".format(
            ", ".join(accession_result["stage7_differential_accessions"])
        ),
        "",
        "## PXD066995 peptide reconstruction",
        "",
    ]

    for cv, result in nmd_reconstructions.items():
        if result.get("status") != "reconstructed":
            lines.append("- {}: input unavailable.".format(cv))
            continue

        rows = result["rows"]
        candidates = sum(
            1 for row in rows
            if row["candidate_tier"] != "Tier_C_or_background"
        )
        g1 = sum(
            1 for row in rows
            if row["effect_group"] in {
                "G1_detection_driven", "G1_plus_G2_mixed"
            }
        )
        g2 = sum(
            1 for row in rows
            if row["effect_group"] in {
                "G2_conditional_intensity_driven", "G1_plus_G2_mixed"
            }
        )

        lines.extend([
            "### {}".format(cv),
            "",
            "- Conditions: {}.".format(result["conditions"]),
            "- Reconstructed peptide records: {}.".format(len(rows)),
            "- Detection-driven or mixed records: {}.".format(g1),
            "- Conditional-intensity-driven or mixed records: {}.".format(g2),
            "- Candidate review rows: {}.".format(candidates),
            "",
        ])

    lines.extend([
        "## NMD–ERAP1 source-gene overlap",
        "",
        "- Any-assignment overlap: {} genes.".format(
            overlap["shared_gene_count_any_assignment"]
        ),
        "- Overlap with single-gene NMD assignment: {} genes.".format(
            overlap["shared_gene_count_single_NMD_assignment"]
        ),
        "",
        "This is a source-gene overlap between separate studies, not "
        "evidence of a combined perturbation or mechanistic interaction.",
        "",
        "## Stage 11 effect-score caveat",
        "",
        "Stage 11 combined heterogeneous peptide- and gene-level records. "
        "Its ERAP1 gained/lost labels are categorical statuses, not measured "
        "detection-prevalence differences. The effect score is a heuristic "
        "and should not be presented as a validated biological score.",
        "",
        "Use the independent Stage 12 NMD peptide reconstruction and the "
        "ERAP1 categorical audit as separate evidence layers.",
        "",
        "## Statistical status",
        "",
        "- PXD066995 paired tests remain unavailable until pairing is verified.",
        "- Unpaired tests are exploratory with small sample counts.",
        "- Pathway analysis must be interpreted with its background universe.",
        "- GSEA-style output is not whole-transcriptome fgsea.",
        "- Cross-CV agreement is within one accession, not independent replication.",
        "",
        "## Most important missing evidence",
        "",
    ])

    for gap in gaps:
        lines.append(
            "- **{} — {}:** {}. Next: {}.".format(
                gap["priority"],
                gap["component"],
                gap["missing_evidence"],
                gap["next_test"],
            )
        )

    lines.extend([
        "",
        "## Recommended initial presentation",
        "",
        "Present the 34-accession framework, four-part peptide decomposition, "
        "ERAP1 processing case study, SMG1/NMD case study, joint hypothesis, "
        "and explicit validation gaps.",
        "",
        "Do not present the NMD–ERAP1 interaction, G3/G4 residual effects, "
        "HLA restriction, or T-cell recognition as established findings.",
        "",
        "## Work worth pursuing after the presentation",
        "",
        "1. Retrieve matched RNA/splicing/PTC evidence for PXD066995.",
        "2. Confirm PXD060572 treatment labels and source-protein mapping.",
        "3. Obtain an experimentally detectable PXD066995 source-proteome universe.",
        "4. Complete IFN/treatment and hypoxia/autophagy adapters across the remaining priority accessions.",
        "5. Verify HLA typing, allele restriction, and normal-tissue context.",
        "6. Develop the same-model 2x2 NMD x ERAP1 validation experiment.",
        "7. Assemble an Excel workbook, final figures, methods, and conference poster after these validations.",
    ])

    write_text(out / "STAGE12_RESEARCH_CHECKPOINT.md", "\n".join(lines))


# ---------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Stage 12 initial research presentation checkpoint"
    )
    parser.add_argument("--repo", default=".")
    args = parser.parse_args()

    root = Path(args.repo).resolve()
    if not root.exists():
        raise SystemExit("Repository does not exist: {}".format(root))

    out = root / OUT_REL
    out.mkdir(parents=True, exist_ok=True)

    print("\nAACR Stage 12 — presentation and validation checkpoint")
    print("Repository: {}".format(root))
    print("Output:     {}".format(out))

    # 1. Input audit.
    input_specs = [
        ("canonical accession manifest", root / "data/manifests/accession_manifest.tsv"),
        ("Stage 7 ERAP1 differential", root / "reports/stage7/ERAP1_all_accession_differential_elution.tsv"),
        ("Stage 7 ERAP1 source bridge", root / "reports/stage7/ERAP1_peptide_source_proteome_link.tsv"),
        ("Stage 8 registry", root / "reports/stage8/master_accession_registry.tsv"),
        ("Stage 9 NMD CV -50 observations", root / "reports/stage9/PXD066995_minus50_sample_peptide_observations.tsv"),
        ("Stage 9 NMD CV -65 observations", root / "reports/stage9/PXD066995_minus65_sample_peptide_observations.tsv"),
        ("Stage 10 v2 CV -50 tests", root / "reports/stage10_v2/PXD066995_minus50_peptide_tests.tsv"),
        ("Stage 10 v2 CV -65 tests", root / "reports/stage10_v2/PXD066995_minus65_peptide_tests.tsv"),
        ("Stage 11 effect stratification", root / "reports/step4_stratification/effect_stratification_all.tsv"),
    ]
    input_audit = [
        audit_input(path, label)
        for label, path in input_specs
    ]
    write_tsv(out / "STAGE12_INPUT_AUDIT.tsv", input_audit)

    # 2. Accession and phase checkpoint.
    print("\n[1/7] Auditing the 34-accession registry and phases...")
    accession_result = accession_checkpoint(root, out)

    # 3. Independent NMD peptide reconstruction.
    print("\n[2/7] Reconstructing NMD peptide effects from sample-level observations...")
    nmd_reconstructions = {}

    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        result = reconstruct_nmd_cv(root, out, suffix, cv)
        nmd_reconstructions[cv] = result
        print(
            "{}: status={}, peptide records={}, sample labels={}".format(
                cv,
                result.get("status"),
                len(result.get("rows", [])),
                result.get("sample_count", 0),
            )
        )

    # 4. ERAP1 detection caveat audit.
    print("\n[3/7] Auditing ERAP1 detection-status interpretation...")
    erap_rows = audit_erap1(root, out)

    # 5. Rebuild source-gene overlap.
    print("\n[4/7] Rebuilding NMD–ERAP1 source-gene overlap...")
    overlap = gene_overlap_audit(root, out)

    # 6. Statistical, source, pairing, HLA and transcript gaps.
    print("\n[5/7] Auditing statistical and biological evidence gaps...")
    gap_result = evidence_gap_audit(root, out, nmd_reconstructions)
    stats = statistical_audit(root, out)

    # 7. Candidate queue and presentation assets.
    print("\n[6/7] Building candidate queue and figure data...")
    nmd_candidates = make_nmd_candidate_queue(nmd_reconstructions)

    write_tsv(
        out / "PXD066995_CANDIDATE_VALIDATION_QUEUE.tsv",
        nmd_candidates,
    )

    figure_rows = build_presentation_figure_data(
        accession_result,
        nmd_reconstructions,
        nmd_candidates,
        overlap,
        gap_result["gaps"],
        stats,
    )
    write_tsv(out / "PRESENTATION_FIGURE_DATA.tsv", figure_rows)

    # Gene-level NMD/ERAP shared-source candidates are separate from peptide claims.
    write_tsv(
        out / "NMD_ERAP1_SHARED_GENE_PRESENTATION_LIST.tsv",
        [
            {
                "source_gene": gene,
                "single_gene_NMD_assignment": (
                    "yes" if gene in overlap["shared_single_genes"] else "no"
                ),
                "mechanistic_module": module_for_gene(gene),
                "interpretation": (
                    "cross-study candidate for researcher review; not "
                    "a demonstrated NMD x ERAP1 interaction"
                ),
            }
            for gene in overlap["shared_genes"]
        ],
    )

    write_slide_outline(out, {
        "manifest_accession_count": accession_result["manifest_accession_count"]
    })

    write_checkpoint_report(
        out,
        accession_result,
        nmd_reconstructions,
        nmd_candidates,
        overlap,
        gap_result["gaps"],
        stats,
        stats,
        erap_rows,
    )

    summary = {
        "generated_utc": timestamp(),
        "repository": str(root),
        "canonical_accession_count": accession_result["manifest_accession_count"],
        "stage7_differential_accessions": accession_result["stage7_differential_accessions"],
        "NMD": {
            cv: {
                "status": result.get("status"),
                "peptide_rows": len(result.get("rows", [])),
                "sample_labels": result.get("sample_count", 0),
                "conditions": result.get("conditions", []),
                "contrasts": result.get("contrasts", []),
            }
            for cv, result in nmd_reconstructions.items()
        },
        "ERAP1_categorical_effect_rows": len(erap_rows),
        "NMD_ERAP1_overlap": overlap,
        "NMD_candidate_queue_rows": len(nmd_candidates),
        "PXD060572_mapped_samples": gap_result["PXD060572_mapped_samples"],
        "PXD060572_total_samples": gap_result["PXD060572_total_samples"],
        "paired_audit_rows_with_confirmed_pairs": gap_result["paired_audit_rows_with_pairs"],
        "matched_source_protein_universe_rows": gap_result["matched_universe_rows"],
        "matched_source_protein_effect_rows": gap_result["matched_source_effect_rows"],
        "Stage11_effect_score_audit": stats["stage11_strata"],
        "outputs": str(out),
        "interpretation_limitations": [
            "NMD–ERAP1 overlap is cross-study source-gene overlap only.",
            "Stage 7 ERAP1 gained/lost statuses are categorical, not prevalence deltas.",
            "No confirmed PXD066995 sample pairing is assumed.",
            "No matched source-protein effects are inferred from unpaired companion proteomics.",
            "HLA restriction and T-cell recognition are not established by these outputs.",
            "RNA/splicing/PTC evidence is required for NMD mechanism claims.",
            "The Stage 11 effect score is heuristic and not a validated biological score.",
            "The checkpoint does not complete all 34 accession ingestions.",
        ],
    }

    write_text(
        out / "STAGE12_RUN_SUMMARY.json",
        json.dumps(summary, indent=2) + "\n",
    )

    print("\n[7/7] STAGE 12 COMPLETED")
    print("Canonical accessions: {}".format(
        accession_result["manifest_accession_count"]
    ))
    print("NMD candidate review rows: {}".format(len(nmd_candidates)))
    print("NMD-ERAP1 shared source genes: {}".format(
        overlap["shared_gene_count_any_assignment"]
    ))
    print("Single-gene NMD overlap: {}".format(
        overlap["shared_gene_count_single_NMD_assignment"]
    ))
    print("Outputs: {}".format(out))
    print("Start with: {}".format(
        out / "STAGE12_RESEARCH_CHECKPOINT.md"
    ))
    print("Slide outline: {}".format(
        out / "INITIAL_RESEARCHER_SLIDE_OUTLINE.md"
    ))

    return 0


if __name__ == "__main__":
    sys.exit(main())
