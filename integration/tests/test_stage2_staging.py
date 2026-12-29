import json
import subprocess
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def test_suggest_role_handles_common_search_files():
    sys.path.insert(0, str(ROOT / "integration" / "staging"))
    from build_review_manifests import suggest_role
    assert suggest_role("db.psms.csv", "SEARCH") == "psm_level"
    assert suggest_role("db.peptides.csv", "SEARCH") == "peptide_identification"
    assert suggest_role("proteinGroups.txt", "SEARCH") == "protein_identification"
    assert suggest_role("run_01.raw", "RAW") == "raw_instrument_file"
    assert suggest_role("sample.sdrf.tsv", "EXPERIMENTAL DESIGN") == "sample_metadata"


def test_build_review_manifests_never_autoselects(tmp_path):
    inv = tmp_path / "inv"
    (inv / "PXD000001").mkdir(parents=True)
    (inv / "PXD000001" / "file_inventory.json").write_text(json.dumps([
        {"fileName":"db.peptides.csv", "fileSizeBytes":100, "fileCategory":"SEARCH", "download_url":"https://example.org/peptides.csv"},
        {"fileName":"run.raw", "fileSizeBytes":1000, "fileCategory":"RAW", "download_url":"https://example.org/run.raw"}
    ]))
    manifest = tmp_path / "manifest.tsv"
    pd.DataFrame([{"accession":"PXD000001", "title":"Example", "doi":"", "organism":"Homo sapiens", "disease":"cancer"}]).to_csv(manifest,sep="\t",index=False)
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(ROOT/"integration/staging/build_review_manifests.py"),
                    "--inventory-root", str(inv), "--manifest", str(manifest), "--outdir", str(out)], check=True)
    df = pd.read_csv(out/"search_file_review.tsv",sep="\t").fillna("")
    assert len(df) == 2
    assert set(df.selection) == {"NO"}
    assert set(df.suggested_role) == {"peptide_identification", "raw_instrument_file"}
    acc = pd.read_csv(out/"accession_inventory_readiness.tsv",sep="\t")
    assert int(acc.iloc[0].file_count) == 2


def test_download_stage_requires_explicit_selection(tmp_path):
    review = tmp_path / "review.tsv"
    pd.DataFrame([{"accession":"PXD000001", "file_name":"peptides.csv", "file_category":"SEARCH",
                   "suggested_role":"peptide_identification", "selection":"NO", "download_url":"https://example.org/file",
                   "size_bytes":1}]).to_csv(review,sep="\t",index=False)
    proc = subprocess.run([sys.executable, str(ROOT/"integration/staging/download_selected_files.py"),
                           "--review", str(review)], capture_output=True, text=True)
    assert proc.returncode != 0
    assert "No rows explicitly selected" in proc.stderr
