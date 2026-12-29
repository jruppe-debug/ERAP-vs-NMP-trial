#!/usr/bin/env python3
"""Download only exact-name files in the Stage 3 manifest.

Safe by default: dry-run. Real downloads require both --execute and
--approve-recommended. No RAW/PEAK files are selected by the manifest builder.
"""
from __future__ import annotations
import argparse, csv, hashlib, os, sys, time
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MANIFEST = ROOT / "reports/integration/first_wave_download_manifest.tsv"
DEFAULT_OUT = ROOT / "data/downloads"
AUDIT = ROOT / "reports/integration/download_audit.tsv"
BASE = "https://www.ebi.ac.uk/pride/ws/archive-file-downloader/files/s3"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""): h.update(block)
    return h.hexdigest()


def download(urls: list[str], dest: Path, expected: int, timeout: int, retries: int) -> tuple[str, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    last_error = ""
    for attempt in range(retries + 1):
        try:
            existing = part.stat().st_size if part.exists() else 0
            for url in urls:
                headers = {"User-Agent": "AACR-ERAP1-research-workflow/1.0"}
                if existing: headers["Range"] = f"bytes={existing}-"
                req = Request(url, headers=headers)
                try:
                    response = urlopen(req, timeout=timeout)
                except HTTPError as exc:
                    last_error = f"HTTP {exc.code} for {url}"
                    if exc.code in (404, 403): continue
                    raise
                with response:
                    status = getattr(response, "status", response.getcode())
                    if existing and status != 206:
                        existing = 0
                        part.unlink(missing_ok=True)
                    mode = "ab" if existing and status == 206 else "wb"
                    with part.open(mode) as out:
                        while True:
                            block = response.read(1024 * 1024)
                            if not block: break
                            out.write(block)
                    got = part.stat().st_size
                    if expected and got != expected:
                        last_error = f"size mismatch: expected {expected}, received {got}"
                        part.unlink(missing_ok=True)
                        existing = 0
                        continue
                    if got <= 0:
                        last_error = "empty download"
                        part.unlink(missing_ok=True)
                        continue
                    part.replace(dest)
                    return "DOWNLOADED", sha256(dest)
            if last_error: raise RuntimeError(last_error)
        except (HTTPError, URLError, TimeoutError, OSError, RuntimeError) as exc:
            last_error = str(exc)
            if attempt < retries: time.sleep(min(2 ** attempt, 20))
    return "FAILED", last_error


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    ap.add_argument("--outdir", default=str(DEFAULT_OUT))
    ap.add_argument("--execute", action="store_true", help="perform downloads; otherwise dry-run")
    ap.add_argument("--approve-recommended", action="store_true", help="explicitly approve rows marked recommendation=DOWNLOAD")
    ap.add_argument("--max-total-gb", type=float, default=2.0)
    ap.add_argument("--timeout", type=int, default=90)
    ap.add_argument("--retries", type=int, default=3)
    args = ap.parse_args()
    manifest_path = Path(args.manifest)
    if not manifest_path.exists(): raise SystemExit(f"Manifest not found: {manifest_path}")
    df = pd.read_csv(manifest_path, sep="\t", dtype=str).fillna("")
    chosen = df[df.recommendation == "DOWNLOAD"].copy()
    if chosen.empty: raise SystemExit("No rows marked recommendation=DOWNLOAD.")
    total = pd.to_numeric(chosen.size_bytes, errors="coerce").fillna(0).sum()
    total_gb = total / (1024 ** 3)
    print(f"{len(chosen)} recommended files; declared total {total/1024**2:.1f} MB ({total_gb:.3f} GB)")
    if total_gb > args.max_total_gb:
        raise SystemExit(f"Manifest exceeds --max-total-gb {args.max_total_gb}; reduce scope or raise cap deliberately.")
    if not args.execute:
        print("DRY RUN ONLY. No files downloaded. Review first_wave_download_manifest.tsv.")
        for _, r in chosen.iterrows(): print(f"  {r.accession}\t{r.file_name}\t{r.size_mb} MB")
        return 0
    if not args.approve_recommended:
        raise SystemExit("Refusing download: pass --approve-recommended in addition to --execute.")

    outroot = Path(args.outdir); audit_rows = []
    for _, r in chosen.iterrows():
        acc, name = r.accession, r.file_name
        dest = outroot / acc / name
        expected = int(float(r.size_bytes or 0))
        if dest.exists() and (not expected or dest.stat().st_size == expected):
            status, digest, detail = "ALREADY_PRESENT", sha256(dest), "existing file size matches inventory"
        else:
            url1 = str(r.download_url).strip()
            url2 = f"{BASE}/{acc}/{quote(name, safe='')}"
            urls = [u for u in (url1, url2) if u]
            # avoid duplicated fallback when inventory already points to the same endpoint
            urls = list(dict.fromkeys(urls))
            status, detail = download(urls, dest, expected, args.timeout, args.retries)
            digest = sha256(dest) if status == "DOWNLOADED" else ""
        audit_rows.append({"accession": acc, "file_name": name, "expected_bytes": expected,
                           "local_path": str(dest), "status": status, "sha256": digest,
                           "detail": detail})
        print(f"{status}: {acc}/{name}")
    audit_path = Path(AUDIT); audit_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(audit_rows).to_csv(audit_path, sep="\t", index=False)
    failed = sum(x["status"] == "FAILED" for x in audit_rows)
    print(f"Download audit: {audit_path}; failures: {failed}/{len(audit_rows)}")
    return 1 if failed else 0

if __name__ == "__main__": raise SystemExit(main())
