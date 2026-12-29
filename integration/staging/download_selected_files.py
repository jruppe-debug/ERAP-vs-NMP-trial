#!/usr/bin/env python3
"""Download only explicitly selected non-RAW PRIDE files from review manifest."""
from __future__ import annotations
import argparse, csv, os, sys, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--review", default=str(ROOT / "reports/integration/search_file_review.tsv"))
    ap.add_argument("--allow-raw", action="store_true", help="Explicitly permit RAW instrument files; normally never use in this stage.")
    ap.add_argument("--timeout", type=int, default=180)
    ap.add_argument("--retries", type=int, default=3)
    args = ap.parse_args()
    review = Path(args.review)
    if not review.exists(): raise SystemExit(f"Review manifest not found: {review}")
    with review.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
    selected = [r for r in rows if r.get("selection", "").strip().upper() in {"YES", "Y", "TRUE", "1"}]
    if not selected:
        raise SystemExit("No rows explicitly selected. Edit selection=YES and provide a selection_reason for each file.")
    failures, downloaded = [], 0
    for r in selected:
        accession, name = r["accession"], r["file_name"]
        category, url = r.get("file_category", ""), r.get("download_url", "")
        if (category.upper() == "RAW" or r.get("suggested_role") == "raw_instrument_file") and not args.allow_raw:
            failures.append((accession, name, "RAW file blocked; use --allow-raw only in an explicitly planned reprocessing stage")); continue
        if not url.startswith("https://"):
            failures.append((accession, name, "missing or non-HTTPS download URL")); continue
        safe_name = Path(name).name
        if safe_name != name or safe_name in {"", ".", ".."}:
            failures.append((accession, name, "unsafe file name in review manifest")); continue
        dest = ROOT / "data" / "downloads" / accession / safe_name
        dest.parent.mkdir(parents=True, exist_ok=True)
        expected = int(r.get("size_bytes") or 0)
        if dest.exists() and dest.stat().st_size > 0:
            if not expected or dest.stat().st_size == expected:
                print(f"SKIP existing verified-size {accession}/{name}")
                continue
            dest.unlink()
        ok = False
        for attempt in range(1, args.retries + 1):
            tmp = dest.with_suffix(dest.suffix + ".part")
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "AACR-immunopeptidomics-integration/2.0"})
                with urllib.request.urlopen(req, timeout=args.timeout) as response, tmp.open("wb") as out:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk: break
                        out.write(chunk)
                if expected and tmp.stat().st_size != expected:
                    raise IOError(f"size mismatch: expected {expected}, received {tmp.stat().st_size}")
                tmp.replace(dest)
                print(f"DOWNLOADED {accession}/{name} ({dest.stat().st_size} bytes)")
                downloaded += 1; ok = True; break
            except Exception as exc:
                try: tmp.unlink(missing_ok=True)
                except Exception: pass
                print(f"Retry {attempt}/{args.retries} failed for {accession}/{name}: {exc}", file=sys.stderr)
                time.sleep(min(attempt * 2, 10))
        if not ok: failures.append((accession, name, "download failed after retries"))
    print(f"Completed: {downloaded} newly downloaded; {len(failures)} failures/blocked rows.")
    if failures:
        for x in failures: print("FAILED", *x, sep="\t")
        raise SystemExit(2)

if __name__ == "__main__": main()
