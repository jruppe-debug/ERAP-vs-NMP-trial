#!/usr/bin/env python3
"""Fetch PRIDE project/file inventories and small SDRF metadata, not raw data."""
import argparse, json, sys, time, urllib.request
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ingest'))
from screen_paired import Fetcher, PRIDE, project_files, https_location

p=argparse.ArgumentParser(); p.add_argument('--accession',required=True); p.add_argument('--download-sdrf',action='store_true'); p.add_argument('--max-sdrf-mb',type=float,default=20)
a=p.parse_args(); root=Path(__file__).resolve().parents[1]; dest=root/'cache'/'integration_inventory'/a.accession; dest.mkdir(parents=True,exist_ok=True)
f=Fetcher(dest/'http_cache')
project=f.get_json(f'{PRIDE}/projects/{a.accession}')
if not project: raise SystemExit(f'No PRIDE project metadata for {a.accession}')
files=project_files(f,a.accession)
(dest/'project.json').write_text(json.dumps(project,indent=2))
(dest/'files.json').write_text(json.dumps(files,indent=2))
summary=[]
for x in files:
    name=str(x.get('fileName') or '')
    summary.append({'fileName':name,'fileSizeBytes':x.get('fileSizeBytes'),'fileCategory':(x.get('fileCategory') or {}).get('value'),'download_url':https_location(x)})
(dest/'file_inventory.json').write_text(json.dumps(summary,indent=2))
print(f'{a.accession}: {len(files)} files inventoried; no raw files downloaded.')
if a.download_sdrf:
    for x in files:
        name=str(x.get('fileName') or '')
        if not name.lower().endswith(('.sdrf.tsv','.sdrf.csv')): continue
        size=int(x.get('fileSizeBytes') or 0)
        if size>a.max_sdrf_mb*1024*1024: print(f'Skip oversized SDRF {name}: {size} bytes'); continue
        url=https_location(x)
        if not url: print(f'No public download URL for {name}'); continue
        req=urllib.request.Request(url,headers={'User-Agent':'AACR-immunopeptidomics-integration/1.0'})
        with urllib.request.urlopen(req,timeout=120) as r: body=r.read()
        (dest/name).write_bytes(body); print(f'Downloaded SDRF {name} ({len(body)} bytes)')
