#!/usr/bin/env bash
set -euo pipefail
python integration/run_workflow.py validate-manifest
pytest -q integration/tests
printf '\nManifest and synthetic tests passed. Add accession-specific canonical TSVs before ingest/analyze.\n'
