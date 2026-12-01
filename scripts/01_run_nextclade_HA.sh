#!/usr/bin/env bash
# Reproduce the revised HA Nextclade export with a pinned software/dataset pair.
# Prepared during revision; the original study used Nextclade Web v3.26.0.
# This CLI reproduction uses the same version and dataset and was checked
# against the original study export. It does not download GISAID study sequences
# or perform strain selection, HA trimming, or IQ-TREE phylogenetic inference.
#
# Usage from the repository root:
#   bash scripts/01_run_nextclade_HA.sh INPUT_FASTA [OUTDIR] [DATASET_DIR]
# Defaults:
#   INPUT_FASTA: HA_67_sequences_CDS_1701nt.fasta
#   OUTDIR: results
#   DATASET_DIR: data/nextclade_h3n2_ha_EPI1857216_2026-08-07
# Optional environment variables: NEXTCLADE_BIN, PYTHON_BIN, NEXTCLADE_JOBS.
# Outputs: nextclade_HA.tsv, nextclade_HA.json, nextclade_run_provenance.json.
# Raw GISAID sequences and private patient-level data are not redistributed.

set -euo pipefail

if [[ "${1:-}" == "--help" || "${1:-}" == "-h" ]]; then
  sed -n '2,17p' "$0"
  exit 0
fi
if (( $# > 3 )); then
  echo "Usage: bash $0 INPUT_FASTA [OUTDIR] [DATASET_DIR]" >&2
  exit 2
fi

INPUT_FASTA="${1:-HA_67_sequences_CDS_1701nt.fasta}"
OUTDIR="${2:-results}"
DATASET_DIR="${3:-data/nextclade_h3n2_ha_EPI1857216_2026-08-07}"
NEXTCLADE_BIN="${NEXTCLADE_BIN:-nextclade}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
JOBS="${NEXTCLADE_JOBS:-2}"
DATASET_NAME="nextstrain/flu/h3n2/ha/EPI1857216"
DATASET_TAG="2026-08-07--07-54-41Z"

if [[ ! -s "${INPUT_FASTA}" ]]; then
  echo "Input FASTA is missing or empty: ${INPUT_FASTA}" >&2
  exit 2
fi
if [[ ! "${JOBS}" =~ ^[1-9][0-9]*$ ]]; then
  echo "NEXTCLADE_JOBS must be a positive integer." >&2
  exit 2
fi
ACTUAL_VERSION="$("${NEXTCLADE_BIN}" --version)"
if [[ "${ACTUAL_VERSION}" != "nextclade 3.26.0" ]]; then
  echo "Expected nextclade 3.26.0; found: ${ACTUAL_VERSION}" >&2
  exit 2
fi

if [[ ! -f "${DATASET_DIR}/pathogen.json" ]]; then
  "${NEXTCLADE_BIN}" dataset get \
    --name "${DATASET_NAME}" \
    --tag "${DATASET_TAG}" \
    --output-dir "${DATASET_DIR}" \
    --http-timeout 45
fi

"${PYTHON_BIN}" - "${DATASET_DIR}" "${DATASET_TAG}" <<'PY'
import json
import sys
from pathlib import Path

root, expected_tag = Path(sys.argv[1]), sys.argv[2]
pathogen = json.loads((root / 'pathogen.json').read_text())
if pathogen.get('version', {}).get('tag') != expected_tag:
    raise SystemExit('Dataset tag mismatch; do not silently substitute a newer dataset.')
attributes = pathogen.get('attributes', {})
if attributes.get('reference accession') != 'EPI1857216':
    raise SystemExit('Reference accession mismatch.')
if attributes.get('reference name') != 'A/Darwin/6/2021':
    raise SystemExit('Reference strain mismatch.')
for name in ['pathogen.json', 'reference.fasta', 'genome_annotation.gff3', 'tree.json']:
    if not (root / name).is_file():
        raise SystemExit('Dataset file missing: ' + name)
print('Verified dataset tag and A/Darwin/6/2021 reference.')
PY

mkdir -p "${OUTDIR}"
"${NEXTCLADE_BIN}" run \
  --input-dataset "${DATASET_DIR}" \
  --output-tsv "${OUTDIR}/nextclade_HA.tsv" \
  --output-json "${OUTDIR}/nextclade_HA.json" \
  --jobs "${JOBS}" \
  "${INPUT_FASTA}"

"${PYTHON_BIN}" - "${INPUT_FASTA}" "${OUTDIR}" "${DATASET_DIR}" "${ACTUAL_VERSION}" "${DATASET_NAME}" "${DATASET_TAG}" "${JOBS}" <<'PY'
import csv
import hashlib
import json
import platform
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

source, outdir, dataset = map(Path, sys.argv[1:4])
version, dataset_name, dataset_tag, jobs = sys.argv[4:]
rows = list(csv.DictReader((outdir / 'nextclade_HA.tsv').open(), delimiter='\t'))
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
report = {
    'purpose': 'Revision-stage CLI reproduction of the documented Nextclade Web analysis.',
    'run_time_utc': datetime.now(timezone.utc).isoformat(),
    'nextclade_version': version,
    'dataset_name': dataset_name,
    'dataset_tag': dataset_tag,
    'reference_name': 'A/Darwin/6/2021',
    'reference_accession': 'EPI1857216',
    'jobs': int(jobs),
    'python_version_for_validation': platform.python_version(),
    'input_file': str(source),
    'input_sha256': sha(source),
    'input_fasta_records': sum(line.startswith('>') for line in source.read_text().splitlines()),
    'output_records': len(rows),
    'subclade_counts': dict(Counter(row.get('clade', '') for row in rows)),
    'overall_QC_counts': dict(Counter(row.get('qc.overallStatus', '') for row in rows)),
    'dataset_sha256': {name: sha(dataset / name) for name in
                       ['pathogen.json', 'reference.fasta', 'genome_annotation.gff3', 'tree.json']},
    'output_sha256': {name: sha(outdir / name) for name in
                      ['nextclade_HA.tsv', 'nextclade_HA.json']},
}
(outdir / 'nextclade_run_provenance.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps({'records': len(rows), 'clades': report['subclade_counts'],
                  'QC': report['overall_QC_counts']}, indent=2))
PY
