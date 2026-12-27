#!/usr/bin/env bash
# One command: builds the image and records 260 `mafft --blastpair` cases with the real NCBI C-toolkit BLAST and fasta34 into ./returned/blast_real.jsonl.gz.
# Apple Silicon: linux/amd64 (emulated); about 10 - 30 minutes. Fails at the first missing program (pre-flight in the image build and in record.py).
set -euo pipefail
cd "$(dirname "$0")"
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
rm -rf context; mkdir -p context/inputs returned
cp ../A2-19c-fastapair2/fetch_fasta34.py context/
cp ../A2-19c-fastaparttree/inputs/fasta-34.26.5.shar.Z context/inputs/
cp ../../../../../scripts/alignment/generate_mafft_wp117_oracle.py ../../../../../scripts/alignment/mafft_command_oracle_lib.py record.py context/
docker build --platform linux/amd64 -t seqeron-wp117-blastpair:1 .
docker run --rm --init --platform linux/amd64 -v "$PWD/returned":/out -e SEQERON_BLAST_REAL=/opt/blast -e SEQERON_FASTA34=/usr/local/bin/fasta34 -e PYTHONDONTWRITEBYTECODE=1 \
    seqeron-wp117-blastpair:1 sh -c 'python3 /opt/oracle/record.py /out; dpkg -l mafft | tail -1; sha256sum /opt/blast/bin/blastall /usr/local/bin/fasta34; chown -R '"$(id -u):$(id -g)"' /out' 2>&1 | tee returned/console.log
rm -rf context
ls -l returned
echo "Send back: docs/Validation/review-2026-09/handoff/WP117-blastpair/returned/ (blast_real.jsonl.gz and console.log)."
