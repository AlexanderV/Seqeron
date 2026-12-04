#!/usr/bin/env bash
# One command: build the image, run the sets twice, zip ./out into ./returned/. Apple Silicon: the image is linux/amd64 (Docker Desktop emulates it).
# The image is the image of ../A2-12b-s5-stderr (DaliLite 3.3 from the authors' server, built and repaired, logging wrapper) plus the two lines that install dali_shim.py as `DaliLite`
# (the Dockerfile and fetch_dali3.py are COPIED from that package into ./build, never duplicated in the repository); the generator is copied from scripts/alignment.
set -euo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-a2-12b:s7-dali-shim
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
BASE=../A2-12b-s5-stderr
rm -rf build; mkdir -p build
cp "$BASE/Dockerfile" "$BASE/fetch_dali3.py" dali_shim.py build/
cat >> build/Dockerfile <<'DOCKER'

# ----- B09 WP96 / A2-12b-s7: the shim. `DaliLite` = the real DaliLite 3.3 (the logging wrapper /opt/dalilite3/DaliLite.wrap) + the Query / Sbjct lines of its index.html on standard output (dali_shim.py)
COPY dali_shim.py /opt/dalilite3/shim/DaliLite
RUN chmod 755 /opt/dalilite3/shim/DaliLite && sha256sum /opt/dalilite3/shim/DaliLite > /opt/dalilite3/shim.sha256
DOCKER
cp ../../../../../scripts/alignment/generate_tcoffee_external_oracle.py ./generate_tcoffee_external_oracle.py
docker build --platform linux/amd64 -t "$IMAGE" build
rm -rf out; mkdir -p out returned
docker run --rm --platform linux/amd64 -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -e ONLY="${ONLY:-}" -v "$PWD":/work "$IMAGE" /work/in_container.sh 2>&1 | tee out/run_console.log
rm -f returned/A2-12b-s7-out.zip returned/A2-12b-s7-out.tar.gz
if command -v zip > /dev/null; then zip -qr returned/A2-12b-s7-out.zip out; else tar czf returned/A2-12b-s7-out.tar.gz out; fi
ls -l returned
echo "Send back: docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim/returned/ (the archive above). Do NOT commit ./out (it holds DaliLite's output pages)."
