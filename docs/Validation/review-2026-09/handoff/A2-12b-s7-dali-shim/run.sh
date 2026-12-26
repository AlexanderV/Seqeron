#!/usr/bin/env bash
# One command: build the image, run the sets twice, zip ./out into ./returned/.   `./run.sh` = the 60 sets (A2-12b-s7-out.zip);  `./run.sh lib` = B09 WP99 / F390: 20 sets WITH t_coffee's library file (A2-12b-s7-lib-out.zip, returned: it did not reach the structure aligners);  `./run.sh lib2` = B09 WP100 / F391: the same with a control run and a health check (A2-12b-s7-lib2-out.zip, returned: HEALTH FAILED, cause found in WP101);  `./run.sh lib3` = B09 WP101 / F392: lib2 with the cause fixed (the variable MODE of the package leaked into t_coffee's perl scripts) and a hard PRE-FLIGHT that aborts the whole run within minutes if DaliLite does not work (A2-12b-s7-lib3-out.zip). Apple Silicon: the image is linux/amd64 (Docker Desktop emulates it).
# The image is the image of ../A2-12b-s5-stderr (DaliLite 3.3 from the authors' server, built and repaired, logging wrapper) plus the two lines that install dali_shim.py as `DaliLite`
# (the Dockerfile and fetch_dali3.py are COPIED from that package into ./build, never duplicated in the repository); the generator is copied from scripts/alignment.
set -euo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-a2-12b:s7-dali-shim
# NOT called MODE and NOT handed to the container under that name: t_coffee's embedded perl script `extract_from_pdb` does `use Env;` (every environment variable becomes a perl global) and tests the global $MODE, so `MODE=lib` in
# the container's environment made it print no structure at all (1-byte pdb1.pdb / pdb2.pdb: the whole lib and lib2 runs were dead, B09 WP101 / F392). The package's own name is S7_RUN_MODE.
RUN_MODE="${1:-s7}"
case "$RUN_MODE" in s7|lib|lib3) ;; lib2) echo "note: lib2 is the dead run of WP100 (its cause is fixed in lib3); running lib3 instead" >&2; RUN_MODE=lib3;; *) echo "usage: ./run.sh [lib|lib3]   (no argument: the 60 sets of the first run; lib: the library run of WP99 (dead: see README), lib3 = the library run with controls, health check and a PRE-FLIGHT that aborts a dead run within minutes; lib2 = lib3)" >&2; exit 2;; esac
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
if [ "$RUN_MODE" = lib ] || [ "$RUN_MODE" = lib3 ]; then
  # the oracle of the run without -out_lib (integrated in WP98): the merge step compares every final alignment and every shim output with it (copied here, not committed)
  cp ../../../../../tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/tcoffee_dali_shim_oracle.tsv.gz ./reference_s7_oracle.tsv.gz
  [ -d out ] && { rm -rf out.before-lib; mv out out.before-lib; }      # an earlier ./out (kept beside, never committed)
  if [ "$RUN_MODE" = lib3 ]; then ZIP=A2-12b-s7-lib3-out; else ZIP=A2-12b-s7-lib-out; fi
else
  rm -f reference_s7_oracle.tsv.gz
  ZIP=A2-12b-s7-out
fi
rm -rf out; mkdir -p out returned
docker run --rm --platform linux/amd64 -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -e S7_RUN_MODE="$RUN_MODE" -e ONLY="${ONLY:-}" -v "$PWD":/work "$IMAGE" /work/in_container.sh 2>&1 | tee out/run_console.log
rm -f "returned/$ZIP.zip" "returned/$ZIP.tar.gz"
if command -v zip > /dev/null; then zip -qr "returned/$ZIP.zip" out; else tar czf "returned/$ZIP.tar.gz" out; fi
ls -l returned
if [ -f out/ABORTED.txt ]; then
  echo; echo "=================================================================="; cat out/ABORTED.txt
  echo "The run was ABORTED on purpose after the pre-flight (it would have been dead). Send back returned/$ZIP.* all the same (it is small): it shows why."; echo "=================================================================="
  exit 3
fi
echo "Send back: docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim/returned/ ($ZIP.*, the archive above). Do NOT commit ./out (it holds DaliLite's output pages)."
