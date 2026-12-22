#!/usr/bin/env bash
# S2.15 gate rows G2.1 - G2.8 and G3.1 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the 5x10^8 chain, step by step, with the scratch deleted between the steps (R7: the disk).
# Steps, in order (each logs its start and the used bytes of the file system after it):
#   1  text      the SHA-256 and the length of the input text
#   2  full      the Full build through the public builder (Bench `sesa build`, 4 threads, --keep true): exit code, length, seconds, RssAnon (G2.1, G2.2); everything but out.sesa is deleted
#   3  hash      SHA-256 of the whole container against ab8da4b1...cfed (G2.3)
#   4  sections  analysis/em/sesa_sections.py hash --crc-c <crc32c_ref>: the SHA-256 of every section and the CRC-32C of every section by the independent C program (G2.6)
#   5  sacheck   g2_sa_check: the SA and the LCP of the container against libsais, in full (G2.4, G2.5)
#   6  queries   g2_queries.py gen (seed 20261210), QueryGate (the engine), g2_oracle a (libsais + binary search), g2_oracle b (streaming scan), g2_queries.py compare (G2.7)
#   7  structure g3_structure.sh on the container (G3.1)
#   8  delete    the Full container is deleted
#   9  core      the Core build (--psi false, --keep true): exit code, length, RssAnon (G2.1, G2.2); the SHA-256 of its SA section equals the Full container's (the same bytes); the container is deleted
# A poller records the used bytes of the file system every 2 s (G2.8: the peak is reported). Files of the run: <RESULTS_DIR>/results_s215_g2_*.
# usage: g2_chain.sh [<text file, default /tmp/stbench/o39/dna_500m.txt>] [<first step, default 1>]      (a step that needs the container finds it in $S215_DIR/g2/full/out.sesa: a chain that a restart killed is rerun from its start)
# needs: setup_builds.sh done (binaries), 13 GB of free disk at the peak (container 6.6 + scratch 6.0 + text 0.5), 7 GB of RAM for the checker.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
T=${1:-/tmp/stbench/o39/dna_500m.txt}; FROM=${2:-1}
W=$S/g2; mkdir -p "$W"; O=$RESULTS_DIR/results_s215_g2; LOG=${O}_chain.txt
REF=ab8da4b17cbf71226784d6214cd1707a03073fdbc33531c4f33e5c8358c6cfed; REFLEN=6625019137
used() { df --output=used -B1 "$W" | tail -1 | tr -d ' '; }
log() { echo "$(date -u +%H:%M:%S) $*" | tee -a "$LOG"; }
step_end() { log "step $1 done; used $(used) bytes (base $BASE)"; echo -e "$1\t$(used)\t$(date -u +%H:%M:%S)" >> "${O}_disk_steps.tsv"; }
[ "$FROM" = 1 ] && { : > "$LOG"; : > "${O}_disk.tsv"; echo -e "step\tused_bytes\ttime" > "${O}_disk_steps.tsv"; }
BASE=$(used)
( while :; do echo -e "$(date +%s)\t$(used)" >> "${O}_disk.tsv"; sleep 2; done ) & POLL=$!
trap 'kill $POLL 2>/dev/null' EXIT
log "G2 chain head $(head_label) text $T base used $BASE"
rc_all=0
if [ "$FROM" -le 1 ]; then
  log "step 1 text"; log "text bytes $(stat -c %s "$T") sha256 $(sha256sum "$T" | cut -c1-64)"; step_end 1
fi
if [ "$FROM" -le 2 ]; then
  log "step 2 full build"; rm -rf "$W/full"; mkdir -p "$W/full"; quiet | tee -a "$LOG"; drift g2_start | tee -a "$LOG"
  dotnet "$BENCH_NEW/SuffixTree.Esa.Bench.dll" sesa build --input "$T" --work "$W/full" --label dna_500m --threads 4 --keep true --rss true > "${O}_build_full.out" 2>&1; rc=$?
  log "full build rc=$rc: $(awk -F'\t' '$3=="path"||$3=="wall_s"||$3=="total_s"||$3=="file_size"||$3=="rssanon_peak_mb"||$3=="scratch_peak"||$3=="threads_used"{printf "%s=%s ", $3, $4}' "${O}_build_full.out")"
  [ $rc = 0 ] || rc_all=1
  log "leftovers in the work directory (deleted): $(ls -A "$W/full" | grep -v '^out.sesa$' | tr '\n' ' ')"
  find "$W/full" -mindepth 1 -maxdepth 1 ! -name out.sesa -exec rm -rf {} +
  step_end 2
fi
C=$W/full/out.sesa
[ -f "$C" ] || { log "no container at $C: stop"; exit 2; }
if [ "$FROM" -le 3 ]; then
  log "step 3 hash"; sha=$(sha256sum "$C" | cut -c1-64); len=$(stat -c %s "$C")
  log "G2.3 container sha256 $sha length $len (reference $REF length $REFLEN): $([ "$sha" = $REF ] && [ "$len" = $REFLEN ] && echo MET || echo 'NOT MET')"; [ "$sha" = $REF ] || rc_all=1; step_end 3
fi
if [ "$FROM" -le 4 ]; then
  log "step 4 sections"; python3 -I "$ANALYSIS/em/sesa_sections.py" "$C" hash --crc-c "$S/crc32c_ref" > "${O}_sections.txt" 2>&1; rcs=$?
  nbad=$(grep -c "CRC MISMATCH" "${O}_sections.txt"); nok=$(grep -c " crc ok" "${O}_sections.txt")
  log "G2.6 sections rc=$rcs, crc ok $nok, mismatches $nbad: $([ $rcs = 0 ] && [ "$nbad" = 0 ] && [ "$nok" -ge 7 ] && echo MET || echo 'NOT MET')"; { [ $rcs = 0 ] && [ "$nbad" = 0 ]; } || rc_all=1; step_end 4
fi
if [ "$FROM" -le 5 ]; then
  log "step 5 sacheck"; "$S/g2_sa_check" "$T" "$C" > "${O}_sa_check.txt" 2>&1; rcc=$?
  log "G2.4 / G2.5 g2_sa_check rc=$rcc: $(grep -E '^G2.4 sa_entries|^G2.5 lcp_entries|^RESULT' "${O}_sa_check.txt" | cut -c1-160 | tr '\n' '|')"; [ $rcc = 0 ] || rc_all=1; step_end 5
fi
if [ "$FROM" -le 6 ]; then
  log "step 6 queries"; Q=${O}_queries.tsv
  python3 "$GATE_SRC/g2_queries.py" gen "$T" 20261210 "$Q" | tee -a "$LOG"
  dotnet "$QUERYGATE/QueryGate.dll" "$C" "$Q" "${O}_answers_engine.tsv" > "${O}_queries_engine.out" 2>&1; log "engine rc=$? $(tail -1 "${O}_queries_engine.out")"
  "$S/g2_oracle" a "$T" "$Q" "${O}_answers_oracle_a.tsv" | tee -a "$LOG"
  "$S/g2_oracle" b "$T" "$Q" "${O}_answers_oracle_b.tsv" | tee -a "$LOG"
  python3 "$GATE_SRC/g2_queries.py" compare "$Q" "${O}_answers_engine.tsv" "${O}_answers_oracle_a.tsv" "${O}_answers_oracle_b.tsv" "${O}_queries_compare.txt" | tee -a "$LOG"; [ ${PIPESTATUS[0]} = 0 ] || rc_all=1; step_end 6
fi
if [ "$FROM" -le 7 ]; then
  log "step 7 structure"; "$GATE_SRC/g3_structure.sh" "$C" dna_500m "${O}_structure.txt" "$W/structure_work" | tee -a "$LOG"; [ ${PIPESTATUS[0]} = 0 ] || rc_all=1; step_end 7
fi
if [ "$FROM" -le 8 ]; then
  log "step 8 delete the Full container"; rm -f "$C"; rm -rf "$W/full"; step_end 8
fi
if [ "$FROM" -le 9 ]; then
  log "step 9 core build"; rm -rf "$W/core"; mkdir -p "$W/core"; quiet | tee -a "$LOG"
  dotnet "$BENCH_NEW/SuffixTree.Esa.Bench.dll" sesa build --input "$T" --work "$W/core" --label dna_500m_core --threads 4 --keep true --psi false --rss true > "${O}_build_core.out" 2>&1; rc=$?
  log "core build rc=$rc: $(awk -F'\t' '$3=="path"||$3=="wall_s"||$3=="total_s"||$3=="file_size"||$3=="rssanon_peak_mb"||$3=="scratch_peak"{printf "%s=%s ", $3, $4}' "${O}_build_core.out")"; [ $rc = 0 ] || rc_all=1
  find "$W/core" -mindepth 1 -maxdepth 1 ! -name out.sesa -exec rm -rf {} +
  python3 -I "$ANALYSIS/em/sesa_sections.py" "$W/core/out.sesa" hash --crc-c "$S/crc32c_ref" > "${O}_sections_core.txt" 2>&1
  sa_core=$(awk '$2=="SA"{print $5}' "${O}_sections_core.txt"); sa_full=$(awk '$2=="SA"{print $5}' "${O}_sections.txt")
  log "Core: $(grep -c ' crc ok' "${O}_sections_core.txt") sections crc ok, $(grep -c 'CRC MISMATCH' "${O}_sections_core.txt") mismatches; SA section sha256 core $sa_core full $sa_full: $([ "$sa_core" = "$sa_full" ] && echo EQUAL || echo DIFFERENT)"; [ "$sa_core" = "$sa_full" ] || rc_all=1
  rm -rf "$W/core"; step_end 9; drift g2_end | tee -a "$LOG"
fi
peak=$(awk -F'\t' 'NR>1 && $2>m{m=$2} END{print m}' "${O}_disk.tsv")
log "G2.8 disk: base $BASE bytes, peak $peak bytes (+$(( peak - BASE )) = $(awk -v a=$peak -v b=$BASE 'BEGIN{printf "%.2f", (a-b)/1e9}') GB), end $(used)"
log "CHAIN rc_all=$rc_all"
exit $rc_all
