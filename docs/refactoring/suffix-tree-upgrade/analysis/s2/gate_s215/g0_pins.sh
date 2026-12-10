#!/usr/bin/env bash
# S2.15 gate rows G0.1 and G0.2 (PROGRESS-S2.md, "S2.15 pre-registered gate rows").
#   g0_pins.sh hashes [<out prefix>]   G0.1 (and G3.2, the Structure pass of the dna_100m container, g3_structure.sh): builds dna_10m, rep_10m, prot_1m and dna_100m through the public builder (sesa build, 4 threads, Full, --keep true) and compares the SHA-256 and the length of the whole
#                                      file with the five reference values (the fifth, 5x10^8, is checked by g2_chain.sh); also builds dna_100m as Core (--psi false) and lists the sections of both 100 Mbp containers
#                                      from their section tables (analysis/em/sesa_sections.py, a decoder written from ADR-003 only), for the definition of Core and Full in G1.3. The containers are deleted after their hash.
#   g0_pins.sh grep [<out file>]       G0.2: `git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps` over the working tree: 0 lines expected; prints the head and the lines.
# default outputs: <RESULTS_DIR>/results_s215_g0_pins.txt and results_s215_g0_grep.txt. Exit code 0 = every row met.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
mode=${1:-hashes}
case $mode in
hashes)
  OUTP=${2:-$RESULTS_DIR/results_s215_g0_pins}; : > "$OUTP.txt"; echo -e "input\tprofile\tbytes\tsha256\texpected_bytes\texpected_sha256\tverdict\trssanon_peak_mb" > "$OUTP.tsv"
  declare -A EB=( [dna_10m]=132515457 [rep_10m]=142515458 [prot_1m]=13640257 [dna_100m]=1325019393 )
  declare -A ES=( [dna_10m]=21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026 [rep_10m]=924545d61c412898f0bae579ff20e76798c459afe7317c1aae3a7b20523c9021
                  [prot_1m]=e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5 [dna_100m]=d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916 )
  rc=0; echo "G0.1 head $(head_label)" | tee -a "$OUTP.txt"
  for x in dna_10m rep_10m prot_1m dna_100m; do
    W=$S/g0_work_$x; rm -rf "$W"; mkdir -p "$W"
    dotnet "$BENCH_NEW/SuffixTree.Esa.Bench.dll" sesa build --input "$D/data/$x.txt" --work "$W" --label "$x" --threads 4 --keep true --rss true > "$OUTP.$x.full.out" 2>&1
    sz=$(stat -c %s "$W/out.sesa"); sha=$(sha256sum "$W/out.sesa" | cut -c1-64); rss=$(awk -F'\t' '$3=="rssanon_peak_mb"{print $4}' "$OUTP.$x.full.out")
    v=MET; [ "$sz" = "${EB[$x]}" ] && [ "$sha" = "${ES[$x]}" ] || { v="NOT MET"; rc=1; }
    echo -e "$x\tfull\t$sz\t$sha\t${EB[$x]}\t${ES[$x]}\t$v\t$rss" | tee -a "$OUTP.tsv" >> "$OUTP.txt"
    if [ "$x" = dna_100m ]; then
      { echo "sections of the Full container of dna_100m:"; python3 -I "$ANALYSIS/em/sesa_sections.py" "$W/out.sesa" hash --no-crc | cut -c1-120; } >> "$OUTP.txt"
      "$GATE_SRC/g3_structure.sh" "$W/out.sesa" dna_100m "$OUTP.structure_dna_100m.txt" "$S/g3_work_100m" > "$OUTP.structure_dna_100m.log" 2>&1; src=$?   # G3.2 on this container
      echo "G3.2 Structure pass of the dna_100m container rc=$src: $(grep -E 'open_result|open_seconds|open_rssanon_peak_mb' "$OUTP.structure_dna_100m.log" | cut -f1-2 | tr '\n' ' ')" | tee -a "$OUTP.txt"; [ $src = 0 ] || rc=1
    fi
    rm -rf "$W"
  done
  W=$S/g0_work_core; rm -rf "$W"; mkdir -p "$W"
  dotnet "$BENCH_NEW/SuffixTree.Esa.Bench.dll" sesa build --input "$D/data/dna_100m.txt" --work "$W" --label dna_100m_core --threads 4 --keep true --psi false --rss true > "$OUTP.dna_100m.core.out" 2>&1
  sz=$(stat -c %s "$W/out.sesa"); sha=$(sha256sum "$W/out.sesa" | cut -c1-64); rss=$(awk -F'\t' '$3=="rssanon_peak_mb"{print $4}' "$OUTP.dna_100m.core.out")
  echo -e "dna_100m\tcore\t$sz\t$sha\t-\t-\treported\t$rss" | tee -a "$OUTP.tsv" >> "$OUTP.txt"
  { echo "sections of the Core container of dna_100m:"; python3 -I "$ANALYSIS/em/sesa_sections.py" "$W/out.sesa" hash --no-crc | cut -c1-120; } >> "$OUTP.txt"
  rm -rf "$W"
  echo "G0.1 (four of five; the 5x10^8 container is checked by g2_chain.sh): $([ $rc = 0 ] && echo MET || echo 'NOT MET')" | tee -a "$OUTP.txt"
  exit $rc ;;
grep)
  OUTF=${2:-$RESULTS_DIR/results_s215_g0_grep.txt}
  cd "$ROOT"; hits=$(git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps); n=$(printf '%s' "$hits" | grep -c . )
  { echo "G0.2 head $(git rev-parse --short=8 HEAD) $(date -u +%Y-%m-%dT%H:%M:%SZ): git grep -nw 'Tick\\|beforeRemove\\|afterOpen\\|EsaBuildSeam\\|BuildWith' -- src apps  ->  $n lines"; printf '%s\n' "$hits" | grep . ; echo "G0.2 $([ "$n" = 0 ] && echo MET || echo 'NOT MET')"; } | tee "$OUTF"
  [ "$n" = 0 ] ;;
*) echo "usage: g0_pins.sh hashes|grep [out]" >&2; exit 2 ;;
esac
