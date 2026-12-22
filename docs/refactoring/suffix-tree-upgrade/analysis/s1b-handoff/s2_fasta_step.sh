#!/bin/bash
# The step `fasta` of s2.sh (work package S2.16), sourced by s2.sh: a real FASTA file (T2T-CHM13, hg38 or any other; the package contains no download, the person who runs it supplies the file) is built through the S2.11
# ingest (`sesa resume build --format fasta`: the reader of the product, two passes over the file, no managed string, the record table written as the section DOCMAP, container format 1.1), and checked with the same steps as a text:
#   1  clean     s2_fasta.py clean: an independent STREAMING parser of the grammar writes the cleaned letters (the text of the oracle and of e8-verify) and the record table; memory: one block
#   2  build     sesa resume build --input FILE --format fasta under the independent sampler (S2.17: with Resume the way s2.sh build has it: --resume auto = on from 10^9 letters, on, off; a build that is killed and called again with the same
#                command and the same FASTA continues at the stage in flight, the state in <work>/out.sesa.tmp.d is bound to the file (its size, the SHA-256 of what the first pass read) and to --no-record-table; another file or option is REFUSED, exit code 5,
#                the state is not touched; --rebuild or --resume off starts over)
#   3  hash, sections, e8-verify --container (eleven checks), the Structure level, the S1 oracle's queries, the engine step: as `chain`, over the cleaned text
#   4  docmap    the record table of the container decoded by s2_sections.py (written from ADR-005 section 7.2.2) against the table of the cleaner: names, starts, lengths, record by record
#   5  twin      for a text of at most 2x10^8 letters (--twin auto): the container of the cleaned text through the text path; every section of the FASTA container except DOCMAP must have the SHA-256 of the twin's, and with --no-record-table
#                the whole container must (the identity gate of S2.11, ruling 8)
# The disk is the cleaned text (n bytes) + the FASTA file + the container + the scratch; the pre-flight counts the FASTA file (--fasta-bytes).

cmd_fasta() {
  [ -n "$FASTA" ] || die "fasta needs --input-fasta FILE"
  [ -f "$FASTA" ] || die "$FASTA is not a file"
  local base; base=$(basename "$FASTA" | sed 's/\.[A-Za-z0-9]*$//; s/[^A-Za-z0-9]/_/g' | cut -c1-40)
  KIND="fasta_$base"
  local fbytes; fbytes=$(fsize "$FASTA")
  local tmp="$DATA/text/.fasta_$base.clean" rc=0
  mkdir -p "$DATA/text" "$DATA/runs"
  step "clean: $(basename "$FASTA") ($(human "$fbytes")) -> the cleaned letters and the record table (streaming; the grammar of the S2.11 ingest)"
  if [ "$DRY" = 1 ]; then
    echo "+ python3 s2_fasta.py clean $FASTA --text <data>/text/fasta_${base}_n<N>.txt --table <run>/records.tsv"
    echo "+ dotnet $BENCH sesa resume build --input $FASTA --format fasta --work <work> --label <label> --threads $THREADS --psi $PSI --fsync $FSYNC --resume <true|false by --resume $RESUME> --keep true --hash false --markers true$([ "$RECORD_TABLE" = false ] && echo ' --no-record-table')   (under s1b_sampler.py)"
    echo "+ then: hash, sections, e8-verify --container, structure, queries, engine, the record table against the cleaner's, the twin (small texts)"
    return 0
  fi
  local out; out=$(python3 -I "$HERE/s2_fasta.py" clean "$FASTA" --text "$tmp.txt" --table "$tmp.tsv") || { echo "the FASTA is refused by the grammar: $out" >&2; rm -f "$tmp.txt" "$tmp.tsv"; return 4; }
  N=$(echo "$out" | awk '{ print $2 }')
  local recs sha; recs=$(echo "$out" | awk '{ print $3 }'); sha=$(echo "$out" | awk '{ print $4 }')
  echo "  $N letters in $recs record(s), SHA-256 of the letters $sha"
  setup_run
  mkdir -p "$RUN" "$WORK"
  mv "$tmp.txt" "$TEXT"; mv "$tmp.tsv" "$RUN/records.tsv"
  printf 'n=%s\nsha256=%s\ngenerator=s2_fasta.py clean of %s (%s bytes)\n' "$N" "$sha" "$(basename "$FASTA")" "$fbytes" > "$TEXT.sums"
  cp "$TEXT.sums" "$RUN/input.sums"
  # S2.17: Resume as s1b.sh has it: auto = on from 10^9 letters of the cleaned text (a kill after 40 minutes costs the stages that are done, not the run), on, off
  local RESUME_BOOL
  case $RESUME in
    auto) if [ "$N" -ge 1000000000 ]; then RESUME_BOOL=true; else RESUME_BOOL=false; fi ;;
    on|true) RESUME_BOOL=true ;;
    off|false) RESUME_BOOL=false ;;
    *) die "--resume must be auto, on or off" ;;
  esac
  printf '{"kind": "%s", "n": %s, "threads": %s, "psi": %s, "resume": %s, "fsync": %s, "tag": "%s"}\n' "$KIND" "$N" "$THREADS" "$PSI" "$RESUME_BOOL" "$FSYNC" "$(s1b_tag)" > "$RUN/run.json"
  write_s2_json
  # what an interrupted attempt left in the work directory is on the volume already: the pre-flight counts it as present (the files of a resumed attempt are not needed twice)
  local existing; existing=$(du -sk "$WORK" 2> /dev/null | cut -f1); existing=$(( ${existing:-0} * 1024 ))
  local have=$(( fbytes + N + existing )) prc
  "$HERE/preflight.sh" --stage s2 --n "$N" --kind dna --profile "$PROFILE" --reader "$READER" --quick --have "$have" --fasta-bytes "$fbytes" > "$DATA/preflight.last.txt" 2>&1; prc=$?
  grep -E '^plan_' "$DATA/env/env.tsv" > "$RUN/plan.tsv" 2> /dev/null
  sed -n '/^RESULT/p;/\[REFUSE\]/p;/\[warn\]/p' "$DATA/preflight.last.txt"
  if [ "$prc" != 0 ] && [ "$FORCE_DISK" = 0 ]; then cat "$DATA/preflight.last.txt"; echo "fasta refused: fix the [REFUSE] lines (s2.sh preflight --n $N --input-fasta shows everything)" >&2; return 3; fi

  # build
  if [ "$REBUILD" = 1 ]; then rm -rf "$WORK" "$RUN/build."* "$RUN/container.sha256" "$RUN/verify."* "$RUN/structure."* "$RUN/queries."* "$RUN/engine."* "$RUN/sections"* "$RUN/twin"* "$RUN/docmap.json"; mkdir -p "$WORK"; fi
  if [ -f "$RUN/container.sha256" ] && [ -f "$WORK/out.sesa" ]; then
    echo "the container of $LBL is built ($(human "$(fsize "$WORK/out.sesa")")): nothing to do (--rebuild starts again)"
  else
    local K; K=$(( $(ls "$RUN"/build.*.out 2> /dev/null | wc -l) + 1 ))
    local state="no earlier attempt"
    [ -d "$WORK/out.sesa.tmp.d" ] && state="an earlier attempt left $(du -sh "$WORK/out.sesa.tmp.d" | cut -f1) of scratch"
    step "build attempt $K of $LBL: sesa resume build --format fasta, $THREADS threads, PSI $PSI, record table $RECORD_TABLE, Resume $RESUME_BOOL ($state)"
    local cmd=(dotnet "$BENCH" sesa resume build --input "$FASTA" --format fasta --work "$WORK" --label "$LBL" --threads "$THREADS" --psi "$PSI" --fsync "$FSYNC" --resume "$RESUME_BOOL" --keep true --hash false --markers true)
    [ "$RECORD_TABLE" = false ] && cmd+=(--no-record-table)
    printf '%s\n' "${cmd[*]}" | sed "s#$DATA#<data>#g; s#$FASTA#<fasta>#g" > "$RUN/build.$K.cmd"
    local start; start=$(now_s)
    RS_KILL_AFTER=$KILL_AFTER run_sampled "build.$K" -- "${cmd[@]}"; rc=$?
    echo "$rc" > "$RUN/build.$K.rc"; echo $(( $(now_s) - start )) > "$RUN/build.$K.wall_s"
    if [ "$rc" != 0 ]; then
      echo "BUILD ATTEMPT $K ENDED WITH EXIT CODE $rc" >&2
      case $rc in
        137) echo "  exit code 137 = SIGKILL: the process was killed (an out-of-memory kill by the Docker VM, docker stop, or --kill-after)." >&2 ;;
        3) echo "  exit code 3: an IOException, usually a full disk ($(head -c 300 "$RUN/build.$K.err"; grep -a 'exception' "$RUN/build.$K.out" | cut -f4 | head -c 300))" >&2 ;;
        5) echo "  exit code 5: REFUSED. The state that the build in $WORK left is not of this FASTA with these options:" >&2
           grep -a '^R	resume	refused	' "$RUN/build.$K.out" | cut -f4 | sed 's/^/    /' >&2
           echo "  Nothing was touched. Give the FASTA and the options of the build that was interrupted, or start over with --rebuild (or --resume off)." >&2 ;;
      esac
      tail -3 "$RUN/build.$K.err" 2> /dev/null | sed 's/^/  /' >&2
      if [ "$rc" != 5 ]; then
        if [ "$RESUME_BOOL" = true ]; then echo "  Resume is ON: run the same command again; it keeps the stages that are done and verified (it checks the CRC-32C of what it keeps, and that the FASTA is the file that it read)." >&2
        else echo "  Resume is OFF: the next call starts the build again from the beginning. Use --resume on for a long run." >&2; fi
      fi
      step "form and checker"; cmd_form; CHECK_RUNS=(--run "$LBL"); cmd_check || true
      [ "$rc" = 5 ] && return 5
      return 4
    fi
    awk -F'\t' '$1 == "R" && $3 ~ /^(total_s|scan_s|pack_s|ph1_s|file_size|scratch_peak|rssanon_peak_mb|docmap_records|skipped|state_found)$/ { printf "  %-18s %s %s\n", $3, $4, $5 }' "$RUN/build.$K.out"
  fi
  rc=0
  cmd_hash || rc=$?
  [ $rc = 0 ] && { cmd_sections || rc=$?; }
  [ $rc = 0 ] && { cmd_verify || rc=$?; }
  if [ $rc = 0 ]; then
    step "record table: the container's DOCMAP against the table of the cleaner ($recs record(s))"
    python3 -I "$HERE/s2_sections.py" compare-docmap "$WORK/out.sesa" "$RUN/records.tsv" > "$RUN/docmap.json"; echo "$?" > "$RUN/docmap.rc"
    echo "  $(cat "$RUN/docmap.json")"
  fi
  if [ $rc = 0 ] && [ "$READER" = yes ]; then cmd_structure || rc=$?; fi
  if [ $rc = 0 ] && [ "$QUERIES" = yes ]; then cmd_queries || rc=$?; fi
  if [ $rc = 0 ] && [ "$READER" = yes ] && [ "$QUERIES" = yes ]; then cmd_engine || rc=$?; fi
  # the twin: the container of the cleaned letters through the text path
  if [ $rc = 0 ] && { [ "$TWIN" = yes ] || { [ "$TWIN" = auto ] && [ "$N" -le 200000000 ]; }; }; then
    step "twin: the container of the cleaned text through the text path (every section but DOCMAP must be the same bytes)"
    local tw="$DATA/work/$LBL-twin"; rm -rf "$tw"; mkdir -p "$tw"
    dotnet "$BENCH" sesa build --input "$TEXT" --work "$tw" --label "$LBL-twin" --threads "$THREADS" --keep true --psi "$PSI" --fsync "$FSYNC" > "$RUN/twin.out" 2> "$RUN/twin.err"; local trc=$?
    echo "$trc" > "$RUN/twin.rc"
    if [ "$trc" = 0 ]; then
      printf '%s  %s\n' "$(sha256_of "$tw/out.sesa")" "$(fsize "$tw/out.sesa")" > "$RUN/twin.sha256"
      python3 -I "$HERE/s2_sections.py" hash "$tw/out.sesa" > "$RUN/twin.sections.tsv"
      echo "  twin container $(cut -c1-16 "$RUN/twin.sha256")..., $(wc -l < "$RUN/twin.sections.tsv") lines of sections"
    else
      echo "  the twin build failed (exit code $trc)" >&2
    fi
    rm -rf "$tw"
  fi
  step "form and checker"
  cmd_form
  CHECK_RUNS=(--run "$LBL"); cmd_check || { local crc=$?; [ $rc = 0 ] && rc=$crc; }
  return $rc
}
