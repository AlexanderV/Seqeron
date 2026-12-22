#!/bin/bash
# Self-test of the S2 hand-off package (work package S2.16, row H1): runs s2.sh at 10^6 and 2x10^7 symbols natively (no Docker; the same file runs inside the image) and checks its outputs and its failure modes: the chain with the reader
# on text of two kinds and both profiles (the Structure level with its scratch in --work, the engine over the long surface, the sections, the S2 gates), the pre-flight with its three refusals, a FASTA through the ingest with its record
# table and its twin, a build that is killed and resumed, the references written twice (a second independent run gives the same file byte for byte), the engine step against a damaged container, doctored forms, the offline file list, and
# the step perf-cell with 3 processes. The S1b steps keep their own self-test (selftest_s1b.sh). Needs the published programs:
#   S1B_BENCH=<SuffixTree.Esa.Bench.dll> S1B_EMPROTO=<SuffixTree.EmProto.dll> S2_ENGINE=<EngineGate.dll> [S1B_TEST_DIR=<work directory>] [S2_SA_CHECK=<g2_sa_check>] selftest_s2.sh [--no-perf-cell]
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
S2=$HERE/s2.sh
W=${S1B_TEST_DIR:-$(mktemp -d)}
D=$W/data
: "${S1B_BENCH:?set S1B_BENCH}" "${S1B_EMPROTO:?set S1B_EMPROTO}" "${S2_ENGINE:?set S2_ENGINE}"
export S1B_BENCH S1B_EMPROTO S2_ENGINE S1B_HEARTBEAT=0
PASS=0; FAIL=0; SKIP=0
NOPERF=0; [ "${1:-}" = --no-perf-cell ] && NOPERF=1
ok()   { PASS=$((PASS + 1)); echo "  PASS  $*"; }
bad()  { FAIL=$((FAIL + 1)); echo "  FAIL  $*"; }
skip() { SKIP=$((SKIP + 1)); echo "  SKIP  $*"; }
expect() { if [ "$2" = 0 ]; then ok "$1"; else bad "$1"; fi; }
run() { "$S2" "$@" --data "$D" > "$W/last.out" 2> "$W/last.err"; echo $? > "$W/last.rc"; LAST_RC=$(cat "$W/last.rc"); }
has() { grep -q -- "$1" "$W/last.out" "$W/last.err" 2> /dev/null; }
sha_of_run() { cut -d' ' -f1 "$D/runs/$1/container.sha256"; }
rm -rf "$D"; mkdir -p "$D"

echo "1. syntax and the unit tests of the Python parts"
for f in "$HERE"/*.sh; do bash -n "$f"; expect "bash -n $(basename "$f")" $?; done
for f in "$HERE"/*.py "$HERE"/mutation_s2/*.py; do python3 -I -c "import ast,sys; ast.parse(open(sys.argv[1]).read())" "$f"; expect "python syntax $(basename "$f")" $?; done
for t in test_s1b_check.py test_s1b_sampler.py test_s2_check.py test_s2_form.py test_s2_fasta.py test_s2_pins.py test_s2_perfcell.py test_s2_preflight.py test_s2_filelist.py; do
  if [ "$t" = test_s2_filelist.py ] && ! git -C "$HERE" rev-parse --is-inside-work-tree > /dev/null 2>&1; then skip "$t needs the repository checkout (git): not in the image"; continue; fi
  python3 -I "$HERE/$t" > "$W/$t.log" 2>&1; trc=$?; expect "unit tests $t ($(grep -E '^Ran ' "$W/$t.log"); $(tail -1 "$W/$t.log"))" $trc
done
if [ -f "$HERE/../em/make_1b9e_inputs.py" ]; then python3 -I "$HERE/test_s1b_gen.py" > "$W/test_s1b_gen.log" 2>&1; trc=$?; expect "unit tests test_s1b_gen.py ($(grep -E '^Ran ' "$W/test_s1b_gen.log"))" $trc; else skip "test_s1b_gen.py needs the in-memory generators of the repository: not in the image"; fi

echo "2. help, plan, dry runs"
run help; expect "help lists the S2 steps" "$([ "$LAST_RC" = 0 ] && grep -q 'scale500' "$W/last.out" && grep -q 'perf-cell' "$W/last.out" && grep -q 'fasta' "$W/last.out" && echo 0 || echo 1)"
run plan --n 3g; expect "plan prints 5x10^8, 3x10^9 and the scratch of the Structure level" "$(grep -q '3000000000' "$W/last.out" && grep -q '500000000' "$W/last.out" && grep -q 'Struct scratch' "$W/last.out" && grep -q 'ESTIMATE' "$W/last.out" && echo 0 || echo 1)"
run chain --n 1m --kind dna --dry-run; expect "chain --dry-run exits 0" "$LAST_RC"
expect "chain --dry-run creates no text and no container" "$([ ! -d "$D/text" ] && [ ! -d "$D/work" ] && echo 0 || echo 1)"
has "e8-verify" && has "handoff open" && has "EngineGate\|$S2_ENGINE\|engine" && has "sections"; expect "chain --dry-run lists the S2 steps" $?
run fasta --input-fasta "$HERE/s2_fasta.py" --dry-run; expect "fasta --dry-run exits 0 and lists the ingest" "$([ "$LAST_RC" = 0 ] && has 'format fasta' && echo 0 || echo 1)"
run fasta --input-fasta "$HERE/s2_fasta.py" --dry-run --resume on; expect "fasta --dry-run names the build that resumes (sesa resume build, --resume)" "$([ "$LAST_RC" = 0 ] && has 'sesa resume build' && has '--resume' && echo 0 || echo 1)"
run perf-cell --procs 3 --dry-run; expect "perf-cell --dry-run exits 0" "$LAST_RC"
run scale500 --dry-run; expect "scale500 --dry-run exits 0 and names the four chains" "$([ "$LAST_RC" = 0 ] && [ "$(grep -c 'scale500:' "$W/last.out")" = 4 ] && echo 0 || echo 1)"
run bogus; expect "an unknown command exits 2" "$([ "$LAST_RC" = 2 ] && echo 0 || echo 1)"

echo "3. the chain at 10^6 with the reader: dna Full, genome Core, genome Full"
run chain --n 1m --kind dna
expect "chain dna 1m exits 0" "$LAST_RC"
has "RESULT: PASS"; expect "  the checker says RESULT: PASS" $?
has "equals the reference table"; expect "  the container equals the reference container of the S1 table" $?
for gate in C1 S2 R3 Q1 E1 E2 W1; do has "PASS    $gate "; expect "  gate $gate is PASS" $?; done
[ -f "$D/runs/dna-n1000000/sections.tsv" ] && [ -f "$D/runs/dna-n1000000/engine.out" ] && [ -f "$D/runs/dna-n1000000/structure.out" ]; expect "  the run left sections, structure and engine rows" $?
grep -q "structure.tmp.d" "$D/runs/dna-n1000000/structure.out"; expect "  the Structure level's scratch was in --work on the data volume" $?
[ ! -d "$D/work/dna-n1000000/structure.tmp.d" ]; expect "  and was removed afterwards" $?
run chain --n 1m --kind genome --profile core
expect "chain genome 1m Core exits 0" "$LAST_RC"
has "RESULT: PASS"; expect "  the checker says RESULT: PASS" $?
run chain --n 1m --kind genome
expect "chain genome 1m Full exits 0" "$LAST_RC"
expect "  the Core container is smaller than the Full one by the PSI section (4 bytes a symbol)" "$(python3 -I -c "
import os
c=os.path.getsize('$D/work/genome-n1000000-core/out.sesa'); f=os.path.getsize('$D/work/genome-n1000000/out.sesa')
print(0 if 3_990_000 < f - c < 4_010_000 else 1)")"
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1]))
assert f['form'] == 's2-handoff' and f['form_version'] == 2
assert sorted(f['runs']) == ['dna-n1000000', 'genome-n1000000', 'genome-n1000000-core'], sorted(f['runs'])
assert f['runs']['genome-n1000000-core']['profile'] == 'core'
assert f['runs']['dna-n1000000']['engine']['status'] == 'ok'
PY
expect "the form is of stage s2 and names the three runs" $?

echo "4. the S1 oracle and the engine answer the same set"
python3 -I - "$D/form.json" <<'PY'
import json, sys
r = json.load(open(sys.argv[1]))['runs']['dna-n1000000']
assert r['queries']['set_sha256'] == r['engine']['set_sha256'] and r['queries']['oracle_hits_total'] == r['engine']['oracle_hits_total'] and r['engine']['total'] == 1500
assert r['engine']['walk']['mode'] == 'full' and r['engine']['traverse']['status'] == 'ok'
# S2.18: the 64-bit traversal of the whole tree equals the walk by GetChildren (nodes, leaves, depth, the sum of the edges), the 32-bit Traverse and the header
t, w, t32 = r['engine']['traverse64'], r['engine']['walk'], r['engine']['traverse']
assert t['status'] == 'ok' and (t['nodes'], t['leaves'], t['depth'], t['edge_sum']) == (w['nodes'], w['leaves'], w['depth'], w['edge_sum']), (t, w)
assert (t['nodes'], t['leaves'], t['depth']) == (t32['nodes'], t32['leaves'], t32['depth']) and t['nodes'] == r['engine']['header_node_count'] and t['leaves'] == 1_000_001 and t['edge_sum'] > 0, (t, t32)
assert r['engine']['ops']['traverse64']['checks'] >= 5 and r['engine']['ops']['traverse64']['mismatches'] == 0
assert all(v['mismatches'] == 0 and v['checks'] > 0 for k, v in r['engine']['ops'].items() if k in ('count', 'exists', 'locate', 'paging', 'lrs', 'descent', 'suffixat', 'lcpat'))
PY
expect "same set (SHA-256), same oracle total, every operation checked with 0 mismatches; the 64-bit traversal of the whole tree equals the walk, the 32-bit Traverse and the header (S2.18)" $?

echo "5. the references are written twice and are equal byte for byte (dna and genome-like, Full and Core)"
run chain --n 1m --kind dna --profile core
for spec in "dna full" "dna core" "genome full" "genome core"; do set -- $spec; run chain --n 1m --kind "$1" --profile "$2" --tag b --reader no --queries no; done
run refs --out "$W/refs_first.tsv"; expect "refs (first set) exits 0" "$LAST_RC"
run refs --tag b --out "$W/refs_second.tsv"; expect "refs (second set, tag b) exits 0" "$LAST_RC"
cmp -s "$W/refs_first.tsv" "$W/refs_second.tsv"; expect "the two tables are equal byte for byte" $?
expect "the table has 4 containers and their sections" "$([ "$(grep -c '	container	' "$W/refs_first.tsv")" = 4 ] && [ "$(grep -c '	section:SA	' "$W/refs_first.tsv")" = 4 ] && echo 0 || echo 1)"
python3 -I "$HERE/s1b_check.py" "$D/form.json" --reference-s2 "$W/refs_first.tsv" > "$W/check_refs.out" 2>&1
grep -q "equal reference_hashes_s2.tsv" "$W/check_refs.out"; expect "the checker compares the runs with the table (I3 PASS)" $?
if [ -n "${S2_SA_CHECK:-}" ] && [ -x "${S2_SA_CHECK:-}" ]; then
  run libsais --n 1m --kind dna; expect "libsais: the SA and the LCP of the container equal libsais" "$LAST_RC"
  run form; run check; has "PASS    L1 "; expect "  gate L1 is PASS" $?
  run refs --out "$W/refs_lib.tsv"; grep -q "	sa_libsais	" "$W/refs_lib.tsv"; expect "  the table has the libsais row" $?
else
  skip "the libsais comparison needs the maintainer program (S2_SA_CHECK): not here"
fi

echo "6. a FASTA through the S2.11 ingest"
python3 -I "$HERE/s2_fasta.py" make --text "$D/text/dna_n1000000.txt" --out "$W/multi.fa" --records 6 > "$W/make.out"; expect "the package makes a multi-record FASTA (utf-8 name, an empty record, CRLF, lower case)" $?
run fasta --input-fasta "$W/multi.fa" --kind dna
expect "fasta (with the record table) exits 0" "$LAST_RC"
has "RESULT: PASS"; expect "  the checker says RESULT: PASS" $?
has "PASS    F1 "; expect "  gate F1 is PASS (the record table equals the FASTA's, every section equals the twin's)" $?
has "format 1.1"; expect "  the container is format 1.1" $?
run fasta --input-fasta "$W/multi.fa" --kind dna --no-record-table --tag nrt
expect "fasta --no-record-table exits 0" "$LAST_RC"
has "format 1.0"; expect "  and is format 1.0 (no DOCMAP)" $?
expect "  its container equals the container of the text (the identity of S2.11)" "$([ "$(sha_of_run fasta_multi-n1000000-nrt 2> /dev/null)" = "$(sha_of_run dna-n1000000)" ] && echo 0 || echo 1)"
printf '>x\nACGT\rACGT\n' > "$W/bad.fa"
run fasta --input-fasta "$W/bad.fa"; expect "a FASTA that the grammar refuses: exit 4 and the kind named" "$([ "$LAST_RC" = 4 ] && has 'lone-cr' && echo 0 || echo 1)"
run fasta; expect "fasta without --input-fasta is a usage error (2)" "$([ "$LAST_RC" = 2 ] && echo 0 || echo 1)"
if [ -n "${SEQERON_BENCH_DIR:-}" ] && [ -f "$SEQERON_BENCH_DIR/data/dna_1m.nrec.fa" ]; then
  run fasta --input-fasta "$SEQERON_BENCH_DIR/data/dna_1m.nrec.fa" --kind dna; expect "the benchmark's dna_1m.nrec.fa (4 records) builds and passes" "$LAST_RC"
else
  skip "the benchmark FASTA files are not here (SEQERON_BENCH_DIR)"
fi

echo "7. failure modes of the pre-flight (stage s2)"
run preflight --n 4294967293; expect "n above 2^32 - 4: exit 3" "$([ "$LAST_RC" = 3 ] && echo 0 || echo 1)"; has "4294967292"; expect "  and the limit is in the message" $?
S1B_FREE_OVERRIDE=1000000000 run preflight --n 3g; expect "too little disk: exit 3" "$([ "$LAST_RC" = 3 ] && echo 0 || echo 1)"; has "needs about"; expect "  and says how much, with the scratch of the Structure level" $?
has "Structure level in --work 36.0 GB"; expect "  36.0 GB of --work scratch at 3x10^9" $?
S1B_FREE_OVERRIDE=1000000000 run chain --n 3g --kind genome --tag nodisk; expect "too little disk: the chain is refused (3)" "$([ "$LAST_RC" = 3 ] && echo 0 || echo 1)"
expect "  and no 3 GB text was written" "$([ ! -f "$D/text/genome_n3000000000.txt" ] && echo 0 || echo 1)"
mkdir -p "$W/fakeproc"; cp /proc/cpuinfo /proc/mounts "$W/fakeproc/" 2> /dev/null
printf 'MemTotal:        1572864 kB\nMemFree:          900000 kB\nSwapTotal:             0 kB\n' > "$W/fakeproc/meminfo"
S1B_FREE_OVERRIDE=900000000000 E8_PROC="$W/fakeproc" run preflight --n 3g; expect "too little memory: exit 3" "$([ "$LAST_RC" = 3 ] && echo 0 || echo 1)"; has "bitmap 375 MB"; expect "  and names the bitmap and the expected peak of the Structure level" $?
S1B_FREE_OVERRIDE=900000000000 E8_PROC="$W/fakeproc" run preflight --n 1m; has "Structure level needs"; expect "  while a small run is not refused for it" "$([ $? = 0 ] && echo 1 || echo 0)"
run preflight --n 3g; has "is inside the width-4 container"; expect "3x10^9 is inside the limits (the message says so)" $?

echo "8. a killed build and its resume (2x10^7 symbols, genome-like)"
run gen --n 20m --kind genome
run build --n 20m --kind genome --tag ref --resume off; expect "the uninterrupted build exits 0" "$LAST_RC"; run hash --n 20m --kind genome --tag ref
REF=$(sha_of_run genome-n20000000-ref)
run build --n 20m --kind genome --tag kon --resume on --kill-after 2.5
if [ "$LAST_RC" = 4 ]; then
  ok "Resume on: the killed build exits 4"
  run build --n 20m --kind genome --tag kon --resume on; expect "  the second call resumes and exits 0" "$LAST_RC"
  run hash --n 20m --kind genome --tag kon; expect "  the resumed container equals the uninterrupted one" "$([ "$(sha_of_run genome-n20000000-kon)" = "$REF" ] && echo 0 || echo 1)"
else
  skip "the kill landed after the end of the build (this machine is faster than the test assumes): rc $LAST_RC"
fi

echo "8b. a FASTA build that is killed and resumed, and a FASTA or an option that changed in between (2x10^7 letters, genome-like, six records)"
python3 -I "$HERE/s2_fasta.py" make --text "$D/text/genome_n20000000.txt" --out "$W/multi20.fa" --records 6 > "$W/make20.out"; expect "the package makes the 2x10^7 multi-record FASTA" $?
FASTA_ARGS=(--input-fasta "$W/multi20.fa" --kind genome --reader no --queries no --twin no)
run fasta "${FASTA_ARGS[@]}" --tag fref --resume off; expect "the uninterrupted FASTA build (Resume off) exits 0 and the checker passes" "$([ "$LAST_RC" = 0 ] && has 'RESULT: PASS' && echo 0 || echo 1)"
FREF=$(sha_of_run fasta_multi20-n20000000-fref 2> /dev/null)
run fasta "${FASTA_ARGS[@]}" --tag fkon --resume on --kill-after 2.5
if [ "$LAST_RC" = 4 ]; then
  ok "FASTA, Resume on: the killed build exits 4"
  has "Resume is ON"; expect "  and tells to run the same command again" $?
  run fasta "${FASTA_ARGS[@]}" --tag fkon --resume on; expect "  the second call resumes and exits 0" "$LAST_RC"
  has "PASS    R4 "; expect "  the checker's gate R4 says what the second attempt found and kept" $?
  has "RESULT: PASS"; expect "  and the checker says RESULT: PASS" $?
  expect "  the resumed container equals the uninterrupted one" "$([ "$(sha_of_run fasta_multi20-n20000000-fkon 2> /dev/null)" = "$FREF" ] && echo 0 || echo 1)"
  grep -aP "^R\tresume\tstate_found\tyes" "$D/runs/fasta_multi20-n20000000-fkon/build.2.out" > /dev/null; expect "  the second attempt found the state of the killed one" $?
else
  skip "the FASTA build ended before the kill (this machine is faster than the test assumes): rc $LAST_RC"
fi
# the refusals: kill again, then call with another option, with another FASTA, and with the original
run fasta "${FASTA_ARGS[@]}" --tag fref2 --resume on --kill-after 2.5
if [ "$LAST_RC" = 4 ]; then
  STATE_DIR=$D/work/fasta_multi20-n20000000-fref2/out.sesa.tmp.d
  BEFORE=$(cd "$STATE_DIR" && find . -type f -exec sha256sum {} + | sort | sha256sum)
  run fasta "${FASTA_ARGS[@]}" --tag fref2 --resume on --no-record-table
  expect "a changed option (--no-record-table) after a kill: REFUSED, exit 5" "$([ "$LAST_RC" = 5 ] && echo 0 || echo 1)"
  has "no-record-table"; expect "  the refusal names the option" $?
  has "multi20.fa"; expect "  and the FASTA file" $?
  expect "  and the state of the killed build is byte for byte as it was" "$([ "$(cd "$STATE_DIR" && find . -type f -exec sha256sum {} + | sort | sha256sum)" = "$BEFORE" ] && echo 0 || echo 1)"
  # one more line break at the end: the file is one byte longer, the cleaned letters (and so the name of the run) are the same
  cp "$W/multi20.fa" "$W/multi20.orig"; printf '\n' >> "$W/multi20.fa"
  run fasta "${FASTA_ARGS[@]}" --tag fref2 --resume on
  expect "a FASTA that is one byte longer after a kill (the same letters): REFUSED, exit 5" "$([ "$LAST_RC" = 5 ] && echo 0 || echo 1)"
  has "size"; expect "  the refusal says that the size differs" $?
  expect "  and the state is untouched again" "$([ "$(cd "$STATE_DIR" && find . -type f -exec sha256sum {} + | sort | sha256sum)" = "$BEFORE" ] && echo 0 || echo 1)"
  cp "$W/multi20.orig" "$W/multi20.fa"
  run fasta "${FASTA_ARGS[@]}" --tag fref2 --resume on; expect "the original FASTA and the original options: the same command resumes and exits 0" "$LAST_RC"
  expect "  and its container equals the uninterrupted one" "$([ "$(sha_of_run fasta_multi20-n20000000-fref2 2> /dev/null)" = "$FREF" ] && echo 0 || echo 1)"
else
  skip "the FASTA build ended before the kill (rc $LAST_RC): the refusals are not tried"
fi

echo "9. the engine step against a damaged container"
CONT=$D/work/dna-n1000000/out.sesa; BAD=$W/bad.sesa; cp "$CONT" "$BAD"
python3 -I - "$BAD" <<'PY'
import struct, sys
path = sys.argv[1]
with open(path, 'r+b') as fh:
    page = fh.read(4096)
    count = struct.unpack_from('<i', page, 48)[0]
    for i in range(count):
        kind, _flags, off, length = struct.unpack_from('<iiqq', page, 128 + 64 * i)
        if kind == 3:                                 # the suffix array: damage one entry in each 8th of it, so that queries meet some
            for k in range(1, 8):
                fh.seek(off + (length // 8) * k)
                fh.write(b'\x01\x00\x00\x00')
PY
dotnet "$S2_ENGINE" "$BAD" "$D/text/dna_n1000000.txt" --label bad > "$W/bad_engine.out" 2> "$W/bad_engine.err"; BRC=$?
expect "EngineGate on a container with damaged suffix-array entries: exit 3" "$([ "$BRC" = 3 ] && echo 0 || echo 1)"
grep -q "e_result	FAIL" "$W/bad_engine.out"; expect "  and the row says FAIL" $?
dotnet "$S2_ENGINE" "$CONT" "$D/text/dna_n1000000.txt" --label good > "$W/good_engine.out" 2> /dev/null; expect "  while the undamaged container passes" "$?"
dotnet "$S2_ENGINE" "$CONT" "$W/multi.fa" --label wrongtext > "$W/wrong_engine.out" 2> /dev/null; expect "a text that is not the text of the container: exit 3" "$([ "$?" = 3 ] && echo 0 || echo 1)"

echo "10. doctored forms fail"
cp "$D/form.json" "$W/form.good"
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
r['engine']['mismatches_total'] = 2
json.dump(f, open(sys.argv[1], 'w'))
PY
run check --run dna-n1000000; expect "a doctored engine mismatch: exit 1" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*E1"; expect "  and E1 says FAIL" $?
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
r['structure']['scratch_in_work'] = False
json.dump(f, open(sys.argv[1], 'w'))
PY
run check --run dna-n1000000; expect "a Structure level whose scratch was not in --work: exit 1" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*S2"; expect "  and S2 says FAIL" $?
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
r['sections']['items'][3]['sha256'] = '0' * 64
json.dump(f, open(sys.argv[1], 'w'))
PY
python3 -I "$HERE/s1b_check.py" "$D/form.json" --reference-s2 "$W/refs_first.tsv" --run dna-n1000000 > "$W/last.out" 2>&1; LAST_RC=$?
expect "a doctored section hash against the table: exit 1" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*I3"; expect "  and I3 says FAIL" $?
run form; run check --run dna-n1000000 --run genome-n1000000 --run genome-n1000000-core --run fasta_multi-n1000000; expect "the real form passes again" "$LAST_RC"

echo "10b. the 64-bit traversal in the form (S2.18): a doctored count, a missing section, a switch-off"
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
r['engine']['traverse64']['nodes'] -= 1
json.dump(f, open(sys.argv[1], 'w'))
PY
run check --run dna-n1000000; expect "a doctored count of the 64-bit traversal (one node fewer): exit 1" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*E1.*64-bit traversal saw"; expect "  and E1 says FAIL, naming the traversal" $?
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
r['engine']['traverse64']['edge_sum'] += 1
json.dump(f, open(sys.argv[1], 'w'))
PY
run check --run dna-n1000000; expect "a doctored sum of the edges of the 64-bit traversal: exit 1 (the full walk does not agree)" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*E1.*full walk"; expect "  and E1 says FAIL, naming the walk" $?
run form
python3 -I - "$D/form.json" <<'PY'
import json, sys
f = json.load(open(sys.argv[1])); r = f['runs']['dna-n1000000']
del r['engine']['traverse64']
json.dump(f, open(sys.argv[1], 'w'))
PY
run check --run dna-n1000000; expect "a form without the 64-bit traversal: exit 1" "$([ "$LAST_RC" = 1 ] && echo 0 || echo 1)"; has "FAIL.*E1.*64-bit traversal has status"; expect "  and E1 says FAIL" $?
run form
run chain --n 1m --kind dna --profile core --tag t64off --traverse64 no
expect "chain --traverse64 no exits 0 and the checker passes" "$([ "$LAST_RC" = 0 ] && has 'RESULT: PASS' && echo 0 || echo 1)"
has "switched off (--traverse64 no)"; expect "  and says that the traversal was switched off" $?
run form; run check --run dna-n1000000 --run genome-n1000000 --run genome-n1000000-core --run fasta_multi-n1000000; expect "the real form passes again" "$LAST_RC"

echo "11. the offline file list"
if git -C "$HERE" rev-parse --is-inside-work-tree > /dev/null 2>&1; then
  python3 -I "$HERE/s2_filelist.py" --closure > "$W/filelist.out" 2>&1; expect "the file list of the image is complete at this checkout ($(grep -E '^image file list' "$W/filelist.out" | cut -c1-90))" $?
  run filelist; expect "s2.sh filelist runs the static closure as the wrapper's filelist does (S2.16b)" "$([ "$LAST_RC" = 0 ] && has 'static closure (analysis/e8/check_docker_context.py --static-only): ok' && has 'RESULT: OK' && echo 0 || echo 1)"
else
  skip "the offline file list needs the repository checkout (git): not in the image"
fi

echo "12. perf-cell (the probe of the cell prot_1m in memory, this head against the S1 head; 3 processes)"
if [ "$NOPERF" = 1 ]; then skip "perf-cell switched off"
elif ! command -v dotnet > /dev/null || ! dotnet --list-sdks 2> /dev/null | grep -q .; then skip "perf-cell needs the .NET SDK"
elif ! git -C "$HERE" cat-file -e 56456a72 2> /dev/null; then skip "perf-cell needs the git history of the S1 head 56456a72 (S2_GIT_DIR)"
else
  D_MAIN=$D; D=$W/pfdata; rm -rf "$D"; mkdir -p "$D"   # a data directory that holds nothing but perf-cell: its form must still know the environment
  S1B_SRC=${S1B_SRC:-$(git -C "$HERE" rev-parse --show-toplevel)} run perf-cell --procs 3
  expect "perf-cell --procs 3 exits 0" "$LAST_RC"
  [ -f "$D/perf_cell.json" ] && python3 -I -c "import json;d=json.load(open('$D/perf_cell.json'));assert d['ab']['n']==3 and d['null']['n']==3 and d['host']['cpu_name'] and d['cell']=='prot_1m:mem:4'"; expect "  the figure, the null (3 processes each), the cell and the host line are in perf_cell.json" $?
  run check; has "PC1 "; expect "  the checker prints the figure with its host (PC1)" $?
  grep -q '^  FAIL' "$W/last.out"; expect "  and nothing in it FAILs for a missing environment fact (P1, X1)" "$([ $? = 1 ] && echo 0 || echo 1)"
  D=$D_MAIN
fi

echo
echo "SELFTEST: $PASS passed, $FAIL failed, $SKIP skipped (work directory $W)"
[ "$FAIL" = 0 ]
