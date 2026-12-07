#!/usr/bin/env bash
# Runs inside the image (never aborts on a failing step). The real DaliLite 3.3 is called through the shim /opt/dalilite3/shim/DaliLite (see dali_shim.py), which is first in the PATH.
cd /work
# B09 WP101 / F392: the package's mode lives in S7_RUN_MODE, never in a variable called MODE: t_coffee's embedded perl script `extract_from_pdb` does `use Env;` and tests the perl global $MODE, so MODE=lib in the environment
# made it print no structure (1-byte pdb1.pdb / pdb2.pdb in every job of the lib and lib2 runs). MODE is unset here as well, whatever the image or the caller put into it.
RUN_MODE="${S7_RUN_MODE:-s7}"
unset S7_RUN_MODE MODE
mkdir -p out out/smoke
export PATH=/opt/dalilite3/shim:$PATH
{
  echo "date: $(date -u +%FT%TZ)"; echo "uname -m: $(uname -m)"; echo "t_coffee: $(t_coffee -version 2>&1 | head -1)"
  echo "DaliLite v3: $( [ -f /opt/dalilite3/BUILD_OK ] && cat /opt/dalilite3/BUILD_OK || echo 'not available (see dalilite3_fetch.log)' )"
  echo "DaliLite tarball: $(sha256sum /opt/dalilite3/src/DaliLite.tar.gz 2>/dev/null)"
  echo "shim: $(cat /opt/dalilite3/shim.sha256 2>/dev/null)"
  echo "first DaliLite in PATH: $(command -v DaliLite)"
  echo "python3: $(python3 -V 2>&1)"
  echo "environment variable NAMES that reach t_coffee (none of them may be MODE): $(env | cut -d= -f1 | sort | tr '\n' ' ')"; echo "MODE=${MODE-<unset>}"
  if [ "$RUN_MODE" = lib3 ]; then   # B09 WP100 / F391: the environment of the run (the lib run of WP99 recorded none of this, so its failure could not be traced to the image)
    echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "LANG=${LANG:-} LC_ALL=${LC_ALL:-} USER=$(id -un) HOME=${HOME:-}"
    echo "t_coffee sha256: $(sha256sum "$(command -v t_coffee)" 2>/dev/null)"; echo "TMalign sha256: $(sha256sum /usr/bin/TMalign 2>/dev/null)"
    echo "dpkg: $(dpkg -l 2>/dev/null | awk '$2 ~ /^(t-coffee|tmalign|libgfortran5|libc6|perl)$/ {printf "%s=%s ", $2, $3}')"
    echo "ulimit: $(ulimit -a 2>&1 | tr '\n' ';')"; echo "df: $(df -h /tmp /var/tmp /work 2>&1 | tr '\n' ';')"
  fi
} > out/ENV.txt
cp /opt/dalilite3/fetch.log out/dalilite3_fetch.log 2>/dev/null
# which files of the installed t_coffee name DaliLite (the question "which methods / modes reach DaliLite": the generator's `dali_pair` sets are the ones that do)
{ for f in $(dpkg -L t-coffee 2>/dev/null); do [ -f "$f" ] && n=$(grep -a -c -i dali "$f" 2>/dev/null) && [ "${n:-0}" -gt 0 ] && echo "$n $f"; done; } > out/tcoffee_files_naming_dali.txt
strings -a "$(command -v t_coffee)" 2>/dev/null | grep -i dali | sort -u | head -80 > out/tcoffee_strings_dali.txt
# smoke test, 1 minute: the two real structures that ship in the DaliLite tarball (test1/8abp.brk, test1/2lbp.brk, about 300 residues: several chunks and several alignments per block) through the shim
smoke() {
  T=$(dirname "$(find /opt/dalilite3/DaliLite.v3 -path '*test1/8abp.brk' | head -1)")
  if [ -f "$T/8abp.brk" ] && [ -f "$T/2lbp.brk" ]; then
    S=$(mktemp -d /tmp/smoke.XXXXXX); cp "$T/8abp.brk" "$T/2lbp.brk" "$S/"; ( cd "$S" && DALI_LOG_DIR=/work/out/smoke/log DaliLite -pairwise 8abp.brk 2lbp.brk > /work/out/smoke/stdout.txt 2> /work/out/smoke/stderr.txt; echo "rc=$?" > /work/out/smoke/rc.txt )
    { echo "smoke: $(cat out/smoke/rc.txt); lines starting with Query: $(grep -c '^Query' out/smoke/stdout.txt); with Sbjct: $(grep -c '^Sbjct' out/smoke/stdout.txt)"; } | tee out/smoke/summary.txt
  else echo "smoke: test1 structures not found" | tee out/smoke/summary.txt; fi
}
# B09 WP101 / F392: ABORT the whole run (nothing after it runs) with a message in out/ABORTED.txt; run.sh zips the small out/ and prints the message. The two runs that died (lib, lib2) cost the user hours each.
abort() { { echo "RUN ABORTED: $1"; echo "(details: out/preflight.txt, out/canary.txt, out/ENV.txt, out/pre/, out/canary/)"; } | tee out/ABORTED.txt; chown -R "${HOST_UID:-0}:${HOST_GID:-0}" out 2>/dev/null; exit 0; }
# PRE-FLIGHT (about 1 minute): ONE set exactly like the first run (set 45 of the 60: `dali_pair`, `-method TMalign_pair,dali_pair`, the first run's command and switches, no -out_lib, none of the library switches), whose result is known (the first run's
# oracle: DaliLite 3.3 wrote a Query / Sbjct block, the final alignment is in reference_s7_oracle.tsv.gz). It fails fast if any DaliLite call exits != 0, if an extract (pdb1.pdb / pdb2.pdb in the wrapper log's listing) has fewer than 100 bytes, if
# there is no call, or if the alignment / shim output differs from the first run.
preflight() {
  DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 ONLY=45 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/pre dali_pair > out/gen_pre.log 2>&1 || echo "preflight generator failed"
  python3 -I /work/merge_deterministic.py --preflight /work/out/pre --idx 45 --reference /work/reference_s7_oracle.tsv.gz 2>&1 | tee out/preflight.txt
  [ "${PIPESTATUS[0]}" = 0 ] || abort "PRE-FLIGHT FAILED: DaliLite / the structure extraction does not work in this container (see out/preflight.txt). Nothing else was run."
}
if [ -f /opt/dalilite3/BUILD_OK ] && [ "$RUN_MODE" = lib3 ]; then
  # B09 WP100 / F391 (`./run.sh lib2`, dead: HEALTH FAILED, cause found in WP101 = the variable MODE, see above) and B09 WP101 / F392 (`./run.sh lib3`): the library run with the controls that the lib run of WP99 lacked. Every set makes FOUR t_coffee runs in
  # their own HOME: the full run with `-out_lib`, `-lib_only -out_lib` (both with the switches hidden from t_coffee), and two controls with the command of the first run: ctl (switches hidden) and leak (OUT_LIB / CONTROL / ONLY left in the environment, as in WP99);
  # plus the start of t_coffee's standard error and the pair alignments it caches. HEALTH (merge_deterministic.py) stops anybody from taking a run in which every DaliLite call fails for an oracle; PRE-FLIGHT and CANARY (set 45 in the library form) come first and
  # abort the run, run a is health-checked before run b starts.
  mkdir -p /tmp/dali_log out/smoke
  smoke
  echo "PRE-FLIGHT: set 45 exactly like the first run"
  preflight
  echo "CANARY: set 45 in the library form (one DaliLite call, the four t_coffee runs)"
  OUT_LIB=1 CONTROL=1 ONLY=45 DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/canary dali_pair > out/gen_canary.log 2>&1 || echo "canary failed"
  python3 -I /work/merge_deterministic.py --health /work/out/canary 2>&1 | tee out/canary.txt
  [ "${PIPESTATUS[0]}" = 0 ] || abort "CANARY FAILED: HEALTH FAILED in the library form of set 45 (see out/canary.txt). The 20 sets were not run."
  SETS="${ONLY:-0,1,2,5,11,14,18,28,29,37,38,40,42,44,45,46,47,48,53,58}"
  echo "library mode with control: sets $SETS" | tee out/lib_sets.txt
  for r in a b; do
    CONTROL=1 OUT_LIB=1 ONLY="$SETS" DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/lib$r dali_pair > out/gen_lib$r.log 2>&1 || echo "lib$r failed"
    if [ "$r" = a ]; then   # fail fast again: a dead run a (about 20 - 30 minutes) must not be repeated as run b
      python3 -I /work/merge_deterministic.py --health /work/out/liba 2>&1 | tee out/health_liba.txt
      [ "${PIPESTATUS[0]}" = 0 ] || abort "HEALTH FAILED after run a of the 20 sets (see out/health_liba.txt). Run b was not started."
    fi
  done
  python3 -I /work/merge_deterministic.py /work/out/liba /work/out/libb /work/out/lib --lib --idx "$SETS" --reference /work/reference_s7_oracle.tsv.gz 2>&1 | tee out/merge.log
elif [ -f /opt/dalilite3/BUILD_OK ] && [ "$RUN_MODE" = lib ]; then
  # B09 WP99 / F390 (`./run.sh lib`): the LIBRARY of the success path. The sets of the first run that reach it (17 sets in which DaliLite wrote a Query / Sbjct block: positions 0 2 11 14 18 28 29 37 38 42 44 45 46 47 48 53 58)
  # plus three control sets without a block (1 = dali_pair, the proba_pair fallback only; 5 = dali_pair, the program stops: no library; 40 = TMalign_pair,dali_pair: the TMalign library only), same generator, same seeds, same settings
  # (FULL_BACKBONE, one worker, TC_STDERR), every set twice (run a, run b), OUT_LIB=1: per set the usual run with `-out_lib <file>` (final alignment + the library of the full run) and a second t_coffee run
  # `-lib_only -out_lib <file>` (the primary library, the form of the other library oracles of the program). merge_deterministic.py --lib keeps the sets that are equal in both runs and compares every final alignment and every
  # shim output with the run without -out_lib (reference_s7_oracle.tsv.gz, copied by run.sh): out/lib/. ONLY=... replaces the default positions (a test run).
  SETS="${ONLY:-0,1,2,5,11,14,18,28,29,37,38,40,42,44,45,46,47,48,53,58}"
  echo "library mode: sets $SETS" | tee out/lib_sets.txt
  preflight
  for r in a b; do
    OUT_LIB=1 ONLY="$SETS" DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/lib$r dali_pair > out/gen_lib$r.log 2>&1 || echo "lib$r failed"
  done
  python3 -I /work/merge_deterministic.py /work/out/liba /work/out/libb /work/out/lib --lib --idx "$SETS" --reference /work/reference_s7_oracle.tsv.gz 2>&1 | tee out/merge.log
elif [ -f /opt/dalilite3/BUILD_OK ]; then
  # (0) smoke test, 1 minute (smoke(), above)
  smoke
  # (1) the 60 `dali_pair` sets of run 10 (same generator, same seeds, FULL_BACKBONE structures, one worker) with the shim as `DaliLite`; t_coffee's standard error recorded (TC_STDERR); the sets that stop are recorded too.
  #     Every set is run TWICE (run a, run b); merge_deterministic.py keeps the sets that are equal in both runs (out/s7), lists the others (out/s7/nondeterministic.tsv). ONLY=0,2 limits the sets (a test run).
  mkdir -p /tmp/dali_log
  for r in a b; do
    DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/s7$r dali_pair > out/gen_s7$r.log 2>&1 || echo "s7$r failed"
  done
  python3 -I /work/merge_deterministic.py /work/out/s7a /work/out/s7b /work/out/s7 2>&1 | tee out/merge.log
fi
chown -R "${HOST_UID:-0}:${HOST_GID:-0}" out 2>/dev/null
ls -l out
