#!/usr/bin/env bash
# Runs inside the image (never aborts on a failing step). The real DaliLite 3.3 is called through the shim /opt/dalilite3/shim/DaliLite (see dali_shim.py), which is first in the PATH.
cd /work
mkdir -p out out/smoke
export PATH=/opt/dalilite3/shim:$PATH
{
  echo "date: $(date -u +%FT%TZ)"; echo "uname -m: $(uname -m)"; echo "t_coffee: $(t_coffee -version 2>&1 | head -1)"
  echo "DaliLite v3: $( [ -f /opt/dalilite3/BUILD_OK ] && cat /opt/dalilite3/BUILD_OK || echo 'not available (see dalilite3_fetch.log)' )"
  echo "DaliLite tarball: $(sha256sum /opt/dalilite3/src/DaliLite.tar.gz 2>/dev/null)"
  echo "shim: $(cat /opt/dalilite3/shim.sha256 2>/dev/null)"
  echo "first DaliLite in PATH: $(command -v DaliLite)"
  echo "python3: $(python3 -V 2>&1)"
  if [ "${MODE:-s7}" = lib2 ]; then   # B09 WP100 / F391: the environment of the run (the lib run of WP99 recorded none of this, so its failure could not be traced to the image)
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
if [ -f /opt/dalilite3/BUILD_OK ] && [ "${MODE:-s7}" = lib2 ]; then
  # B09 WP100 / F391 (`./run.sh lib2`): the library run again, with the controls that the lib run of WP99 lacked. That run (`./run.sh lib`, returned/A2-12b-s7-lib-out.zip) is deterministic but EMPTY of structure work: in all 248 DaliLite calls and in t_coffee's own TMalign the extracts
  # pdb1.pdb / pdb2.pdb had 1 byte (DaliLite: "pdb1.pdb is list not a PDB file", exit 255), while the first run (same sets, same command without -out_lib) had files of 3793+ bytes and exit 0. What caused it (`-out_lib`, the switches OUT_LIB / ONLY that the generator left in the environment of
  # t_coffee, or the container) is not in that data. Here every set makes FOUR t_coffee runs in their own HOME: the full run with `-out_lib`, `-lib_only -out_lib` (both with the switches hidden from t_coffee), and two controls with the command of the first run: ctl (switches hidden) and leak
  # (switches left in the environment, as in WP99); plus the start of t_coffee's standard error and the pair alignments it caches. A HEALTH check (merge_deterministic.py) stops anybody from taking a run in which every DaliLite call fails for an oracle; a CANARY (set 45, one DaliLite call,
  # a minute) is printed first.
  mkdir -p /tmp/dali_log out/smoke
  smoke
  echo "CANARY: set 45 (one DaliLite call), the four t_coffee runs"
  OUT_LIB=1 CONTROL=1 ONLY=45 DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/canary dali_pair > out/gen_canary.log 2>&1 || echo "canary failed"
  python3 -I /work/merge_deterministic.py --health /work/out/canary 2>&1 | tee out/canary.txt
  SETS="${ONLY:-0,1,2,5,11,14,18,28,29,37,38,40,42,44,45,46,47,48,53,58}"
  echo "library mode with control: sets $SETS" | tee out/lib_sets.txt
  for r in a b; do
    CONTROL=1 OUT_LIB=1 ONLY="$SETS" DALI_REAL=1 DALI_SHIM=1 FULL_BACKBONE=1 TC_STDERR=1 WORKERS=1 python3 -I /work/generate_tcoffee_external_oracle.py /work/out/lib$r dali_pair > out/gen_lib$r.log 2>&1 || echo "lib$r failed"
  done
  python3 -I /work/merge_deterministic.py /work/out/liba /work/out/libb /work/out/lib --lib --idx "$SETS" --reference /work/reference_s7_oracle.tsv.gz 2>&1 | tee out/merge.log
elif [ -f /opt/dalilite3/BUILD_OK ] && [ "${MODE:-s7}" = lib ]; then
  # B09 WP99 / F390 (`./run.sh lib`): the LIBRARY of the success path. The sets of the first run that reach it (17 sets in which DaliLite wrote a Query / Sbjct block: positions 0 2 11 14 18 28 29 37 38 42 44 45 46 47 48 53 58)
  # plus three control sets without a block (1 = dali_pair, the proba_pair fallback only; 5 = dali_pair, the program stops: no library; 40 = TMalign_pair,dali_pair: the TMalign library only), same generator, same seeds, same settings
  # (FULL_BACKBONE, one worker, TC_STDERR), every set twice (run a, run b), OUT_LIB=1: per set the usual run with `-out_lib <file>` (final alignment + the library of the full run) and a second t_coffee run
  # `-lib_only -out_lib <file>` (the primary library, the form of the other library oracles of the program). merge_deterministic.py --lib keeps the sets that are equal in both runs and compares every final alignment and every
  # shim output with the run without -out_lib (reference_s7_oracle.tsv.gz, copied by run.sh): out/lib/. ONLY=... replaces the default positions (a test run).
  SETS="${ONLY:-0,1,2,5,11,14,18,28,29,37,38,40,42,44,45,46,47,48,53,58}"
  echo "library mode: sets $SETS" | tee out/lib_sets.txt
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
