#!/bin/bash
# Runs inside the image. Every step is independent: a failing step is recorded and the others still run.
# Writes everything to /out (mount a host folder there) and builds /out/b10-return.tar.gz at the end.
#   container-run.sh             full run (needs the third-party binaries built by the Dockerfile)
#   container-run.sh --selftest  package self-check WITHOUT the binaries: generates every input set, writes synthetic binary-output
#                                fixtures in the real formats, runs the Python parsers and the C# compare-driver on them
#                                (needs only python3 + dotnet; run on the host: OUT=/some/dir tools/review/b10-binaries-handoff/container-run.sh --selftest)
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ "${1:-}" = "--selftest" ]; then
  H=$HERE; ORA=$HERE/../oracles/B10; OUT=${OUT:-$PWD/b10-selftest}
  mkdir -p "$OUT"; cd "$OUT" || exit 2
  rc=0
  python3 -I "$ORA/binaries_handoff_compare.py" selftest-parse || rc=1
  for t in musket bowtie2 miniprot cutadapt nucmer aux; do
    d=gen_$t; python3 -I "$H/gen_inputs.py" $t "$d" || { echo "generator $t FAILED"; rc=1; }
  done
  python3 -I - <<'PY' || rc=1
import json, os, subprocess, sys
# every case of the generated cutadapt corpus must carry its exact command line and C# parameters
c = json.load(open("gen_cutadapt/cutadapt_cases.json"))["cases"]
assert len(c) >= 50 and all(x["args"] and x["input"] for x in c), "cutadapt corpus incomplete"
assert all(os.path.exists("gen_cutadapt/" + x["input"]) for x in c)
n = json.load(open("gen_nucmer/nucmer_cases.json"))
assert len(n["cases"]) == 3 and len(n["filters"]) == 7
print("selftest generators OK:", len(c), "cutadapt cases,", len(n["cases"]), "nucmer cases")
PY
  rm -rf fixtures; python3 -I "$ORA/binaries_handoff_compare.py" selftest-make fixtures || exit 2
  python3 -I "$ORA/binaries_handoff_compare.py" parse-all fixtures || rc=1
  DRV=${DRIVER:-"dotnet run -c Release --project $HERE/compare-driver --"}
  $DRV all fixtures 2>&1 | tee selftest_driver.log
  python3 -I "$ORA/binaries_handoff_compare.py" selftest-check fixtures selftest_driver.log || rc=1
  [ $rc = 0 ] && echo "SELFTEST PASSED" || echo "SELFTEST FAILED"
  exit $rc
fi
H=/opt/handoff; ORA=$H/oracles
OUT=${OUT:-/out}
mkdir -p "$OUT"; cd "$OUT" || exit 2
: > STATUS.tsv
step() { local name=$1; shift; if "$@" > "log_$name.txt" 2>&1; then echo -e "$name\tOK" >> STATUS.tsv; else echo -e "$name\tFAIL($?)" >> STATUS.tsv; fi; }
cp "$H/VERSIONS.txt" VERSIONS.txt
{ echo "--- runtime versions (best effort)"; miniprot --version 2>&1 | head -1; musket 2>&1 | head -3; nucmer --version 2>&1 | head -2; delta-filter -h 2>&1 | head -1
  dnadiff --version 2>&1 | head -2; trf -v 2>&1 | head -1; cutadapt --version; bowtie2 --version 2>&1 | head -1; samtools --version | head -1
  hmmsearch -h 2>&1 | sed -n 2p; velveth 2>&1 | sed -n 1,2p; idba_ud 2>&1 | sed -n 1p; spades.py --version 2>&1 | head -1
  jellyfish --version 2>&1 | head -1; quast.py --version 2>&1 | head -1; python3 --version; } >> VERSIONS.txt 2>&1
{ uname -a; date -u; cat /etc/os-release | head -3; nproc; free -m | sed -n 2p; env | grep -E '^(LANG|LC_|PATH)=' ; } > ENV.txt 2>&1

# ---- 1. MUMmer mgaps parity (Python-only comparison against the literal-port oracle)
run_mgaps() {
  local rc=0
  for seed in 5 6 7 8 9 10; do
    { python3 -I $ORA/binaries_handoff_compare.py mgaps-gen $seed 200 mgaps_$seed &&
      python3 -I $ORA/binaries_handoff_compare.py mgaps-run mgaps_$seed /opt/mummer/libexec/mummer/mgaps &&
      python3 -I $ORA/binaries_handoff_compare.py mgaps-cmp mgaps_$seed; } || { echo "seed $seed FAILED"; rc=1; }
  done
  return $rc
}
step mgaps run_mgaps

# ---- 2. TRF 4.10: run the binary; the Seqeron side (got.json) is produced by the reviewer afterwards from trf_cases.json
run_trf() {
  python3 -I $ORA/binaries_handoff_compare.py trf-gen 11 300 trf_parity &&
  python3 -I $ORA/binaries_handoff_compare.py trf-run trf_parity /usr/local/bin/trf
}
step trf run_trf

# ---- 3. Musket 1.1: corrected reads + estimated cut-off per case (compared with the C# side afterwards)
run_musket() {
  python3 -I $H/gen_inputs.py musket musket_in || return 1
  mkdir -p musket_out
  for fq in musket_in/*.fq; do
    n=$(basename "$fq" .fq); k=${n##*_k}
    ( cd musket_out && musket -k "$k" 5000000 -p 1 -inorder -o "$n.auto.fq" "../$fq" ) > "musket_out/$n.auto.log" 2>&1
    ( cd musket_out && musket -k "$k" 5000000 -p 1 -inorder -minmulti 1 -o "$n.min1.fq" "../$fq" ) > "musket_out/$n.min1.log" 2>&1
    ( cd musket_out && musket -k "$k" 5000000 -p 1 -inorder -maxtrim 4 -o "$n.maxtrim4.fq" "../$fq" ) > "musket_out/$n.maxtrim4.log" 2>&1
  done
  # multik: syntax differs between builds; record both attempts verbatim, the reviewer reads the usage text
  musket -h > musket_out/usage.txt 2>&1 || true
}
step musket run_musket

# ---- 4. Bowtie 2: SAM with MAPQ, AS:i, XS:i in both modes
run_bt2() {
  python3 -I $H/gen_inputs.py bowtie2 bt2_in || return 1
  bowtie2-build -q bt2_in/ref.fa bt2_in/ref &&
  bowtie2 --end-to-end -p 1 --reorder --seed 0 --no-unal -x bt2_in/ref -U bt2_in/reads.fq -S bt2_in/e2e.sam &&
  bowtie2 --local      -p 1 --reorder --seed 0 --no-unal -x bt2_in/ref -U bt2_in/reads.fq -S bt2_in/local.sam &&
  bowtie2 --end-to-end -p 1 --reorder --seed 0 --no-unal --ignore-quals -x bt2_in/ref -U bt2_in/reads.fq -S bt2_in/e2e_noquals.sam &&
  samtools view -c bt2_in/e2e.sam > bt2_in/e2e.count.txt
}
step bowtie2 bt2

# ---- 5. miniprot: spliced protein-to-genome alignments (PAF with cs, and GFF)
run_mp() {
  python3 -I $H/gen_inputs.py miniprot mp_in || return 1
  miniprot -t1 --aln mp_in/genome.fa mp_in/proteins.fa > mp_in/out.paf &&
  miniprot -t1 --gff mp_in/genome.fa mp_in/proteins.fa > mp_in/out.gff &&
  miniprot -t1 --gff --aln mp_in/genome.fa mp_in/proteins.fa > mp_in/out_aln.gff
}
step miniprot mp

# ---- 6. cutadapt 5.2: broad corpus (indels, N/IUPAC, quality tails, -b, linked, --revcomp, --action, --times, --no-indels, -N,
#         --match-read-wildcards, file: adapters, X / $ / ^ anchoring, -q, --nextseq-trim, --poly-a); exact command lines stored
run_cutadapt() {
  python3 -I $H/gen_inputs.py cutadapt cutadapt_in || return 1
  python3 -I $ORA/binaries_handoff_compare.py cutadapt-run . cutadapt   # cwd = archive root; writes cutadapt_out/<case>.fq|.log + commands.txt
}
step cutadapt run_cutadapt

# ---- 7. MUMmer 4 nucmer + delta-filter modes + dnadiff end-to-end on generated references (SNPs / indels / inversion / translocation / repeats)
run_nucmer() {
  python3 -I $H/gen_inputs.py nucmer nucmer_in || return 1
  python3 -I $ORA/binaries_handoff_compare.py nucmer-run .
}
step nucmer run_nucmer

# ---- 8. extra tools for FUTURE work packages (no C# comparator yet): inputs generated, outputs stored. Each step independent + non-fatal.
python3 -I $H/gen_inputs.py aux aux_in > log_aux_gen.txt 2>&1
mkdir -p aux_out
run_hmmer() ( cd aux_in && hmmbuild ../aux_out/fam1.hmm family.sto && hmmsearch --tblout ../aux_out/hmmsearch.tbl --domtblout ../aux_out/hmmsearch.domtbl -o ../aux_out/hmmsearch.out ../aux_out/fam1.hmm proteins.fa )
step hmmer run_hmmer
run_velvet() ( cd aux_in && velveth ../aux_out/velvet 31 -shortPaired -fasta interleaved.fa && velvetg ../aux_out/velvet -ins_length 300 -exp_cov auto -cov_cutoff auto -scaffolding yes )
step velvet run_velvet
run_idba() ( cd aux_in && idba_ud -r interleaved.fa -o ../aux_out/idba --num_threads 1 )
step idba run_idba
run_spades() ( cd aux_in && spades.py -1 r1.fq -2 r2.fq -o ../aux_out/spades -t 1 -m 4 --only-assembler -k 21,33,55 )
step spades run_spades
run_jellyfish() ( cd aux_in && jellyfish count -m 21 -s 20M -C -t 1 -o ../aux_out/mer_counts.jf r1.fq r2.fq && jellyfish histo ../aux_out/mer_counts.jf > ../aux_out/kmer.histo && jellyfish dump -c ../aux_out/mer_counts.jf | sort -k1,1 > ../aux_out/kmers.tsv )
step jellyfish run_jellyfish
run_quast() ( cd aux_in && { quast.py -r genome.fa -o ../aux_out/quast -t 1 --no-html --no-plots --no-icarus assembly.fa || quast -r genome.fa -o ../aux_out/quast assembly.fa; } )
step quast run_quast

# ---- 9. parse every returned output into <tool>_cmp.json (the next session runs the C# compare-driver on these, no binaries needed)
step parse python3 -I $ORA/binaries_handoff_compare.py parse-all .
tar czf b10-return.tar.gz --exclude=b10-return.tar.gz . && echo "wrote $OUT/b10-return.tar.gz"
cat STATUS.tsv
