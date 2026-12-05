#!/bin/bash
# Runs inside the image. Every step is independent: a failing step is recorded and the others still run.
# Writes everything to /out (mount a host folder there) and builds /out/b10-return.tar.gz at the end.
set -u
OUT=${OUT:-/out}; H=/opt/handoff; ORA=$H/oracles
mkdir -p "$OUT"; cd "$OUT" || exit 2
: > STATUS.tsv
step() { local name=$1; shift; if "$@" > "log_$name.txt" 2>&1; then echo -e "$name\tOK" >> STATUS.tsv; else echo -e "$name\tFAIL($?)" >> STATUS.tsv; fi; }
cp "$H/VERSIONS.txt" VERSIONS.txt; miniprot --version >> VERSIONS.txt 2>&1; musket 2>&1 | head -3 >> VERSIONS.txt; { uname -a; date -u; } > ENV.txt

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

# ---- 6. cutadapt 5.2: 3' (-a) and 5' (-g) runs with the defaults the C# TrimAdapters ports (-e 0.1, -O 3, --times 1)
run_cutadapt() {
  python3 -I $H/gen_inputs.py cutadapt cutadapt_in || return 1
  mkdir -p cutadapt_out
  for a in a1:AGATCGGAAGAGC a2:TGGAATTCTCGGGTGCCAAGG a3:CTGTCTCTTATACACATCT; do
    n=${a%%:*}; seq=${a#*:}
    cutadapt -a "$seq" -e 0.1 -O 3 -o "cutadapt_out/3p_$n.fq" cutadapt_in/reads3.fq > "cutadapt_out/3p_$n.log" 2>&1
    cutadapt -g "$seq" -e 0.1 -O 3 -o "cutadapt_out/5p_$n.fq" cutadapt_in/reads5.fq > "cutadapt_out/5p_$n.log" 2>&1
    cutadapt -a "${seq}\$" -e 0.1 -O 3 -o "cutadapt_out/3pend_$n.fq" cutadapt_in/reads3.fq > "cutadapt_out/3pend_$n.log" 2>&1
    cutadapt -g "^${seq}" -e 0.1 -O 3 -o "cutadapt_out/5panch_$n.fq" cutadapt_in/reads5.fq > "cutadapt_out/5panch_$n.log" 2>&1
  done
}
step cutadapt run_cutadapt

# ---- 7. optional end-to-end nucmer on the mgaps generator inputs is NOT run (see the hand-off document, section 1)
tar czf b10-return.tar.gz --exclude=b10-return.tar.gz . && echo "wrote $OUT/b10-return.tar.gz"
cat STATUS.tsv
