#!/bin/bash
# B11 F76: the eight zebrafish data variants, exactly as run (paths: D = download directory, WORK = output directory).
#   E1  Ensembl 116 only            R1  RefSeq curated only (NM_ / NR_)    R2  RefSeq all (NM/XM/NR/XR)
#   U1  Ensembl + RefSeq (SHIPPED)  U2  U1 + NONCODE (RNAcentral, licence of NONCODE itself unverified: information only)
#   U1N U1 without the sequence-identity step (leaks paralog copies across the split: diagnostic)
#   E1F Ensembl only without the coding-exon overlap filter, U1F union without it (ablations)
# Rule (size rule and filters fixed before any held-out comparison; the NONCODE licence exclusion was decided on licence grounds after the numbers
# were seen, U1 and U2 both meet the criterion so the verdict does not depend on it): candidates = variants with the locus + sequence-identity split and the
# coding-exon filter whose sources have a verified open licence; the shipped one is the largest class-balanced training set
# (U1: 2,824 + 2,824; U2 is larger but NONCODE's own licence is unverified; U1N / U1F are diagnostics); shipped only if the
# held-out AUC is within 0.01 of CPAT 3.0.5 prebuilt Zebrafish (no tuning against the oracle).
# Requires: CPAT 3.0.5 (cpat, make_hexamer_tab, make_logitModel -t TAG,TAA,TGA), R, dotnet 10, python3 with numpy / scipy.
set -e
D=${D:?download dir}; WORK=${WORK:?work dir}; EV=$(dirname "$0")/..; DLL=$EV/cpat_driver/bin/Release/net10.0/cpat_driver.dll
PM=${PM:?CPAT prebuilt_models dir (oracle only)}
ENS="$D/ens/Danio_rerio.GRCz11.cdna.all.fa.gz $D/ens/Danio_rerio.GRCz11.cds.all.fa.gz $D/ens/Danio_rerio.GRCz11.ncrna.fa.gz $D/ens/Danio_rerio.GRCz11.116.gtf.gz"
RS="$D/refseq/GCF_000002035.6_GRCz11_rna.fna.gz $D/refseq/GCF_000002035.6_GRCz11_cds_from_genomic.fna.gz $D/refseq/GCF_000002035.6_GRCz11_genomic.gff.gz"
NC="$D/rnac/noncode.fasta.gz $D/rnac/noncode.tsv $D/rnac/danio_rerio.GRCz11.bed.gz"
AR="--assembly-report $D/refseq/GCF_000002035.6_GRCz11_assembly_report.txt"
ALL="--ens-all $ENS --refseq-all $RS --noncode-all $NC"      # every variant clusters with all three annotations: one locus partition
for V in ${VARIANTS:-E1 R1 R2 U1 U2 U1N E1F U1F}; do
  EXTRA=""
  case $V in
    E1) SEL="--ensembl $ENS";;
    R1) SEL="--refseq $RS --refseq-curated-only";;
    R2) SEL="--refseq $RS";;
    U1) SEL="--ensembl $ENS --refseq $RS";;
    U2) SEL="--ensembl $ENS --refseq $RS --noncode $NC";;
    U1N) SEL="--ensembl $ENS --refseq $RS"; EXTRA="--no-sequence-identity";;
    E1F) SEL="--ensembl $ENS"; EXTRA="--no-overlap-filter";;
    U1F) SEL="--ensembl $ENS --refseq $RS"; EXTRA="--no-overlap-filter";;
  esac
  S=$WORK/sets/$V; R=$WORK/res/$V; mkdir -p $S $R
  python3 -I $EV/cpat_prepare.py --organism zebrafish --format multi $AR $SEL $ALL $EXTRA $S > $S/prepare.log
  dotnet $DLL train $S $R/model.txt $R/train.json zebrafish > /dev/null
  cat $S/test_coding_mrna.fa $S/test_noncoding.fa > $R/test_all.fa
  dotnet $DLL score $R/model.txt $R/test_all.fa $R/ours.tsv
  (cd $R && cpat -g test_all.fa -d $PM/Zebrafish_logitModel.RData -x $PM/zebrafish_Hexamer.tsv -o cpat > cpat.log 2>&1)   # oracle only
  CUT=$(python3 -I -c "import json;print(json.load(open('$R/train.json'))['cutoff'])")
  python3 -I $EV/cpat_compare.py $S/test_coding_mrna.fa $S/test_noncoding.fa $R/cpat.ORF_prob.best.tsv $R/ours.tsv $CUT $R/compare.json 0.381 > /dev/null
done
# unit-test oracle of the shipped model (U1): make_hexamer_tab on train_coding_cds / train_noncoding, make_logitModel -t TAG,TAA,TGA, R glm coefficients,
# then `cpat -g sel.fa -d m.logit.RData -x hex.tsv` on 8 held-out transcripts + 1 without ORF (tests/.../TestData/Cpat/builtin_zebrafish_oracle.tsv).
