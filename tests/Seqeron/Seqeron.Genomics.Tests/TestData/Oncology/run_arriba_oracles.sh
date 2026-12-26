#!/bin/bash
# Runs the generators and the executed Arriba v2.5.1 code behind the arriba_*, eml4_alk_* and fusion_transcripts_* files of this directory and compares the result with the stored file (see README.md).
# Usage: run_arriba_oracles.sh <checkout of suhrig/arriba at v2.5.1> <work directory> <oracle> ...
# Oracles: low_entropy event_filters read_filters coverage_stages genomic_support find_fusions chain pipeline output frames biopython transcripts strands pfam eml4_alk; the last two take the domain file of the Arriba release
# from $PFAM_GFF3, pipeline and output take the source directories of htslib 1.22.1 and hat-trie 0.6.0 from $HTSLIB and $HAT_TRIE.
set -e
here=$(cd "$(dirname "$0")" && pwd); arriba=$(cd "$1" && pwd); mkdir -p "$2"; work=$(cd "$2" && pwd); shift 2; cd "$work"
py() { python3 -I "$here/$1" "${@:2}"; }
"$here/build_arriba.sh" "$arriba" lib
F="-std=c++17 -O1 -w -I$here/stub -I$arriba/source"

# harness <source> [other objects]: the harness with the original objects it needs
harness() { local name; name=$(basename "$1" .cpp); g++ $F "$here/$1" "${@:2}" lib/libarriba.a -o "$name"; }

# output_fusions.cpp with a replaceable pileup function; "by_id" also orders the isoform maps of get_transcripts by transcript id instead of by address
transcript_objects() {
	[ -f original.o ] || { g++ $F -Dpileup_chimeric_alignments=real_pileup_chimeric_alignments -c "$arriba/source/output_fusions.cpp" -o original.o; objcopy --weaken original.o; }
	[ -f by_id.o ] || { by_id_source; g++ $F -Dpileup_chimeric_alignments=real_pileup_chimeric_alignments -c by_id.cpp -o by_id.o; objcopy --weaken by_id.o; }
}

by_id_source() {
	sed -E 's/^\tunordered_map<transcript_t,(unsigned int|bool)> (score|peak_score|is_coding_at_breakpoint|transcribed_utr_bases);/\tmap<transcript_t,\1,ById> \2;/
		s/^void get_transcripts\(/struct ById { bool operator()(const transcript_t a, const transcript_t b) const { return a->id < b->id; } };\n&/' "$arriba/source/output_fusions.cpp" > by_id.cpp
	[ "$(grep -c ',ById> ' by_id.cpp)" = 4 ]
}

compare() { # <stored file>: the text, not the gzip container
	if cmp <(gzip -dc "$1") <(gzip -dc "$here/$1"); then echo "$1: identical"; else echo "$1: DIFFERENT"; status=1; fi
}

real_data() { [ -f gene_data/ea/cases.tsv ] || py real13.py "${PFAM_GFF3:?path of protein_domains_hg38_GRCh38_v2.5.1.gff3}" gene_data; }

for oracle in "$@"; do case "$oracle" in
	low_entropy)
		harness harness_le.cpp; py gen_le.py > le_in.txt; ./harness_le le_in.txt | gzip -9 > arriba_low_entropy_oracle.tsv.gz; compare arriba_low_entropy_oracle.tsv.gz ;;
	event_filters)
		harness harness8.cpp; parts=()
		for p in "21 40 0" "22 2 1" "23 1 2"; do n=8_${p%% *}; py gen8.py $p $n.in $n.json; ./harness8 $n.in > $n.out; parts+=($n.json $n.out); done
		py combine.py arriba_event_filters_oracle.tsv.gz "${parts[@]}"; compare arriba_event_filters_oracle.tsv.gz ;;
	read_filters)
		harness harness9.cpp; py gen9.py > 9.in; ./harness9 9.in > 9.out; py combine9.py 9.in 9.out arriba_read_filters_oracle.tsv.gz; compare arriba_read_filters_oracle.tsv.gz ;;
	coverage_stages)
		harness harness10.cpp; py gen10.py 7 30 70 15 30 > 10.in; ./harness10 10.in 10.list > 10.out
		py combine10.py 10.in 10.out arriba_coverage_stages_oracle.tsv.gz; compare arriba_coverage_stages_oracle.tsv.gz ;;
	genomic_support) # one added line prints every parsed breakpoint of the original
		py instr12.py "$arriba/source/filter_genomic_support.cpp" filter_genomic_support_printed.cpp; g++ $F -c filter_genomic_support_printed.cpp
		harness harness12.cpp filter_genomic_support_printed.o; (py gen12.py 2027 90 75; py hand12.py) > 12.in; ./harness12 12.in 12.breakpoints > 12.out
		py combine12.py 12.in 12.out arriba_genomic_support_mismappers_oracle.tsv.gz; compare arriba_genomic_support_mismappers_oracle.tsv.gz ;;
	find_fusions)
		"$here/run17.sh" "$arriba" lib 0 1350 | py select17.py arriba_find_fusions_oracle.txt.gz 9 20 39 46 196 690 862 1065 1278; compare arriba_find_fusions_oracle.txt.gz ;;
	chain)
		"$here/run15.sh" "$arriba" lib 0 400 small | py select15.py 14 arriba_chain_oracle.txt.gz; compare arriba_chain_oracle.txt.gz ;;
	pipeline)
		(for range in "0 1000" "2944 1" "1000000 1"; do "$here/run18.sh" "$arriba" "${HTSLIB:?source directory of htslib 1.22.1}" "${HAT_TRIE:?source directory of hat-trie 0.6.0}" lib18 $range; done) | py select18.py arriba_pipeline_oracle.txt.gz \
			63 165 167 177 179 198 206 238 263 292 325 359 360 372 399 477 519 535 606 622 738 798 821 872 907 962 982 994 2944 1000000
		compare arriba_pipeline_oracle.txt.gz ;;
	output) # the output files; the second run visits the isoforms by transcript id
		: "${HTSLIB:?source directory of htslib 1.22.1}" "${HAT_TRIE:?source directory of hat-trie 0.6.0}"; by_id_source
		g++ -std=c++11 -O2 -w -I"$HTSLIB/htslib" -I"$HTSLIB" -I"$HAT_TRIE/include/tsl" -I"$arriba/source" -c by_id.cpp -o by_id19.o
		known="63 165 167 177 179 198 206 238 263 292 325 359 360 372 399 477 519 535 606 622 738 821 907 962 982 994 2944 1000000 2002104 3000000 +2000142 +2000576 +4000060 +4000085 +4001327 +4001587 +5000141 +5000259 +5000285 +5000424 +5000430 +5000457 +6000238"
		ranges() { for n in $known; do echo "${n#+} 1"; done; for n in 2000000 2001000 2002000; do echo "$n 400"; done; }
		(ranges | while read -r range; do "$here/run18.sh" "$arriba" "$HTSLIB" "$HAT_TRIE" lib18 $range rows; OUTPUT_FUSIONS="$work/by_id19.o" "$here/run18.sh" "$arriba" "$HTSLIB" "$HAT_TRIE" lib19 $range rows; done) | py select19.py arriba_output_oracle.txt.gz $known
		compare arriba_output_oracle.txt.gz ;;
	frames) # vectors in OncologyAnalyzer_ArribaFrameOracle_Tests.cs
		transcript_objects; harness harness5.cpp original.o
		for seed in 3 4 5; do py gen5.py $seed 4000 frames$seed; ./harness5 frames$seed > frames$seed/out.tsv; done
		py select5.py frames3:300000 frames4:400000 frames5:500000 || status=1 ;;
	biopython) # vectors in OncologyAnalyzer_FusionBiopythonCrossCheck_Tests.cs; needs Biopython
		py bio5.py || status=1 ;;
	transcripts) # needs AGFusion 1.5.0 and pyensembl 2.47.0
		transcript_objects; harness harness13.cpp by_id.o
		py gen13.py 21 9000 random13; LANDMARKS=1 python3 -I "$here/gen13.py" 21 30000 landmarks13
		for d in random13 landmarks13; do ./harness13 $d > $d/sorted.txt; py agf13.py $d > $d/agf.txt; done
		py select13.py random13 landmarks13 selected13; py combine13.py transcripts selected13 fusion_transcripts_arriba_agfusion_oracle.tsv.gz; compare fusion_transcripts_arriba_agfusion_oracle.tsv.gz ;;
	strands) # the genes of "transcripts" with given strands
		transcript_objects; harness harness13.cpp by_id.o; STRANDS=1 python3 -I "$here/gen13.py" 21 600 strands13; ./harness13 strands13 > strands13/sorted.txt
		py combine13.py strands strands13 fusion_transcripts_strands_arriba_oracle.tsv.gz; compare fusion_transcripts_strands_arriba_oracle.tsv.gz ;;
	pfam) # needs rest.ensembl.org
		transcript_objects; harness domreal13.cpp original.o; real_data; (cd gene_data/real && ../../domreal13 genes.gtf domains.gff3 < cases.tsv > dom_orig.tsv)
		py combine13.py pfam gene_data/real arriba_protein_domains_pfam_oracle.tsv.gz; compare arriba_protein_domains_pfam_oracle.tsv.gz ;;
	eml4_alk) # needs rest.ensembl.org
		transcript_objects; harness harness13.cpp original.o; real_data; ./harness13 gene_data/ea > gene_data/ea/orig.txt
		py combine13.py eml4_alk gene_data/ea eml4_alk_ensembl116_arriba_oracle.tsv.gz; compare eml4_alk_ensembl116_arriba_oracle.tsv.gz ;;
	*) echo "unknown oracle $oracle"; exit 2 ;;
esac; done
exit ${status:-0}
