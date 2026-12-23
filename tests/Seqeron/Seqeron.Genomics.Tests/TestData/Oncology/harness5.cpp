// Frame oracle of ONCO-FUSION-003 (B23 WP5): the REAL annotation.cpp, output_fusions.cpp (get_fusion_transcript_sequence, get_transcripts, get_fusion_site) and
// annotate_protein_domains.cpp (get_fusion_peptide_sequence, is_in_frame) of Arriba on the cases of gen5.py.  Only the pileup of the reads is replaced (run_arriba_oracles.sh
// makes the original function a weak symbol): it is filled with the reference bases of the retained exons.
// usage: harness5 <dir of gen5.py>; output: id gene5 gene3 kind5 kind3 position5 position3 site5 site3 reading_frame peptide transcript
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <sstream>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "annotate_protein_domains.hpp"
#include "assembly.hpp"
#include "read_stats.hpp"
using namespace std;

typedef map< position_t, map<string,unsigned int> > pileup_t;
void get_fusion_transcript_sequence(fusion_t& fusion, const assembly_t& assembly, string& sequence, vector<position_t>& positions);
void get_transcripts(const string& transcript_sequence, const vector<position_t>& transcribed_bases, const gene_t gene, const strand_t strand, const bool strand_ambiguous, const unsigned char which_end, const exon_annotation_index_t& exon_annotation_index, vector<transcript_t>& best_transcripts);
string get_fusion_site(const gene_t gene, const bool spliced, const bool exonic, const contig_t contig, const position_t breakpoint, const exon_annotation_index_t& exon_annotation_index);

int coverage_t::get_coverage(const contig_t, const position_t, const direction_t) const { return 0; }

struct Inject { pileup_t p1, p2; position_t bp1, bp2; vector<chimeric_alignments_t::iterator>* l1; vector<chimeric_alignments_t::iterator>* l2; } G;

void real_pileup_chimeric_alignments(vector<chimeric_alignments_t::iterator>& list, const unsigned int mate, const bool, const direction_t, const position_t breakpoint, pileup_t& pileup) {
	if (mate == SPLIT_READ && &list == G.l1 && breakpoint == G.bp1) pileup = G.p1;
	else if (mate == SPLIT_READ && &list == G.l2 && breakpoint == G.bp2) pileup = G.p2;
}

static vector<exon_t> exons_of(exon_annotation_t& all, gene_t g) {
	vector<exon_t> v;
	for (auto& e : all) if (e.gene == g) v.push_back(&e);
	sort(v.begin(), v.end(), [](exon_t a, exon_t b){ return a->start < b->start; });
	return v;
}

static pileup_t build(const vector<exon_t>& ex, direction_t dir, position_t bp, const string& seq) {
	pileup_t p;
	auto put = [&](position_t pos){ p[pos][string(1, seq[pos])]++; };
	vector<pair<position_t,position_t>> ret;
	for (exon_t e : ex) {
		if (dir == DOWNSTREAM && e->start <= bp) ret.push_back({e->start, min(e->end, bp)});
		if (dir == UPSTREAM && e->end >= bp) ret.push_back({max(e->start, bp), e->end});
	}
	for (size_t i = 0; i < ret.size(); i++) {
		for (position_t x = ret[i].first; x <= ret[i].second; x++) put(x);
		if (i + 1 < ret.size()) {
			position_t is = ret[i].second + 1, ie = ret[i+1].first - 1;
			p[is][">"]++; p[ie]["<"]++;
			for (position_t x = is + 1; x < ie; x++) p[x]["_"]++;
		}
	}
	// contiguous tail (intron / intergenic breakpoint)
	if (dir == DOWNSTREAM) {
		position_t from = ret.empty() ? max(0, (int) bp - 20) : ret.back().second + 1;
		if (!ret.empty() && ret.back().second >= bp) from = bp + 1;
		for (position_t x = from; x <= bp; x++) put(x);
	} else {
		position_t to = ret.empty() ? min((int) seq.size() - 1, (int) bp + 20) : ret.front().first - 1;
		if (!ret.empty() && ret.front().first <= bp) to = bp - 1;
		for (position_t x = bp; x <= to; x++) put(x);
	}
	return p;
}

int main(int argc, char** argv) {
	string dir = argv[1];
	assembly_t assembly; contigs_t contigs; vector<string> original_contig_names;
	load_assembly(assembly, dir + "/genome.fa", contigs, original_contig_names, "c*");
	gene_annotation_t gene_annotation; transcript_annotation_t transcript_annotation; exon_annotation_t exon_annotation;
	unordered_map<string,gene_t> gene_names;
	read_annotation_gtf(dir + "/genes.gtf", DEFAULT_GTF_FEATURES, contigs, original_contig_names, assembly, gene_annotation, transcript_annotation, exon_annotation, gene_names);
	exon_annotation_index_t exon_index; make_annotation_index(exon_annotation, exon_index);
	gene_annotation_index_t gene_index; make_annotation_index(gene_annotation, gene_index);

	chimeric_alignments_t ca;
	mates_t m; m.resize(3);
	for (int i = 0; i < 3; i++) { m[i].cigar.push_back(bam_cigar_gen(10, BAM_CMATCH)); m[i].sequence = "ACGTACGTAC"; m[i].strand = FORWARD; }
	ca["r"] = m;

	ifstream cs(dir + "/cases.tsv"); string line;
	while (getline(cs, line)) {
		istringstream is(line); int id, a, b; string k5, k3; long p5, p3;
		is >> id >> a >> b >> k5 >> k3 >> p5 >> p3;
		gene_t g1 = gene_names["G" + to_string(a)], g2 = gene_names["G" + to_string(b)];
		fusion_t f;
		f.transcript_start_ambiguous = false; f.predicted_strands_ambiguous = false;
		f.transcript_start = TRANSCRIPT_START_GENE1;
		f.gene1 = g1; f.gene2 = g2; f.contig1 = g1->contig; f.contig2 = g2->contig;
		f.predicted_strand1 = g1->strand; f.predicted_strand2 = g2->strand;
		f.direction1 = (g1->strand == FORWARD) ? DOWNSTREAM : UPSTREAM;   // 5' partner retains the transcript-upstream side
		f.direction2 = (g2->strand == FORWARD) ? UPSTREAM : DOWNSTREAM;   // 3' partner retains the transcript-downstream side
		f.breakpoint1 = p5; f.breakpoint2 = p3;
		f.split_read1_list.push_back(ca.begin());
		G.l1 = &f.split_read1_list; G.l2 = &f.split_read2_list; G.bp1 = p5; G.bp2 = p3;
		vector<exon_t> e1 = exons_of(exon_annotation, g1), e2 = exons_of(exon_annotation, g2);
		G.p1 = build(e1, f.direction1, p5, assembly.at(g1->contig));
		G.p2 = build(e2, f.direction2, p3, assembly.at(g2->contig));
		string seq; vector<position_t> positions;
		get_fusion_transcript_sequence(f, assembly, seq, positions);
		auto isexonic = [](const vector<exon_t>& ex, position_t pos){ for (exon_t e : ex) if (e->start <= pos && e->end >= pos) return true; return false; };
		string site5 = get_fusion_site(g1, false, isexonic(e1, p5), g1->contig, p5, exon_index);
		string site3 = get_fusion_site(g2, false, isexonic(e2, p3), g2->contig, p3, exon_index);
		// real selection loop (write_fusions_to_file)
		vector<transcript_t> t5s, t3s; transcript_t tr5 = NULL, tr3 = NULL;
		string pep = ".", rf = ".";
		get_transcripts(seq, positions, g1, f.predicted_strand1, false, 5, exon_index, t5s);
		get_transcripts(seq, positions, g2, f.predicted_strand2, false, 3, exon_index, t3s);
		for (auto t_5 = t5s.begin(); (t5s.empty() || t_5 != t5s.end()) && rf != "in-frame"; ++t_5) {
			if (t_5 != t5s.end()) tr5 = *t_5;
			for (auto t_3 = t3s.begin(); (t3s.empty() || t_3 != t3s.end()) && rf != "in-frame"; ++t_3) {
				if (t_3 != t3s.end()) tr3 = *t_3;
				pep = get_fusion_peptide_sequence(seq, positions, g1, g2, tr5, tr3, f.predicted_strand2, exon_index, assembly);
				rf = is_in_frame(pep);
				if (t_3 == t3s.end()) break;
			}
			if (t_5 == t5s.end() || t3s.empty()) break;
		}
		cout << id << "\t" << a << "\t" << b << "\t" << k5 << "\t" << k3 << "\t" << p5 << "\t" << p3 << "\t" << site5 << "\t" << site3 << "\t" << rf << "\t" << pep << "\t" << seq << endl;
	}
}
