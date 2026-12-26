// Oracle driver for ONCO-FUSION-003 (A1-14, A1-31): links the ORIGINAL Arriba v2.5.1 objects (annotation.cpp, output_fusions.cpp,
// annotate_protein_domains.cpp, assembly.cpp, read_compressed_file.cpp; htslib header stubbed).  The driver only builds the transcript
// sequence of an isoform pair (5' isoform up to the breakpoint | non-template bases | 3' isoform) and repeats the isoform loop and the
// domain column of write_fusions_to_file; every value printed is computed by an Arriba function.
// Two more columns of cases.tsv give predicted_strand1/2 (+, -, or . for predicted_strands_ambiguous); without them the strands follow from the directions.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "annotate_protein_domains.hpp"
#include "assembly.hpp"
#include "read_stats.hpp"
using namespace std;
void get_transcripts(const string&, const vector<position_t>&, const gene_t, const strand_t, const bool, const unsigned char, const exon_annotation_index_t&, vector<transcript_t>&);
string get_fusion_site(const gene_t, const bool, const bool, const contig_t, const position_t, const exon_annotation_index_t&);
int coverage_t::get_coverage(const contig_t, const position_t, const direction_t) const { return 0; }
void real_pileup_chimeric_alignments(vector<chimeric_alignments_t::iterator>&, const unsigned int, const bool, const direction_t, const position_t, map< position_t, map<string,unsigned int> >&) {}

typedef vector<pair<position_t,position_t>> segs_t;
static vector<exon_t> exons_of(transcript_t t) { vector<exon_t> v; for (exon_t e = t->first_exon; e != NULL; e = e->next_exon) v.push_back(e); return v; }
// transcribed bases (ascending) of an isoform on the retained side; non-exonic bases up to the nearest retained exon are transcribed
static vector<position_t> retained(transcript_t t, position_t bp, bool down) {
	vector<position_t> p; vector<exon_t> ex = exons_of(t); segs_t r;
	for (exon_t e : ex) { if (down && e->start <= bp) r.push_back({e->start, min(e->end, bp)}); if (!down && e->end >= bp) r.push_back({max(e->start, bp), e->end}); }
	if (r.empty()) return p;
	if (down && r.back().second < bp) r.push_back({r.back().second + 1, bp});
	if (!down && r.front().first > bp) r.insert(r.begin(), {bp, r.front().first - 1});
	for (auto& s : r) for (position_t x = s.first; x <= s.second; x++) p.push_back(x);
	return p;
}
static void append(string& seq, vector<position_t>& pos, vector<position_t> p, bool forward, const string& genome) {
	if (!forward) reverse(p.begin(), p.end());
	for (position_t x : p) { char b = forward ? genome[x] : dna_to_complement(genome[x]); seq += b == 'N' ? '?' : b; pos.push_back(x); } // get_fusion_transcript_sequence also ends with this replacement
}
static vector<position_t> parse(const string& s, position_t bp) {
	vector<position_t> p; if (s != ".") { istringstream is(s); string f; while (getline(is, f, ',')) { int a, b; sscanf(f.c_str(), "%d-%d", &a, &b); for (int x = a; x <= b; x++) p.push_back(x); } }
	if (find(p.begin(), p.end(), bp) == p.end()) { p.push_back(bp); sort(p.begin(), p.end()); }
	return p;
}
int main(int argc, char** argv) {
	string dir = argv[1];
	assembly_t assembly; contigs_t contigs; vector<string> names; load_assembly(assembly, dir + "/genome.fa", contigs, names, "*");
	gene_annotation_t ga; transcript_annotation_t ta; exon_annotation_t ea; unordered_map<string,gene_t> gene_names;
	read_annotation_gtf(dir + "/genes.gtf", DEFAULT_GTF_FEATURES, contigs, names, assembly, ga, ta, ea, gene_names);
	exon_annotation_index_t ei; make_annotation_index(ea, ei);
	protein_domain_annotation_t pa; protein_domain_annotation_index_t pi; load_protein_domains(dir + "/domains.gff3", contigs, ga, gene_names, pa, pi);
	cerr << "domains " << pa.size() << endl;
	map<gene_t, vector<transcript_t>> isoforms;
	for (auto& e : ea) { auto& v = isoforms[e.gene]; if (find(v.begin(), v.end(), e.transcript) == v.end()) v.push_back(e.transcript); }
	auto single = [&](gene_t g, transcript_t t) { auto f = gene_names.find("I" + t->name); return f == gene_names.end() ? g : f->second; };
	auto exonic = [&](const vector<transcript_t>& ts, position_t p) { for (auto t : ts) for (exon_t e : exons_of(t)) if (e->start <= p && e->end >= p) return true; return false; };
	long junctionless = 0;
	ifstream cs(dir + "/cases.tsv"); string line;
	while (getline(cs, line)) {
		istringstream is(line); string id, a, b, s5, s3, nt; int p5, p3, d5, d3; is >> id >> a >> b >> p5 >> p3 >> d5 >> d3 >> s5 >> s3 >> nt; string x5, x3; is >> x5 >> x3; if (nt == ".") nt = ""; replace(nt.begin(), nt.end(), 'N', '?');
		gene_t g5 = gene_names.at(a), g3 = gene_names.at(b);
		bool sense5 = (g5->strand == FORWARD) == (bool) d5, sense3 = (g3->strand == FORWARD) != (bool) d3;
		strand_t strand5 = sense5 ? g5->strand : complement_strand(g5->strand), strand3 = sense3 ? g3->strand : complement_strand(g3->strand);
		const bool given = !x5.empty(), ambiguous = x5 == ".";
		if (given) { strand5 = x5 == "+" ? FORWARD : REVERSE; strand3 = x3 == "+" ? FORWARD : REVERSE; }
		// predict_transcript_start assigns a strand that contradicts the direction only without split reads; get_fusion_transcript_sequence marks the unknown breakpoints then
		const string dots = given && !ambiguous && (strand5 == FORWARD) != (bool) d5 ? "..." : "";
		string site5 = get_fusion_site(g5, false, exonic(isoforms[g5], p5), g5->contig, p5, ei), site3 = get_fusion_site(g3, false, exonic(isoforms[g3], p3), g3->contig, p3, ei);
		const string mid = dots + (nt.empty() ? "|" : "|" + nt + "|") + dots;
		// isoforms selected from the read-covered bases
		string rseq; vector<position_t> rpos; append(rseq, rpos, parse(s5, p5), strand5 == FORWARD, assembly.at(g5->contig));
		rseq += mid; rpos.resize(rseq.size(), -1); append(rseq, rpos, parse(s3, p3), !d3, assembly.at(g3->contig)); // the 3' part is read by direction
		if (ambiguous) { rseq = "."; rpos.assign(1, -1); }
		vector<transcript_t> t5s, t3s;
		get_transcripts(rseq, rpos, g5, strand5, ambiguous, 5, ei, t5s); get_transcripts(rseq, rpos, g3, strand3, ambiguous, 3, ei, t3s);
		// peptide and frame of one isoform pair; "" = the 3' isoform has no transcribed base
		auto evaluate = [&](transcript_t t5, transcript_t t3) -> pair<string,string> {
			string seq; vector<position_t> pos;
			append(seq, pos, retained(t5, p5, d5), g5->strand == FORWARD, assembly.at(g5->contig)); if (seq.empty()) return {".", "."};
			vector<position_t> r3 = t3 == NULL ? parse(s3, p3) : retained(t3, p3, d3); bool empty3 = r3.empty();
			if (empty3) for (int x = 0; x < 12; x++) { int q = p3 + (d3 ? -x : x); if (q >= 0 && q < (int) assembly.at(g3->contig).size()) r3.push_back(q); }
			sort(r3.begin(), r3.end());
			seq += mid; pos.resize(seq.size(), -1); append(seq, pos, r3, !d3, assembly.at(g3->contig));
			// fill_gaps_in_fusion_transcript_sequence marks the end of the isoform; without the mark get_fusion_peptide_sequence does not translate the last base
			if (t3 != NULL && pos.back() == (strand3 == FORWARD ? t3->last_exon->end : t3->first_exon->start)) { seq += "$"; pos.push_back(-1); }
			string pep = get_fusion_peptide_sequence(seq, pos, g5, g3, t5, t3, strand3, ei, assembly);
			if (pep.find('|') == string::npos && pep != ".") { junctionless++; return {pep, "."}; }   // is_in_frame would index past the end (npos): undefined
			return {pep, is_in_frame(pep)};
		};
		transcript_t c5 = NULL, c3 = NULL; string rf = ".", pep = ".";
		for (auto t_5 = t5s.begin(); (t5s.empty() || t_5 != t5s.end()) && rf != "in-frame"; ++t_5) {
			if (t_5 != t5s.end()) c5 = *t_5;
			for (auto t_3 = t3s.begin(); (t3s.empty() || t_3 != t3s.end()) && rf != "in-frame"; ++t_3) {
				if (t_3 != t3s.end()) c3 = *t_3;
				if (c5 != NULL && (c3 != NULL || s3 != ".")) { auto r = evaluate(c5, c3); pep = r.first; rf = r.second; }
				if (t_3 == t3s.end()) break;
			}
			if (t_5 == t5s.end() || t3s.empty()) break;
		}
		string dom5 = annotate_retained_protein_domains(g5->contig, p5, strand5, ambiguous, g5, d5 ? DOWNSTREAM : UPSTREAM, pi);
		string dom3 = annotate_retained_protein_domains(g3->contig, p3, strand3, ambiguous, g3, d3 ? DOWNSTREAM : UPSTREAM, pi);
		cout << "S\t" << id << "\t" << site5 << "\t" << site3 << "\t" << (c5 ? c5->name : ".") << "\t" << (c3 && (c5 || given) ? c3->name : ".") << "\t" << rf << "\t"
		     << ((dom5.empty() && dom3.empty()) ? string(".") : dom5 + "|" + dom3) << "\n";
		if (given || !sense5 || !sense3) continue;
		for (auto t5 : isoforms[g5]) for (auto t3 : isoforms[g3]) {
			gene_t i5 = single(g5, t5), i3 = single(g3, t3); auto r = evaluate(t5, t3); bool none3 = retained(t3, p3, d3).empty();
			cout << "P\t" << id << "\t" << t5->name << "\t" << t3->name << "\t" << get_fusion_site(i5, false, exonic({t5}, p5), i5->contig, p5, ei) << "\t"
			     << get_fusion_site(i3, false, exonic({t3}, p3), i3->contig, p3, ei) << "\t" << r.second << "\t" << (none3 ? "-" : r.first) << "\n";
		}
	}
	cerr << "junction-less peptides " << junctionless << endl;
}
