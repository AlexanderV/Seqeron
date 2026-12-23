#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <sstream>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "assembly.hpp"
#include "filter_mismappers.hpp"
#include "filter_homologs.hpp"
#include "select_best.hpp"
#include "merge_adjacent_fusions.hpp"
#include "filter_relative_support.hpp"
#include "filter_non_coding_neighbors.hpp"
#include "filter_intragenic_both_exonic.hpp"
#include "filter_min_support.hpp"
#include "filter_both_intronic.hpp"
#include "filter_short_anchor.hpp"
#include "recover_many_spliced.hpp"
#include "recover_isoforms.hpp"
#include "filter_end_to_end.hpp"
using namespace std;
float calculate_intronic_fraction(const gene_t gene, const exon_annotation_index_t& exon_annotation_index);
bool is_homolog(const gene_t gene1, const gene_t gene2, const kmer_indices_t& kmer_indices, const char kmer_length, const assembly_t& assembly, const float max_identity_fraction);

struct FusIn { int g1, g2, c1, c2, bp1, bp2, d1, d2, s1, s2, disc, sp1, sp2, ex1, ex2, a1, a2, n1, n2, exr; };

int main(int argc, char** argv) {
	ifstream in(argv[1]); string line;
	bool have = false;
	float mapped = 0, ident = 0.3, evcut = 0.3, exfrac = 0.33; int padding = 200, minsup = 2, minspl = 4, minanchor = 23, maxitd = 100;
	assembly_t assembly;
	list<gene_annotation_record_t> genes_store; map<int,gene_t> genes;
	exon_annotation_t exon_annotation;
	vector<FusIn> fus; vector<tuple<int,int,int>> exons_in;
	int caseno = 0;
	auto run = [&]() {
		// annotation
		gene_annotation_t gene_annotation; exon_annotation_t exons;
		map<int,gene_t> gmap; unsigned int id = 0;
		for (auto& kv : genes) {}
		// (genes are rebuilt below from stored vectors)
	};
	(void) run;
	// Parse whole file into cases, run each
	struct GeneIn { int id, contig, start, end, strand, coding, dummy, exlen; };
	vector<GeneIn> gin; map<int,string> contig_seq;
	auto flush_case = [&]() {
		if (!have) return;
		cout << "CASE " << caseno++ << endl;
		assembly.clear();
		for (auto& kv : contig_seq) assembly[kv.first] = kv.second;
		gene_annotation_t gene_annotation; exon_annotation_t exon_ann;
		map<int,gene_t> gmap; unsigned int idc = 0;
		for (auto& g : gin) {
			gene_annotation_record_t r;
			r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = g.strand ? FORWARD : REVERSE;
			r.id = g.id; r.exonic_length = g.exlen; r.is_dummy = g.dummy; r.is_protein_coding = g.coding;
			gene_annotation.push_back(r);
			gmap[g.id] = &gene_annotation.back();
		}
		// exons per gene, linked in coordinate order
		map<int, vector<exon_annotation_record_t*>> byg;
		for (auto& e : exons_in) {
			exon_annotation_record_t x; x.gene = gmap[get<0>(e)]; x.contig = x.gene->contig; x.start = get<1>(e); x.end = get<2>(e); x.strand = x.gene->strand;
			x.transcript = NULL; x.previous_exon = NULL; x.next_exon = NULL; x.coding_region_start = -1; x.coding_region_end = -1;
			exon_ann.push_back(x);
			byg[get<0>(e)].push_back(&exon_ann.back());
		}
		for (auto& kv : byg) {
			auto& v = kv.second;
			sort(v.begin(), v.end(), [](exon_annotation_record_t* a, exon_annotation_record_t* b){ return a->start < b->start; });
			for (size_t i = 0; i + 1 < v.size(); i++) { v[i]->next_exon = v[i+1]; v[i+1]->previous_exon = v[i]; }
		}
		exon_annotation_index_t exon_index; make_annotation_index(exon_ann, exon_index);
		chimeric_alignments_t ca;
		fusions_t fusions; vector<fusions_t::iterator> order_in;
		int n = 0;
		for (auto& f : fus) {
			mates_t m; m.resize(1); m[0].exonic = f.exr; m[0].cigar.push_back(bam_cigar_gen(10, BAM_CMATCH)); m[0].sequence = "ACGTACGTAC";
			ca["r" + to_string(n)] = m;
			fusion_t fu;
			fu.gene1 = gmap[f.g1]; fu.gene2 = gmap[f.g2]; fu.contig1 = f.c1; fu.contig2 = f.c2; fu.breakpoint1 = f.bp1; fu.breakpoint2 = f.bp2;
			fu.direction1 = f.d1; fu.direction2 = f.d2; fu.split_reads1 = f.s1; fu.split_reads2 = f.s2; fu.discordant_mates = f.disc;
			fu.spliced1 = f.sp1; fu.spliced2 = f.sp2; fu.exonic1 = f.ex1; fu.exonic2 = f.ex2; fu.anchor_start1 = f.a1; fu.anchor_start2 = f.a2;
			for (int i = 0; i < f.n1; i++) fu.split_read1_list.push_back(ca.find("r" + to_string(n)));
			for (int i = 0; i < f.n2; i++) fu.split_read2_list.push_back(ca.find("r" + to_string(n)));
			fu.discordant_mate_list.push_back(ca.find("r" + to_string(n)));
			auto key = make_tuple(fu.gene1->id, fu.gene2->id, fu.contig1, fu.contig2, fu.breakpoint1, fu.breakpoint2, (direction_t) fu.direction1, (direction_t) fu.direction2);
			auto ins = fusions.insert(make_pair(key, fu));
			if (!ins.second) { cerr << "dup" << endl; exit(2); }
			n++;
		}
		// iteration order -> input index (identify by key)
		map<tuple<int,int,int,int,int,int,int,int>, int> idx;
		n = 0;
		for (auto& f : fus) { idx[make_tuple(f.g1, f.g2, f.c1, f.c2, f.bp1, f.bp2, f.d1, f.d2)] = n++; }
		vector<fusions_t::iterator> its;
		cout << "ORDER";
		for (auto it = fusions.begin(); it != fusions.end(); ++it) {
			const fusion_t& fu = it->second;
			cout << " " << idx[make_tuple((int) fu.gene1->id, (int) fu.gene2->id, (int) fu.contig1, (int) fu.contig2, fu.breakpoint1, fu.breakpoint2, (int) fu.direction1, (int) fu.direction2)];
			its.push_back(it);
		}
		cout << endl;
		// spliced distance for every fusion (input order printed via ORDER positions)
		for (auto it : its) {
			const fusion_t& fu = it->second;
			cout << "SD " << idx[make_tuple((int) fu.gene1->id, (int) fu.gene2->id, (int) fu.contig1, (int) fu.contig2, fu.breakpoint1, fu.breakpoint2, (int) fu.direction1, (int) fu.direction2)] << " " << get_spliced_distance(fu.contig1, fu.breakpoint1, fu.breakpoint2, fu.gene1, exon_index) << endl;
		}
		// homolog matrix on a fresh index of all fusion genes
		{
			kmer_indices_t ki; make_kmer_index(fusions, assembly, padding, 8, ki);
			set<int> gs; for (auto& f : fus) if (f.g1 != f.g2) { gs.insert(f.g1); gs.insert(f.g2); }
			for (int a : gs) for (int b : gs) if (a != b) cout << "H " << a << " " << b << " " << (is_homolog(gmap[a], gmap[b], ki, 8, assembly, ident) ? 1 : 0) << endl;
		}
		for (auto& kv : gmap) { char b[64]; snprintf(b, sizeof b, "%.9g", calculate_intronic_fraction(kv.second, exon_index)); cout << "IF " << kv.first << " " << b << endl; }
		auto dump = [&](const char* stage, unsigned int remaining) {
			cout << "STAGE " << stage << " " << remaining << endl;
			for (auto it : its) {
				const fusion_t& fu = it->second;
				char buf[64]; snprintf(buf, sizeof buf, "%.9g", fu.evalue);
				cout << "S " << idx[make_tuple((int) fu.gene1->id, (int) fu.gene2->id, (int) fu.contig1, (int) fu.contig2, fu.breakpoint1, fu.breakpoint2, (int) fu.direction1, (int) fu.direction2)]
				     << " " << (FILTERS[fu.filter].empty() ? "-" : FILTERS[fu.filter]) << " " << fu.split_reads1 << " " << fu.split_reads2 << " " << buf << endl;
			}
		};
		vector<bool> viral(16, false);
		dump("start", 0);
		dump("merge_adjacent", merge_adjacent_fusions(fusions, 5, maxitd));
		estimate_expected_fusions(fusions, (unsigned long) mapped, exon_index);
		dump("evalue", 0);
		dump("non_coding_neighbors", filter_non_coding_neighbors(fusions));
		dump("intragenic_exonic", filter_intragenic_both_exonic(fusions, exon_index, exfrac));
		dump("min_support", filter_min_support(fusions, minsup));
		dump("relative_support", filter_relative_support(fusions, evcut));
		dump("intronic", filter_both_intronic(fusions, viral));
		dump("select_best", select_most_supported_breakpoints(fusions));
		dump("many_spliced", recover_many_spliced(fusions, minspl));
		dump("short_anchor", filter_short_anchor(fusions, minanchor));
		kmer_indices_t ki; make_kmer_index(fusions, assembly, padding, 8, ki);
		dump("end_to_end", filter_end_to_end_fusions(fusions, exon_index, viral));
		dump("homologs", filter_homologs(fusions, ki, 8, assembly, ident));
		dump("select_best2", select_most_supported_breakpoints(fusions));
		dump("isoforms", recover_isoforms(fusions));
		cout << "ENDCASE" << endl;
		gin.clear(); contig_seq.clear(); fus.clear(); exons_in.clear(); have = false;
	};
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag == "CASE") { flush_case(); have = true; is >> mapped >> padding >> ident >> evcut >> exfrac >> minsup >> minspl >> minanchor >> maxitd; }
		else if (tag == "CONTIG") { int i, l; is >> i >> l; contig_seq[i] = string(l, 'N'); }
		else if (tag == "CHUNK") { int i, o; string s; is >> i >> o >> s; contig_seq[i].replace(o, s.size(), s); }
		else if (tag == "GENE") { GeneIn g; is >> g.id >> g.contig >> g.start >> g.end >> g.strand >> g.coding >> g.dummy >> g.exlen; gin.push_back(g); }
		else if (tag == "EXON") { int g, s, e; is >> g >> s >> e; exons_in.push_back(make_tuple(g, s, e)); }
		else if (tag == "FUS") { FusIn f; is >> f.g1 >> f.g2 >> f.c1 >> f.c2 >> f.bp1 >> f.bp2 >> f.d1 >> f.d2 >> f.s1 >> f.s2 >> f.disc >> f.sp1 >> f.sp2 >> f.ex1 >> f.ex2 >> f.a1 >> f.a2 >> f.n1 >> f.n2 >> f.exr; fus.push_back(f); }
	}
	flush_case();
}
