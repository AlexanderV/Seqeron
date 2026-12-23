// Oracle harness for the Arriba v2.5.1 record-level filters (B23 WP9 / A1-34): runs the REAL filter_duplicates.cpp, filter_uninteresting_contigs.cpp,
// filter_inconsistently_clipped.cpp, filter_homopolymer.cpp, filter_small_insert_size.cpp, filter_long_gap.cpp, filter_same_gene.cpp, filter_hairpin.cpp,
// filter_mismatches.cpp, filter_multimappers.cpp and annotation.cpp (make_annotation_index / is_breakpoint_spliced) on the cases of gen9.py.
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <sstream>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "assembly.hpp"
#include "filter_duplicates.hpp"
#include "filter_uninteresting_contigs.hpp"
#include "filter_inconsistently_clipped.hpp"
#include "filter_homopolymer.hpp"
#include "filter_small_insert_size.hpp"
#include "filter_long_gap.hpp"
#include "filter_same_gene.hpp"
#include "filter_hairpin.hpp"
#include "filter_mismatches.hpp"
#include "filter_multimappers.hpp"
using namespace std;

struct GeneIn { int id, contig, start, end, strand, coding; };
struct ExonIn { int gene, start, end, prev, next, cs, ce; };
struct AlnIn { int contig, start, end, strand; string cigar, seq; vector<int> genes; };
struct FragIn { string name; int multi, dup; vector<AlnIn> alns; };
struct FusIn { int g1, g2, c1, c2, bp1, bp2, d1, d2, s1, s2, disc; vector<int> l1, l2, ld; };

static uint32_t parse_op(char c) {
	switch (c) { case 'M': return BAM_CMATCH; case 'I': return BAM_CINS; case 'D': return BAM_CDEL; case 'N': return BAM_CREF_SKIP;
		case 'S': return BAM_CSOFT_CLIP; case 'H': return BAM_CHARD_CLIP; case 'P': return BAM_CPAD; case '=': return BAM_CEQUAL; default: return BAM_CDIFF; }
}

int main(int argc, char** argv) {
	ifstream in(argv[1]); string line;
	int hp = 6, maxoverhang = 5, nomm = 0; float mmp = 0.01f, pcut = 0.01f;
	vector<GeneIn> gin; vector<ExonIn> ein; vector<FragIn> fin; vector<FusIn> fus; map<int,string> contig_seq; vector<bool> interesting, viral;
	bool have = false; int caseno = 0;
	exon_annotation_record_t dummy_exon;
	auto flush_case = [&]() {
		if (!have) return;
		cout << "CASE " << caseno++ << endl;
		assembly_t assembly; for (auto& kv : contig_seq) assembly[kv.first] = kv.second;
		gene_annotation_t gene_annotation; map<int,gene_t> gmap;
		for (auto& g : gin) {
			gene_annotation_record_t r; r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = FORWARD; r.id = g.id; r.exonic_length = 0; r.is_dummy = false; r.is_protein_coding = g.coding;
			gene_annotation.push_back(r); gmap[g.id] = &gene_annotation.back();
		}
		exon_annotation_t exon_ann;
		for (auto& e : ein) {
			exon_annotation_record_t x; x.gene = gmap[e.gene]; x.contig = x.gene->contig; x.start = e.start; x.end = e.end; x.strand = FORWARD; x.transcript = NULL;
			x.previous_exon = e.prev ? &dummy_exon : NULL; x.next_exon = e.next ? &dummy_exon : NULL; x.coding_region_start = e.cs; x.coding_region_end = e.ce;
			exon_ann.push_back(x);
		}
		exon_annotation_index_t exon_index; make_annotation_index(exon_ann, exon_index);
		exon_index.resize(max((size_t) 16, exon_index.size()));
		// build the chimeric alignments (fresh each time)
		auto build = [&]() {
			chimeric_alignments_t ca;
			for (auto& f : fin) {
				mates_t m; m.multimapper = f.multi; m.duplicate = f.dup;
				for (auto& a : f.alns) {
					alignment_t al; al.contig = a.contig; al.start = a.start; al.end = a.end; al.strand = a.strand ? FORWARD : REVERSE; al.sequence = a.seq;
					unsigned len = 0; for (char c : a.cigar) { if (isdigit(c)) len = len * 10 + (c - '0'); else { al.cigar.push_back(bam_cigar_gen(len, parse_op(c))); len = 0; } }
					for (int g : a.genes) al.genes.insert(gmap[g]);
					m.push_back(al);
				}
				ca[f.name] = m;
			}
			return ca;
		};
		auto dump = [&](const char* stage, unsigned remaining, chimeric_alignments_t& ca) {
			cout << "STAGE " << stage << " " << remaining << endl << "FS";
			for (auto& kv : ca) cout << " " << (int) kv.second.filter;
			cout << endl;
		};
		// each filter on its own, on fresh state
		{ auto ca = build(); dump("duplicates", filter_duplicates(ca, false), ca); }
		{ auto ca = build(); dump("duplicates_external", filter_duplicates(ca, true), ca); }
		{ auto ca = build(); dump("uninteresting_contigs", filter_uninteresting_contigs(ca, interesting), ca); }
		{ auto ca = build(); dump("inconsistently_clipped", filter_inconsistently_clipped_mates(ca), ca); }
		{ auto ca = build(); dump("homopolymer", filter_homopolymer(ca, hp, exon_index), ca); }
		{ auto ca = build(); dump("small_insert_size", filter_small_insert_size(ca, maxoverhang), ca); }
		{ auto ca = build(); dump("long_gap", filter_long_gap(ca), ca); }
		{ auto ca = build(); dump("same_gene", filter_same_gene(ca, exon_index), ca); }
		{ auto ca = build(); dump("hairpin", filter_hairpin(ca, exon_index, 100), ca); }
		if (!nomm) { auto ca = build(); dump("mismatches", filter_mismatches(ca, assembly, interesting, viral, mmp, pcut), ca); }
		// chain in the order of main()
		{
			auto ca = build();
			dump("chain_duplicates", filter_duplicates(ca, false), ca);
			dump("chain_uninteresting_contigs", filter_uninteresting_contigs(ca, interesting), ca);
			dump("chain_inconsistently_clipped", filter_inconsistently_clipped_mates(ca), ca);
			dump("chain_homopolymer", filter_homopolymer(ca, hp, exon_index), ca);
			dump("chain_small_insert_size", filter_small_insert_size(ca, maxoverhang), ca);
			dump("chain_long_gap", filter_long_gap(ca), ca);
			dump("chain_same_gene", filter_same_gene(ca, exon_index), ca);
			dump("chain_hairpin", filter_hairpin(ca, exon_index, 100), ca);
			if (!nomm) dump("chain_mismatches", filter_mismatches(ca, assembly, interesting, viral, mmp, pcut), ca);
		}
		// is_breakpoint_spliced on a grid of positions
		for (auto& g : gin) {
			cout << "SPL " << g.id;
			for (int pos = g.start - 4; pos <= g.end + 4; pos += 3) cout << " " << (is_breakpoint_spliced(gmap[g.id], UPSTREAM, pos, exon_index) ? 1 : 0) << (is_breakpoint_spliced(gmap[g.id], DOWNSTREAM, pos, exon_index) ? 1 : 0);
			cout << endl;
		}
		// multimappers
		if (!fus.empty() && !nomm) {
			auto ca = build();
			fusions_t fusions; int n = 0;
			for (auto& f : fus) {
				fusion_t fu; fu.gene1 = gmap[f.g1]; fu.gene2 = gmap[f.g2]; fu.contig1 = f.c1; fu.contig2 = f.c2; fu.breakpoint1 = f.bp1; fu.breakpoint2 = f.bp2;
				fu.direction1 = f.d1; fu.direction2 = f.d2; fu.split_reads1 = f.s1; fu.split_reads2 = f.s2; fu.discordant_mates = f.disc;
				for (int i : f.l1) fu.split_read1_list.push_back(ca.find(fin[i].name));
				for (int i : f.l2) fu.split_read2_list.push_back(ca.find(fin[i].name));
				for (int i : f.ld) fu.discordant_mate_list.push_back(ca.find(fin[i].name));
				auto key = make_tuple(fu.gene1->id, fu.gene2->id, fu.contig1, fu.contig2, fu.breakpoint1, fu.breakpoint2, (direction_t) fu.direction1, (direction_t) fu.direction2);
				if (!fusions.insert(make_pair(key, fu)).second) { cerr << "dup fusion" << endl; exit(2); }
				n++;
			}
			unsigned rem = filter_multimappers(ca, fusions, exon_index, assembly);
			dump("multimappers", rem, ca);
			map<tuple<int,int,int,int,int,int,int,int>, int> idx; n = 0;
			for (auto& f : fus) idx[make_tuple(f.g1, f.g2, f.c1, f.c2, f.bp1, f.bp2, f.d1, f.d2)] = n++;
			vector<string> outl(fus.size());
			for (auto it = fusions.begin(); it != fusions.end(); ++it) {
				const fusion_t& fu = it->second;
				int i = idx[make_tuple((int) fu.gene1->id, (int) fu.gene2->id, (int) fu.contig1, (int) fu.contig2, fu.breakpoint1, fu.breakpoint2, (int) fu.direction1, (int) fu.direction2)];
				outl[i] = "FU " + to_string(i) + " " + to_string((int) fu.filter) + " " + to_string((int) fu.split_reads1) + " " + to_string((int) fu.split_reads2) + " " + to_string((int) fu.discordant_mates);
			}
			for (auto& s : outl) cout << s << endl;
		}
		cout << "ENDCASE" << endl;
		gin.clear(); ein.clear(); fin.clear(); fus.clear(); contig_seq.clear(); interesting.clear(); viral.clear(); have = false;
	};
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag == "CASE") { flush_case(); have = true; is >> hp >> maxoverhang >> mmp >> pcut >> nomm; }
		else if (tag == "CONTIG") { int i; string s; is >> i >> s; contig_seq[i] = s; }
		else if (tag == "INTERESTING") { int b; interesting.clear(); while (is >> b) interesting.push_back(b); }
		else if (tag == "VIRAL") { int b; viral.clear(); while (is >> b) viral.push_back(b); }
		else if (tag == "GENE") { GeneIn g; is >> g.id >> g.contig >> g.start >> g.end >> g.strand >> g.coding; gin.push_back(g); }
		else if (tag == "EXON") { ExonIn e; is >> e.gene >> e.start >> e.end >> e.prev >> e.next >> e.cs >> e.ce; ein.push_back(e); }
		else if (tag == "FRAG") { FragIn f; is >> f.name >> f.multi >> f.dup; fin.push_back(f); }
		else if (tag == "ALN") { AlnIn a; int ng; is >> a.contig >> a.start >> a.end >> a.strand >> a.cigar >> a.seq >> ng; for (int i = 0; i < ng; i++) { int g; is >> g; a.genes.push_back(g); } fin.back().alns.push_back(a); }
		else if (tag == "FUS") { FusIn f; int n1, n2, nd; is >> f.g1 >> f.g2 >> f.c1 >> f.c2 >> f.bp1 >> f.bp2 >> f.d1 >> f.d2 >> f.s1 >> f.s2 >> f.disc >> n1 >> n2 >> nd;
			for (int i = 0; i < n1; i++) { int x; is >> x; f.l1.push_back(x); } for (int i = 0; i < n2; i++) { int x; is >> x; f.l2.push_back(x); } for (int i = 0; i < nd; i++) { int x; is >> x; f.ld.push_back(x); } fus.push_back(f); }
	}
	flush_case();
}
