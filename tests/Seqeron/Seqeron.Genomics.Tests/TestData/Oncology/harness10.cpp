// Oracle harness for the Arriba v2.5.1 coverage-dependent stages (B23 WP10 / A1-35, A1-36): runs the REAL read_stats.cpp (coverage_t), filter_no_coverage.cpp,
// recover_internal_tandem_duplication.cpp, recover_known_fusions.cpp, filter_blacklisted_ranges.cpp, filter_viral_contigs.cpp, filter_top_expressed_viral_contigs.cpp,
// filter_low_coverage_viral_contigs.cpp (sam.h stubbed with the htslib bam_cigar_type macro) on the cases written by gen10.py.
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
#include "read_stats.hpp"
#include "filter_no_coverage.hpp"
#include "recover_internal_tandem_duplication.hpp"
#include "recover_known_fusions.hpp"
#include "filter_blacklisted_ranges.hpp"
#include "filter_viral_contigs.hpp"
#include "filter_top_expressed_viral_contigs.hpp"
#include "filter_low_coverage_viral_contigs.hpp"
#include "filter_in_vitro.hpp"
#include "recover_both_spliced.hpp"
using namespace std;

struct GeneIn { int id, contig, start, end, fwd, coding, dummy; string name; };
struct ExonIn { int gene, start, end, prev, next, cs, ce; };
struct ReadIn { int c1, p1, f1; string cig1; int c2, p2, f2; string cig2; int chim; };
struct AlnIn { int contig, start, end, fwd; string cigar; vector<int> genes; };
struct FragIn { string name; string filter; int dup; vector<int> contig; vector<vector<int>> genes; int multi = 0; vector<AlnIn> alns; };
struct FusIn { int id, g1, g2, c1, c2, bp1, bp2, d1, d2, s1, s2, disc, sp1, sp2, ex1, ex2, a1, a2; string filter; int tstart, tamb, ps1, ps2, pamb; float ev; int cl1, cl2; vector<string> l1, l2, ld; };

static uint32_t parse_op(char c) {
	switch (c) { case 'M': return BAM_CMATCH; case 'I': return BAM_CINS; case 'D': return BAM_CDEL; case 'N': return BAM_CREF_SKIP;
		case 'S': return BAM_CSOFT_CLIP; case 'H': return BAM_CHARD_CLIP; case 'P': return BAM_CPAD; case '=': return BAM_CEQUAL; default: return BAM_CDIFF; }
}
static vector<uint32_t> parse_cigar(const string& s) {
	vector<uint32_t> v; unsigned len = 0;
	for (char c : s) { if (isdigit(c)) len = len * 10 + (c - '0'); else { v.push_back(bam_cigar_gen(len, parse_op(c))); len = 0; } }
	return v;
}
static filter_t filter_by_name(const string& n) { if (n == "-") return 0; for (size_t i = 0; i < FILTERS.size(); i++) if (FILTERS[i] == n) return i; cerr << "unknown filter " << n << endl; exit(2); }

int main(int argc, char** argv) {
	ifstream in(argv[1]); string line;
	string kind; bool have = false; int caseno = 0;
	map<string,string> par;
	map<int,string> cname; map<int,int> clen;
	vector<GeneIn> gin; vector<ExonIn> ein; vector<ReadIn> rin; vector<FragIn> fin; vector<FusIn> fus; vector<string> bl, kf; vector<string> queries;
	map<int,string> vseq; vector<int> viral_in, interesting_in; vector<unsigned long> vreads;
	exon_annotation_record_t dummy_exon;
	auto P = [&](const string& k, const string& d) { return par.count(k) ? par[k] : d; };
	auto flush_case = [&]() {
		if (!have) return;
		cout << "CASE " << caseno++ << endl;
		contigs_t contigs; int ncontigs = 0;
		for (auto& kv : cname) { contigs[kv.second] = kv.first; ncontigs = max(ncontigs, kv.first + 1); }
		assembly_t assembly;
		for (auto& kv : clen) if (kv.second > 0) assembly[kv.first] = string(kv.second, 'N');
		for (auto& kv : vseq) assembly[kv.first] = kv.second;
		auto make_coverage = [&](coverage_t& cov) {
			cov.resize(contigs, assembly);
			for (auto& r : rin) {
				vector<uint32_t> c1 = parse_cigar(r.cig1), c2;
				bam1_t m1, m2; m1.core.tid = r.c1; m1.core.pos = r.p1; m1.core.flag = r.f1; m1.core.n_cigar = c1.size(); m1.cigar = c1.data();
				if (r.c2 >= 0) { c2 = parse_cigar(r.cig2); m2.core.tid = r.c2; m2.core.pos = r.p2; m2.core.flag = r.f2; m2.core.n_cigar = c2.size(); m2.cigar = c2.data(); }
				cov.add_fragment(&m1, r.c2 >= 0 ? &m2 : NULL, r.chim);
			}
		};
		if (kind == "COV") {
			coverage_t cov; make_coverage(cov);
			for (size_t c = 0; c < cov.coverage.size(); c++)
				for (size_t w = 0; w < cov.coverage[c].size(); w++)
					if (cov.fragment_starts[c][w] || cov.fragment_ends[c][w] || cov.coverage[c][w])
						cout << "W " << c << " " << w << " " << cov.fragment_starts[c][w] << " " << cov.fragment_ends[c][w] << " " << cov.coverage[c][w] << endl;
			for (auto& q : queries) {
				istringstream is(q); string t; int c, a, b; is >> t >> c >> a >> b;
				if (t == "S") cout << "QR " << q << " = " << cov.fragment_starts_here(c, a, b) << endl;
				else if (t == "E") cout << "QR " << q << " = " << cov.fragment_ends_here(c, a, b) << endl;
				else cout << "QR " << q << " = " << cov.get_coverage(c, a, b ? UPSTREAM : DOWNSTREAM) << endl;
			}
		} else if (kind == "EV") {
			coverage_t cov; make_coverage(cov);
			for (string stage : {"no_coverage", "itd", "known_fusions", "blacklist"}) {
				gene_annotation_t gene_annotation; map<int,gene_t> gmap; unordered_map<string,gene_t> gnames;
				for (auto& g : gin) {
					gene_annotation_record_t r; r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = g.fwd ? FORWARD : REVERSE; r.id = g.id; r.exonic_length = 0;
					r.is_dummy = g.dummy; r.is_protein_coding = g.coding; r.name = g.name;
					gene_annotation.push_back(r); gmap[g.id] = &gene_annotation.back(); if (!g.name.empty()) gnames[g.name] = &gene_annotation.back();
				}
				exon_annotation_t exon_ann;
				for (auto& e : ein) {
					exon_annotation_record_t x; x.gene = gmap[e.gene]; x.contig = x.gene->contig; x.start = e.start; x.end = e.end; x.strand = x.gene->strand; x.transcript = NULL;
					x.previous_exon = e.prev ? &dummy_exon : NULL; x.next_exon = e.next ? &dummy_exon : NULL; x.coding_region_start = e.cs; x.coding_region_end = e.ce;
					exon_ann.push_back(x);
				}
				exon_annotation_index_t exon_index; make_annotation_index(exon_ann, exon_index);
				chimeric_alignments_t ca;
				for (auto& f : fin) { mates_t m; m.filter = filter_by_name(f.filter); m.duplicate = f.dup; ca[f.name] = m; }
				fusions_t fusions; map<int, fusions_t::iterator> byid;
				for (auto& f : fus) {
					fusion_t fu; fu.gene1 = gmap[f.g1]; fu.gene2 = gmap[f.g2]; fu.contig1 = f.c1; fu.contig2 = f.c2; fu.breakpoint1 = f.bp1; fu.breakpoint2 = f.bp2;
					fu.direction1 = f.d1; fu.direction2 = f.d2; fu.split_reads1 = f.s1; fu.split_reads2 = f.s2; fu.discordant_mates = f.disc; fu.spliced1 = f.sp1; fu.spliced2 = f.sp2;
					fu.exonic1 = f.ex1; fu.exonic2 = f.ex2; fu.anchor_start1 = f.a1; fu.anchor_start2 = f.a2; fu.filter = filter_by_name(f.filter);
					fu.transcript_start = f.tstart; fu.transcript_start_ambiguous = f.tamb; fu.predicted_strand1 = f.ps1; fu.predicted_strand2 = f.ps2; fu.predicted_strands_ambiguous = f.pamb;
					fu.evalue = f.ev; fu.closest_genomic_breakpoint1 = f.cl1; fu.closest_genomic_breakpoint2 = f.cl2;
					for (auto& n : f.l1) fu.split_read1_list.push_back(ca.find(n));
					for (auto& n : f.l2) fu.split_read2_list.push_back(ca.find(n));
					auto key = make_tuple(fu.gene1->id, fu.gene2->id, fu.contig1, fu.contig2, fu.breakpoint1, fu.breakpoint2, (direction_t) fu.direction1, (direction_t) fu.direction2);
					auto ins = fusions.insert(make_pair(key, fu)); if (!ins.second) { cerr << "dup" << endl; exit(2); }
					byid[f.id] = ins.first;
				}
				cout << "ORDER";
				for (auto it = fusions.begin(); it != fusions.end(); ++it) for (auto& kv : byid) if (kv.second == it) cout << " " << kv.first;
				cout << endl;
				unsigned rem = 0;
				if (stage == "no_coverage") rem = filter_no_coverage(fusions, cov, exon_index);
				else if (stage == "itd") rem = recover_internal_tandem_duplication(fusions, ca, cov, exon_index, stoi(P("maxitd", "100")), stoi(P("minsup", "10")), stof(P("minfrac", "0.07")), stoi(P("subs", "300")));
				else if (stage == "known_fusions" || stage == "blacklist") {
					const char* tmp = "/tmp/claude-0/s/293135437710/scratchpad/wp10/tmp_list.tsv";
					{ ofstream o(tmp); for (auto& l : (stage == "blacklist" ? bl : kf)) o << l << "\n"; }
					if (stage == "blacklist") rem = filter_blacklisted_ranges(fusions, tmp, contigs, gnames, stof(P("evcut", "0.3")), stoi(P("gap", "200")));
					else rem = recover_known_fusions(fusions, tmp, contigs, gnames, cov, stoi(P("gap", "200")));
				}
				cout << "STAGE " << stage << " " << rem << endl;
				for (auto& f : fus) { const fusion_t& fu = byid[f.id]->second; cout << "S " << f.id << " " << (FILTERS[fu.filter].empty() ? "-" : FILTERS[fu.filter]) << " " << fu.split_reads1 << " " << fu.split_reads2 << endl; }
				for (auto& f : fin) cout << "F " << f.name << " " << (FILTERS[ca[f.name].filter].empty() ? "-" : FILTERS[ca[f.name].filter]) << endl;
			}
		} else if (kind == "IV") {
			coverage_t cov; make_coverage(cov);
			for (string stage : {"in_vitro", "spliced"}) {
				gene_annotation_t gene_annotation; map<int,gene_t> gmap;
				for (auto& g : gin) {
					gene_annotation_record_t r; r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = g.fwd ? FORWARD : REVERSE; r.id = g.id; r.exonic_length = 0;
					r.is_dummy = g.dummy; r.is_protein_coding = g.coding;
					gene_annotation.push_back(r); gmap[g.id] = &gene_annotation.back();
				}
				gene_annotation_index_t gene_index; make_annotation_index(gene_annotation, gene_index);
				exon_annotation_t exon_ann;
				for (auto& e : ein) {
					exon_annotation_record_t x; x.gene = gmap[e.gene]; x.contig = x.gene->contig; x.start = e.start; x.end = e.end; x.strand = x.gene->strand; x.transcript = NULL;
					x.previous_exon = e.prev ? &dummy_exon : NULL; x.next_exon = e.next ? &dummy_exon : NULL; x.coding_region_start = e.cs; x.coding_region_end = e.ce;
					exon_ann.push_back(x);
				}
				exon_annotation_index_t exon_index; make_annotation_index(exon_ann, exon_index);
				chimeric_alignments_t ca;
				for (auto& f : fin) {
					mates_t m; m.filter = filter_by_name(f.filter); m.multimapper = f.multi;
					for (auto& a : f.alns) {
						alignment_t al; al.contig = a.contig; al.start = a.start; al.end = a.end; al.strand = a.fwd ? FORWARD : REVERSE;
						unsigned len = 0; for (char c : a.cigar) { if (isdigit(c)) len = len * 10 + (c - '0'); else { al.cigar.push_back(bam_cigar_gen(len, parse_op(c))); len = 0; } }
						for (int g : a.genes) al.genes.insert(gmap[g]);
						m.push_back(al);
					}
					ca[f.name] = m;
				}
				fusions_t fusions; map<int, fusions_t::iterator> byid;
				for (auto& f : fus) {
					fusion_t fu; fu.gene1 = gmap[f.g1]; fu.gene2 = gmap[f.g2]; fu.contig1 = f.c1; fu.contig2 = f.c2; fu.breakpoint1 = f.bp1; fu.breakpoint2 = f.bp2;
					fu.direction1 = f.d1; fu.direction2 = f.d2; fu.split_reads1 = f.s1; fu.split_reads2 = f.s2; fu.discordant_mates = f.disc; fu.spliced1 = f.sp1; fu.spliced2 = f.sp2;
					fu.exonic1 = f.ex1; fu.exonic2 = f.ex2; fu.anchor_start1 = f.a1; fu.anchor_start2 = f.a2; fu.filter = filter_by_name(f.filter);
					for (auto& n : f.l1) fu.split_read1_list.push_back(ca.find(n));
					for (auto& n : f.l2) fu.split_read2_list.push_back(ca.find(n));
					for (auto& n : f.ld) fu.discordant_mate_list.push_back(ca.find(n));
					auto key = make_tuple(fu.gene1->id, fu.gene2->id, fu.contig1, fu.contig2, fu.breakpoint1, fu.breakpoint2, (direction_t) fu.direction1, (direction_t) fu.direction2);
					auto ins = fusions.insert(make_pair(key, fu)); if (!ins.second) { cerr << "dup" << endl; exit(2); }
					byid[f.id] = ins.first;
				}
				unsigned rem = 0;
				if (stage == "in_vitro") rem = filter_in_vitro(fusions, ca, stof(P("quantile", "0.998")), gene_index, cov);
				else rem = recover_both_spliced(fusions, ca, exon_index, cov, stoi(P("maxrec", "200")), stof(P("quantile", "0.998")), stoi(P("maxexon", "1000")), stoi(P("maxcov", "1000")));
				cout << "STAGE " << stage << " " << rem << endl;
				for (auto& f : fus) { const fusion_t& fu = byid[f.id]->second; cout << "S " << f.id << " " << (FILTERS[fu.filter].empty() ? "-" : FILTERS[fu.filter]) << " " << fu.split_reads1 << " " << fu.split_reads2 << endl; }
			}
		} else if (kind == "VI") {
			coverage_t cov; make_coverage(cov);
			gene_annotation_t gene_annotation; map<int,gene_t> gmap;
			for (auto& g : gin) {
				gene_annotation_record_t r; r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = FORWARD; r.id = g.id; r.exonic_length = 0; r.is_dummy = g.dummy; r.is_protein_coding = g.coding;
				gene_annotation.push_back(r); gmap[g.id] = &gene_annotation.back();
			}
			vector<bool> viral(ncontigs, false), interesting(ncontigs, false);
			for (int c : viral_in) viral[c] = true; for (int c : interesting_in) interesting[c] = true;
			for (string stage : {"viral", "top_expressed", "low_coverage"}) {
				chimeric_alignments_t ca;
				for (auto& f : fin) {
					mates_t m; m.filter = filter_by_name(f.filter);
					for (size_t i = 0; i < f.contig.size(); i++) { alignment_t a; a.contig = f.contig[i]; for (int g : f.genes[i]) a.genes.insert(gmap[g]); m.push_back(a); }
					ca[f.name] = m;
				}
				unsigned rem = 0;
				if (stage == "viral") rem = filter_viral_contigs(ca, viral);
				else if (stage == "top_expressed") rem = filter_top_expressed_viral_contigs(ca, stoi(P("top", "5")), viral, interesting, vreads, assembly);
				else rem = filter_low_coverage_viral_contigs(ca, cov, viral, stof(P("minfrac", "0.1")), stof(P("minbases", "100")));
				cout << "STAGE " << stage << " " << rem << endl;
				for (auto& f : fin) cout << "F " << f.name << " " << (FILTERS[ca[f.name].filter].empty() ? "-" : FILTERS[ca[f.name].filter]) << endl;
			}
		}
		cout << "ENDCASE" << endl;
		par.clear(); cname.clear(); clen.clear(); gin.clear(); ein.clear(); rin.clear(); fin.clear(); fus.clear(); bl.clear(); kf.clear(); queries.clear(); vseq.clear(); viral_in.clear(); interesting_in.clear(); vreads.clear();
		have = false;
	};
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag == "CASE") { flush_case(); have = true; is >> kind; }
		else if (tag == "PAR") { string k, v; is >> k >> v; par[k] = v; }
		else if (tag == "CONTIG") { int i, l; string n; is >> i >> n >> l; cname[i] = n; clen[i] = l; }
		else if (tag == "VSEQ") { int i; string s; is >> i >> s; vseq[i] = s; }
		else if (tag == "VIRAL") { int c; while (is >> c) viral_in.push_back(c); }
		else if (tag == "INTERESTING") { int c; while (is >> c) interesting_in.push_back(c); }
		else if (tag == "VREADS") { unsigned long c; while (is >> c) vreads.push_back(c); }
		else if (tag == "GENE") { GeneIn g; is >> g.id >> g.contig >> g.start >> g.end >> g.fwd >> g.coding >> g.dummy; is >> g.name; if (g.name == "-") g.name = ""; gin.push_back(g); }
		else if (tag == "EXON") { ExonIn e; is >> e.gene >> e.start >> e.end >> e.prev >> e.next >> e.cs >> e.ce; ein.push_back(e); }
		else if (tag == "READ") { ReadIn r; is >> r.c1 >> r.p1 >> r.f1 >> r.cig1 >> r.c2 >> r.p2 >> r.f2 >> r.cig2 >> r.chim; rin.push_back(r); }
		else if (tag == "Q") { queries.push_back(line.substr(2)); }
		else if (tag == "BL") { bl.push_back(line.substr(3)); }
		else if (tag == "KF") { kf.push_back(line.substr(3)); }
		else if (tag == "FRAG") { FragIn f; is >> f.name >> f.filter >> f.dup; fin.push_back(f); }
		else if (tag == "AFRAG") { FragIn f; int n; is >> f.name >> f.filter >> f.multi >> n; f.dup = 0; for (int i = 0; i < n; i++) { AlnIn a; int ng; is >> a.contig >> a.start >> a.end >> a.fwd >> a.cigar >> ng; for (int k = 0; k < ng; k++) { int g; is >> g; a.genes.push_back(g); } f.alns.push_back(a); } fin.push_back(f); }
		else if (tag == "VFRAG") { FragIn f; int n; is >> f.name >> f.filter >> n; for (int i = 0; i < n; i++) { int c, ng; is >> c >> ng; f.contig.push_back(c); vector<int> g(ng); for (auto& x : g) is >> x; f.genes.push_back(g); } fin.push_back(f); }
		else if (tag == "FUS") {
			FusIn f; is >> f.id >> f.g1 >> f.g2 >> f.c1 >> f.c2 >> f.bp1 >> f.bp2 >> f.d1 >> f.d2 >> f.s1 >> f.s2 >> f.disc >> f.sp1 >> f.sp2 >> f.ex1 >> f.ex2 >> f.a1 >> f.a2 >> f.filter >> f.tstart >> f.tamb >> f.ps1 >> f.ps2 >> f.pamb >> f.ev >> f.cl1 >> f.cl2;
			string t; int mode = 0; while (is >> t) { if (t == "L1") mode = 1; else if (t == "L2") mode = 2; else if (t == "LD") mode = 3; else if (mode == 3) f.ld.push_back(t); else if (mode == 1) f.l1.push_back(t); else if (mode == 2) f.l2.push_back(t); }
			fus.push_back(f);
		}
	}
	flush_case();
}
