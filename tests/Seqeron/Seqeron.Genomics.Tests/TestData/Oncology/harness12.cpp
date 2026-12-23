// Oracle harness for the Arriba v2.5.1 stages 'genomic_support' / 'no_genomic_support' / confidence and 'mismappers' (B23 WP12 / A1-35): runs the REAL
// filter_genomic_support.cpp (one added line prints every parsed adjacency to stderr, see instr12.py) and the unmodified filter_mismappers.cpp (sam.h stubbed) on the cases of gen12.py.
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "assembly.hpp"
#include "read_stats.hpp"
#include "filter_genomic_support.hpp"
#include "filter_mismappers.hpp"
using namespace std;

struct GeneIn { int id, contig, start, end, fwd, coding, dummy; };
struct ExonIn { int gene, start, end, prev, next, cs, ce; };
struct AlnIn { int contig, start, end, fwd; string cigar, seq; vector<int> genes; };
struct FragIn { string name, filter; vector<AlnIn> alns; };
struct FusIn { int id, g1, g2, c1, c2, bp1, bp2, d1, d2, s1, s2, disc, sp1, sp2, ex1, ex2; string filter; float ev; int cl1, cl2, n1, n2, nd; vector<string> l1, l2, ld; };

static uint32_t parse_op(char c) {
	switch (c) { case 'M': return BAM_CMATCH; case 'I': return BAM_CINS; case 'D': return BAM_CDEL; case 'N': return BAM_CREF_SKIP;
		case 'S': return BAM_CSOFT_CLIP; case 'H': return BAM_CHARD_CLIP; case 'P': return BAM_CPAD; case '=': return BAM_CEQUAL; default: return BAM_CDIFF; }
}
static filter_t filter_by_name(const string& n) { if (n == "-") return 0; for (size_t i = 0; i < FILTERS.size(); i++) if (FILTERS[i] == n) return i; cerr << "unknown filter " << n << endl; exit(2); }
static string fname(filter_t f) { return FILTERS[f].empty() ? "-" : FILTERS[f]; }

int main(int argc, char** argv) {
	ifstream in(argv[1]); string tmp = argv[2]; string line, kind; bool have = false; int caseno = 0;
	map<string,string> par; map<int,string> cname; map<int,int> clen; map<int,string> seq;
	vector<GeneIn> gin; vector<ExonIn> ein; vector<FragIn> fin; vector<FusIn> fus; vector<string> bpl, kq; vector<int> viral_in; vector<vector<int>> cv;
	exon_annotation_record_t dummy_exon;
	auto P = [&](const string& k) { return par.at(k); };
	auto flush_case = [&]() {
		if (!have) return;
		cout << "CASE " << caseno++ << endl;
		contigs_t contigs; int nc = 0;
		for (auto& kv : cname) { contigs[kv.second] = kv.first; nc = max(nc, kv.first + 1); }
		assembly_t assembly; for (auto& kv : seq) assembly[kv.first] = kv.second;
		gene_annotation_t gann; map<int,gene_t> gmap;
		for (auto& g : gin) {
			gene_annotation_record_t r; r.contig = g.contig; r.start = g.start; r.end = g.end; r.strand = g.fwd ? FORWARD : REVERSE; r.id = g.id; r.exonic_length = 0; r.is_dummy = g.dummy; r.is_protein_coding = g.coding;
			gann.push_back(r); gmap[g.id] = &gann.back();
		}
		chimeric_alignments_t ca;
		for (auto& f : fin) {
			mates_t m; m.filter = filter_by_name(f.filter);
			for (auto& a : f.alns) {
				alignment_t al; al.contig = a.contig; al.start = a.start; al.end = a.end; al.strand = a.fwd ? FORWARD : REVERSE; al.sequence = a.seq == "*" ? "" : a.seq;
				unsigned len = 0; for (char c : a.cigar) { if (isdigit(c)) len = len * 10 + (c - '0'); else { al.cigar.push_back(bam_cigar_gen(len, parse_op(c))); len = 0; } }
				for (int g : a.genes) al.genes.insert(gmap[g]);
				m.push_back(al);
			}
			ca[f.name] = m;
		}
		if (kind == "GS") ca["dummy"] = mates_t();
		fusions_t fusions; map<int, fusions_t::iterator> byid;
		for (auto& f : fus) {
			fusion_t fu; fu.gene1 = gmap[f.g1]; fu.gene2 = gmap[f.g2]; fu.contig1 = f.c1; fu.contig2 = f.c2; fu.breakpoint1 = f.bp1; fu.breakpoint2 = f.bp2;
			fu.direction1 = f.d1; fu.direction2 = f.d2; fu.split_reads1 = f.s1; fu.split_reads2 = f.s2; fu.discordant_mates = f.disc; fu.spliced1 = f.sp1; fu.spliced2 = f.sp2;
			fu.exonic1 = f.ex1; fu.exonic2 = f.ex2; fu.filter = filter_by_name(f.filter); fu.evalue = f.ev; fu.closest_genomic_breakpoint1 = f.cl1; fu.closest_genomic_breakpoint2 = f.cl2;
			for (auto& n : f.l1) fu.split_read1_list.push_back(ca.find(n));
			for (auto& n : f.l2) fu.split_read2_list.push_back(ca.find(n));
			for (auto& n : f.ld) fu.discordant_mate_list.push_back(ca.find(n));
			if (kind == "GS") { fu.split_read1_list.assign(f.n1, ca.begin()); fu.split_read2_list.assign(f.n2, ca.begin()); fu.discordant_mate_list.assign(f.nd, ca.begin()); }
			auto key = make_tuple(fu.gene1->id, fu.gene2->id, fu.contig1, fu.contig2, fu.breakpoint1, fu.breakpoint2, (direction_t) fu.direction1, (direction_t) fu.direction2);
			auto ins = fusions.insert(make_pair(key, fu)); if (!ins.second) { cerr << "dup" << endl; exit(2); }
			byid[f.id] = ins.first;
		}
		cout << "ORDER"; for (auto it = fusions.begin(); it != fusions.end(); ++it) for (auto& kv : byid) if (kv.second == it) cout << " " << kv.first; cout << endl;
		auto dump_filters = [&]() { for (auto& f : fus) cout << "S " << f.id << " " << fname(byid[f.id]->second.filter) << endl; };
		auto dump_confidence = [&]() { for (auto& f : fus) cout << "C " << f.id << " " << (int) byid[f.id]->second.confidence << endl; };
		if (kind == "GS") {
			coverage_t cov; cov.coverage.resize(nc); cov.fragment_starts.resize(nc); cov.fragment_ends.resize(nc);
			for (auto& kv : clen) if (kv.second > 0) cov.coverage[kv.first].resize(kv.second / 20 + 2);
			for (auto& c : cv) for (int w = c[1]; w <= c[2]; w++) cov.coverage[c[0]][w] = c[3];
			vector<bool> viral(nc, false); for (int c : viral_in) viral[c] = true;
			{ ofstream o(tmp, ios::binary); for (auto& l : bpl) o << l << "\n"; }
			stringstream err; streambuf* old = cerr.rdbuf(err.rdbuf());
			unsigned marked = mark_genomic_support(fusions, tmp, contigs, stoi(P("maxdist")), stoi(P("maxitd")));
			cerr.rdbuf(old);
			string l; while (getline(err, l)) { if (l.compare(0, 7, "PARSED ") == 0) cout << l << endl; else cout << "BAD " << l.substr(string("WARNING: failed to parse line: ").size()) << endl; }
			cout << "STAGE mark " << marked << endl;
			for (auto& f : fus) cout << "G " << f.id << " " << byid[f.id]->second.closest_genomic_breakpoint1 << " " << byid[f.id]->second.closest_genomic_breakpoint2 << endl;
			assign_confidence(fusions, cov); cout << "STAGE confidence1 0" << endl; dump_confidence();
			unsigned r = filter_no_genomic_support(fusions, viral); cout << "STAGE no_genomic_support " << r << endl; dump_filters();
			r = recover_genomic_support(fusions); cout << "STAGE genomic_support " << r << endl; dump_filters();
			assign_confidence(fusions, cov); cout << "STAGE confidence2 0" << endl; dump_confidence();
		} else {
			exon_annotation_t eann;
			for (auto& e : ein) {
				exon_annotation_record_t x; x.gene = gmap[e.gene]; x.contig = x.gene->contig; x.start = e.start; x.end = e.end; x.strand = x.gene->strand; x.transcript = NULL;
				x.previous_exon = e.prev ? &dummy_exon : NULL; x.next_exon = e.next ? &dummy_exon : NULL; x.coding_region_start = e.cs; x.coding_region_end = e.ce;
				eann.push_back(x);
			}
			exon_annotation_index_t eidx; make_annotation_index(eann, eidx);
			const char k = stoi(P("k")); kmer_indices_t kidx; make_kmer_index(fusions, assembly, stoi(P("padding")), k, kidx);
			for (auto& q : kq) {
				istringstream is(q); int c; string km; is >> c >> km; cout << "KR " << c << " " << km << " =";
				if (c < (int) kidx.size()) { auto h = kidx[c].find(kmer_to_int(km, 0, k)); if (h != kidx[c].end()) for (int p : h->second) cout << " " << p; }
				cout << endl;
			}
			unsigned r = filter_mismappers(fusions, kidx, k, assembly, eidx, stof(P("frac")), stoi(P("gap")));
			cout << "STAGE mismappers " << r << endl;
			for (auto& f : fus) { const fusion_t& fu = byid[f.id]->second; cout << "M " << f.id << " " << fname(fu.filter) << " " << fu.split_reads1 << " " << fu.split_reads2 << " " << fu.discordant_mates << endl; }
			for (auto& f : fin) cout << "F " << f.name << " " << fname(ca[f.name].filter) << endl;
		}
		cout << "ENDCASE" << endl;
		par.clear(); cname.clear(); clen.clear(); seq.clear(); gin.clear(); ein.clear(); fin.clear(); fus.clear(); bpl.clear(); kq.clear(); viral_in.clear(); cv.clear(); have = false;
	};
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag == "CASE") { flush_case(); have = true; is >> kind; }
		else if (tag == "PAR") { string k, v; is >> k >> v; par[k] = v; }
		else if (tag == "CONTIG") { int i, l; string n; is >> i >> n >> l; cname[i] = n; clen[i] = l; }
		else if (tag == "SEQ") { int i; string s; is >> i >> s; seq[i] = s; }
		else if (tag == "VIRAL") { int c; while (is >> c) viral_in.push_back(c); }
		else if (tag == "CV") { vector<int> v(4); for (auto& x : v) is >> x; cv.push_back(v); }
		else if (tag == "GENE") { GeneIn g; is >> g.id >> g.contig >> g.start >> g.end >> g.fwd >> g.coding >> g.dummy; gin.push_back(g); }
		else if (tag == "EXON") { ExonIn e; is >> e.gene >> e.start >> e.end >> e.prev >> e.next >> e.cs >> e.ce; ein.push_back(e); }
		else if (tag == "BP") { string l = line.size() > 3 ? line.substr(3) : ""; if (l.size() >= 4 && l.substr(l.size() - 4) == "<CR>") l = l.substr(0, l.size() - 4) + "\r"; bpl.push_back(l); }
		else if (tag == "KQ") kq.push_back(line.substr(3));
		else if (tag == "FRAG") { FragIn f; int n; is >> f.name >> f.filter >> n; for (int i = 0; i < n; i++) { AlnIn a; int ng; is >> a.contig >> a.start >> a.end >> a.fwd >> a.cigar >> a.seq >> ng; for (int j = 0; j < ng; j++) { int g; is >> g; a.genes.push_back(g); } f.alns.push_back(a); } fin.push_back(f); }
		else if (tag == "FUS") {
			FusIn f; is >> f.id >> f.g1 >> f.g2 >> f.c1 >> f.c2 >> f.bp1 >> f.bp2 >> f.d1 >> f.d2 >> f.s1 >> f.s2 >> f.disc >> f.sp1 >> f.sp2 >> f.ex1 >> f.ex2 >> f.filter >> f.ev >> f.cl1 >> f.cl2 >> f.n1 >> f.n2 >> f.nd;
			string t; int mode = 0; while (is >> t) { if (t == "L1") mode = 1; else if (t == "L2") mode = 2; else if (t == "LD") mode = 3; else (mode == 1 ? f.l1 : mode == 2 ? f.l2 : f.ld).push_back(t); }
			fus.push_back(f);
		}
	}
	flush_case();
}
