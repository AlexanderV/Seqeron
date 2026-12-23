// B23 WP17 (A2-1, A2-7): from chimeric alignments to events, oracle of Arriba v2.5.1 (suhrig/arriba 02bfd7d). Builds a random GTF file and random fragments and runs the UNMODIFIED code of source/ in the
// order of main(): read_annotation_gtf, make_annotation_index, mark_multimappers, detect_strandedness, assign_strands_from_strandedness, the annotation of the alignments (main() itself), filter_duplicates,
// estimate_fragment_length, filter_proximal_read_through, filter_low_entropy, find_fusions, filter_marginal_read_through; and get_spliced_distance and calculate_intronic_fraction. Built and run by run17.sh.
// Usage: harness17 <first case> <number of cases> <temporary directory> > cases.txt
//   CONTIG name length (0: not in the assembly) | GTF line | GENE id contig start end forward coding dummy exonic_length name (again for the dummy genes, after the annotation of the alignments) |
//   EXON gene start end has_previous next_start coding_start coding_end | FRAG name single_end duplicate n (contig start end forward first_in_pair cigar sequence)*n | MULTI count bits | STRANDED value |
//   ANN fragment (exonic strand(0 1 -) genes(,))*n | FSTAGE name remaining (fragment:filter)* | LENGTH n found mean stddev read_length (estimate_fragment_length on n fragments, the case's repeated) |
//   PAR name value | SWAP bits | FOUND remaining | FUS gene1 gene2 contig1 contig2 breakpoint1 breakpoint2 upstream1 upstream2 split_reads1 split_reads2 discordant_mates spliced1 spliced2 exonic1 exonic2
//   anchor1 anchor2 filter transcript_start ambiguous strand1 strand2 strands_ambiguous, in the iteration order of fusions_t | LIST split_read1_list / split_read2_list / discordant_mate_list |
//   COV contig level (coverage of window w is w % 3 * level) | MARGINAL remaining bits | SD contig position1 position2 gene distance | IF intronic fractions of the genes that are not dummies
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "read_stats.hpp"
#include "read_chimeric_alignments.hpp"
#include "filter_duplicates.hpp"
#include "filter_proximal_read_through.hpp"
#include "filter_low_entropy.hpp"
#include "filter_marginal_read_through.hpp"
#include "fusions.hpp"
using namespace std;

// Arriba keeps the genes and exons of an alignment in the order of their addresses. Here an address is never used twice and the next one is always higher: the order is that of the creation (file order),
// which is what a fresh heap gives, but without its accidents.
static char* arena; static size_t used;
void* operator new(size_t n) {
	const size_t size = (size_t) 1 << 36;
	if (!arena && (arena = (char*) mmap(NULL, size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0)) == (char*) MAP_FAILED) _exit(3);
	size_t at = (used + 15) & ~(size_t) 15; used = at + n; if (used > size) _exit(4); return arena + at;
}
void* operator new[](size_t n) { return operator new(n); }
void operator delete(void*) noexcept {}
void operator delete[](void*) noexcept {}
void operator delete(void*, size_t) noexcept {}
void operator delete[](void*, size_t) noexcept {}

#include "strands17.inc" // from read_chimeric_alignments.cpp: assign_strands_from_strandedness, mark_multimappers
float calculate_intronic_fraction(const gene_t gene, const exon_annotation_index_t& exon_annotation_index); // filter_end_to_end.cpp

static mt19937_64 rng;
static int R(int a, int b) { return a + (int) (rng() % (unsigned long) (b - a + 1)); } // inclusive
static bool P(double p) { return (rng() % 1000000) < p * 1000000; }
template <class T> static const T& pick(const vector<T>& v) { return v[R(0, v.size() - 1)]; }

struct model { string transcript, gene; int contig; bool forward; vector<pair<int,int>> exons; }; // 0-based

static void run(const int c, const string& tmp) {
	rng.seed(c * 7919 + 17);
	cout << "CASE " << c << "\n";

	// ---- contigs: 1, 2, 9 and the viral AC_1 are in the assembly, GL1 is only in the GTF file; AC_1 has no genes
	vector<string> names = {"1", "2", "9", "AC_1", "GL1"}; const int nc = names.size(); const bool dense = P(0.5); vector<int> length(nc);
	contigs_t contigs; assembly_t assembly; vector<string> original_contig_names;
	for (int i = 0; i < nc; i++) {
		length[i] = i == 3 ? P(0.5) ? R(20000, 60000) : R(3000, 6000) : dense ? R(8000, 20000) : R(30000, 90000);
		if (i < nc - 1) { contigs[names[i]] = i; assembly[i] = string(length[i], 'A'); original_contig_names.push_back(names[i]); }
		cout << "CONTIG " << (P(0.3) ? "chr" : "") << names[i] << " " << (i < nc - 1 ? length[i] : 0) << "\n";
	}

	// ---- GTF file
	vector<model> models; vector<string> gtf; int genes = 0, transcripts = 0; const bool ensembl = P(0.5); const int order = R(0, 3);
	const int max_exons = P(0.2) ? 1 : dense ? 4 : 7; int dropped = 0; set<string> shared;
	// ENST00000404796: Arriba drops this transcript of the forward strand of contig 9 (here it is in one gene only, because Arriba updates the bounds of only one gene); on the reverse strand it occurs in several
	// genes, but once in each, because std::sort does not define the order of equal exons
	vector<pair<pair<int,int>,string>> sortable;
	auto line = [&](int contig, const char* feature, int start, int end, bool forward, const string& g, const string& t, const string& name) {
		ostringstream o; o << (contig % 2 && P(0.5) ? "chr" : "") << names[contig] << "\tx\t" << feature << "\t" << start + 1 << "\t" << end + 1 << "\t.\t" << (forward ? "+" : "-") << "\t.\tgene_id \"" << g << "\"; ";
		if (!t.empty()) o << "transcript_id \"" << t << "\"; "; if (!name.empty()) o << "gene_name \"" << name << "\";";
		gtf.push_back(o.str()); sortable.push_back({{contig, start}, o.str()});
	};
	for (int i = 0; i < nc; i++) {
		if (i == 3) continue;
		int pos = R(200, dense ? 1500 : 12000); int here = 0;
		while (here == 0 || pos < length[i] - 1000) {
			bool forward = P(0.5); string g = (ensembl ? "ENSG" : "g") + to_string(genes), name = "N" + to_string(genes); genes++;
			vector<pair<int,int>> ex; int p = pos, n = R(1, max_exons);
			for (int e = 0; e < n; e++) { int l = P(0.1) ? R(1, 6) : R(20, dense ? 120 : 300); ex.push_back({p, p + l - 1}); p += l + (P(0.1) ? R(1, 5) : R(30, dense ? 400 : 2500)); }
			line(i, "gene", ex[0].first, ex.back().second, forward, g, "", name);
			bool coding = P(0.7), named = P(0.9); int nt = R(1, 4);
			if (P(0.1)) forward = !forward; // the same identifier on both strands: two genes
			for (int t = 0; t < nt; t++) {
				model m; m.gene = g; m.contig = i; m.forward = P(0.03) ? !forward : forward; m.transcript = i == 2 && P(0.05) && (m.forward ? dropped++ == 0 : shared.insert(g).second) ? "ENST00000404796.1" : (ensembl ? "ENST" : "t") + to_string(transcripts) + (ensembl && P(0.5) ? ".2" : ""); transcripts++;
				for (size_t e = 0; e < ex.size(); e++) if (t == 0 || P(0.7)) { auto x = ex[e]; if (t > 0 && P(0.3)) x.second = max(x.first, x.second - R(0, 30)); if (t > 0 && P(0.3)) x.first = min(x.second, x.first + R(0, 20)); m.exons.push_back(x); }
				if (m.exons.empty()) m.exons.push_back(ex[0]);
				models.push_back(m); vector<pair<int,int>> written = m.exons; if (!m.forward && P(0.8)) reverse(written.begin(), written.end());
				string gene_version = g + (ensembl && P(0.3) ? ".1" : "");
				line(i, "transcript", m.exons[0].first, m.exons.back().second, m.forward, gene_version, m.transcript, named ? name : "");
				for (auto& x : written) line(i, "exon", x.first, x.second, m.forward, gene_version, m.transcript, named ? name : "");
				if (coding && P(0.8)) { int cs = P(0.3) ? m.exons[0].first : R(m.exons[0].first, m.exons[0].second), ce = P(0.3) ? m.exons.back().second : R(m.exons.back().first, m.exons.back().second); if (cs <= ce) for (auto& x : written) if (cs <= x.second && ce >= x.first) line(i, "CDS", max(cs, x.first), min(ce, x.second), m.forward, gene_version, m.transcript, named ? name : ""); }
			}
			here++; int end = ex.back().second;
			if (i == 4 && P(0.3)) { string far = "far" + to_string(genes++); line(i, "exon", pos, pos + 50, true, far, "t" + far, far); line(i, "exon", pos + 3100000, pos + 3100050, true, far, "t" + far, far); } // more than 3 Mb: ignored
			if (i < 3 && P(0.05)) { string beyond = "beyond" + to_string(genes++); line(i, "exon", length[i] - 50, length[i] + R(-1, 1), true, beyond, "t" + beyond, beyond); } // reaches the end of the contig (ignored) or not
			if (P(0.25)) pos = max(1, end - R(0, end - pos)); else if (P(0.2)) pos = end + R(1, 3); else pos = end + (dense ? R(20, 1500) : R(100, 25000));
		}
	}
	if (order == 1) { stable_sort(sortable.begin(), sortable.end(), [](const pair<pair<int,int>,string>& a, const pair<pair<int,int>,string>& b) { return a.first < b.first; }); gtf.clear(); for (auto& s : sortable) gtf.push_back(s.second); } // coordinate-sorted: the exons of genes interleave
	{ ofstream o(tmp + "/genes.gtf"); for (auto& l : gtf) { o << l << "\n"; cout << "GTF " << l << "\n"; } }
	gene_annotation_t gene_annotation; transcript_annotation_t transcript_annotation; exon_annotation_t exon_annotation; unordered_map<string,gene_t> gene_names;
	read_annotation_gtf(tmp + "/genes.gtf", DEFAULT_GTF_FEATURES, contigs, original_contig_names, assembly, gene_annotation, transcript_annotation, exon_annotation, gene_names);
	exon_annotation_index_t exon_annotation_index; make_annotation_index(exon_annotation, exon_annotation_index);
	gene_annotation_index_t gene_annotation_index; make_annotation_index(gene_annotation, gene_annotation_index);
	gene_annotation_index.resize(contigs.size()); exon_annotation_index.resize(contigs.size());
	{ gene_t previous = NULL; for (auto& g : gene_annotation) { if (&g <= previous) { cerr << "addresses\n"; _exit(5); } previous = &g; } }

	// ---- fragments
	const bool many = P(0.15), single = P(0.15); const int rl = R(12, 40); chimeric_alignments_t chimeric_alignments; int number = 0; vector<pair<int,int>> sites; vector<vector<int>> junctions;
	const double strandedness = pick(vector<double>{0, 0.02, 0.05, 0.5, 0.95, 0.96, 0.98, 1}), typical = pick(vector<double>{0, 0.5, 0.95});
	auto site = [&](int& contig, int& position) {
		if (!sites.empty() && P(0.35)) { contig = pick(sites).first; for (int k = 0; k < 20; k++) { auto s = pick(sites); if (s.first == contig) { position = s.second + (P(0.5) ? 0 : P(0.2) ? (P(0.5) ? 1 : -1) * R(9999, 10001) : R(-4, 4)); return; } } }
		const model& m = pick(models);
		if (P(0.45)) { contig = m.contig; auto e = pick(m.exons); position = (P(0.5) ? e.first : e.second) + (P(0.6) ? 0 : R(-5, 5)); }
		else if (P(0.3)) { contig = m.contig; position = P(0.5) ? m.exons[0].first - R(0, 3) : m.exons.back().second + R(0, 3); }
		else if (P(0.3)) { contig = m.contig; position = R(m.exons[0].first, m.exons.back().second); }
		else { contig = P(0.2) ? 3 : R(0, 2); position = R(0, length[contig] - 1); }
		if (P(0.15)) position += (P(0.5) ? 1 : -1) * (P(0.5) ? 10000 : R(9990, 10010));
	};
	// aligns `len` bases from `pos` on in direction +1/-1, along a transcript if there is one
	auto walk = [&](int contig, int pos, int dir, int len, alignment_t& a) {
		const model* m = NULL; for (int k = 0; k < 6 && !m; k++) { const model& x = pick(models); if (x.contig == contig && pos >= x.exons[0].first - 3 && pos <= x.exons.back().second + 3) m = &x; }
		vector<pair<int,int>> blocks; int p = pos, rem = len; vector<int> between;
		while (rem > 0) {
			int room = rem, next = -1, op = BAM_CREF_SKIP;
			if (m && P(0.9)) for (size_t e = 0; e < m->exons.size(); e++) if (p >= m->exons[e].first && p <= m->exons[e].second) {
				if (dir > 0 && e + 1 < m->exons.size()) { room = m->exons[e].second - p + 1; next = m->exons[e + 1].first; }
				if (dir < 0 && e > 0) { room = p - m->exons[e].first + 1; next = m->exons[e - 1].second; }
				if (P(0.08)) room = max(1, room + R(-2, 2));
			}
			if (next < 0 && rem > 3 && P(0.08)) { room = R(1, rem - 1); op = P(0.5) ? BAM_CDEL : BAM_CREF_SKIP; next = p + dir * (room + R(1, op == BAM_CDEL ? 6 : P(0.2) ? 25000 : 3000)); }
			int l = min(room, rem); if (dir > 0) blocks.push_back({p, p + l - 1}); else blocks.insert(blocks.begin(), {p - l + 1, p});
			rem -= l; if (rem > 0) { if (dir > 0) between.push_back(op); else between.insert(between.begin(), op); p = next; }
		}
		if (blocks[0].first < 0) return false;
		a.contig = contig; a.start = blocks[0].first; a.end = blocks.back().second; a.cigar.clear();
		for (size_t i = 0; i < blocks.size(); i++) { if (i && blocks[i].first > blocks[i-1].second + 1) a.cigar.push_back(bam_cigar_gen(blocks[i].first - blocks[i-1].second - 1, between[i-1])); int l = blocks[i].second - blocks[i].first + 1; if (l > 4 && P(0.05)) { a.cigar.push_back(bam_cigar_gen(l - 2, BAM_CMATCH)); a.cigar.push_back(bam_cigar_gen(1, BAM_CINS)); a.cigar.push_back(bam_cigar_gen(2, BAM_CMATCH)); } else a.cigar.push_back(bam_cigar_gen(l, P(0.05) ? P(0.5) ? BAM_CEQUAL : BAM_CDIFF : BAM_CMATCH)); }
		return true;
	};
	auto bases = [&](int n) { string s; if (many && P(0.8)) return s; string u; int k = P(0.25) ? R(1, 3) : n; for (int i = 0; i < k; i++) u += "ACGTN"[P(0.03) ? 4 : R(0, 3)]; for (int i = 0; i < n; i++) s += P(0.03) ? "ACGT"[R(0, 3)] : u[i % k]; return s; };
	auto clip = [&](alignment_t& a, bool front, int n, int op) { if (front) { a.cigar.insert(a.cigar.begin(), bam_cigar_gen(n, op)); } else a.cigar.push_back(bam_cigar_gen(n, op)); };
	int wanted = many ? R(140, 260) : R(10, 45);
	for (int tries = 0; number < wanted && tries < 20 * wanted; tries++) {
		mates_t m; m.duplicate = P(0.05); int c1, p1, c2, p2; site(c1, p1); site(c2, p2); bool up1 = P(0.5), up2 = P(0.5);
		if (P(0.35)) { c2 = c1; if (P(0.6)) p2 = p1 + R(-600, 600); if (P(0.5)) { up1 = false; up2 = true; if (p1 > p2) swap(p1, p2); } } // proximal; deletion or read-through
		if (!junctions.empty() && P(0.25)) { auto j = pick(junctions); c1 = j[0]; c2 = j[2]; up1 = j[4]; up2 = j[5]; p1 = j[1] + (P(0.5) ? 0 : R(-3, 3)); p2 = j[3] + (P(0.5) ? 0 : R(-3, 3)); } // another read of the same junction
		if (many && P(0.95)) { // spliced, for detect_strandedness
			const model* x = &pick(models); for (int k = 0; k < 20 && x->exons.size() < 2; k++) x = &pick(models); int n = x->exons.size(), e = R(0, max(0, n - 2)); up1 = P(0.5); up2 = !up1; c1 = c2 = x->contig; auto f = pick(x->exons);
			p1 = up1 ? x->exons[min(e + 1, n - 1)].first : x->exons[e].second; p2 = up2 ? f.first : f.second;
		}
		if (p1 < 0 || p2 < 0) continue;
		if (P(0.65) || many) { // split read
			int a = R(3, rl - 3); alignment_t e, s, u;
			if (!walk(c1, p1, up1 ? 1 : -1, rl - a, s) || !walk(c2, p2, up2 ? 1 : -1, a, u)) continue;
			s.strand = up1 ? FORWARD : REVERSE; u.strand = up2 ? REVERSE : FORWARD; clip(s, up1, a, BAM_CSOFT_CLIP); clip(u, up2, rl - a, P(0.5) ? BAM_CSOFT_CLIP : BAM_CHARD_CLIP);
			if (P(0.05)) clip(s, !up1, R(1, 4), BAM_CSOFT_CLIP); if (P(0.05)) clip(u, true, R(1, 4), BAM_CHARD_CLIP);
			s.sequence = bases(rl); m.single_end = single;
			if (single) { e = s; e.strand = complement_strand(s.strand); e.first_in_pair = P(0.5); }
			else {
				int offset = P(0.1) ? R(500, 16000) : P(0.3) ? 0 : R(0, 150); int q = p1 + (up1 ? offset : -offset); if (P(0.5)) { alignment_t skipped; if (offset > 0) { if (!walk(c1, p1, up1 ? 1 : -1, min(offset, 1500), skipped)) continue; q = up1 ? skipped.end : skipped.start; } }
				if (q < 0 || !walk(c1, q, up1 ? 1 : -1, rl, e)) continue;
				e.strand = up1 ? REVERSE : FORWARD; e.sequence = bases(rl); e.first_in_pair = P(0.5); if (P(0.1)) clip(e, P(0.5), R(1, 5), BAM_CSOFT_CLIP);
				if (many) { gene_set_t g; get_annotation_by_coordinate(s.contig, s.start, s.end, g, gene_annotation_index); if (!g.empty()) { bool match = P(strandedness); e.first_in_pair = (e.strand == g[0]->strand) == match; } }
			}
			s.first_in_pair = u.first_in_pair = !e.first_in_pair; u.supplementary = true; m.push_back(e); m.push_back(s); m.push_back(u);
			if (P(0.8)) { sites.push_back({c1, p1}); sites.push_back({c2, p2}); junctions.push_back({c1, p1, c2, p2, up1, up2}); }
		} else { // discordant mates
			for (int w = 0; w < 2; w++) { alignment_t e; int offset = P(0.3) ? 0 : R(0, 60); bool up = w ? up2 : up1; int q = (w ? p2 : p1) + (up ? offset : -offset); if (q < 0 || !walk(w ? c2 : c1, q, up ? 1 : -1, rl, e)) break; e.strand = up ? REVERSE : FORWARD; e.sequence = bases(rl); e.first_in_pair = w == 0; if (P(0.1)) clip(e, P(0.5), R(1, 5), BAM_CSOFT_CLIP); m.push_back(e); }
			if (m.size() < 2) continue;
			if (P(0.5)) swap(m[0], m[1]);
		}
		char id[20]; sprintf(id, "r%d", number++); string name = id; if (P(0.7)) name += ",1";
		chimeric_alignments[name] = m;
		if (P(0.15)) { mates_t m2 = m; int shift = R(-300, 300); bool ok = true; for (auto& a : m2) { a.start += shift; a.end += shift; ok &= a.start >= 0; } if (ok) chimeric_alignments[string(id) + ",2"] = m2; if (P(0.3)) chimeric_alignments[string(id) + ",3"] = m; }
		for (int again = P(0.25) ? R(1, 6) : 0; again > 0; again--) { mates_t m3 = m; int shift = P(0.4) ? 0 : R(-3, 3); if (m3.size() == 3) m3[0].start += shift, m3[0].end += shift; else for (auto& a : m3) a.start += shift, a.end += shift; bool ok = true; for (auto& a : m3) ok &= a.start >= 0; if (ok) { sprintf(id, "r%d", number++); chimeric_alignments[id] = m3; } }
	}
	for (auto f = chimeric_alignments.begin(); f != chimeric_alignments.end();) { bool on_contig = true; for (auto& a : f->second) on_contig &= a.start >= 0 && a.end >= a.start && a.end < length[a.contig]; if (on_contig) ++f; else f = chimeric_alignments.erase(f); } // aligners do not write others; Arriba would read outside of the coverage
	unordered_map<string,int> fragment_index; vector<mates_t*> fragments;
	for (auto& f : chimeric_alignments) {
		fragment_index[f.first] = fragments.size(); fragments.push_back(&f.second);
		cout << "FRAG " << f.first << " " << f.second.single_end << " " << f.second.duplicate << " " << f.second.size();
		for (auto& a : f.second) { cout << " " << a.contig << " " << a.start << " " << a.end << " " << (a.strand == FORWARD) << " " << a.first_in_pair << " "; for (auto o : a.cigar) cout << bam_cigar_oplen(o) << "MIDNSHP=X"[bam_cigar_op(o)]; cout << " " << (a.sequence.empty() ? "*" : a.sequence); }
		cout << "\n";
	}

	// ---- the stages
	cout << "MULTI " << mark_multimappers(chimeric_alignments) << " "; for (auto f : fragments) cout << f->multimapper; cout << "\n";
	strandedness_t detected = detect_strandedness(chimeric_alignments, gene_annotation_index, exon_annotation_index); cout << "STRANDED " << (int) detected << "\n";
	if (detected == STRANDEDNESS_NO && P(0.4)) detected = P(0.5) ? STRANDEDNESS_YES : STRANDEDNESS_REVERSE; // as with -s yes / -s reverse
	cout << "PAR strandedness " << (int) detected << "\n";
	assign_strands_from_strandedness(chimeric_alignments, detected);
	const size_t known = gene_annotation.size();
	{

#include "annotate17.inc" // from arriba.cpp: exonic lengths, annotate_alignments, dummy genes, gene ids

	}
	for (auto& g : gene_annotation) cout << "GENE " << g.id << " " << g.contig << " " << g.start << " " << g.end << " " << (g.strand == FORWARD) << " " << g.is_protein_coding << " " << g.is_dummy << " " << g.exonic_length << " " << (g.name.empty() ? "-" : g.name) << "\n";
	for (auto& e : exon_annotation) cout << "EXON " << e.gene->id << " " << e.start << " " << e.end << " " << (e.previous_exon != NULL) << " " << (e.next_exon ? e.next_exon->start : -1) << " " << e.coding_region_start << " " << e.coding_region_end << "\n";
	for (size_t i = 0; i < fragments.size(); i++) { cout << "ANN " << i; for (auto& a : *fragments[i]) { cout << " " << a.exonic << " " << (a.predicted_strand_ambiguous ? "-" : a.predicted_strand == FORWARD ? "1" : "0") << " "; for (size_t k = 0; k < a.genes.size(); k++) cout << (k ? "," : "") << a.genes[k]->id; } cout << "\n"; }

	vector<int> filters(fragments.size(), 0);
	auto FS = [&](const char* name, unsigned remaining) { cout << "FSTAGE " << name << " " << remaining; for (size_t i = 0; i < fragments.size(); i++) if (fragments[i]->filter != filters[i]) { filters[i] = fragments[i]->filter; cout << " " << i << ":" << filters[i]; } cout << "\n"; };
	FS("duplicates", filter_duplicates(chimeric_alignments, false));
	{ // estimate_fragment_length needs 10000 split reads: the case's fragments are repeated
		size_t split = 0; for (auto f : fragments) split += f->size() == 3 && f->filter == FILTER_none;
		size_t n = P(0.3) || split == 0 || split * 4 < fragments.size() || c % 5 ? fragments.size() : fragments.size() * (R(9900, 13000) / split + 1); if (n > fragments.size() && P(0.2)) n = fragments.size() * (101500 / split);
		chimeric_alignments_t repeated; for (size_t i = 0; i < n; i++) { char id[20]; sprintf(id, "%09zu", i); repeated.insert(repeated.end(), make_pair(string(id), *fragments[i % fragments.size()])); }
		float mean = 0, stddev = 0, read_length = 0; bool found = estimate_fragment_length(repeated, mean, stddev, read_length, gene_annotation_index, exon_annotation_index);
		char text[100]; sprintf(text, "%.9g %.9g %.9g", mean, stddev, read_length); cout << "LENGTH " << n << " " << found << " " << (found ? text : "0 0 0") << "\n";
	}
	const int min_distance = P(0.5) ? 10000 : 100; cout << "PAR min_read_through_distance " << min_distance << "\n"; FS("read_through", filter_proximal_read_through(chimeric_alignments, min_distance));
	double discarded = P(0.3) ? 0 : P(0.5) ? 0.2 : 0.6; unsigned left = 0; for (auto f : fragments) { if (f->filter == FILTER_none && P(discarded)) f->filter = pick(vector<int>{FILTER_duplicates, FILTER_hairpin, FILTER_mismatches, FILTER_same_gene, FILTER_homopolymer}); left += f->filter == FILTER_none; }
	FS("random", left);
	const unsigned itd = P(0.7) ? 100 : 400; cout << "PAR max_itd_length " << itd << "\n"; FS("low_entropy", filter_low_entropy(chimeric_alignments, 3, 0.6, itd));

	const int max_mate_gap = R(0, 300), threshold = P(0.5) ? 300 : R(1, 4);
	cout << "PAR max_mate_gap " << max_mate_gap << "\nPAR subsampling_threshold " << threshold << "\n";
	vector<string> before; auto key = [](const alignment_t& a) { ostringstream o; o << a.contig << " " << a.start << " " << a.end << " " << a.strand << " " << a.first_in_pair; return o.str(); }; for (auto f : fragments) before.push_back(key((*f)[0]));
	fusions_t fusions; unsigned remaining = find_fusions(chimeric_alignments, fusions, exon_annotation_index, max_mate_gap, threshold);
	cout << "SWAP "; for (size_t i = 0; i < fragments.size(); i++) cout << (before[i] != key((*fragments[i])[0])); cout << "\nFOUND " << remaining << "\n";
	for (auto& x : fusions) {
		const fusion_t& f = x.second;
		cout << "FUS " << f.gene1->id << " " << f.gene2->id << " " << f.contig1 << " " << f.contig2 << " " << f.breakpoint1 << " " << f.breakpoint2 << " " << f.direction1 << " " << f.direction2 << " " << f.split_reads1 << " " << f.split_reads2 << " " << f.discordant_mates << " " << f.spliced1 << " " << f.spliced2 << " " << f.exonic1 << " " << f.exonic2 << " " << f.anchor_start1 << " " << f.anchor_start2 << " " << (int) f.filter << " " << f.transcript_start << " " << f.transcript_start_ambiguous << " " << f.predicted_strand1 << " " << f.predicted_strand2 << " " << f.predicted_strands_ambiguous << "\nLIST";
		for (auto& z : f.split_read1_list) cout << " " << fragment_index[z->first]; cout << " /"; for (auto& z : f.split_read2_list) cout << " " << fragment_index[z->first]; cout << " /"; for (auto& z : f.discordant_mate_list) cout << " " << fragment_index[z->first]; cout << "\n";
	}
	coverage_t coverage; coverage.resize(contigs, assembly);
	for (int i = 0; i < nc - 1; i++) { int level = P(0.3) ? 0 : R(5, 400); for (size_t w = 0; w < coverage.coverage[i].size(); w++) coverage.coverage[i][w] = w % 3 * level; cout << "COV " << i << " " << level << "\n"; }
	unsigned marginal = filter_marginal_read_through(fusions, coverage); cout << "MARGINAL " << marginal << " "; for (auto& f : fusions) cout << (f.second.filter == FILTER_marginal_read_through); cout << "\n";
	for (int k = 0; k < 25; k++) { const gene_annotation_record_t* g = &*next(gene_annotation.begin(), R(0, gene_annotation.size() - 1)); int a = R(max(0, g->start - 100), g->end + 100), b = R(max(0, g->start - 100), g->end + 100); if (P(0.4)) { const exon_annotation_record_t& e = *next(exon_annotation.begin(), R(0, exon_annotation.size() - 1)); g = e.gene; a = P(0.5) ? e.start : e.end; b = P(0.5) ? e.gene->end : R(max(0, g->start - 50), g->end + 50); } cout << "SD " << g->contig << " " << a << " " << b << " " << g->id << " " << get_spliced_distance(g->contig, a, b, (gene_t) g, exon_annotation_index) << "\n"; }
	cout << "IF"; size_t k = 0; for (auto& g : gene_annotation) if (k++ < known) { char b[40]; sprintf(b, "%.9g", calculate_intronic_fraction(&g, exon_annotation_index)); cout << " " << b; } cout << "\nENDCASE\n";
}

int main(int argc, char** argv) {
	for (int c = atoi(argv[1]); c < atoi(argv[1]) + atoi(argv[2]); c++) {
		cout.flush(); int child = fork(), status = 0;
		if (child == 0) { freopen("/dev/null", "w", stderr); run(c, argv[3]); cout.flush(); _exit(0); }
		waitpid(child, &status, 0); if (status != 0) { cerr << "case " << c << " failed: " << status << "\n"; return 1; }
	}
}
