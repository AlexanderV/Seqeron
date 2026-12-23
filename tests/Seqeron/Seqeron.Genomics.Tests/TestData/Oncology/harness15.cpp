// B23 WP15 (A2-14): chained oracle of Arriba v2.5.1 (suhrig/arriba 02bfd7d). Builds random genomes, annotations and chimeric fragments, runs the UNMODIFIED
// stages of source/ in the order of main() (arriba.cpp) and prints the initial state and what every stage changes. Built and run by run15.sh.
// Usage: chain15 <first case> <number of cases> <temporary directory> [small]
//   CONTIG id name length viral interesting | SEQ id sequence as in the (soft-masked) FastA file; the stages see what load_assembly makes of it | COV id value*windows.. |
//   FS / FE id bits | PAR name value | GENE id contig start end forward coding dummy exonic_length name | EXON gene start end previous next coding_start coding_end |
//   FRAG name multimapper duplicate n (contig start end forward cigar sequence exonic n_genes genes..)*n | FSTAGE name remaining (fragment:filter)* |
//   SWAP bits (find_fusions put the mates of the pair in the order of their coordinates) | FUS index gene1 gene2 contig1 contig2 breakpoint1 breakpoint2 upstream1 upstream2
//   split_reads1 split_reads2 discordant_mates spliced1 spliced2 exonic1 exonic2 anchor1 anchor2 filter transcript_start ambiguous strand1 strand2 strands_ambiguous |
//   LIST index split_read1_list / split_read2_list / discordant_mate_list (fragment indices) | SD spliced distances | IF intronic fractions | GS, BL, KF input lines |
//   ESTAGE name remaining, then S index filter split_reads1 split_reads2 discordant_mates evalue confidence genomic1 genomic2 for every event that changed and R (fragment:filter)* |
//   LEND like LIST, for the events whose lists differ from LIST after the last stage.
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "assembly.hpp"
#include "read_stats.hpp"
#include "fusions.hpp"
#include "filter_duplicates.hpp"
#include "filter_uninteresting_contigs.hpp"
#include "filter_viral_contigs.hpp"
#include "filter_low_coverage_viral_contigs.hpp"
#include "filter_top_expressed_viral_contigs.hpp"
#include "filter_proximal_read_through.hpp"
#include "filter_inconsistently_clipped.hpp"
#include "filter_homopolymer.hpp"
#include "filter_small_insert_size.hpp"
#include "filter_long_gap.hpp"
#include "filter_same_gene.hpp"
#include "filter_hairpin.hpp"
#include "filter_mismatches.hpp"
#include "filter_low_entropy.hpp"
#include "merge_adjacent_fusions.hpp"
#include "filter_multimappers.hpp"
#include "filter_relative_support.hpp"
#include "filter_non_coding_neighbors.hpp"
#include "filter_intragenic_both_exonic.hpp"
#include "filter_min_support.hpp"
#include "recover_internal_tandem_duplication.hpp"
#include "filter_both_intronic.hpp"
#include "filter_in_vitro.hpp"
#include "recover_both_spliced.hpp"
#include "select_best.hpp"
#include "filter_marginal_read_through.hpp"
#include "recover_many_spliced.hpp"
#include "filter_genomic_support.hpp"
#include "filter_short_anchor.hpp"
#include "filter_end_to_end.hpp"
#include "filter_no_coverage.hpp"
#include "filter_homologs.hpp"
#include "filter_mismappers.hpp"
#include "recover_isoforms.hpp"
#include "filter_blacklisted_ranges.hpp"
#include "recover_known_fusions.hpp"
using namespace std;

static mt19937_64 rng;
static int R(int a, int b) { return a + (int) (rng() % (unsigned long) (b - a + 1)); } // inclusive
static bool P(double p) { return (rng() % 1000000) < p * 1000000; }

float calculate_intronic_fraction(const gene_t gene, const exon_annotation_index_t& exon_annotation_index); // filter_end_to_end.cpp

struct transcript_model { gene_t gene; vector<pair<int,int>> exons; };
struct event_template { int contig1, breakpoint1; bool upstream1; int contig2, breakpoint2; bool upstream2; int fragments; double split_fraction, mutation_rate; };

int main(int argc, char** argv) {
	const int first_case = atoi(argv[1]), cases = atoi(argv[2]);
	const string tmp = argv[3];
	const bool small = argc > 4;
	const string interesting_contigs_option = "1 2 3 AC_*";
	for (int c = first_case; c < first_case + cases; c++) {
		rng.seed(c * 7919 + (small ? 29 : 13));
		cout << "CASE " << c << "\n";

		// ---- genome: three host contigs, three viral ones, one that is not interesting (load_assembly leaves it out)
		const vector<string> names = {"1", "2", "3", "AC_1", "AC_2", "AC_3", "GL1"};
		const int nc = names.size(), hosts = 3;
		vector<string> genome(nc); vector<int> clen(nc);
		for (int i = 0; i < nc; i++) {
			clen[i] = i < hosts ? (small ? R(13000, 17000) : R(60000, 90000)) : small ? R(700, 1200) : i == nc - 1 ? R(9000, 12000) : R(3000, 6000);
			string& s = genome[i]; s.reserve(clen[i]);
			for (int j = 0; j < clen[i]; j++) s += "ACGT"[rng() & 3];
			if (i == 4 && P(0.5)) for (int j = 0; j < min(clen[3], clen[4]); j++) if (P(0.97)) s[j] = genome[3][j]; // a related strain
			for (int k = 0; k < clen[i] / 900; k++) { // low complexity and N patches
				int p = R(0, clen[i] - 80), l = R(6, 60), ul = R(1, 3); string u;
				for (int q = 0; q < ul; q++) u += P(0.1) ? 'N' : "ACGT"[rng() & 3];
				for (int q = 0; q < l; q++) s[p + q] = u[q % ul];
			}
		}
		if (P(0.5)) { // a homologous copy of a stretch of contig 1 on contig 2
			int l = small ? 1500 : 6000, a = R(0, clen[0] - l), b = R(0, clen[1] - l);
			string copy = genome[0].substr(a, l); if (P(0.5)) copy = dna_to_reverse_complement(copy);
			for (int j = 0; j < l; j++) if (P(0.98)) genome[1][b + j] = copy[j];
		}
		// soft-masked FastA file -> load_assembly
		assembly_t assembly; contigs_t contigs; vector<string> original_contig_names;
		{
			ofstream fasta(tmp + "/genome.fa");
			for (int i = 0; i < nc; i++) {
				string masked = genome[i]; bool lower = P(0.5);
				for (int j = 0, next = R(20, 2000); j < clen[i]; j++) { if (j == next) { lower = !lower; next = j + R(20, 2000); } if (lower) masked[j] = tolower(masked[j]); }
				fasta << ">" << (P(0.3) ? "chr" : "") << names[i] << " description\n";
				for (int j = 0; j < clen[i]; j += 70) fasta << masked.substr(j, 70) << "\n";
				cout << "CONTIG " << i << " " << names[i] << " " << clen[i] << " " << (i >= hosts && i < nc - 1) << " " << (i < nc - 1) << "\n";
				if (i < nc - 1) cout << "SEQ " << i << " " << masked << "\n";
			}
		}
		load_assembly(assembly, tmp + "/genome.fa", contigs, original_contig_names, interesting_contigs_option);
		vector<bool> viral_contigs(nc), interesting_contigs(nc);
		for (int i = 0; i < nc; i++) { viral_contigs[i] = i >= hosts && i < nc - 1; interesting_contigs[i] = i < nc - 1; if (contigs.at(names[i]) != i || (assembly.count(i) && assembly[i] != genome[i])) { cerr << "bad assembly\n"; return 1; } }

		// ---- annotation
		gene_annotation_t gene_annotation; exon_annotation_t exon_annotation; transcript_annotation_t transcript_annotation;
		vector<transcript_model> transcripts; unordered_map<string,gene_t> gene_names; int number_of_genes = 0;
		const int max_intron = small ? 500 : 1500, max_exons = small ? 5 : 7;
		for (int i = 0; i < nc; i++) {
			if (i >= hosts && i < nc - 1) continue;
			int pos = R(300, small ? 1500 : 6000);
			while (pos < clen[i] - (small ? 3500 : 9000) || (i == nc - 1 && pos < clen[i] - 600)) {
				gene_annotation_record_t g; g.contig = i; g.start = pos; g.strand = P(0.5) ? FORWARD : REVERSE; g.exonic_length = 0; g.is_dummy = false; g.is_protein_coding = P(0.75); g.id = 0;
				int nex = i == nc - 1 ? 1 : R(1, max_exons); vector<pair<int,int>> ex; int p = pos;
				for (int e = 0; e < nex; e++) { int l = R(60, small ? 250 : 400); ex.push_back({p, p + l - 1}); p += l + R(80, max_intron); }
				g.end = ex.back().second; if (P(0.2)) g.end += R(20, 200);
				g.name = "G" + to_string(number_of_genes++); gene_annotation.push_back(g); gene_t gp = &gene_annotation.back(); gene_names[g.name] = gp;
				int nt = R(1, 3);
				for (int t = 0; t < nt; t++) {
					transcript_model tr; tr.gene = gp;
					for (size_t e = 0; e < ex.size(); e++) if (t == 0 || ex.size() == 1 || P(0.7)) { auto x = ex[e]; if (t > 0 && P(0.3)) x.second -= R(0, 30); if (t > 0 && P(0.3)) x.first += R(0, 20); tr.exons.push_back(x); }
					if (tr.exons.empty()) continue;
					transcripts.push_back(tr);
					int cs = -1, ce = -1;
					if (gp->is_protein_coding && (t == 0 || P(0.7))) { cs = P(0.2) ? tr.exons[0].first : tr.exons[0].first + R(0, 40); ce = P(0.2) ? tr.exons.back().second : tr.exons.back().second - R(0, 40); }
					transcript_annotation_record_t record; record.id = transcript_annotation.size(); record.name = "T"; record.first_exon = record.last_exon = NULL; record.coding_length = 0; transcript_annotation.push_back(record);
					exon_t previous = NULL;
					for (auto& x : tr.exons) {
						exon_annotation_record_t e; e.contig = i; e.start = x.first; e.end = x.second; e.strand = gp->strand; e.gene = gp; e.transcript = &transcript_annotation.back(); e.previous_exon = previous; e.next_exon = NULL;
						e.coding_region_start = e.coding_region_end = -1; if (cs != -1 && cs <= x.second && ce >= x.first) { e.coding_region_start = max(cs, x.first); e.coding_region_end = min(ce, x.second); }
						exon_annotation.push_back(e); if (previous) previous->next_exon = &exon_annotation.back(); previous = &exon_annotation.back();
					}
				}
				if (P(0.15)) pos = g.end - R(0, min(500, g.end - g.start)); else if (P(0.5)) pos = g.end + R(50, small ? 800 : 3000); else pos = g.end + R(small ? 800 : 3000, small ? 3000 : 16000);
			}
		}
		exon_annotation_index_t exon_annotation_index; make_annotation_index(exon_annotation, exon_annotation_index); if ((int) exon_annotation_index.size() < nc) exon_annotation_index.resize(nc);
		gene_annotation_index_t gene_annotation_index; make_annotation_index(gene_annotation, gene_annotation_index); if ((int) gene_annotation_index.size() < nc) gene_annotation_index.resize(nc);

		// ---- chimeric fragments
		const int rl = R(40, 80), edge = small ? 160 : 200; chimeric_alignments_t chimeric_alignments; int fragment_number = 0;
		const bool stranded = P(0.3);
		auto mutate = [&](string s, double rate) { for (auto& ch : s) if (P(rate)) ch = "ACGTN"[R(0, 4)]; return s; };
		// aligns `len` bases from `pos` on in direction +1/-1, spliced along the transcript
		auto walk = [&](int contig, int pos, int dir, int len, const transcript_model* tr, int& start, int& end, vector<uint32_t>& cig, string& s) -> bool {
			cig.clear(); s.clear(); vector<pair<int,int>> blocks; int p = pos, rem = len;
			while (rem > 0) {
				int room = rem, next = -1;
				if (tr) for (size_t e = 0; e < tr->exons.size(); e++) if (p >= tr->exons[e].first && p <= tr->exons[e].second) {
					if (dir > 0 && e + 1 < tr->exons.size()) { room = tr->exons[e].second - p + 1; next = tr->exons[e + 1].first; }
					if (dir < 0 && e > 0) { room = p - tr->exons[e].first + 1; next = tr->exons[e - 1].second; }
				}
				int l = min(room, rem); if (dir > 0) blocks.push_back({p, p + l - 1}); else blocks.insert(blocks.begin(), {p - l + 1, p});
				rem -= l; if (rem > 0) { if (next < 0) return false; p = next; }
			}
			if (blocks[0].first < 0 || blocks.back().second >= clen[contig]) return false;
			for (size_t i = 0; i < blocks.size(); i++) { if (i) cig.push_back(bam_cigar_gen(blocks[i].first - blocks[i-1].second - 1, BAM_CREF_SKIP)); cig.push_back(bam_cigar_gen(blocks[i].second - blocks[i].first + 1, BAM_CMATCH)); s += genome[contig].substr(blocks[i].first, blocks[i].second - blocks[i].first + 1); }
			start = blocks[0].first; end = blocks.back().second; return true;
		};
		auto transcript_at = [&](int contig, int pos) -> const transcript_model* { vector<const transcript_model*> v; for (auto& t : transcripts) if (t.gene->contig == contig) for (auto& e : t.exons) if (pos >= e.first && pos <= e.second) v.push_back(&t); return v.empty() ? NULL : v[R(0, v.size() - 1)]; };
		auto any_site = [&](int& contig, int& breakpoint, bool& upstream) {
			upstream = P(0.5); const transcript_model& t = transcripts[R(0, transcripts.size() - 1)];
			if (P(0.55)) { auto e = t.exons[R(0, t.exons.size() - 1)]; contig = t.gene->contig; breakpoint = upstream ? e.first : e.second; if (P(0.3)) breakpoint += R(-6, 6); }
			else if (P(0.5)) { contig = t.gene->contig; breakpoint = R(t.gene->start, t.gene->end); }
			else { contig = P(0.15) ? R(hosts, nc - 1) : R(0, hosts - 1); breakpoint = R(edge, clen[contig] - edge); }
		};
		vector<event_template> templates; int nt = small ? R(5, 12) : R(8, 30);
		for (int t = 0; t < nt; t++) {
			event_template x; bool itd = false; x.fragments = P(0.3) ? R(1, 2) : P(0.8) ? R(2, 12) : R(12, small ? 20 : 40); x.split_fraction = P(0.2) ? 0 : P(0.2) ? 1 : 0.6; x.mutation_rate = P(0.3) ? 0.05 : 0.004;
			if (P(0.4)) { // internal tandem duplication
				itd = true; const transcript_model& tr = transcripts[R(0, transcripts.size() - 1)]; auto e = tr.exons[R(0, tr.exons.size() - 1)]; x.contig1 = x.contig2 = tr.gene->contig; int len = R(10, 95);
				x.breakpoint1 = R(max(edge, e.first - 20), max(edge, e.second)); x.breakpoint2 = x.breakpoint1 + len - 1; x.upstream1 = true; x.upstream2 = false; x.fragments = R(4, small ? 20 : 30); x.split_fraction = 1; if (P(0.5)) x.mutation_rate = 0.08;
			} else {
				any_site(x.contig1, x.breakpoint1, x.upstream1);
				if (P(0.25)) { x.contig2 = x.contig1; x.breakpoint2 = min(clen[x.contig1] - edge, max(edge, x.breakpoint1 + R(-3000, 3000))); x.upstream2 = P(0.5); }
				else if (!templates.empty() && P(0.3)) { auto y = templates[R(0, templates.size() - 1)]; x.contig1 = y.contig1; x.breakpoint1 = y.breakpoint1 + R(-300, 300); x.upstream1 = y.upstream1; x.contig2 = y.contig2; x.breakpoint2 = y.breakpoint2 + R(-300, 300); x.upstream2 = y.upstream2; }
				else any_site(x.contig2, x.breakpoint2, x.upstream2);
			}
			if (x.breakpoint1 < 150 || x.breakpoint2 < 150 || x.breakpoint1 > clen[x.contig1] - 150 || x.breakpoint2 > clen[x.contig2] - 150) continue;
			templates.push_back(x);
			for (int neighbours = itd ? R(0, 3) : P(0.35); neighbours > 0; neighbours--) { // breakpoints a few bases away: merge_adjacent
				event_template y = x; int d = R(1, 6); y.breakpoint1 += d * (P(0.5) ? 1 : -1); y.breakpoint2 = x.breakpoint2 + (y.breakpoint1 - x.breakpoint1) * ((P(0.7) == (x.upstream1 == x.upstream2)) ? -1 : 1); if (itd && P(0.5)) y.breakpoint2 = x.breakpoint2 + R(-6, 6);
				if (itd && P(0.6)) y.mutation_rate = 0.08; y.fragments = R(1, 12); templates.push_back(y);
			}
		}
		auto put = [&](const mates_t& m, const string& name, int hi) { chimeric_alignments[name + "," + to_string(hi)] = m; };
		for (auto& x : templates) for (int k = 0; k < x.fragments; k++) {
			mates_t m; m.duplicate = P(0.03);
			const transcript_model* t1 = P(0.8) ? transcript_at(x.contig1, x.breakpoint1) : NULL; const transcript_model* t2 = P(0.8) ? transcript_at(x.contig2, x.breakpoint2) : NULL;
			if (P(x.split_fraction)) { // split read: mate1, split read, supplementary alignment
				bool side1 = P(0.5); int cS = side1 ? x.contig1 : x.contig2, bS = side1 ? x.breakpoint1 : x.breakpoint2, cU = side1 ? x.contig2 : x.contig1, bU = side1 ? x.breakpoint2 : x.breakpoint1; bool upS = side1 ? x.upstream1 : x.upstream2, upU = side1 ? x.upstream2 : x.upstream1; const transcript_model* tS = side1 ? t1 : t2; const transcript_model* tU = side1 ? t2 : t1;
				int a = R(10, rl / 2 + 5), b = rl - a; alignment_t s, u, e; vector<uint32_t> cg; string sq, uq;
				if (!walk(cS, bS, upS ? 1 : -1, b, tS, s.start, s.end, cg, sq)) continue;
				s.contig = cS; s.strand = upS ? FORWARD : REVERSE; for (auto o : cg) s.cigar.push_back(o);
				if (upS) s.cigar.insert(s.cigar.begin(), bam_cigar_gen(a, BAM_CSOFT_CLIP)); else s.cigar.push_back(bam_cigar_gen(a, BAM_CSOFT_CLIP));
				if (!walk(cU, bU, upU ? 1 : -1, a, tU, u.start, u.end, cg, uq)) continue;
				u.contig = cU; u.strand = upU ? REVERSE : FORWARD; for (auto o : cg) u.cigar.push_back(o); int cl = P(0.5) ? BAM_CSOFT_CLIP : BAM_CHARD_CLIP;
				if (upU) u.cigar.insert(u.cigar.begin(), bam_cigar_gen(b, cl)); else u.cigar.push_back(bam_cigar_gen(b, cl));
				string us = (u.strand == s.strand) ? uq : dna_to_reverse_complement(uq);
				s.sequence = mutate(upS ? us + sq : sq + us, x.mutation_rate); u.supplementary = true;
				int off = R(0, 120), mp = bS, q1, q2; vector<uint32_t> ignored; string ds;
				if (off > 0) { if (!walk(cS, bS, upS ? 1 : -1, off + 1, tS, q1, q2, ignored, ds)) continue; mp = upS ? q2 : q1; }
				if (!walk(cS, mp, upS ? 1 : -1, rl, tS, e.start, e.end, cg, ds)) continue;
				for (auto o : cg) e.cigar.push_back(o);
				e.contig = cS; e.strand = upS ? REVERSE : FORWARD; e.sequence = mutate(ds, x.mutation_rate); e.first_in_pair = P(0.5); s.first_in_pair = !e.first_in_pair; u.first_in_pair = s.first_in_pair;
				if (P(0.1) && e.cigar.size() == 1) { int q = R(3, 12); e.cigar[0] = bam_cigar_gen(rl - q, BAM_CMATCH); if (P(0.5)) { e.cigar.insert(e.cigar.begin(), bam_cigar_gen(q, BAM_CSOFT_CLIP)); e.start += q; } else { e.cigar.push_back(bam_cigar_gen(q, BAM_CSOFT_CLIP)); e.end -= q; } }
				if (P(0.1)) for (auto* z : {&s, &e}) for (auto& o : z->cigar) if (bam_cigar_op(o) == BAM_CMATCH) o = bam_cigar_gen(bam_cigar_oplen(o), P(0.5) ? BAM_CEQUAL : BAM_CDIFF);
				m.push_back(e); m.push_back(s); m.push_back(u);
			} else { // discordant mates
				bool ok = true;
				for (int w = 0; w < 2 && ok; w++) {
					int ct = w ? x.contig2 : x.contig1, bp = w ? x.breakpoint2 : x.breakpoint1, off = R(0, 100), q1, q2, mp = bp; bool up = w ? x.upstream2 : x.upstream1; const transcript_model* tr = w ? t2 : t1; vector<uint32_t> cg; string ds; alignment_t e;
					if (off > 0) { ok = walk(ct, bp, up ? 1 : -1, off + 1, tr, q1, q2, cg, ds); if (!ok) break; mp = up ? q2 : q1; }
					ok = walk(ct, mp, up ? 1 : -1, rl, tr, e.start, e.end, cg, ds); if (!ok) break;
					for (auto o : cg) e.cigar.push_back(o);
					e.contig = ct; e.strand = up ? REVERSE : FORWARD; e.sequence = mutate(ds, x.mutation_rate); e.first_in_pair = w == 0; m.push_back(e);
				}
				if (!ok) continue;
				if (P(0.5)) swap(m[0], m[1]);
			}
			string name = "r" + to_string(fragment_number++); put(m, name, 1);
			if (P(0.12)) { // multi-mapping read: a second, shifted alignment
				mates_t m2 = m; int shift = R(-3, 3) * R(1, 400); bool ok = shift != 0;
				for (auto& al : m2) { if (al.contig == m2.back().contig) { al.start += shift; al.end += shift; } if (al.start < 100 || al.end > clen[al.contig] - 100) ok = false; }
				if (ok) put(m2, name, 2);
			}
			if (P(0.05)) { mates_t m3 = m; m3.duplicate = P(0.5); put(m3, "r" + to_string(fragment_number++), 1); }
		}
		if (chimeric_alignments.empty()) { cout << "ENDCASE\n"; continue; }
		for (auto it = chimeric_alignments.begin(); next(it) != chimeric_alignments.end(); ++it) if (strip_hi_tag_from_read_name(it->first) == strip_hi_tag_from_read_name(next(it)->first)) it->second.multimapper = next(it)->second.multimapper = true;
		if (stranded) for (auto& f : chimeric_alignments) for (auto& a : f.second) { a.predicted_strand = complement_strand_if(a.strand, a.first_in_pair); a.predicted_strand_ambiguous = false; }

#include "annotate15.inc" // from arriba.cpp: exonic lengths, annotate_alignments, dummy genes, gene ids

		coverage_t coverage; coverage.resize(contigs, assembly); vector<vector<int>> dummy;
		for (int i = 0; i < nc; i++) { int level = R(0, 60); for (size_t j = 0; j < coverage.coverage[i].size(); j++) { if (P(0.03)) level = P(0.3) ? 0 : R(0, P(0.1) ? 3000 : 80); coverage.coverage[i][j] = level; coverage.fragment_starts[i][j] = level > 0 && P(0.6); coverage.fragment_ends[i][j] = level > 0 && P(0.6); } }
		vector<unsigned long int> mapped_viral_reads(nc); for (int i = hosts; i < nc - 1; i++) mapped_viral_reads[i] = P(0.2) ? 0 : R(1, 2000);
		const int max_mate_gap = R(0, 200), top_viral_contigs = P(0.5) ? 5 : 1; const float read_length_mean = rl; const unsigned long mapped_reads = P(0.5) ? 1000000 : 40000000;

		// ---- the initial state
		for (int i = 0; i < nc; i++) {
			cout << "COV " << i; const auto& v = coverage.coverage[i];
			for (size_t j = 0, k; j < v.size(); j = k) { for (k = j; k < v.size() && v[k] == v[j]; k++); cout << " " << v[j] << "*" << k - j; }
			cout << "\nFS " << i << " "; for (bool b : coverage.fragment_starts[i]) cout << b; cout << "\nFE " << i << " "; for (bool b : coverage.fragment_ends[i]) cout << b; cout << "\n";
		}
		cout << "PAR max_mate_gap " << max_mate_gap << "\nPAR read_length " << rl << "\nPAR mapped_reads " << mapped_reads << "\nPAR top_viral_contigs " << top_viral_contigs << "\n";
		for (int i = 0; i < nc; i++) cout << "PAR viral_reads" << i << " " << mapped_viral_reads[i] << "\n";
		for (auto& g : gene_annotation) cout << "GENE " << g.id << " " << g.contig << " " << g.start << " " << g.end << " " << (g.strand == FORWARD) << " " << g.is_protein_coding << " " << g.is_dummy << " " << g.exonic_length << " " << (g.name.empty() ? "-" : g.name) << "\n";
		for (auto& e : exon_annotation) cout << "EXON " << e.gene->id << " " << e.start << " " << e.end << " " << (e.previous_exon != NULL) << " " << (e.next_exon != NULL) << " " << e.coding_region_start << " " << e.coding_region_end << "\n";
		unordered_map<string,int> fragment_index; vector<mates_t*> fragments;
		for (auto& f : chimeric_alignments) {
			fragment_index[f.first] = fragments.size(); fragments.push_back(&f.second);
			cout << "FRAG " << f.first << " " << f.second.multimapper << " " << f.second.duplicate << " " << f.second.size();
			for (auto& a : f.second) { cout << " " << a.contig << " " << a.start << " " << a.end << " " << (a.strand == FORWARD) << " "; for (auto o : a.cigar) cout << bam_cigar_oplen(o) << "MIDNSHP=X"[bam_cigar_op(o)]; cout << " " << (a.sequence.empty() ? "*" : a.sequence) << " " << a.exonic << " " << a.genes.size(); for (auto g : a.genes) cout << " " << g->id; }
			cout << "\n";
		}

		// ---- read-level stages in the order of main()
		vector<int> fragment_filter(fragments.size(), 0);
		auto fragment_changes = [&]() { for (size_t i = 0; i < fragments.size(); i++) if (fragments[i]->filter != fragment_filter[i]) { fragment_filter[i] = fragments[i]->filter; cout << " " << i << ":" << fragment_filter[i]; } cout << "\n"; };
		auto FS = [&](const char* name, unsigned remaining) { cout << "FSTAGE " << name << " " << remaining; fragment_changes(); };
		FS("duplicates", filter_duplicates(chimeric_alignments, false));
		FS("uninteresting_contigs", filter_uninteresting_contigs(chimeric_alignments, interesting_contigs));
		FS("viral_contigs", filter_viral_contigs(chimeric_alignments, viral_contigs));
		FS("top_expressed_viral_contigs", filter_top_expressed_viral_contigs(chimeric_alignments, top_viral_contigs, viral_contigs, interesting_contigs, mapped_viral_reads, assembly));
		FS("low_coverage_viral_contigs", filter_low_coverage_viral_contigs(chimeric_alignments, coverage, viral_contigs, 0.05, 100));
		FS("read_through", filter_proximal_read_through(chimeric_alignments, 10000));
		FS("inconsistently_clipped", filter_inconsistently_clipped_mates(chimeric_alignments));
		FS("homopolymer", filter_homopolymer(chimeric_alignments, 6, exon_annotation_index));
		FS("small_insert_size", filter_small_insert_size(chimeric_alignments, 5));
		FS("long_gap", filter_long_gap(chimeric_alignments));
		FS("same_gene", filter_same_gene(chimeric_alignments, exon_annotation_index));
		FS("hairpin", filter_hairpin(chimeric_alignments, exon_annotation_index, max_mate_gap));
		FS("mismatches", filter_mismatches(chimeric_alignments, assembly, interesting_contigs, viral_contigs, 0.01, 0.01));
		FS("low_entropy", filter_low_entropy(chimeric_alignments, 3, 0.6, 100));

		// ---- find_fusions: the initial state of the events
		vector<pair<int,int>> mate1_before; for (auto m : fragments) mate1_before.push_back({(*m)[0].contig, (*m)[0].start * 2 + ((*m)[0].strand == FORWARD)});
		vector<string> mate1_cigar; for (auto m : fragments) mate1_cigar.push_back((*m)[0].sequence);
		fusions_t fusions; find_fusions(chimeric_alignments, fusions, exon_annotation_index, max_mate_gap, 300);
		cout << "SWAP "; for (size_t i = 0; i < fragments.size(); i++) { auto& a = (*fragments[i])[0]; cout << (mate1_before[i] != make_pair((int) a.contig, a.start * 2 + (a.strand == FORWARD)) || mate1_cigar[i] != a.sequence); } cout << "\n";
		vector<fusion_t*> events; for (auto& f : fusions) events.push_back(&f.second);
		auto print_lists = [&](const fusion_t& f) { ostringstream o; for (auto& z : f.split_read1_list) o << " " << fragment_index[z->first]; o << " /"; for (auto& z : f.split_read2_list) o << " " << fragment_index[z->first]; o << " /"; for (auto& z : f.discordant_mate_list) o << " " << fragment_index[z->first]; return o.str(); };
		auto print_event = [&](const fusion_t& f) { char evalue[40]; sprintf(evalue, "%.9g", f.evalue); ostringstream o; o << (int) f.filter << " " << f.split_reads1 << " " << f.split_reads2 << " " << f.discordant_mates << " " << evalue << " " << (int) f.confidence << " " << f.closest_genomic_breakpoint1 << " " << f.closest_genomic_breakpoint2; return o.str(); };
		vector<string> lists, states;
		for (size_t i = 0; i < events.size(); i++) {
			const fusion_t& f = *events[i];
			cout << "FUS " << i << " " << f.gene1->id << " " << f.gene2->id << " " << f.contig1 << " " << f.contig2 << " " << f.breakpoint1 << " " << f.breakpoint2 << " " << f.direction1 << " " << f.direction2 << " " << f.split_reads1 << " " << f.split_reads2 << " " << f.discordant_mates << " " << f.spliced1 << " " << f.spliced2 << " " << f.exonic1 << " " << f.exonic2 << " " << f.anchor_start1 << " " << f.anchor_start2 << " " << (int) f.filter << " " << f.transcript_start << " " << f.transcript_start_ambiguous << " " << f.predicted_strand1 << " " << f.predicted_strand2 << " " << f.predicted_strands_ambiguous << "\n";
			lists.push_back(print_lists(f)); states.push_back(print_event(f)); cout << "LIST " << i << lists[i] << "\n";
		}
		cout << "SD"; for (auto f : events) cout << " " << get_spliced_distance(f->contig1, f->breakpoint1, f->breakpoint2, f->gene1, exon_annotation_index); cout << "\n";
		cout << "IF"; for (auto& g : gene_annotation) { char b[40]; sprintf(b, "%.9g", calculate_intronic_fraction(&g, exon_annotation_index)); cout << " " << b; } cout << "\n";

		// input files of the optional stages
		{ ofstream o(tmp + "/gs"); for (int k = 0; k < 12 && !events.empty(); k++) { const fusion_t& f = *events[R(0, events.size() - 1)]; ostringstream l; l << names[f.contig1] << ":" << max(1, f.breakpoint1 + R(-200, 200) + 1) << "\t" << names[f.contig2] << ":" << max(1, f.breakpoint2 + R(-200, 200) + 1) << "\t" << (f.direction1 == DOWNSTREAM ? "+" : "-") << "\t" << (f.direction2 == DOWNSTREAM ? "+" : "-"); o << l.str() << "\n"; cout << "GS " << l.str() << "\n"; } }
		{ ofstream o(tmp + "/bl"); static const char* keywords[] = {"any","split_read_donor","split_read_acceptor","split_read_any","discordant_mates","read_through","low_support","filter_spliced","not_both_spliced"};
			for (int k = 0; k < (small ? 3 : 10) && !events.empty(); k++) { const fusion_t& f = *events[R(0, events.size() - 1)]; ostringstream l; auto item = [&](int w) { int ct = w ? f.contig2 : f.contig1, bp = w ? f.breakpoint2 : f.breakpoint1; gene_t g = w ? f.gene2 : f.gene1; if (P(0.3) && !g->is_dummy) l << g->name; else if (P(0.4)) l << names[ct] << ":" << bp + 1; else l << (P(0.5) ? "" : P(0.5) ? "+" : "-") << names[ct] << ":" << max(1, bp - R(0, 50)) << "-" << bp + R(1, 50); }; bool sw = P(0.3); item(sw); l << "\t"; if (P(0.6)) l << keywords[R(0, 8)]; else item(!sw); o << l.str() << "\n"; cout << "BL " << l.str() << "\n"; } }
		{ ofstream o(tmp + "/kf"); for (int k = 0; k < 6 && !events.empty(); k++) { const fusion_t& f = *events[R(0, events.size() - 1)]; if (f.gene1->is_dummy || f.gene2->is_dummy) continue; ostringstream l; bool sw = P(0.4); l << (sw ? f.gene2 : f.gene1)->name << "\t" << (sw ? f.gene1 : f.gene2)->name; o << l.str() << "\n"; cout << "KF " << l.str() << "\n"; } }

		// ---- event-level stages in the order of main()
		auto ES = [&](const char* name, unsigned remaining) {
			cout << "ESTAGE " << name << " " << remaining << "\n";
			for (size_t i = 0; i < events.size(); i++) { string s = print_event(*events[i]); if (s != states[i]) { states[i] = s; cout << "S " << i << " " << s << "\n"; } }
			cout << "R"; fragment_changes();
		};
		ES("mark_genomic_support", mark_genomic_support(fusions, tmp + "/gs", contigs, 100000, 100));
		ES("merge_adjacent", merge_adjacent_fusions(fusions, 5, 100));
		ES("multimappers", filter_multimappers(chimeric_alignments, fusions, exon_annotation_index, assembly));
		estimate_expected_fusions(fusions, mapped_reads, exon_annotation_index); ES("evalue", 0);
		ES("non_coding_neighbors", filter_non_coding_neighbors(fusions));
		ES("intragenic_exonic", filter_intragenic_both_exonic(fusions, exon_annotation_index, 0.33));
		ES("min_support", filter_min_support(fusions, 2));
		ES("relative_support", filter_relative_support(fusions, 0.3));
		ES("internal_tandem_duplication", recover_internal_tandem_duplication(fusions, chimeric_alignments, coverage, exon_annotation_index, 100, 10, 0.07, 300));
		ES("intronic", filter_both_intronic(fusions, viral_contigs));
		ES("known_fusions", recover_known_fusions(fusions, tmp + "/kf", contigs, gene_names, coverage, max_mate_gap));
		ES("in_vitro", filter_in_vitro(fusions, chimeric_alignments, 0.998, gene_annotation_index, coverage));
		ES("spliced", recover_both_spliced(fusions, chimeric_alignments, exon_annotation_index, coverage, 200, 0.998, 1000, 1000));
		ES("select_best", select_most_supported_breakpoints(fusions));
		ES("marginal_read_through", filter_marginal_read_through(fusions, coverage));
		ES("many_spliced", recover_many_spliced(fusions, 4));
		assign_confidence(fusions, coverage); ES("confidence", 0);
		ES("no_genomic_support", filter_no_genomic_support(fusions, viral_contigs));
		ES("blacklist", filter_blacklisted_ranges(fusions, tmp + "/bl", contigs, gene_names, 0.3, max_mate_gap));
		ES("short_anchor", filter_short_anchor(fusions, 23));
		ES("end_to_end", filter_end_to_end_fusions(fusions, exon_annotation_index, viral_contigs));
		ES("no_coverage", filter_no_coverage(fusions, coverage, exon_annotation_index));
		kmer_indices_t kmer_indices; make_kmer_index(fusions, assembly, max_mate_gap + 2*read_length_mean, 8, kmer_indices);
		ES("homologs", filter_homologs(fusions, kmer_indices, 8, assembly, 0.3));
		ES("mismappers", filter_mismappers(fusions, kmer_indices, 8, assembly, exon_annotation_index, 0.8, max_mate_gap));
		ES("genomic_support", recover_genomic_support(fusions));
		ES("select_best", select_most_supported_breakpoints(fusions));
		ES("isoforms", recover_isoforms(fusions));
		assign_confidence(fusions, coverage); ES("confidence", 0);
		for (size_t i = 0; i < events.size(); i++) { string s = print_lists(*events[i]); if (s != lists[i]) cout << "LEND " << i << s << "\n"; }
		cout << "ENDCASE\n";
	}
}
