// B23 WP18 (A2-1): from SAM records to the final list of events, oracle of Arriba v2.5.1 (suhrig/arriba 02bfd7d). Writes a random genome, GTF file, SAM file and optional files (Chimeric.out.sam, blacklist,
// known fusions, structural variants) and runs the whole UNMODIFIED program on them: main() of arriba.cpp with options.cpp, read_chimeric_alignments.cpp and all filters, linked with htslib 1.22.1.
// arriba.cpp is compiled with three names replaced (run18.sh), so that the state is printed after read_chimeric_alignments and before write_fusions_to_file; both originals are called.
// Usage: harness18 <first case> <number of cases> <temporary directory> [rows] > cases.txt     (rows: also the lines of the two output files)
// Case 1000000 is the example of docs/algorithms/Oncology/Fusion_Gene_Detection.md. `harness18 match` prints the cases of is_interesting_contig.
//   CASE number | ARG argument (the command line without the files) | CONTIG name sequence | GTF line | CHIM line of Chimeric.out.sam | SAM line of the SAM file | REPEAT n (the records of the SAM file are there
//   n times, the names end in _0 .. _n-1) | BLACK / KNOWN / SV line | EXIT code | ERR line of stderr
//   after reading: MAPPED mapped_reads | NAMES original contig names | VIRAL mapped_viral_reads_by_contig | COV contig coverage/starts/ends (value*windows) | FRAG name single_end duplicate (contig start end forward
//   first_in_pair cigar sequence-length:hash)* (the hash: the lower 32 bits of FNV-1a) | FRAGS number hash (instead of more than 3000 FRAG lines)
//   at the end: STAGE name number (as printed) | STRANDED text | LENGTH mean stddev read_length (as printed) | PAR name value | DUMMY id contig start end | READS filter[m]*count (in the order of the names) |
//   FUS gene1 gene2 contig1 contig2 breakpoint1 breakpoint2 upstream1 upstream2 split_reads1 split_reads2 discordant_mates spliced1 spliced2 exonic1 exonic2 anchor1 anchor2 filter confidence evalue
//   genomic1 genomic2 transcript_start ambiguous strand1 strand2 strands_ambiguous, in the iteration order of fusions_t | LIST split_read1_list / split_read2_list / discordant_mate_list | ROW / DROW line
#include <algorithm>
#include <cstdio>
#include <cstring>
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
#include <fcntl.h>
#include <unistd.h>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "read_stats.hpp"
#include "read_chimeric_alignments.hpp"
#include "output_fusions.hpp"
using namespace std;

// ascending addresses that are never used twice: see harness17.cpp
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

int arriba_main(int argc, char** argv);

// ------------------------------------------------------------------------------------------------ the state of the original

static FILE* dump; static const chimeric_alignments_t* fragments; static string tmp; static bool rows;
static unsigned long long hash_of(const string& s, unsigned long long h = 14695981039346656037ULL) { for (unsigned char c : s) h = (h ^ c) * 1099511628211ULL; return h; } // FNV-1a
template <class T> static string runs(const vector<T>& v) { ostringstream o; for (size_t i = 0; i < v.size();) { size_t j = i; while (j < v.size() && v[j] == v[i]) j++; o << (i ? "," : "") << v[i]; if (j - i > 1) o << "*" << j - i; i = j; } return o.str(); }

unsigned int hooked_read_chimeric_alignments(const string& file, const assembly_t& assembly, const string& assembly_file, chimeric_alignments_t& chimeric_alignments, unsigned long int& mapped_reads, vector<unsigned long int>& viral, coverage_t& coverage, contigs_t& contigs, vector<string>& names, const string& interesting_contigs, const string& viral_contigs, const gene_annotation_index_t& genes, const bool separate, const bool is_rna, const bool external, const unsigned int max_itd_length, int threads) {
	unsigned int n = read_chimeric_alignments(file, assembly, assembly_file, chimeric_alignments, mapped_reads, viral, coverage, contigs, names, interesting_contigs, viral_contigs, genes, separate, is_rna, external, max_itd_length, threads);
	if (!is_rna) return n;
	fragments = &chimeric_alignments;
	fprintf(dump, "MAPPED %lu\nNAMES", mapped_reads); for (auto& x : names) fprintf(dump, " %s", x.empty() ? "-" : x.c_str());
	fprintf(dump, "\nVIRAL"); for (auto x : viral) fprintf(dump, " %lu", x); fprintf(dump, "\n");
	for (size_t i = 0; i < coverage.coverage.size(); i++) if (!coverage.coverage[i].empty()) fprintf(dump, "COV %zu %s %s %s\n", i, runs(coverage.coverage[i]).c_str(), runs(coverage.fragment_starts[i]).c_str(), runs(coverage.fragment_ends[i]).c_str());
	vector<string> lines;
	for (auto& f : chimeric_alignments) {
		ostringstream o; o << "FRAG " << f.first << " " << f.second.single_end << " " << f.second.duplicate;
		for (auto& a : f.second) { o << " " << a.contig << " " << a.start << " " << a.end << " " << (a.strand == FORWARD) << " " << a.first_in_pair << " "; for (auto c : a.cigar) o << bam_cigar_oplen(c) << "MIDNSHP=X"[bam_cigar_op(c)]; o << " " << a.sequence.size() << ":" << hex << (hash_of(a.sequence) & 0xFFFFFFFF) << dec; }
		lines.push_back(o.str());
	}
	if (lines.size() <= 3000) for (auto& l : lines) fprintf(dump, "%s\n", l.c_str());
	else { unsigned long long h = 14695981039346656037ULL; for (auto& l : lines) h = hash_of(l + "\n", h); fprintf(dump, "FRAGS %zu %llx\n", lines.size(), h); }
	return n;
}

void hooked_write_fusions_to_file(fusions_t& fusions, const string& file, const coverage_t& coverage, const assembly_t& assembly, gene_annotation_index_t& genes, exon_annotation_index_t& exons, vector<string> names, const tags_t& tags, const protein_domain_annotation_index_t& domains, const int max_mate_gap, const unsigned max_itd_length, const bool extra, const bool gaps, const bool discarded) {
	if (rows) write_fusions_to_file(fusions, file, coverage, assembly, genes, exons, names, tags, domains, max_mate_gap, max_itd_length, extra, gaps, discarded);
	if (discarded) return;
	set<gene_t> dummies; for (auto& c : genes) for (auto& r : c) for (auto g : r.second) if (g->is_dummy) dummies.insert(g);
	fprintf(dump, "PAR max_mate_gap %d\nPAR max_itd_length %u\n", max_mate_gap, max_itd_length);
	for (auto g : dummies) fprintf(dump, "DUMMY %u %d %d %d\n", g->id, g->contig, g->start, g->end);
	unordered_map<string,int> index; vector<string> state; for (auto& f : *fragments) { index[f.first] = index.size(); state.push_back(to_string((int) f.second.filter) + (f.second.multimapper ? "m" : "")); }
	fprintf(dump, "READS %s\n", runs(state).c_str());
	for (auto& x : fusions) {
		const fusion_t& f = x.second;
		fprintf(dump, "FUS %u %u %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %.9g %d %d %d %d %d %d %d\nLIST", f.gene1->id, f.gene2->id, f.contig1, f.contig2, f.breakpoint1, f.breakpoint2, f.direction1, f.direction2, f.split_reads1, f.split_reads2, f.discordant_mates,
			f.spliced1, f.spliced2, f.exonic1, f.exonic2, f.anchor_start1, f.anchor_start2, f.filter, f.confidence, f.evalue, f.closest_genomic_breakpoint1, f.closest_genomic_breakpoint2, f.transcript_start, f.transcript_start_ambiguous, f.predicted_strand1, f.predicted_strand2, f.predicted_strands_ambiguous);
		for (auto list : {&f.split_read1_list, &f.split_read2_list, &f.discordant_mate_list}) { for (auto& z : *list) fprintf(dump, " %d", index[z->first]); if (list != &f.discordant_mate_list) fprintf(dump, " /"); }
		fprintf(dump, "\n");
	}
}

// ------------------------------------------------------------------------------------------------ the random input

static mt19937_64 rng;
static int R(int a, int b) { return a + (int) (rng() % (unsigned long) (b - a + 1)); } // inclusive
static bool P(double p) { return (rng() % 1000000) < p * 1000000; }
template <class T> static const T& pick(const vector<T>& v) { return v[R(0, v.size() - 1)]; }
static string rc(const string& s) { string r; for (size_t i = s.size(); i-- > 0;) r += s[i] == 'A' ? 'T' : s[i] == 'C' ? 'G' : s[i] == 'G' ? 'C' : s[i] == 'T' ? 'A' : s[i]; return r; }

struct model { string transcript, gene; int contig; bool forward; vector<pair<int,int>> exons; }; // 0-based
struct piece { int contig, start, end; vector<uint32_t> cigar; string sequence; };
struct record { string name; int flag, contig, start, end; string cigar, sequence, tags; int hit; };
enum { PAIRED = 1, PROPER = 2, UNMAPPED = 4, MATE_UNMAPPED = 8, REVERSED = 16, MATE_REVERSED = 32, READ1 = 64, READ2 = 128, SECONDARY = 256, DUPLICATE = 1024, SUPPLEMENTARY_FLAG = 2048 };

struct input { vector<string> arguments, contig_names, contig_lines, gtf, chimeric, sam, header, blacklist, known, variants; int repeat; };

// the example of docs/algorithms/Oncology/Fusion_Gene_Detection.md: exon 2 of A (contig 1) is joined to exon 2 of B (contig 2); OncologyAnalyzer_ArribaPipeline_Tests.cs makes the same files
static input example() {
	input in; in.repeat = 1; in.arguments = {"-f", "blacklist"}; in.header = {"@HD\tVN:1.4", "@SQ\tSN:chr1\tLN:3000", "@SQ\tSN:chr2\tLN:3000"}; string g[2];
	for (uint32_t c = 0, x = 1; c < 2; c++, x = 2) { for (int i = 0; i < 3000; i++) { x = x * 1103515245 + 12345; g[c] += "ACGT"[x >> 16 & 3]; } in.contig_names.push_back("chr" + to_string(c + 1)); in.contig_lines.push_back(g[c]); }
	for (int c = 1; c <= 2; c++) for (int start : c == 1 ? vector<int>{501, 1001, 1501} : vector<int>{1801, 2201, 2601}) { string n = c == 1 ? "A" : "B"; in.gtf.push_back("chr" + to_string(c) + "\tx\texon\t" + to_string(start) + "\t" + to_string(start + 199) + "\t.\t+\t.\tgene_id \"" + n + "\"; transcript_id \"" + n + "1\"; gene_name \"" + n + "\";"); }
	auto bases = [&](int c, int start, int n) { return g[c - 1].substr(start - 1, n); };
	auto sam = [&](const string& name, int flag, int c, int start, const string& cigar, const string& sequence, const string& tags = "") { in.sam.push_back(name + "\t" + to_string(flag) + "\tchr" + to_string(c) + "\t" + to_string(start) + "\t255\t" + cigar + "\t*\t0\t0\t" + sequence + "\t*" + tags); };
	for (int a = 15; a < 27; a++) { // the first mate crosses the junction: a bases of A, 50 - a of B
		string n = "s" + to_string(a), l = to_string(a), r = to_string(50 - a), read = bases(1, 1201 - a, a) + bases(2, 2201, 50 - a);
		sam(n, 99, 2, 2201, l + "S" + r + "M", read, "\tSA:Z:chr1," + to_string(1201 - a) + ",+," + l + "M" + r + "S,255,0;"); sam(n, 147, 2, 2300 + a, "50M", bases(2, 2300 + a, 50)); sam(n, 2147, 1, 1201 - a, l + "M" + r + "H", bases(1, 1201 - a, a));
	}
	for (int a = 20; a < 28; a++) { // the second mate crosses it
		string n = "t" + to_string(a), l = to_string(a), r = to_string(50 - a), read = bases(1, 1201 - a, a) + bases(2, 2201, 50 - a);
		sam(n, 99, 1, 1020 + a, "50M", bases(1, 1020 + a, 50)); sam(n, 147, 1, 1201 - a, l + "M" + r + "S", read, "\tSA:Z:chr2,2201,-," + l + "S" + r + "M,255,0;"); sam(n, 2195, 2, 2201, l + "H" + r + "M", bases(2, 2201, 50 - a));
	}
	for (int i : {1, 9}) { string n = "d" + to_string(i); sam(n, 97, 1, 1120 + i, "50M", bases(1, 1120 + i, 50)); sam(n, 145, 2, 2230 + i, "50M", bases(2, 2230 + i, 50)); } // one mate in each gene
	for (int c = 1; c <= 2; c++) for (int i = 0; i < 20; i++) { string n = "n" + to_string(c) + to_string(i); int p = (c == 1 ? 1001 : 2201) + 3 * i; sam(n, 99, c, p, "50M", bases(c, p, 50)); sam(n, 147, c, p + 79, "50M", bases(c, p + 79, 50)); } // reads of the normal transcripts
	return in;
}

static input generate(const int c) {
	if (c == 1000000) return example();
	rng.seed(c * 104729 + 18);
	input in;
	// ---- contigs: 1, 2, X with genes; two viral ones; GL1 and MT are not interesting; KI1, KI2 only in the GTF file; HLA only in the SAM header
	const vector<string> names = {"1", "2", "X", "AC_000007.1", "NC_001526.4", "GL1", "MT", "KI2", "KI1", "HLA*A"}; const int nc = names.size(); const bool complete = P(0.35), small = P(0.5); const int assembled = 7;
	vector<int> length(nc); vector<string> genome(nc);
	for (int i = 0; i < nc; i++) {
		length[i] = i == 3 || i == 4 ? R(1200, 2500) : i >= 5 ? (small ? R(1300, 2000) : R(2500, 4000)) : small ? R(3600, 6500) : R(9000, 22000);
		for (int k = 0; k < length[i];) { // some low-complexity stretches and N
			if (P(0.0015)) { int n = R(8, 60), u = R(1, 3); string unit; for (int j = 0; j < u; j++) unit += "ACGT"[R(0, 3)]; for (int j = 0; j < n && k < length[i]; j++, k++) genome[i] += unit[j % u]; }
			else if (P(0.0002)) { for (int j = R(1, 30); j > 0 && k < length[i]; j--, k++) genome[i] += 'N'; }
			else { genome[i] += "ACGT"[R(0, 3)]; k++; }
		}
	}
	const int present = complete ? assembled : nc; // contigs that exist in this case
	auto spelled = [&](int i) { return names[i] == "MT" ? pick(vector<string>{"MT", "chrM", "M"}) : (names[i].size() <= 2 && P(0.3) ? "chr" : "") + names[i]; };

	// ---- GTF file
	vector<model> models; int genes = 0, transcripts = 0; vector<string> gene_names; vector<pair<int,pair<int,int>>> bounds; vector<bool> gene_forward;
	auto line = [&](int contig, const char* feature, int start, int end, bool forward, const string& g, const string& t, const string& name) {
		ostringstream o; o << spelled(contig) << "\tx\t" << feature << "\t" << start + 1 << "\t" << end + 1 << "\t.\t" << (forward ? "+" : "-") << "\t.\tgene_id \"" << g << "\"; transcript_id \"" << t << "\"; "; if (!name.empty()) o << "gene_name \"" << name << "\";";
		in.gtf.push_back(o.str());
	};
	for (int i = 0; i < present; i++) {
		if (i == 3 || (i == 4 && P(0.5)) || names[i] == "HLA*A" || (i >= 5 && P(0.3))) continue;
		int pos = R(150, 1200); bool here = false;
		while (!here || pos < length[i] - 900) {
			bool forward = P(0.5); string g = "g" + to_string(genes), name = P(0.03) && !gene_names.empty() ? pick(gene_names) : "N" + to_string(genes); genes++; here = true; // the same name twice
			vector<pair<int,int>> ex; int p = pos, n = R(1, 5);
			for (int e = 0; e < n; e++) { int l = R(40, 220); if (p + l > length[i] - 20) { if (e == 0) l = 10; else break; } ex.push_back({p, p + l - 1}); p += l + R(40, 500); }
			bool coding = P(0.75); int nt = R(1, 2);
			for (int t = 0; t < nt; t++) {
				model m; m.gene = g; m.contig = i; m.forward = forward; m.transcript = "t" + to_string(transcripts++);
				for (size_t e = 0; e < ex.size(); e++) if (t == 0 || P(0.7)) m.exons.push_back(ex[e]);
				if (m.exons.empty()) m.exons.push_back(ex[0]);
				models.push_back(m); vector<pair<int,int>> written = m.exons; if (!m.forward) reverse(written.begin(), written.end());
				for (auto& x : written) line(i, "exon", x.first, x.second, forward, g, m.transcript, P(0.95) ? name : "");
				if (coding && t == 0) for (auto& x : written) line(i, "CDS", x.first, x.second, forward, g, m.transcript, name);
			}
			gene_names.push_back(name); bounds.push_back({i, {ex[0].first, ex.back().second}}); gene_forward.push_back(forward);
			int end = ex.back().second; pos = P(0.12) ? max(1, end - R(0, end - pos)) : end + R(30, P(0.5) ? 300 : 2500);
		}
	}
	while (genes <= nc) { // make_annotation_index makes as many entries as there are genes and writes behind them when there are more contigs
		model m; m.gene = "g" + to_string(genes); m.contig = R(0, 2); m.forward = P(0.5); m.transcript = "t" + to_string(transcripts++); const int start = R(100, length[m.contig] - 300), end = start + R(50, 250); const string name = "N" + to_string(genes++);
		m.exons.push_back({start, end}); models.push_back(m); line(m.contig, "exon", start, end, m.forward, m.gene, m.transcript, name); gene_names.push_back(name); bounds.push_back({m.contig, {start, end}}); gene_forward.push_back(m.forward);
	}
	auto strand_at = [&](int contig, int position) { for (size_t g = 0; g < bounds.size(); g++) if (bounds[g].first == contig && bounds[g].second.first <= position && bounds[g].second.second >= position) return gene_forward[g] ? 1 : 0; return R(0, 1); };
	if (P(0.2)) { // the genes of the GTF file in any order
		map<string,vector<string>> by_gene; vector<string> order; for (auto& l : in.gtf) { string g = l.substr(l.find("gene_id \"") + 9); g = g.substr(0, g.find('"')); if (!by_gene.count(g)) order.push_back(g); by_gene[g].push_back(l); }
		for (size_t i = order.size(); i > 1; i--) swap(order[i - 1], order[R(0, i - 1)]); in.gtf.clear(); for (auto& g : order) in.gtf.insert(in.gtf.end(), by_gene[g].begin(), by_gene[g].end());
	}
	int far = 0; if (P(0.03)) { genome[1] += string(710000, 'N'); far = genome[1].size(); for (int k = 0; k < 2000; k++) genome[1] += "ACGT"[R(0, 3)]; length[1] = genome[1].size(); } // room for introns that are too long
	vector<pair<const model*,const model*>> homologous;
	if (P(0.4)) for (int k = R(1, 3); k > 0; k--) { // homologous genes: a stretch of one gene is copied into another one
		const model& a = pick(models); const model& b = pick(models); if (a.contig >= assembled || b.contig >= assembled || a.gene == b.gene) continue; int la = a.exons.back().second - a.exons[0].first + 1, lb = b.exons.back().second - b.exons[0].first + 1, l = min(la, lb);
		string s = genome[a.contig].substr(a.exons[0].first, l); if (P(0.5)) s = rc(s); for (auto& x : s) if (P(0.02)) x = "ACGT"[R(0, 3)]; genome[b.contig].replace(b.exons[0].first, l, s); homologous.push_back({&a, &b});
	}

	// ---- alignments
	const bool single = P(0.2), separate = P(0.22), hits = P(0.75), stranded = P(0.5), first_sense = P(0.5), errors = P(0.6), many = P(0.2); const int rl = P(0.3) ? R(36, 50) : R(50, 76); const double odd = P(0.3) ? 0 : 0.05;
	in.repeat = 1; vector<record> chimeric, normal; int number = 0;
	auto cigar_text = [](const vector<uint32_t>& v) { string s; for (auto x : v) s += to_string(bam_cigar_oplen(x)) + "MIDNSHP=X"[bam_cigar_op(x)]; return s; };
	auto new_name = [&]() { return (P(0.9) ? "r" : "R:7,") + to_string(number++); };
	// aligns `len` bases from `pos` on in direction +1/-1, along a transcript if there is one; the bases are those of the genome
	auto walk = [&](int contig, int pos, int dir, int len, piece& a) {
		if (len <= 0 || contig >= present || pos < 0 || pos >= length[contig]) return false;
		const model* m = NULL; for (int k = 0; k < 40 && !m; k++) { const model& x = pick(models); if (x.contig == contig && pos >= x.exons[0].first - 3 && pos <= x.exons.back().second + 3) m = &x; }
		vector<pair<int,int>> blocks; int p = pos, rem = len; vector<int> between;
		while (rem > 0) {
			int room = rem, next = -1, op = BAM_CREF_SKIP;
			if (m) for (size_t e = 0; e < m->exons.size(); e++) if (p >= m->exons[e].first && p <= m->exons[e].second) {
				if (dir > 0 && e + 1 < m->exons.size()) { room = m->exons[e].second - p + 1; next = m->exons[e + 1].first; }
				if (dir < 0 && e > 0) { room = p - m->exons[e].first + 1; next = m->exons[e - 1].second; }
				if (next >= 0 && P(0.01)) room = max(1, room + R(-2, 2));
			}
			if (next < 0 && rem > 3 && P(0.015)) { room = R(1, rem - 1); op = P(0.5) ? BAM_CDEL : BAM_CREF_SKIP; next = p + dir * (room + R(1, op == BAM_CDEL ? 6 : 2000)); }
			int l = min(room, rem); if (dir > 0) blocks.push_back({p, p + l - 1}); else blocks.insert(blocks.begin(), {p - l + 1, p});
			rem -= l; if (rem > 0) { if (dir > 0) between.push_back(op); else between.insert(between.begin(), op); p = next; }
		}
		if (blocks[0].first < 0 || blocks.back().second >= length[contig]) return false;
		a = piece(); a.contig = contig; a.start = blocks[0].first; a.end = blocks.back().second;
		for (size_t i = 0; i < blocks.size(); i++) {
			if (i && blocks[i].first > blocks[i-1].second + 1) a.cigar.push_back(bam_cigar_gen(blocks[i].first - blocks[i-1].second - 1, between[i-1]));
			int l = blocks[i].second - blocks[i].first + 1; string s = genome[contig].substr(blocks[i].first, l);
			if (l > 4 && P(0.01)) { a.cigar.push_back(bam_cigar_gen(l - 2, BAM_CMATCH)); a.cigar.push_back(bam_cigar_gen(1, BAM_CINS)); a.cigar.push_back(bam_cigar_gen(2, BAM_CMATCH)); s.insert(l - 2, 1, "ACGT"[R(0, 3)]); }
			else a.cigar.push_back(bam_cigar_gen(l, P(0.01) ? P(0.5) ? BAM_CEQUAL : BAM_CDIFF : BAM_CMATCH));
			a.sequence += s;
		}
		return true;
	};
	auto noisy = [&](string s) { if (errors) for (auto& x : s) if (P(0.004)) x = P(0.1) ? 'N' : "ACGT"[R(0, 3)]; if (P(0.002)) for (auto& x : s) x = tolower(x); if (P(0.002)) s[R(0, s.size() - 1)] = "=RYu"[R(0, 3)]; return s; };
	auto make = [&](const piece& a, const string& sequence, int flag) { record r; r.flag = flag; r.contig = a.contig; r.start = a.start; r.end = a.end; r.cigar = cigar_text(a.cigar); r.sequence = sequence; r.hit = 1; return r; };
	auto pairing = [&](bool forward, bool first) { return PAIRED | PROPER | (forward ? MATE_REVERSED : REVERSED) | (first ? READ1 : READ2); };

	// the two mates of an ordinary fragment along a transcript; false: outside of the contig
	auto ordinary = [&](int contig, int pos, vector<record>& out) {
		piece a, b, skipped; int gap = P(0.3) ? R(0, 5) : R(5, 200); if (!walk(contig, pos, 1, rl, a)) return false; string s = noisy(a.sequence); bool sense = strand_at(contig, pos);
		if (single) { bool forward = P(0.5); out.push_back(make(a, s, forward ? 0 : REVERSED)); return true; }
		if (!walk(contig, a.end, P(0.2) ? -1 : 1, gap + 1, skipped) || !walk(contig, skipped.end, 1, rl, b)) return false;
		bool first = stranded ? sense == first_sense : P(0.5); out.push_back(make(a, s, pairing(true, first))); out.push_back(make(b, noisy(b.sequence), pairing(false, !first)));
		if (P(0.02)) { int k = R(3, 20); piece t; if (walk(contig, a.start + k, 1, rl - k, t)) { t.cigar.insert(t.cigar.begin(), bam_cigar_gen(k, BAM_CSOFT_CLIP)); out[0] = make(t, s, out[0].flag); } } // clipped
		return true;
	};
	// a split read with the anchor at (c1, p1) and `a` clipped bases that align at (c2, p2); up: the retained part is above the breakpoint
	auto split = [&](int c1, int p1, bool up1, int c2, int p2, bool up2, int a, vector<record>& out) {
		piece s, u, e, skipped; int overlap = P(0.04) ? R(1, 15) : 0; const string bad = P(odd) ? pick(vector<string>{"no supplementary", "two supplementaries", "wrong end", "wrong strand", "one mate", "hard-clipped anchor", "other contig", "third record", "no SA", "unclipped", "wrong pair flag"}) : "";
		if (!walk(c1, p1, up1 ? 1 : -1, rl - a, s) || !walk(c2, p2, up2 ? 1 : -1, a, u)) return false;
		if (far && c2 == 1 && up2 && a > 10 && p2 < far - 710000 && P(0.3)) { piece v, w; int l = R(4, a - 4); if (!walk(c2, p2, 1, l, v) || !walk(c2, far + R(0, 1500), 1, a - l, w)) return false; u = v; u.end = w.end; u.cigar.push_back(bam_cigar_gen(w.start - v.end - 1, BAM_CREF_SKIP)); u.cigar.insert(u.cigar.end(), w.cigar.begin(), w.cigar.end()); u.sequence += w.sequence; }
		string clipped = up1 == up2 ? rc(u.sequence) : u.sequence, read = noisy(up1 ? clipped + s.sequence : s.sequence + clipped);
		if ((int) read.size() != rl && P(0.5)) return false;
		if (overlap && !walk(c2, p2 + (up2 ? -overlap : overlap), up2 ? 1 : -1, a + overlap, u)) return false;
		int n = read.size() - s.sequence.size(), m = read.size() - u.sequence.size(); if (m <= 0) return false;
		s.cigar.insert(up1 ? s.cigar.begin() : s.cigar.end(), bam_cigar_gen(n, BAM_CSOFT_CLIP)); bool hard = P(0.5); u.cigar.insert(up2 ? u.cigar.begin() : u.cigar.end(), bam_cigar_gen(m, hard ? BAM_CHARD_CLIP : BAM_CSOFT_CLIP));
		bool forward1 = up1, forward2 = !up2; string other = up1 == up2 ? rc(read) : read; if (hard) other = up2 ? other.substr(m) : other.substr(0, other.size() - m);
		if (P(0.03)) { int k = R(1, 4); piece t; if (walk(c1, p1, up1 ? 1 : -1, rl - a - k, t)) { string rest = up1 ? read : read; s = t; s.cigar.insert(up1 ? s.cigar.begin() : s.cigar.end(), bam_cigar_gen(n, BAM_CSOFT_CLIP)); int clip = read.size() - n - t.sequence.size(); if (clip > 0) s.cigar.insert(up1 ? s.cigar.end() : s.cigar.begin(), bam_cigar_gen(clip, BAM_CSOFT_CLIP)); read = rest; } }
		if (bad == "wrong end") forward1 = !forward1; if (bad == "hard-clipped anchor") { s.cigar[up1 ? 0 : s.cigar.size() - 1] = bam_cigar_gen(n, BAM_CHARD_CLIP); read = up1 ? read.substr(n) : read.substr(0, read.size() - n); }
		if (single) {
			bool flip = P(0.5); if (flip) { forward1 = !forward1; forward2 = !forward2; } bool swapped = P(0.4); // which part is the primary alignment
			if (swapped && hard) { u.cigar[up2 ? 0 : u.cigar.size() - 1] = bam_cigar_gen(m, BAM_CSOFT_CLIP); other = up1 == up2 ? rc(read) : read; }
			if (swapped && P(0.5) && bad.empty()) { s.cigar[up1 ? 0 : s.cigar.size() - 1] = bam_cigar_gen(n, BAM_CHARD_CLIP); if (bam_cigar_op(s.cigar[up1 ? s.cigar.size() - 1 : 0]) == BAM_CSOFT_CLIP) return false; read = up1 ? read.substr(n) : read.substr(0, read.size() - n); }
			out.push_back(make(s, read, (forward1 ? 0 : REVERSED) | (swapped ? SUPPLEMENTARY_FLAG : 0))); out.push_back(make(u, other, (forward2 ? 0 : REVERSED) | (swapped ? 0 : SUPPLEMENTARY_FLAG)));
			for (auto& r : out) if (!(r.flag & SUPPLEMENTARY_FLAG) && bad != "no SA") r.tags = "\tSA:Z:x";
		} else {
			int offset = P(0.15) ? 0 : R(1, 150); int q = p1; if (offset > 0) { if (!walk(c1, p1, up1 ? 1 : -1, offset, skipped)) return false; q = up1 ? skipped.end : skipped.start; }
			if (!walk(bad == "other contig" ? R(0, 2) : c1, q, up1 ? 1 : -1, rl, e)) return false;
			bool sense = strand_at(c1, p1), first = stranded && P(0.985) ? (!up1 == sense) == first_sense : P(0.5); bool forward = bad == "wrong strand" ? forward1 : !up1; string mate = noisy(e.sequence);
			if (P(0.03)) { int k = R(1, 6); if (bam_cigar_oplen(e.cigar[0]) > (unsigned) k + 1 && bam_cigar_op(e.cigar[0]) == BAM_CMATCH) { e.cigar[0] = bam_cigar_gen(bam_cigar_oplen(e.cigar[0]) - k, BAM_CMATCH); e.cigar.insert(e.cigar.begin(), bam_cigar_gen(k, BAM_CSOFT_CLIP)); e.start += k; } }
			out.push_back(make(e, mate, pairing(forward, first))); out.push_back(make(s, read, pairing(forward1, !first))); out.push_back(make(u, other, (pairing(forward2, !first) & ~MATE_REVERSED) | (forward ? 0 : MATE_REVERSED) | SUPPLEMENTARY_FLAG));
			if (bad != "no SA") out[1].tags = "\tSA:Z:x";
		}
		record last = out.back();
		if (bad == "no supplementary") out.pop_back(); if (bad == "two supplementaries") out.push_back(last); if (bad == "one mate") out.erase(out.begin()); if (bad == "third record") out.push_back(out[0]);
		if (bad == "unclipped") { int i = last.cigar.find_first_of("SH"); out.back().cigar = to_string(out.back().sequence.size()) + "M"; out.back().end = out.back().start + out.back().sequence.size() - 1; (void) i; if (out.back().end >= length[out.back().contig]) return false; }
		if (bad == "wrong pair flag") out.back().flag ^= READ1 | READ2;
		return true;
	};
	auto discordant = [&](int c1, int p1, bool up1, int c2, int p2, bool up2, vector<record>& out) {
		bool sense = strand_at(c1, p1), first = stranded ? (!up1 == sense) == first_sense : P(0.5);
		for (int w = 0; w < 2; w++) {
			piece e, skipped; int offset = P(0.2) ? 0 : R(1, 60); bool up = w ? up2 : up1; int contig = w ? c2 : c1, q = w ? p2 : p1; if (offset > 0) { if (!walk(contig, q, up ? 1 : -1, offset, skipped)) return false; q = up ? skipped.end : skipped.start; }
			if (!walk(contig, q, up ? 1 : -1, rl, e)) return false; out.push_back(make(e, noisy(e.sequence), PAIRED | (up ? REVERSED : 0) | ((w ? !up1 : !up2) ? 0 : MATE_REVERSED) | (first == (w == 0) ? READ1 : READ2)));
		}
		return true;
	};
	// a read across the junction of a tandem duplication of [q, q + d); b clipped bases, x of them not from the genome
	auto tandem = [&](int contig, int q, int d, int b, int x, bool at_end, vector<record>& out) {
		if (b >= rl - 3 || q - rl < 0 || q + d + rl >= length[contig]) return false; piece s; string extra; for (int i = 0; i < x; i++) extra += "ACGT"[R(0, 3)];
		if (at_end ? !walk(contig, q + d - 1, -1, rl - b, s) : !walk(contig, q, 1, rl - b, s)) return false; string tail = at_end ? extra + genome[contig].substr(q, max(0, b - x)) : genome[contig].substr(max(0, q + d - (b - x)), max(0, b - x)) + extra; if ((int) tail.size() != b) return false;
		if (P(0.1)) tail[R(0, b - 1)] = "ACGT"[R(0, 3)];
		string read = noisy(at_end ? s.sequence + tail : tail + s.sequence); s.cigar.insert(at_end ? s.cigar.end() : s.cigar.begin(), bam_cigar_gen(b, BAM_CSOFT_CLIP)); bool forward = P(0.15) ? at_end : !at_end;
		if (P(0.08)) { const int c = P(0.6) ? b : R(5, 25), other = at_end ? 0 : s.cigar.size() - 1; if (bam_cigar_op(s.cigar[other]) == BAM_CMATCH && (int) bam_cigar_oplen(s.cigar[other]) > c) { s.cigar[other] -= c << 4; (at_end ? s.start : s.end) += at_end ? c : -c; s.cigar.insert(at_end ? s.cigar.begin() : s.cigar.end(), bam_cigar_gen(c, BAM_CSOFT_CLIP)); } } // clipped on both sides
		if (single) { out.push_back(make(s, read, P(0.5) ? 0 : REVERSED)); return true; }
		if (P(0.08)) { bool first = P(0.5); out.push_back(make(s, read, pairing(forward, first))); out.push_back(make(s, read, pairing(!forward, !first))); return true; } // both mates cross it
		piece e, skipped; int offset = R(0, 120), up = !at_end; int from = at_end ? q + d - 1 : q; if (!walk(contig, from, up ? 1 : -1, offset + 1, skipped) || !walk(contig, up ? skipped.end : skipped.start, up ? 1 : -1, rl, e)) return false; bool first = P(0.5);
		out.push_back(make(s, read, pairing(forward, first))); out.push_back(make(e, noisy(e.sequence), pairing(P(0.03) ? forward : !forward, !first))); return true;
	};
	// gives the records of a fragment their name, adds duplicates and further alignments
	auto store = [&](vector<record> fragment, bool is_chimeric) {
		for (auto& r : fragment) { int n = 0, bases = 0; for (char x : r.cigar) if (isdigit(x)) n = n * 10 + x - '0'; else { if (strchr("MIS=X", x)) bases += n; n = 0; } if (bases != (int) r.sequence.size()) return; } // htslib rejects such a file
		if (fragment.empty()) return; string name = new_name(); bool copies = P(0.06); bool marked = P(0.05); for (auto& r : fragment) { r.name = name; if (marked) r.flag |= DUPLICATE; } if (P(0.01)) fragment[R(0, fragment.size() - 1)].flag |= DUPLICATE; if (P(0.003)) fragment[R(0, fragment.size() - 1)].flag &= ~PAIRED;
		vector<record>& out = separate && is_chimeric ? chimeric : normal; vector<vector<record>> all = {fragment};
		if (copies) for (int k = R(1, 2); k > 0; k--) { vector<record> copy = fragment; string other = new_name(); bool duplicate = P(0.6); for (auto& r : copy) { r.name = other; if (duplicate) r.flag |= DUPLICATE; } all.push_back(copy); }
		if (hits && !(separate && is_chimeric) && P(0.08)) for (int k = 2, n = R(2, 3); k <= n; k++) { // another alignment of the same read
			vector<record> other = fragment; int shift = P(0.3) ? 0 : R(-400, 400), which = R(0, 2); bool move = P(0.5); bool ok = true; for (auto& r : other) { if (move && r.contig < 3) r.contig = which; r.start += shift; r.end += shift; r.hit = k; r.flag |= SECONDARY; ok &= r.start >= 0 && r.end < length[r.contig]; } if (ok) all.push_back(other);
		}
		for (auto& f : all) { if (P(0.5)) for (size_t i = f.size(); i > 1; i--) swap(f[i - 1], f[R(0, i - 1)]); for (auto& r : f) out.push_back(r); }
	};

	// ---- fragments
	vector<vector<int>> junctions; vector<pair<int,int>> reused;
	auto end_of = [&](const model& m, bool five_prime, int& position, bool& up) { // the breakpoint of a transcript that keeps its 5' or 3' part
		up = five_prime != m.forward; int e = R(0, m.exons.size() - 1); if (P(0.7)) position = up ? m.exons[e].first : m.exons[e].second; else position = P(0.6) ? R(m.exons[e].first, m.exons[e].second) : R(m.exons[0].first, m.exons.back().second);
	};
	for (int k = many ? R(8, 14) : R(3, 9); k > 0; k--) {
		const bool similar = !homologous.empty() && P(0.4); const auto pair_of = similar ? pick(homologous) : make_pair(&pick(models), &pick(models)); const model& a = *pair_of.first; const model& b = P(0.15) ? a : *pair_of.second; int p1, p2; bool up1, up2; end_of(a, true, p1, up1); end_of(b, false, p2, up2); int c1 = a.contig, c2 = b.contig;
		if (P(0.1)) { c1 = R(0, 2); p1 = R(0, length[c1] - 1); up1 = P(0.5); } if (P(0.1)) { c2 = R(0, 2); p2 = R(0, length[c2] - 1); up2 = P(0.5); } if (P(0.12)) { c2 = R(3, 4); p2 = R(0, length[c2] - 1); up2 = P(0.5); }
		if (many && P(0.8)) { if (a.exons.size() < 2) continue; c2 = c1; int e = R(0, a.exons.size() - 2); p1 = a.exons[e].second; up1 = false; p2 = a.exons[e + 1].first; up2 = true; if (P(0.5)) p2 = a.exons.back().first; } // spliced and colinear, for detect_strandedness
		junctions.push_back({c1, p1, up1, c2, p2, up2, many ? R(10, 25) : P(0.4) ? R(1, 3) : R(3, 25), P(0.4) ? 0 : R(1, 15)});
		if (P(0.25)) { auto j = junctions.back(); j[1] += R(-6, 6); j[6] = R(1, 4); j[7] = 0; junctions.push_back(j); } // a neighbour
		if (P(0.15)) { auto j = junctions.back(); swap(j[0], j[3]); swap(j[1], j[4]); swap(j[2], j[5]); j[2] = !j[2]; j[5] = !j[5]; j[6] = R(1, 6); junctions.push_back(j); } // the reciprocal one
	}
	if (P(0.015)) junctions.clear(); // Arriba stops: no chimeric reads
	for (auto& j : junctions) {
		for (int n = j[6]; n > 0; n--) { vector<record> f; bool other = P(0.5); int a = P(0.9) ? R(12, rl / 2 + 5) : R(3, rl - 3); if (other ? split(j[3], j[4], j[5], j[0], j[1], j[2], a, f) : split(j[0], j[1], j[2], j[3], j[4], j[5], a, f)) store(f, true); }
		if (!single) for (int n = j[7]; n > 0; n--) { vector<record> f; if (discordant(j[0], j[1], j[2], j[3], j[4], j[5], f)) store(f, true); }
	}
	for (int k = P(0.5) ? R(1, 3) : 0; k > 0; k--) { // tandem duplications
		const model& m = pick(models); auto e = pick(m.exons); int q = R(e.first, e.second), d = P(0.8) ? R(12, 90) : R(5, 130), x = P(0.7) ? 0 : R(1, 7); for (int n = R(1, 30); n > 0; n--) { vector<record> f; if (tandem(m.contig, q, d, P(0.8) ? R(12, 35) : R(9, 16), x, P(0.5), f)) store(f, false); }
	}
	if (P(0.15)) for (int k = R(1, 12); k > 0; k--) { // tandem duplications as far from the ends of the contig as is_tandem_duplication wants (with -l 100)
		vector<record> f; const int contig = R(0, 2), b = R(12, 30), d = R(12, 60), size = length[contig], off = R(-1, 1); const bool at_end = P(0.5), lower = P(0.5); if (tandem(contig, at_end ? (lower ? 201 + b : size - 92 - b) + off - d : (lower ? 92 + 2 * b : size - 201) + off, d, b, 0, at_end, f)) store(f, false);
	}
	for (int k = R(0, 6); k > 0; k--) { // read-through: from the end of a gene to the start of the next one on the contig
		size_t g = R(0, bounds.size() - 1), h = g; for (size_t i = 0; i < bounds.size(); i++) if (bounds[i].first == bounds[g].first && bounds[i].second.first > bounds[g].second.second && (h == g || bounds[i].second.first < bounds[h].second.first)) h = i; if (h == g) continue;
		int contig = bounds[g].first, gap = P(0.8) ? 0 : R(-20, 20), p = bounds[g].second.second + gap, q = bounds[h].second.first + (P(0.8) ? 0 : R(-20, 20)); if (P(0.4)) p -= R(0, 200); if (P(0.4)) q += R(0, 200); if (P(0.06)) { q = bounds[g].second.second + R(-1, 1); p = q - R(2, 100); } if (q <= p + 1) continue;
		for (int n = R(1, 8); n > 0; n--) {
			piece a, b, e; int l = R(5, rl - 5); vector<record> f; if (!walk(contig, p, -1, l, a) || !walk(contig, q, 1, rl - l, b)) continue; piece s = a; s.end = b.end; s.cigar.push_back(bam_cigar_gen(q - p - 1, BAM_CREF_SKIP)); s.cigar.insert(s.cigar.end(), b.cigar.begin(), b.cigar.end()); s.sequence += b.sequence;
			if (P(0.1)) { int c = R(1, 3); if (bam_cigar_oplen(s.cigar[0]) > (unsigned) c && bam_cigar_op(s.cigar[0]) == BAM_CMATCH) { const int clip = P(0.3) ? BAM_CHARD_CLIP : BAM_CSOFT_CLIP; s.cigar[0] -= c << 4; s.start += c; s.cigar.insert(s.cigar.begin(), bam_cigar_gen(c, clip)); if (clip == BAM_CHARD_CLIP) s.sequence = s.sequence.substr(c); } }
			if (P(0.05)) { const int c = R(1, 3), last = s.cigar.size() - 1, clip = P(0.5) ? BAM_CHARD_CLIP : BAM_CSOFT_CLIP; if (bam_cigar_oplen(s.cigar[last]) > (unsigned) c && bam_cigar_op(s.cigar[last]) == BAM_CMATCH) { s.cigar[last] -= c << 4; s.end -= c; s.cigar.push_back(bam_cigar_gen(c, clip)); if (clip == BAM_CHARD_CLIP) s.sequence.resize(s.sequence.size() - c); } }
			if (single) { f.push_back(make(s, noisy(s.sequence), P(0.5) ? 0 : REVERSED)); store(f, false); continue; }
			bool first = P(0.5), kind = P(0.35); if (kind) { // no read across the junction
				if (!walk(contig, p, -1, rl, a) || !walk(contig, q, 1, rl, b)) continue; f.push_back(make(a, noisy(a.sequence), pairing(true, first))); f.push_back(make(b, noisy(b.sequence), pairing(false, !first)));
			} else { bool forward = P(0.5), both = P(0.3); if (both) { int l2 = R(5, rl - 5); piece a2, b2; if (!walk(contig, p, -1, l2, a2) || !walk(contig, q, 1, rl - l2, b2)) continue; e = a2; e.end = b2.end; e.cigar.push_back(bam_cigar_gen(q - p - 1, BAM_CREF_SKIP)); e.cigar.insert(e.cigar.end(), b2.cigar.begin(), b2.cigar.end()); e.sequence += b2.sequence; } else { piece skipped; if (!walk(contig, forward ? q : p, forward ? 1 : -1, R(1, 100), skipped) || !walk(contig, forward ? skipped.end : skipped.start, forward ? 1 : -1, rl, e)) continue; } f.push_back(make(s, noisy(s.sequence), pairing(forward, first))); f.push_back(make(e, noisy(e.sequence), pairing(!forward, !first))); }
			store(f, false);
		}
	}
	for (int k = P(0.03) ? 0 : R(60, small ? 160 : 260); k > 0; k--) { vector<record> f; int contig, p; if (P(0.75)) { const model& m = pick(models); contig = m.contig; auto e = pick(m.exons); p = R(e.first, e.second); } else { contig = R(0, present - 1); p = R(0, length[contig] - 1); } if (ordinary(contig, p, f)) store(f, false); }
	for (int v = 3; v <= 4; v++) if (P(0.6)) { int from = P(0.7) ? 0 : R(0, 1000), to = P(0.7) ? length[v] : R(from, length[v]); for (int k = P(0.3) ? R(1, 5) : R(20, 80); k > 0; k--) { vector<record> f; if (ordinary(v, R(from, to), f)) store(f, false); } } // infection
	if (single && P(0.2)) for (int k = R(1, 4); k > 0; k--) { // both segments clipped by as many bases on both sides; the one with the intron counts as the longer one
		record a, b; a.sequence = genome[0].substr(R(0, 3000), 50); a.contig = 0; a.start = R(0, 3000); a.cigar = "15S10M500N10M15S"; a.end = a.start + 519; a.hit = 1; a.flag = P(0.5) ? REVERSED : 0; a.tags = "\tSA:Z:x"; b = a; b.tags = ""; b.contig = 1; b.start = R(0, 3000); b.end = b.start + 39; b.cigar = "5S40M5S"; b.flag = (P(0.5) ? REVERSED : 0) | SUPPLEMENTARY_FLAG; store({a, b}, true);
	}
	for (int k = R(0, 4); k > 0; k--) { vector<record> f; const model& m = pick(models); if (!ordinary(m.contig, m.exons[0].first, f)) continue; f[0].tags = "\tSA:Z:x"; store(f, false); } // SA without a clipped end
	if (!single && P(0.3)) for (int k = R(1, 5); k > 0; k--) { // adapters: the mates start at the same position and their ends are clipped
		const model& m = pick(models); auto e = pick(m.exons); int n = R(12, 20); piece a; if (!walk(m.contig, e.first, 1, rl - n, a)) continue; piece b = a; string x; for (int i = 0; i < n; i++) x += "ACGT"[R(0, 3)]; const int d = R(9, 80); if (P(0.5) && a.end + 1 >= d && a.end + 1 - d + n < length[a.contig]) x = genome[a.contig].substr(a.end + 1 - d, n); // the clipped end also occurs shortly before
		a.cigar.push_back(bam_cigar_gen(n, BAM_CSOFT_CLIP)); b.cigar.insert(b.cigar.begin(), bam_cigar_gen(n, BAM_CSOFT_CLIP));
		vector<record> f = {make(a, a.sequence + x, pairing(true, true)), make(b, x + b.sequence, pairing(false, false))}; store(f, false);
	}
	for (auto* v : {&chimeric, &normal}) for (size_t i = 0; i < v->size(); i++) { // records that aligners do write but Arriba ignores or counts only
		record& r = (*v)[i]; string hit = P(0.004) ? pick(vector<string>{"HI:Z:2", "HI:f:2", "HI:A:2", "HI:i:-1", "HI:i:4000000000"}) : "HI:i:" + to_string(r.hit); if (hits && !P(0.003)) r.tags += "\tNH:i:1\t" + hit; if (v == &normal && !(r.flag & SECONDARY) && P(0.002)) r.flag |= SECONDARY;
	}
	if (P(0.7)) for (int k = R(1, 6); k > 0; k--) { vector<record> f; if (!ordinary(R(0, 2), R(0, 3000), f)) continue; store(f, false); if (f.size() == 2) { size_t n = normal.size(); normal[n - 1].flag |= UNMAPPED; normal[n - 2].flag |= MATE_UNMAPPED; if (P(0.3)) normal[n - 1].contig = -1; if (P(0.2)) normal[n - 2].cigar = "*"; } }

	// ---- options
	auto option = [&](const string& name, const string& value) { in.arguments.push_back(name); if (!value.empty()) in.arguments.push_back(value); };
	const vector<string> filters(FILTERS.begin() + 1, FILTERS.end()); set<string> disabled; bool plain = P(0.35);
	if (P(0.3)) disabled.insert("blacklist"); if (!plain) { for (int k = P(0.5) ? 1 : R(0, 12); k > 0; k--) disabled.insert(pick(filters)); } if (!complete) disabled.erase("uninteresting_contigs"); if (P(0.015)) disabled.insert("uninteresting_contigs");
	if (many && !separate && P(0.6)) { in.repeat = 0; disabled.insert("duplicates"); }
	if (!disabled.count("blacklist")) { for (int k = R(1, 6); k > 0; k--) { // blacklist
		auto side = [&]() { if (P(0.4)) return pick(gene_names); auto j = junctions.empty() ? vector<int>{0, 100, 1, 1, 100, 0} : pick(junctions); bool w = P(0.5); int contig = w ? j[3] : j[0], p = w ? j[4] : j[1]; string o = (P(0.3) ? (P(0.5) ? "+" : "-") : "") + names[contig] + ":" + to_string(p + 1 + (P(0.5) ? 0 : R(-3, 3))); if (P(0.4)) o += "-" + to_string(p + R(2, 3000)); return o; };
		in.blacklist.push_back(side() + "\t" + (P(0.4) ? pick(vector<string>{"any", "split_read_any", "split_read_donor", "split_read_acceptor", "discordant_mates", "read_through", "low_support", "filter_spliced", "not_both_spliced"}) : side())); } }
	if (P(0.4)) for (int k = R(1, 5); k > 0; k--) { auto j = junctions.empty() ? vector<int>{0, 100, 1, 1, 100, 0} : pick(junctions); in.known.push_back(P(0.5) ? pick(gene_names) + "\t" + pick(gene_names) : names[j[0]] + ":" + to_string(j[1] + 1) + "\t" + names[j[3]] + ":" + to_string(j[4] + 1)); if (P(0.4)) in.known.push_back("#" + pick(gene_names)); }
	if (P(0.4)) for (int k = R(1, 6); k > 0; k--) { auto j = junctions.empty() ? vector<int>{0, 100, 1, 1, 100, 0} : pick(junctions); int far = P(0.5) ? 300 : 5000; auto sign = [&](int up) { return up != P(0.1) ? "-" : "+"; }; auto at = [&](int contig, int p) { return names[contig] + ":" + to_string(max(1, p + 1 + R(-far, far))); }; in.variants.push_back(at(j[0], j[1]) + "\t" + at(j[3], j[4]) + "\t" + sign(j[2]) + "\t" + sign(j[5])); }
	if (!disabled.empty()) { string list; for (auto& f : disabled) list += (list.empty() ? "" : ",") + f; option("-f", list); }
	if (P(0.15)) option("-u", ""); if (P(0.5)) option("-R", pick(vector<string>{"0", "100", "1000"})); if (P(0.15)) option("-s", pick(vector<string>{"yes", "no", "reverse", "auto"}));
	if (!plain) {
		const vector<pair<string,vector<string>>> values = {{"-E", {"0.0001", "0.1", "10", "1000"}}, {"-S", {"0", "1", "3", "5"}}, {"-m", {"0", "0.3", "0.5", "1"}}, {"-L", {"0", "0.1", "0.8", "1"}}, {"-H", {"2", "4", "9"}}, {"-D", {"0", "200", "2000"}}, {"-A", {"0", "15", "30", "50"}},
			{"-M", {"0", "1", "2", "3"}}, {"-K", {"0", "0.3", "0.9", "1"}}, {"-V", {"0", "0.0001", "0.5", "1"}}, {"-F", {"1", "50", "500"}}, {"-U", {"1", "2", "5", "10", "32767"}}, {"-Q", {"0", "0.3", "0.8", "1"}}, {"-e", {"0", "0.1", "0.7", "1"}}, {"-T", {"1", "2"}}, {"-C", {"0", "0.3", "0.9", "1"}}, {"-l", {"1", "20", "60", "200", "400"}},
			{"-z", {"0", "0.02", "0.3", "1"}}, {"-Z", {"1", "2", "5"}}, {"-i", {"1,2,X,AC_*,NC_*", "1 X NC*", "chr1 chr2 *.1", "* ", "1 2 X *C_*0*", "2", "none"}}, {"-v", {"AC_*", "NC_* AC_*,X", "*.*", "none"}}};
		for (auto& v : values) if (P(v.first == "-C" ? 0.3 : 0.1)) { string value = pick(v.second); if (v.first == "-i" && value == "* " && !complete) value = "1 2 X"; option(v.first, value); }
	}

	// ---- text
	if (in.repeat == 0) { int splits = 0; for (auto& r : normal) splits += (r.flag & SUPPLEMENTARY_FLAG) != 0; in.repeat = splits < 20 ? 1 : 16000 / splits + 2; }
	vector<int> order; vector<string> header_names(nc); int missing = P(0.08) ? R(0, present - 1) : -1;
	for (int i = 0; i < present; i++) { header_names[i] = spelled(i); if (names[i] != "KI1" && i != missing) order.push_back(i); } if (P(0.4)) for (size_t i = order.size(); i > 1; i--) swap(order[i - 1], order[R(0, i - 1)]);
	in.header.push_back("@HD\tVN:1.4"); for (int i : order) in.header.push_back("@SQ\tSN:" + header_names[i] + "\tLN:" + to_string(length[i]));
	auto text = [&](const record& r) { bool nowhere = r.contig < 0; int position = nowhere ? 0 : r.start + 1; if (P(0.001)) position = 0; return "\t" + to_string(r.flag) + "\t" + (nowhere ? "*" : header_names[r.contig]) + "\t" + to_string(position) + "\t255\t" + (nowhere ? "*" : r.cigar) + "\t*\t0\t0\t" + r.sequence + "\t*" + r.tags; };
	auto sorted = [&](vector<record>& v) { if (P(0.5)) stable_sort(v.begin(), v.end(), [&](const record& a, const record& b) { return make_pair(a.contig < 0 ? 99 : a.contig, a.start) < make_pair(b.contig < 0 ? 99 : b.contig, b.start); }); };
	sorted(normal); sorted(chimeric); for (auto& r : normal) if (r.contig < 0 || find(order.begin(), order.end(), r.contig) != order.end()) in.sam.push_back(r.name + text(r)); // htslib takes a contig that is not in the header for *
	if (separate) { in.chimeric = in.header; for (auto& r : chimeric) { if (r.flag & SUPPLEMENTARY_FLAG) r.flag ^= SUPPLEMENTARY_FLAG | SECONDARY; if (!(r.flag & UNMAPPED)) { string t = text(r); if (t.find("\t0\t255\t") == string::npos && find(order.begin(), order.end(), r.contig) != order.end()) in.chimeric.push_back(r.name + t); } } } // unmapped records there: undefined in Arriba (tid -1)
	for (int i = 0; i < assembled; i++) { string s = genome[i]; if (P(0.5)) for (int k = R(0, 3); k > 0; k--) { int a = R(0, s.size() - 1), b = R(a, s.size() - 1); for (int j = a; j <= b; j++) s[j] = tolower(s[j]); } in.contig_names.push_back(spelled(i) + (P(0.2) ? " description" : "")); in.contig_lines.push_back(s); }
	return in;
}

// ------------------------------------------------------------------------------------------------ one run

static void write(const string& path, const vector<string>& lines) { ofstream o(path); for (auto& l : lines) o << l << "\n"; }
static const vector<pair<string,string>> STAGES = {{"Reading chimeric alignments", "read_chimeric_alignments"}, {"Marking multi-mapping", "mark_multimappers"}, {"Filtering duplicates", "duplicates"}, {"Filtering mates which do not map", "uninteresting_contigs"}, {"Filtering mates which only map", "viral_contigs"},
	{"Filtering viral contigs with expression", "top_expressed_viral_contigs"}, {"Filtering viral contigs with less", "low_coverage_viral_contigs"}, {"Filtering read-through fragments", "read_through"}, {"Filtering inconsistently", "inconsistently_clipped"}, {"Filtering breakpoints adjacent to homopolymers", "homopolymer"},
	{"Filtering fragments with small", "small_insert_size"}, {"Filtering alignments with long gaps", "long_gap"}, {"Filtering fragments with both mates", "same_gene"}, {"Filtering fusions arising from hairpin", "hairpin"}, {"Filtering reads with a mismatch", "mismatches"}, {"Filtering reads with low entropy", "low_entropy"},
	{"Finding fusions", "find_fusions"}, {"Marking fusions with support", "mark_genomic_support"}, {"Merging adjacent", "merge_adjacent"}, {"Filtering multi-mapping", "multimappers"}, {"Filtering fusions with both breakpoints in adjacent", "non_coding_neighbors"}, {"Filtering intragenic", "intragenic_exonic"},
	{"Filtering fusions with <", "min_support"}, {"Filtering fusions with an e-value", "relative_support"}, {"Searching for internal tandem", "internal_tandem_duplication"}, {"Filtering fusions with both breakpoints in intronic", "intronic"}, {"Searching for known", "known_fusions"}, {"Filtering in vitro", "in_vitro"},
	{"Searching for fusions with spliced", "spliced"}, {"Selecting best", "select_best"}, {"Filtering read-through fusions", "marginal_read_through"}, {"Searching for fusions with >=", "many_spliced"}, {"Filtering low-confidence", "no_genomic_support"}, {"Filtering blacklisted", "blacklist"},
	{"Filtering fusions with anchors", "short_anchor"}, {"Filtering end-to-end", "end_to_end"}, {"Filtering fusions with no coverage", "no_coverage"}, {"Filtering genes with", "homologs"}, {"Re-aligning", "mismappers"}, {"Searching for fusions with support", "genomic_support"}, {"Searching for additional isoforms", "isoforms"}};

static void run(const int c) {
	input in = generate(c); auto path = [&](const string& name) { return tmp + "/" + name; };
	cout << "CASE " << c << "\n"; for (auto& a : in.arguments) cout << "ARG " << a << "\n";
	{ ofstream o(path("genome.fa")); for (size_t i = 0; i < in.contig_names.size(); i++) { const string& s = in.contig_lines[i]; o << ">" << in.contig_names[i] << "\n"; for (size_t k = 0; k < s.size(); k += 70) o << s.substr(k, 70) << "\n"; cout << "CONTIG " << in.contig_names[i].substr(0, in.contig_names[i].find(' ')) << " " << s << "\n"; } }
	auto echo = [](const char* tag, const vector<string>& lines) { for (auto& l : lines) cout << tag << " " << l << "\n"; };
	write(path("genes.gtf"), in.gtf); write(path("chimeric.sam"), in.chimeric); write(path("blacklist.tsv"), in.blacklist); write(path("known.tsv"), in.known); write(path("variants.tsv"), in.variants);
	{ ofstream o(path("reads.sam")); for (auto& l : in.header) o << l << "\n"; for (int k = 0; k < in.repeat; k++) for (auto& l : in.sam) if (in.repeat == 1) o << l << "\n"; else { size_t t = l.find('\t'); o << l.substr(0, t) << "_" << k << l.substr(t) << "\n"; } }
	echo("GTF", in.gtf); echo("CHIM", in.chimeric); echo("SAM", in.header); if (in.repeat > 1) cout << "REPEAT " << in.repeat << "\n"; echo("SAM", in.sam); echo("BLACK", in.blacklist); echo("KNOWN", in.known); echo("SV", in.variants); cout.flush();

	int status = 0, child = fork();
	if (child == 0) {
		dump = fopen(path("dump.txt").c_str(), "w"); dup2(open(path("out.txt").c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644), 1); dup2(open(path("err.txt").c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644), 2);
		vector<string> a = {"arriba", "-x", path("reads.sam"), "-g", path("genes.gtf"), "-a", path("genome.fa"), "-o", path("fusions.tsv"), "-O", path("discarded.tsv"), "-X"};
		if (!in.chimeric.empty()) { a.push_back("-c"); a.push_back(path("chimeric.sam")); } if (!in.blacklist.empty()) { a.push_back("-b"); a.push_back(path("blacklist.tsv")); } if (!in.known.empty()) { a.push_back("-k"); a.push_back(path("known.tsv")); } if (!in.variants.empty()) { a.push_back("-d"); a.push_back(path("variants.tsv")); }
		a.insert(a.end(), in.arguments.begin(), in.arguments.end()); vector<char*> argv; for (auto& x : a) argv.push_back((char*) x.c_str()); argv.push_back(NULL);
		int code = arriba_main(a.size(), argv.data()); fclose(dump); cout.flush(); _exit(code);
	}
	waitpid(child, &status, 0); if (!WIFEXITED(status)) { cerr << "case " << c << ": signal " << WTERMSIG(status) << "\n"; _exit(1); }
	cout << "EXIT " << WEXITSTATUS(status) << "\n"; string l;
	{ ifstream e(path("err.txt")); while (getline(e, l)) { if (l.compare(0, 3, "[W:") != 0) cout << "ERR " << l << "\n"; } }
	if (WEXITSTATUS(status) != 0) { cout << "ENDCASE\n"; return; }
	{ ifstream o(path("out.txt")); while (getline(o, l)) {
		if (l.find("Estimating fra") != string::npos && l.find("mean=") == string::npos) { cout << "LENGTH -\n"; l = l.substr(l.find("] ") + 2); } // without an estimate the line has no end
		l = l.substr(min(l.size(), l.find("] ") + 2)); size_t open = l.rfind('('), equal = l.rfind('=');
		if (l.compare(0, 13, "Detecting str") == 0) cout << "STRANDED " << l.substr(open + 1, l.size() - open - 2) << "\n";
		else if (l.compare(0, 14, "Estimating fra") == 0) { float x, y, z; sscanf(l.c_str() + l.find("mean="), "mean=%f, mate gap stddev=%f, read length mean=%f", &x, &y, &z); cout << "LENGTH " << x << " " << y << " " << z << "\n"; }
		else for (auto& s : STAGES) if (l.compare(0, s.first.size(), s.first) == 0) { cout << "STAGE " << s.second << " " << atoi(l.c_str() + equal + 1) << "\n"; break; } } }
	{ ifstream d(path("dump.txt")); while (getline(d, l)) cout << l << "\n"; }
	if (rows) { ifstream o(path("fusions.tsv")); while (getline(o, l)) cout << "ROW " << l << "\n"; ifstream d(path("discarded.tsv")); while (getline(d, l)) cout << "DROW " << l << "\n"; }
	cout << "ENDCASE\n";
}

static void match() { // is_interesting_contig: some cases as C# attributes, and a checksum of random ones
	const char* cases[][2] = {{"1", "1"}, {"10", "1"}, {"chr1", "1"}, {"1", "chr1"}, {"chrM", "MT"}, {"MT", "chrM"}, {"M", "MT"}, {"NC_001526.4", "AC_* NC_*"}, {"NT_1", "AC_* NC_*"}, {"X", "1 2\tX"}, {"HLA*A", "HLA*"}, {"aXbYc", "a*b*c"}, {"aXbY", "a*b*c"}, {"ab1", "*1"}, {"abab", "*ab"}, {"abc", "*b*"},
		{"", "*"}, {"1", ""}, {"", "1"}, {"ab", "a**b"}, {"ba", "a*"}, {"1", "chr*"}};
	for (auto& x : cases) cout << "[TestCase(\"" << x[0] << "\", \"" << x[1] << "\", " << (is_interesting_contig(x[0], x[1]) ? "true" : "false") << ")]\n";
	uint32_t x = 1; auto r = [&](uint32_t n) { x = x * 1103515245 + 12345; return (x >> 16 & 0x7FFF) % n; }; int hits = 0; string results;
	for (int i = 0; i < 100000; i++) { string c, p; for (int n = r(6); n > 0; n--) c += "ab"[r(2)]; for (int n = 1 + r(8); n > 0; n--) p += "aabb** "[r(7)]; bool y = is_interesting_contig(c, p); hits += y; results += y ? '1' : '0'; }
	cout << hits << " " << hash_of(results) << "\n";
}

int main(int argc, char** argv) {
	if (string(argv[1]) == "match") { match(); return 0; }
	tmp = argv[3]; rows = argc > 4;
	for (int c = atoi(argv[1]); c < atoi(argv[1]) + atoi(argv[2]); c++) {
		cout.flush(); int child = fork(), status = 0;
		if (child == 0) { run(c); cout.flush(); _exit(0); }
		waitpid(child, &status, 0); if (status != 0) { cerr << "case " << c << " failed: " << status << "\n"; return 1; }
	}
}
