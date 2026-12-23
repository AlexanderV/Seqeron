// Runs the ORIGINAL Arriba v2.5.1 load_protein_domains / annotate_retained_protein_domains on real Pfam entries (excerpt of
// database/protein_domains_hg38_GRCh38_v2.5.1.gff3) for the genes of genes.gtf.  stdin: gene5 pos5(1-based) dir5(1=DOWNSTREAM) gene3 pos3 dir3
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "annotation.hpp"
#include "annotate_protein_domains.hpp"
#include "assembly.hpp"
#include "read_stats.hpp"
using namespace std;
int coverage_t::get_coverage(const contig_t, const position_t, const direction_t) const { return 0; }
void real_pileup_chimeric_alignments(vector<chimeric_alignments_t::iterator>&, const unsigned int, const bool, const direction_t, const position_t, map< position_t, map<string,unsigned int> >&) {}
int main(int, char** argv) {
	assembly_t assembly; contigs_t contigs; vector<string> names; gene_annotation_t ga; transcript_annotation_t ta; exon_annotation_t ea; unordered_map<string,gene_t> gene_names;
	read_annotation_gtf(argv[1], DEFAULT_GTF_FEATURES, contigs, names, assembly, ga, ta, ea, gene_names);
	protein_domain_annotation_t pa; protein_domain_annotation_index_t pi; load_protein_domains(argv[2], contigs, ga, gene_names, pa, pi);
	cerr << "genes " << ga.size() << " domains " << pa.size() << endl;
	string a, b; int p5, d5, p3, d3;
	while (cin >> a >> p5 >> d5 >> b >> p3 >> d3) {
		gene_t g5 = gene_names.at(a), g3 = gene_names.at(b);
		// a retained 5' part ends at the breakpoint: DOWNSTREAM = transcribed from the forward strand; the 3' part starts there
		string x = annotate_retained_protein_domains(g5->contig, p5 - 1, d5 ? FORWARD : REVERSE, false, g5, d5 ? DOWNSTREAM : UPSTREAM, pi);
		string y = annotate_retained_protein_domains(g3->contig, p3 - 1, d3 ? REVERSE : FORWARD, false, g3, d3 ? DOWNSTREAM : UPSTREAM, pi);
		cout << a << "\t" << p5 << "\t" << d5 << "\t" << b << "\t" << p3 << "\t" << d3 << "\t" << ((x.empty() && y.empty()) ? string(".") : x + "|" + y) << "\n";
	}
}
