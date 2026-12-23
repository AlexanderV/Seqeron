// low_entropy oracle (B23 WP8): the REAL filter_low_entropy.cpp on the fragments of gen_le.py; prints the locked file (input lines, each fragment followed by its result).
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include "sam.h"
#include "common.hpp"
#include "filter_low_entropy.hpp"
using namespace std;
int main(int argc, char** argv) {
	ifstream in(argv[1]); string line;
	cout << "# Arriba low_entropy oracle (review 2026-09, B23 WP8, A1-11): real filter_low_entropy.cpp of suhrig/arriba v2.5.1 compiled with g++ -O1 (htslib sam.h stubbed). R = fragment (2 = discordant mates, 3 = split read + supplementary), kmer_content; M = sequence, soft clip 5', soft clip 3', forward strand; E = fragment discarded (1)." << endl;
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag != "R") continue;
		cout << line << endl;
		int n; float content; is >> n >> content;
		chimeric_alignments_t ca; mates_t m; m.resize(n);
		for (int i = 0; i < n; i++) {
			getline(in, line); cout << line << endl; istringstream ms(line); string t; string seq; unsigned pre, post; int strand; ms >> t >> seq >> pre >> post >> strand;
			m[i].sequence = seq; m[i].strand = strand ? FORWARD : REVERSE; m[i].contig = i; m[i].start = 1000 * (i + 1); m[i].end = 1000 * (i + 1) + 50;
			unsigned mid = seq.size() - pre - post;
			if (pre) m[i].cigar.push_back(bam_cigar_gen(pre, BAM_CSOFT_CLIP));
			m[i].cigar.push_back(bam_cigar_gen(mid, BAM_CMATCH));
			if (post) m[i].cigar.push_back(bam_cigar_gen(post, BAM_CSOFT_CLIP));
		}
		ca["r"] = m;
		filter_low_entropy(ca, 3, content, 100);
		cout << "E " << (ca["r"].filter == FILTER_low_entropy ? 1 : 0) << endl;
	}
}
