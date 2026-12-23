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
	while (getline(in, line)) {
		istringstream is(line); string tag; is >> tag;
		if (tag != "R") continue;
		int n; float content; is >> n >> content;
		chimeric_alignments_t ca; mates_t m; m.resize(n);
		for (int i = 0; i < n; i++) {
			getline(in, line); istringstream ms(line); string t; string seq; unsigned pre, post; int strand; ms >> t >> seq >> pre >> post >> strand;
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
