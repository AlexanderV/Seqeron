// Driver of the aggressive-pass oracle (fermi_lite_aggressive_simulate.py): example.c of fermi-lite (fml-asm) with the graph-cleaning flags of magopt_t exposed.
// Linked against the unchanged fermi-lite sources of the macs3 3.1.0 sdist. Usage: fml-aggr [-e ec_k] [-l min_ovlp] [-f flag] [-T trim_len] [-D trim_depth] [-V max_bvtx] [-B max_bdist] [-d max_bdiff] <in.fq>
// flag: 0x20 MAG_F_AGGRESSIVE, 0x40 MAG_F_POPOPEN, 0x80 MAG_F_NO_SIMPL (fml-asm has no switch that clears 0x80).
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>
#include "fml.h"

int main(int argc, char *argv[])
{
	fml_opt_t opt;
	int c, n_seqs, n_utg;
	bseq1_t *seqs;
	fml_utg_t *utg;
	fml_opt_init(&opt);
	while ((c = getopt(argc, argv, "e:l:f:T:D:V:B:d:")) >= 0) {
		if (c == 'e') opt.ec_k = atoi(optarg);
		else if (c == 'l') opt.min_asm_ovlp = atoi(optarg);
		else if (c == 'f') opt.mag_opt.flag = strtol(optarg, 0, 0);
		else if (c == 'T') opt.mag_opt.trim_len = atoi(optarg);
		else if (c == 'D') opt.mag_opt.trim_depth = atoi(optarg);
		else if (c == 'V') opt.mag_opt.max_bvtx = atoi(optarg);
		else if (c == 'B') opt.mag_opt.max_bdist = atoi(optarg);
		else if (c == 'd') opt.mag_opt.max_bdiff = atoi(optarg);
	}
	if (argc == optind) return 1;
	seqs = bseq_read(argv[optind], &n_seqs);
	utg = fml_assemble(&opt, n_seqs, seqs, &n_utg);
	fml_utg_print(n_utg, utg);
	fml_utg_destroy(n_utg, utg);
	return 0;
}
