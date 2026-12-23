/* PROTMOTIF-HMM-001 oracle: HMMER 3.4's own generic Viterbi / Forward (p7_GViterbi, p7_GForward) on a GLOCAL profile whose length model
 * expects 0 flanking residues (p7_UNIGLOCAL, L = 0: N/C loops = 0, moves = 1), i.e. the log-odds of B -> M1..MM -> E over the whole sequence.
 * This is what Plan7ProfileHmm.ViterbiScore / ForwardScore compute.
 *
 * One JSON line per (profile, sequence): {"acc", "id", "vit", "fwd", "vitCore", "fwdCore"} (nats).
 *   vit/fwd           HMMER's search profile unchanged (insert log-odds hardwired to 0, B->M1 = 1 - t(B->D1)).
 *   vitCore/fwdCore   the same DP with the core-model values of the .hmm file put back: insert log-odds = ln(ins/bg) and B->M1 = t(B->M1)
 *                     (Durbin et al. 5.4; the "original (informative) insert setting" kept in modelconfig.c under #if 0).
 *
 * Build in an unpacked + built hmmer-3.4 tree (http://eddylab.org/software/hmmer/hmmer-3.4.tar.gz):
 *   gcc -O1 -Isrc -Ieasel -Ilibdivsufsort -o glocal hmmer_glocal_oracle.c -Lsrc -Leasel -Llibdivsufsort -lhmmer -leasel -ldivsufsort -lm -lpthread
 * Run:  ./glocal <seqs.fa> <a.hmm> [<b.hmm> ...] | gzip -9n > plan7_glocal_oracle.jsonl.gz
 */
#include "p7_config.h"
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_sq.h"
#include "esl_sqio.h"
#include "hmmer.h"

static void score(P7_PROFILE *gm, ESL_SQ *sq, double *v, double *f)
{
  P7_GMX *gx = p7_gmx_Create(gm->M, sq->n);
  float   sc;
  p7_GViterbi(sq->dsq, sq->n, gm, gx, &sc); *v = sc;
  p7_gmx_Reuse(gx);
  p7_GForward(sq->dsq, sq->n, gm, gx, &sc); *f = sc;
  p7_gmx_Destroy(gx);
}

int main(int argc, char **argv)
{
  p7_FLogsumInit();
  for (int a = 2; a < argc; a++) {
    P7_HMMFILE *hfp = NULL; P7_HMM *hmm = NULL; ESL_ALPHABET *abc = NULL; char err[eslERRBUFSIZE];
    if (p7_hmmfile_Open(argv[a], NULL, &hfp, err) != eslOK) p7_Fail("%s", err);
    if (p7_hmmfile_Read(hfp, &abc, &hmm) != eslOK) p7_Fail("read %s", hfp->errbuf);
    P7_BG *bg = p7_bg_Create(abc);
    P7_PROFILE *gm = p7_profile_Create(hmm->M, abc), *gc = p7_profile_Create(hmm->M, abc);
    p7_ProfileConfig(hmm, bg, gm, 0, p7_UNIGLOCAL);
    p7_ProfileConfig(hmm, bg, gc, 0, p7_UNIGLOCAL);
    p7P_TSC(gc, 0, p7P_BM) = log(hmm->t[0][p7H_MM]);
    for (int k = 1; k < hmm->M; k++) {
      float sc[p7_MAXCODE];
      for (int x = 0; x < abc->Kp; x++) sc[x] = -eslINFINITY;
      for (int x = 0; x < abc->K; x++) sc[x] = log((double) hmm->ins[k][x] / bg->f[x]);
      esl_abc_FExpectScVec(abc, sc, bg->f);
      for (int x = 0; x < abc->Kp; x++) p7P_ISC(gc, k, x) = sc[x];
    }
    ESL_SQFILE *sfp = NULL; ESL_SQ *sq = esl_sq_CreateDigital(abc);
    esl_sqfile_OpenDigital(abc, argv[1], eslSQFILE_FASTA, NULL, &sfp);
    while (esl_sqio_Read(sfp, sq) == eslOK) {
      double v, f, vc, fc;
      score(gm, sq, &v, &f); score(gc, sq, &vc, &fc);
      printf("{\"acc\":\"%.7s\",\"id\":\"%s\",\"vit\":%.5f,\"fwd\":%.5f,\"vitCore\":%.5f,\"fwdCore\":%.5f}\n", hmm->acc, sq->name, v, f, vc, fc);
      esl_sq_Reuse(sq);
    }
    esl_sqfile_Close(sfp); esl_sq_Destroy(sq);
    p7_profile_Destroy(gm); p7_profile_Destroy(gc); p7_bg_Destroy(bg); p7_hmm_Destroy(hmm); p7_hmmfile_Close(hfp); esl_alphabet_Destroy(abc);
  }
  return 0;
}
