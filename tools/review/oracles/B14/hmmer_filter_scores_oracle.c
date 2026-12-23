/* Oracle for Plan7ProfileHmm.RunHmmerFilters: the filter scores and P-values of HMMER 3.4, computed by its own functions in the float variables of
 * p7_pipeline.c p7_Pipeline().
 *
 * Build (HMMER = configured and built hmmer-3.4 source tree):
 *   gcc -O2 -I$HMMER/src -I$HMMER/easel -I$HMMER/libdivsufsort hmmer_filter_scores_oracle.c -o hmmer_filter_scores \
 *       $HMMER/src/libhmmer.a $HMMER/easel/libeasel.a $HMMER/libdivsufsort/libdivsufsort.a -lm -lpthread
 * Input (stdin): one "profile.hmm<TAB>sequence" per line. Output per line, tab-separated: nullsc usc filtersc vfsc fwdsc (floats, %.9g = exact) and the
 * P-values msv, bias, viterbi, forward, forward with --nobias (doubles, %.17g = exact). fwdsc is nan where p7_ForwardParser throws.
 * The driver is hmmer_filter_thresholds_oracle.py.
 */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "p7_config.h"
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_exponential.h"
#include "esl_gumbel.h"
#include "hmmer.h"

static void ignore(int code, int use_errno, char *file, int line, char *format, va_list argp) { }

static double survival(float a, float b, const P7_OPROFILE *om, int mu, int lambda, int gumbel)
{
  float seq_score = (a - b) / eslCONST_LOG2;
  return gumbel ? esl_gumbel_surv(seq_score, om->evparam[mu], om->evparam[lambda]) : esl_exp_surv(seq_score, om->evparam[mu], om->evparam[lambda]);
}

int main(void)
{
  static char line[1 << 20];
  char errbuf[eslERRBUFSIZE];
  impl_Init();
  p7_FLogsumInit();
  esl_exception_SetHandler(&ignore);
  while (fgets(line, sizeof line, stdin)) {
    ESL_ALPHABET *abc = NULL;
    P7_HMMFILE *hfp = NULL;
    P7_HMM *hmm = NULL;
    ESL_DSQ *dsq = NULL;
    float nullsc, usc, filtersc, vfsc, fwdsc;
    char *seq = strchr(line, '\t');
    *seq++ = '\0';
    seq[strcspn(seq, "\r\n")] = '\0';
    if (p7_hmmfile_Open(line, NULL, &hfp, errbuf) != eslOK) p7_Fail("%s", errbuf);
    if (p7_hmmfile_Read(hfp, &abc, &hmm) != eslOK) p7_Fail("%s", hfp->errbuf);
    P7_BG *bg = p7_bg_Create(abc);
    P7_PROFILE *gm = p7_profile_Create(hmm->M, abc);
    P7_OPROFILE *om = p7_oprofile_Create(hmm->M, abc);
    p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);     /* hmmsearch.c */
    p7_oprofile_Convert(gm, om);
    p7_bg_SetFilter(bg, om->M, om->compo);            /* p7_pli_NewModel */
    int L = strlen(seq);
    esl_abc_CreateDsq(abc, seq, &dsq);
    p7_bg_SetLength(bg, L);
    p7_oprofile_ReconfigLength(om, L);
    P7_OMX *ox = p7_omx_Create(om->M, 0, L);
    p7_bg_NullOne(bg, dsq, L, &nullsc);
    p7_MSVFilter(dsq, L, om, ox, &usc);
    p7_bg_FilterScore(bg, dsq, L, &filtersc);
    p7_ViterbiFilter(dsq, L, om, ox, &vfsc);
    if (p7_ForwardParser(dsq, L, om, ox, &fwdsc) != eslOK) fwdsc = NAN;
    printf("%.9g\t%.9g\t%.9g\t%.9g\t%.9g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", nullsc, usc, filtersc, vfsc, fwdsc,
           survival(usc, nullsc, om, p7_MMU, p7_MLAMBDA, 1), survival(usc, filtersc, om, p7_MMU, p7_MLAMBDA, 1),
           survival(vfsc, filtersc, om, p7_VMU, p7_VLAMBDA, 1), survival(fwdsc, filtersc, om, p7_FTAU, p7_FLAMBDA, 0),
           survival(fwdsc, nullsc, om, p7_FTAU, p7_FLAMBDA, 0));
    p7_omx_Destroy(ox); free(dsq); p7_oprofile_Destroy(om); p7_profile_Destroy(gm); p7_bg_Destroy(bg);
    p7_hmm_Destroy(hmm); p7_hmmfile_Close(hfp); esl_alphabet_Destroy(abc);
  }
  return 0;
}
