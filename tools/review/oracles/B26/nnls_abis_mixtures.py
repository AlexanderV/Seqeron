"""ONCO-IMMUNE-001 oracle: scipy.optimize.nnls on the 12 synthetic ABIS-Seq mixtures (1296 genes x 17 cell types).

The mixtures are those of cibersort_mixtures.py (planted fractions, multiplicative LCG noise of 0..60 %, rounded to 1/1024), so the C#
test ImmuneAnalyzer_NnlsReference_Tests.SolveNnls_12AbisMixtures_MatchScipy rebuilds bit-identical right-hand sides with its own LCG.
Prints, per mixture, the scipy solution x (17 values, 17 significant digits), the residual norm ||A x - b|| and ||b|| as C# literals.

usage: python3 nnls_abis_mixtures.py ABIS_sigmatrixRNAseq.tsv      (src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/)
"""
import sys

import numpy as np
import scipy
from scipy.optimize import nnls

import cibersort_mixtures as cm


def main(path):
    genes, cols, rows = cm.read_abis(path)
    mixtures = cm.build(genes, cols, rows)
    a = np.array(rows, dtype=float)
    print("// scipy %s numpy %s; A = %d genes x %d cell types" % (scipy.__version__, np.__version__, a.shape[0], a.shape[1]))
    worst_cols = 0
    for name, b in mixtures.items():
        b = np.array(b, dtype=float)
        x, rn = nnls(a, b, maxiter=10000)
        worst_cols = max(worst_cols, int((x > 0).sum()))
        print('        new("%s", new[] { %s }, %r, %r),' % (
            name, ", ".join(repr(float(v)) for v in x), float(rn), float(np.linalg.norm(b))))
    print("// cond(A) = %.1f; largest number of positive coefficients = %d" % (np.linalg.cond(a), worst_cols))


if __name__ == "__main__":
    main(sys.argv[1])
