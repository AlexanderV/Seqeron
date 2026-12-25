#!/usr/bin/env python3
"""Random numbers of NumPy and R for the tests of NumPyRandom and MersenneTwister19937.

    python3 -I numpy_random_oracle.py <output.txt>     # needs numpy and Rscript

Lines (tab separated, lists comma separated):
  STATE  program  position  624 state words  next numbers: the words themselves (NumPy) or runif() (R, word * 2.3283064365386963e-10)
  DRAW   stream   seed      integers: one randint / integers(0, high) for every bound of BOUNDS   choice(n, size=n) for n = 1, 7, 96
                            shuffle of 0..99   random() afterwards (shows that all of them used up as many words)
"""
import subprocess
import sys
import numpy as np

BOUNDS = [1, 2, 3, 6, 96, 1000, 2**31, 3 * 2**30, 2**32 - 1, 2**32, 2**32 + 1, 3 * 2**61, 2**63 - 1]


def text(values):
    return ','.join(repr(v) for v in (v.item() if hasattr(v, 'item') else v for v in values))


with open(sys.argv[1], 'w') as out:
    for seed, skip in ((7, 0), (7, 1), (123, 1000), (5, 624)):
        state = np.random.RandomState(seed)
        state.randint(0, 2**32, size=skip, dtype=np.uint32)
        _, key, position, *_ = state.get_state()
        words = state.randint(0, 2**32, size=700, dtype=np.uint32)
        out.write(f'STATE\tNumPy\t{position}\t{text(key)}\t{text(words[[0, 1, 2, 3, 4, 623, 624, 698, 699]])}\n')
    r = '''for (skip in c(0, 1, 1000)) { set.seed(42); invisible(runif(skip)); s <- .Random.seed
           cat("STATE", "R", s[2], paste(sprintf("%.0f", s[-(1:2)] %% 2^32), collapse = ","),
               paste(sprintf("%.17g", runif(700)[c(1:5, 624, 625, 699, 700)]), collapse = ","), sep = "\\t"); cat("\\n") }'''
    out.write(subprocess.run(['Rscript', '-e', r], capture_output=True, text=True, check=True).stdout)
    for name in ('RandomState', 'PCG64', 'PCG64DXSM'):
        for seed in (0, 1, 2024, 77):
            if name == 'RandomState':
                g = np.random.RandomState(seed)
                integers = [g.randint(0, b, dtype=np.int64) for b in BOUNDS for _ in range(3)]
            else:
                g = np.random.Generator(getattr(np.random, name)(seed))
                integers = [g.integers(0, b) for b in BOUNDS for _ in range(3)]
            choices = [i for n in (1, 7, 96) for i in g.choice(n, size=n)]
            order = np.arange(100)
            g.shuffle(order)
            out.write(f'DRAW\t{name}\t{seed}\t{text(integers)}\t{text(choices)}\t{text(order)}\t{g.random()!r}\n')
