#!/usr/bin/env python3
"""Runs the unmodified bootstrap functions of MSA (bin/run_NNLS.py) and writes one JSON object per case.

    python3 -I msa_bootstrap_oracle.py <MSA bin directory> <output.jsonl.gz> <first case> <number of cases>

A case is one random catalog with one resampling scheme (--bootstrap_method), one random stream and one set of fit options.
  stream "RandomState": the loop of `run_NNLS.py --n_bootstrap 3 --seed <seed>`: np.random.seed(SeedSequence([seed, i])...)
                        for i = 1, 2, 3, then bootstrap_attributions().
  other streams       : not an option of MSA. The same functions run with np.random replaced by one Generator for all
                        replicates, so that Generator.choice / poisson / multinomial / shuffle are covered.
Replaced: numba (jit only compiles; an identity decorator runs the same Python). bootstrap_mutation_table is wrapped to
record the table it returns.
Keys: n = case, d = catalog, s = signatures (integers; a signature is the row divided by its sum), m = scheme, r = stream,
seed, o = [optimise_signatures, strategy, weak, strong, normalise_mutations], t = resampled catalogs, x = exposures
(mutations table) per replicate, c = exposures of the original catalog.
"""
import argparse
import gzip
import json
import sys
import types
import warnings

site, out, first, count = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
numba = types.ModuleType('numba')
numba.jit = lambda *a, **k: a[0] if a and callable(a[0]) else (lambda f: f)
sys.modules['numba'] = numba
sys.path.insert(0, site)
warnings.filterwarnings('ignore')
import numpy as np    # noqa: E402
import pandas as pd   # noqa: E402
import run_NNLS as M  # noqa: E402

METHODS = ['poisson', 'multinomial_weight', 'classic', 'bootstrap_residuals', 'binomial', 'multinomial']
STREAMS = ['RandomState', 'PCG64', 'RandomState', 'PCG64DXSM']
STRATEGIES = ['removal', 'addition', 'add-remove']
tables = []
real_table = M.bootstrap_mutation_table


def recording_table(*args, **kwargs):
    table = real_table(*args, **kwargs)
    tables.append(table)
    return table


class NumPyWithGenerator:
    """numpy, but np.random is one Generator."""

    def __init__(self, generator):
        self.random = generator

    def __getattr__(self, name):
        return getattr(np, name)


def number(value):
    value = float(value)
    return int(value) if value.is_integer() else value


def rows(table):
    return [[number(v) for v in row] for row in table]


M.bootstrap_mutation_table = recording_table
with gzip.GzipFile('', 'wb', fileobj=open(out, 'wb'), mtime=0) as target:
    for case in range(first, first + count):
        g = np.random.default_rng([2026, case])
        method = METHODS[case % 6]
        stream = STREAMS[case // 6 % 4]
        n_sigs = int(g.integers(1, 6))
        n = 1 if case % 97 == 5 else 96 if case % 41 == 7 else int(g.integers(n_sigs + 1, 25))
        n_sigs = min(n_sigs, n)
        weights = np.floor(g.gamma(0.5, 100, (n_sigs, n))).astype(int)
        weights[np.arange(n_sigs), g.permutation(n)[:n_sigs]] += 50
        sigs = weights / weights.sum(axis=1, keepdims=True)
        d = g.poisson(g.gamma(0.6, float(g.choice([5, 60, 2000])), n_sigs) @ sigs)
        d = d + g.poisson(1.5, n) * (g.random() < 0.5)
        if case % 53 == 11:
            d = d * 0
        real = g.random() < 0.35
        if real:
            d = np.round(d * g.uniform(0.3, 2.0, n), 3)
        optimise, normalise = bool(g.random() < 0.4), bool(g.random() < 0.3)
        strategy, weak, strong = STRATEGIES[int(g.integers(3))], *(float(g.choice([0.005, 0.01, 0.03, 0.1])) for _ in range(2))
        args = argparse.Namespace(bootstrap_method=method, optimise_signatures=optimise, optimisation_strategy=strategy,
                                  weak_threshold=weak, strong_threshold=strong, normalise_mutations=normalise,
                                  verbose=False, threshold_scan='trajectory', use_gpu=False)
        table = pd.DataFrame({'sample': d})
        signatures = pd.DataFrame(sigs.T, columns=[f'S{j}' for j in range(n_sigs)])
        selected = list(range(n_sigs))
        seed = int(g.integers(0, 2**31 - 1))
        M.np = np
        central, _ = M.attribute_at_thresholds(table.reindex(signatures.index), signatures, selected, args, [weak], [strong])
        if stream != 'RandomState':
            M.np = NumPyWithGenerator(np.random.Generator(getattr(np.random, stream)(seed)))
        tables.clear()
        exposures = []
        for i in range(1, 4):
            if stream == 'RandomState':
                np.random.seed(int(np.random.SeedSequence([seed, i]).generate_state(1)[0]))
            fits = M.bootstrap_attributions(table, signatures, selected, args, [weak], [strong], central)
            exposures.append(fits[(weak, strong)][1].values[0])
        record = dict(n=case, d=rows([d])[0], s=weights.tolist(), m=method, r=stream, seed=seed,
                      o=[optimise, strategy, weak, strong, normalise], t=rows(t.values[:, 0] for t in tables),
                      x=rows(exposures), c=rows([central[(weak, strong)][1].values[0]])[0])
        target.write((json.dumps(record, separators=(',', ':')) + '\n').encode())
