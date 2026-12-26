"""Oracle of OncologyAnalyzer.SelectRank: runs the unmodified sigProfilerExtractor() on random matrices.

usage: python3 sigprofiler_selectrank_oracle.py <site> <out.jsonl.gz> <case or first:end> ...

Cases from HIGH_RANKS on evaluate ranks from 8 on, where NumPy adds the stabilities in another order. Cases from CORRELATION on
use clustering_distance="correlation" and are otherwise like the first ones.

<site> is a directory with the unpacked wheels sigprofilerextractor 1.6.1, sigprofilerassignment 1.1.6 and
sigprofilerplotting 1.6.0. Replaced by stand-ins: PyTorch (the factorisations come from the function factorize below and
are written to the output), the process pools (run in this process), SigProfilerMatrixGenerator (not used for a matrix),
the plots. Everything from check_input_samples to stabVsRError is the original code.
"""
import contextlib
import gzip
import io
import json
import os
import shutil
import sys
import tempfile
import types
import warnings

import numpy as np
import pandas as pd
import scipy.io
import scipy.stats
import sklearn.metrics
import sklearn.mixture

warnings.filterwarnings("ignore")
site, target = sys.argv[1:3]
sys.path[:0] = site.split(os.pathsep)


def stand_in(name, **members):
    module = types.ModuleType(name)
    module.__dict__.update(members)
    module.__path__ = []
    sys.modules[name] = module
    parent, _, child = name.rpartition(".")
    if parent in sys.modules:
        setattr(sys.modules[parent], child, module)
    return module


def nothing(*args, **kwargs):
    return None


stand_in("torch", nn=None, __version__="none")
stand_in("torch.nn")
stand_in("psutil", Process=lambda pid: types.SimpleNamespace(memory_info=lambda: [0]),
         virtual_memory=lambda: types.SimpleNamespace(total=0))
stand_in("SigProfilerMatrixGenerator", __version__="none")
stand_in("SigProfilerMatrixGenerator.scripts")
for script in ("SigProfilerMatrixGeneratorFunc", "SVMatrixGenerator", "CNVMatrixGenerator"):
    stand_in("SigProfilerMatrixGenerator.scripts." + script)
stand_in("sigProfilerPlotting.sbs4608_interactive", plotInteractive=nothing)
import SigProfilerAssignment  # noqa: E402

stand_in("SigProfilerAssignment.decompose_subroutines")
stand_in("SigProfilerAssignment.decomposition")
from SigProfilerExtractor import sigpro, subroutines as sub  # noqa: E402

del sys.modules["torch"], sys.modules["torch.nn"]  # SciPy would take it for the real one


class SerialPool:
    def __init__(self, processes=None):
        pass

    def map(self, function, items):
        return [function(item) for item in items]

    def apply_async(self, function, args):
        value = function(*args)
        return types.SimpleNamespace(get=lambda: value)

    close = join = nothing


sub.SPAWN = types.SimpleNamespace(Pool=SerialPool)
sub.plt.savefig = nothing
sub.custom_signatures_plot = nothing
sub.tmb = types.SimpleNamespace(plotTMB=nothing)
sub.plot_ac = types.SimpleNamespace(plotActivity=nothing)

state = {}
HIGH_RANKS, CORRELATION = 10000, 20000


def six_digits(matrix):
    return np.array([[float("%.6g" % x) for x in row] for row in matrix])


def factorize(matrix, rank, rng, iterations):
    """Kullback-Leibler multiplicative updates from the start of nmf_cpu ("random"); W has column sums of 1.

    Both factors are rounded to 6 significant digits, so that the stored ones are the ones that were used."""
    w, h = rng.random((matrix.shape[0], rank)), rng.random((rank, matrix.shape[1]))
    for _ in range(iterations):
        h *= w.T @ (matrix / (w @ h)) / w.sum(axis=0)[:, None]
        w *= (matrix / (w @ h)) @ h.T / h.sum(axis=1)
    return six_digits(w / w.sum(axis=0)), six_digits(h * w.sum(axis=0)[:, None])


def parallel_runs(execution_parameters, genomes=1, totalProcesses=1, verbose=False, replicate_generators=None):
    runs = execution_parameters["NMF_replicates"]
    noise = replicate_generators[0][0].spawn(runs)
    starts = replicate_generators[1].spawn(runs)
    results, ws, hs, matrices = [], [], [], []
    for run in range(runs):
        matrix, totals = sub.prepare_replicate(
            pd.DataFrame(genomes), sub.Generator(sub.PCG64DXSM(noise[run])), execution_parameters["resample"],
            np.float64, execution_parameters["matrix_normalization"], execution_parameters["normalization_cutoff"])
        w, h = factorize(matrix, totalProcesses, sub.Generator(sub.PCG64DXSM(starts[run])), state["iterations"])
        diagnostics = sub.replicate_diagnostics(matrix, w, h, state["iterations"])
        results.append((w, sub.denormalize_samples(h, totals), diagnostics))
        ws.append(w.T.tolist())
        hs.append(h.tolist())
        matrices.append(matrix)
    state["w"].append(ws)
    state.setdefault("h", []).append(hs)
    state["replicates"] = matrices
    return results


sub.parallel_runs = parallel_runs
export_information, stab_vs_r_error = sub.export_information, sub.stabVsRError


def table_rows(frame):
    return [[None if np.isnan(x) else float(x) for x in row] for row in frame.to_numpy()]


def export(loop, mutation_type, output, index, colnames, **kwargs):
    export_information(loop, mutation_type, output, index, colnames, **kwargs)
    state["names"] = [str(name) for name in colnames]
    state["ranks"].append({
        "rank": loop[14], "signatures": loop[1].T.tolist(), "exposures": loop[2].tolist(),
        "stability": loop[6].tolist(), "total": loop[7].tolist(), "l2": loop[8]["L2_Norm_%"].tolist()})
    state.setdefault("spread", []).append({
        "signatures": loop[3].T.tolist(), "exposures": loop[4].tolist(), "replicates": loop[11].tolist(),
        "samples": table_rows(loop[8])})


def choose(csv, *args, **kwargs):
    table = pd.read_csv(csv)
    for row, rank in zip(table.itertuples(index=False), state["ranks"]):
        rank["minimum"], rank["frobenius"], rank["average"] = row[1], row[2], row[3]
    state["choices"] = []  # exome=False/True (sequence) x allow_stability_drop=False/True
    for sequence, drop in ((s, d) for s in ("genome", "exome") for d in (False, True)):
        options = dict(kwargs, sequence=sequence, allow_stability_drop=drop)
        try:
            solution, statistics = stab_vs_r_error(csv, *args, **options)
            state["choices"].append([int(solution), [str(p) for p in statistics["P-value"]]])
        except Exception:  # see run
            state["choices"].append(None)
    # The summary of the samples. Without the rank-sum test there is no walk, which could raise.
    summary = stab_vs_r_error(csv, *args, **dict(kwargs, statistics=False))[1].loc[:, "Mean Sample L1%":]
    summary = summary.map(lambda x: float(str(x).rstrip("%")))
    for row, rank in zip(table_rows(summary), state["spread"]):
        rank["summary"] = row
    solution, statistics = stab_vs_r_error(csv, *args, **kwargs)
    state["solution"] = int(solution)
    state["p"] = [str(p) for p in statistics["P-value"]]
    return solution, statistics


sub.export_information, sub.stabVsRError = export, choose


def make_case(case):
    rng = np.random.default_rng([21, case])
    channels, samples = int(rng.integers(5, 15)), int(rng.choice([1, 2, 3, 4, 6, 8, 10, 12]))
    high_ranks = HIGH_RANKS <= case < CORRELATION
    if high_ranks:
        channels, samples = int(rng.integers(8, 13)), int(rng.integers(8, 13))
    planted = int(rng.integers(1, 5))
    signatures = rng.dirichlet(np.full(channels, rng.choice([0.2, 0.5, 1.0])), planted).T
    scale = float(rng.choice([2, 20, 200, 2000, 20000]))
    exposures = rng.gamma(0.7, scale, (planted, samples))
    if rng.random() < 0.3:
        exposures[:, rng.integers(samples)] *= 40
    v = rng.poisson(signatures @ exposures).astype(float)
    resample = bool(rng.random() < 0.7)
    normalization = [("gmm", "100X", "log2", "none")[int(rng.integers(4))], int(rng.integers(1, int(8 * scale) + 2))][
        int(rng.random() < 0.4)]
    if not resample and rng.random() < 0.4:
        v = np.round(v * rng.uniform(0.3, 3.0, samples), 3)
    if rng.random() < 0.5 and not high_ranks:
        v[:, rng.random(samples) < 0.35] = 0.0
    if not v.any():
        v[0, 0] = 5.0
    if normalization == "log2":
        v[0, (v.sum(axis=0) > 0) & (v.sum(axis=0) < 1)] += 1.0
    low = int(rng.integers(1, 4))
    high = int(rng.integers(low, 6))
    if high_ranks:
        low = high = int(rng.integers(8, channels + 1))
    thresholds = [0.8, 0.2, 1.0] if rng.random() < 0.7 else np.round(rng.uniform([0, 0, 0], [1, 1, 1.6]), 2).tolist()
    runs = int(rng.integers(2, 4 if high_ranks else 6))
    return dict(case=case, v=v.tolist(), min=low, max=high, runs=runs, seed=int(rng.integers(2**31)),
                resample=resample, normalization=normalization, thresholds=thresholds), int(rng.choice([15, 60, 250]))


def run(case):
    data, iterations = make_case(case)
    state.clear()
    state.update(iterations=iterations, w=[], ranks=[], solution=None, p=None, names=None)
    v = np.array(data["v"])
    frame = pd.DataFrame(v, columns=["S%d" % s for s in range(v.shape[1])])
    frame.insert(0, "MutationType", ["c%02d" % c for c in range(v.shape[0])])
    work = tempfile.mkdtemp()
    error = None
    try:
        pd.DataFrame({"Seed": [data["seed"]]}).to_csv(work + "/Seeds.txt", sep="\t")
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            sigpro.sigProfilerExtractor(
                "matrix", work + "/out", frame, minimum_signatures=data["min"], maximum_signatures=data["max"],
                nmf_replicates=data["runs"], resample=data["resample"], matrix_normalization=data["normalization"],
                cpu=1, precision="double", seeds=work + "/Seeds.txt", stability=data["thresholds"][0],
                min_stability=data["thresholds"][1], combined_stability=data["thresholds"][2],
                stop_after_extraction=True, make_dashboard=False,
                clustering_distance="correlation" if case >= CORRELATION else "cosine")
    except Exception as exception:  # recorded: the walk of stabVsRError can leave its list
        error = "%s: %s" % (type(exception).__name__, exception)
    finally:
        shutil.rmtree(work)
        sub.plt.close("all")
    if case >= CORRELATION:
        data["distance"] = "correlation"
    data.update(kept=state["names"] and [int(name[1:]) for name in state["names"]], w=state["w"],
                h=state.get("h"), ranks=state["ranks"], spread=state.get("spread"), choices=state.get("choices"),
                replicate=state["replicates"][-1].tolist() if state["w"] else None, solution=state["solution"],
                p=state["p"], unstable="no signature over the thresh-hold" in printed.getvalue(), error=error)
    return data


with gzip.GzipFile(target, "wb", mtime=0) as out:
    for argument in sys.argv[3:]:
        begin, _, end = argument.partition(":")
        for number in range(int(begin), int(end or int(begin) + 1)):
            out.write((json.dumps(run(number), separators=(",", ":")) + "\n").encode())
