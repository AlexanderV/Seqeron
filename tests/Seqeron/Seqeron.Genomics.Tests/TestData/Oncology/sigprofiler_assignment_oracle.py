"""Oracle of OncologyAnalyzer.DecomposeAndAssignSignatures: runs the unmodified spa_analyze() of SigProfilerAssignment as
sigProfilerExtractor() calls it after the extraction (decompose_fit_option=True, denovo_refit_option=True).

usage: python3 -I sigprofiler_assignment_oracle.py <site> <COSMIC_v3.4_SBS_GRCh37.txt> <out.jsonl.gz> <case or first:end> ...

<site>: unpacked wheels sigprofilerassignment 1.1.6 and sigprofilerplotting 1.6.0, separated by ':' when they are in two
directories. Replaced by stand-ins: the plots, joblib's process pool (run in this process), the progress bar, pdf2image,
SigProfilerMatrixGenerator (not used for a matrix). The reference signatures are given as signature_database.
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

warnings.filterwarnings("ignore")
site, cosmic_file, target = sys.argv[1:4]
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


stand_in("alive_progress", alive_bar=nothing)
stand_in("pdf2image", convert_from_path=nothing)
stand_in("SigProfilerMatrixGenerator", __version__="none")
stand_in("SigProfilerMatrixGenerator.scripts")
for script in ("SigProfilerMatrixGeneratorFunc", "CNVMatrixGenerator", "SVMatrixGenerator"):
    stand_in("SigProfilerMatrixGenerator.scripts." + script)
stand_in("sigProfilerPlotting.sbs4608_interactive", plotInteractive=nothing)
import SigProfilerAssignment  # noqa: E402

stand_in("SigProfilerAssignment.DecompositionPlots")
stand_in("SigProfilerAssignment.DecompositionPlots.PlotDecomposition")
from SigProfilerAssignment import decompose_subroutines as sub, decomposition, single_sample as ss  # noqa: E402

sub.Parallel = lambda **options: lambda calls: [function(*args, **kwargs) for function, args, kwargs in calls]

COSMIC = pd.read_csv(cosmic_file, sep="\t", index_col=0)
GROUPS = [["SBS1", "SBS5"], ["SBS2", "SBS13"], ["SBS7a", "SBS7b", "SBS7c", "SBS7d"], ["SBS10a", "SBS10b"], ["SBS17a", "SBS17b"]]
EXCLUDABLE = {"HR_deficiency_signatures": ["SBS3"], "BER_deficiency_signatures": ["SBS30", "SBS36"],
              "APOBEC_signatures": ["SBS2", "SBS13"], "UV_signatures": ["SBS7a", "SBS7b", "SBS7c", "SBS7d", "SBS38"]}
HALVES = 5000  # from this case on every total ends in .5, where the last bit decides how it is rounded
state = {}


def numbers(values):
    return [None if np.isnan(x) else ("inf" if np.isinf(x) else float(x)) for x in values]


def spy(module, name, after):
    original = getattr(module, name)

    def call(*args, **kwargs):
        value = original(*args, **kwargs)
        after(value, args, kwargs)
        return value

    setattr(module, name, call)


def composition(value, args, kwargs):
    if state["stage"] == "decompose":
        exposures = value[1]
        # what signature_decomposition derives from the exposures before it looks at the threshold
        l1 = np.linalg.norm(args[1] - args[0] @ exposures, ord=1) / np.linalg.norm(args[1], ord=1)
        state["compositions"].append({
            "exposures": {str(i): float(exposures[i]) for i in np.nonzero(exposures)[0]}, "l1": float(l1),
            "l2": float(value[2]), "cosine": float(value[3]), "kl": numbers([value[4]])[0], "r": numbers([value[5]])[0],
            "cosine4": float(value[6])})


def decomposed(value, args, kwargs):
    state["decomposition"] = {
        "global": [str(x) for x in value["globalsigids"] if x is not None], "novel": value["newsigids"],
        "map": {k: [str(x) for x in v] for k, v in value["dictionary"].items()},
        "percent": [[float(x) for x in row] for row in value["activity_percentages"]]}


spy(ss, "add_remove_signatures", composition)
spy(sub, "signature_decomposition", decomposed)
similarities = sub.calculate_similarities


def calculate(genomes, estimate, names):
    value = similarities(genomes, estimate, names)
    state["fits"].append([numbers(row) for row in value[0].to_numpy()])
    return value


sub.calculate_similarities = calculate
process_sample = sub.process_sample


def sample(args):
    if args[0] == 0:
        state["stage"] = "refit"
        state["exposures"].append([])
    value = process_sample(args)
    state["exposures"][-1].append([int(x) for x in value.astype(int)])
    return value


sub.process_sample = sample


def denovo_done(value, args, kwargs):
    state["stage"] = "decompose"


spy(sub, "make_final_solution", denovo_done)


def make_case(case):
    rng = np.random.default_rng([32, case])
    kind = int(rng.integers(10))
    labels = list(COSMIC.columns)
    if kind < 7:  # real signatures, with the names the label rules know
        count = len(labels) if kind == 6 and case >= 1000 else int(rng.integers(3, 16))
        chosen = set(rng.choice(labels, count, replace=False))
        for group in GROUPS:
            if rng.random() < 0.55:
                chosen |= set(group)
        references = COSMIC[[x for x in labels if x in chosen]]
    else:  # sparse artificial ones
        count = int(rng.integers(2, 14))
        weights = rng.dirichlet(np.full(96, rng.choice([0.03, 0.1, 0.4])), count).T
        weights = np.round(weights / weights.sum(axis=0), 4)
        names = list(rng.choice(sum(GROUPS, []) + ["X%d" % i for i in range(6)], count, replace=False))
        references = pd.DataFrame(weights, index=COSMIC.index, columns=names)
    planted = int(rng.integers(1, 6))
    mixture = np.zeros((96, planted))
    for j in range(planted):
        parts = rng.choice(references.shape[1], min(references.shape[1], int(rng.integers(1, 7))), replace=False)
        mixture[:, j] = references.to_numpy()[:, parts] @ rng.dirichlet(np.full(len(parts), rng.choice([0.5, 2.0])))
        if rng.random() < 0.6:
            noise = rng.choice([0.02, 0.1, 0.3, 0.8])
            mixture[:, j] = (1 - noise) * mixture[:, j] + noise * rng.dirichlet(np.full(96, rng.choice([0.1, 1.0])))
    denovo = np.round(mixture / mixture.sum(axis=0), 5)
    denovo[0, denovo.sum(axis=0) == 0] = 1.0
    samples = int(rng.integers(1, 6))
    activity = rng.gamma(0.6, 1.0, (planted, samples)) + 1e-9
    totals = rng.choice([8, 40, 300, 3000, 50000], samples) * rng.uniform(0.5, 1.5, samples)
    v = rng.poisson(mixture @ (activity / activity.sum(axis=0) * totals)).astype(float)
    if rng.random() < 0.2:
        v = np.round(v * rng.uniform(0.3, 3.0, samples), 3)
    v[0, v.sum(axis=0) < 1] = 3.0
    if case >= HALVES:
        v = np.floor(v)
        v[0] += 0.5
    options = dict(add=0.05, remove=0.01, initial=0.05, novel=0.8, background=True, connected=True, genome="GRCh37", exclude=None)
    if rng.random() < 0.4:
        options.update(add=float(rng.choice([0.0, 0.005, 0.02, 0.1])), remove=float(rng.choice([0.0, 0.003, 0.03, 0.1])),
                       initial=float(rng.choice([0.0, 0.01, 0.1])))
    if rng.random() < 0.25:
        options["novel"] = float(rng.choice([0.5, 0.9, 0.97]))
    options["background"] = bool(rng.random() < 0.7)
    options["connected"] = bool(rng.random() < 0.7)
    if rng.random() < 0.25:
        options["genome"] = "mm10"
    if rng.random() < 0.25:
        options["exclude"] = [str(x) for x in rng.choice(sorted(EXCLUDABLE), int(rng.integers(1, 3)), replace=False)]
    names = [str(x) for x in sub.make_letter_ids(planted, "SBS96")]
    if rng.random() < 0.15:  # de novo names to which the label rules apply
        names = [str(x) for x in rng.choice(["SBS1", "SBS5", "SBS2", "SBS13", "SBS7a", "SBS7c", "Y"], planted, replace=False)]
    references = references.drop(columns=[x for x in names if x in references])  # the library wants different names
    stored = list(references.columns) if kind < 7 else {
        name: {str(i): float(x) for i, x in enumerate(references[name]) if x} for name in references}
    return references, stored, pd.DataFrame(denovo, index=COSMIC.index, columns=names), v, options


def run(case):
    references, stored, denovo, v, options = make_case(case)
    state.clear()
    state.update(stage="refit", compositions=[], exposures=[], fits=[], decomposition=None)
    work, error, here = tempfile.mkdtemp(), None, os.getcwd()
    try:
        os.chdir(work)
        references.to_csv("references.txt", sep="\t")
        denovo.to_csv("denovo.txt", sep="\t")
        genomes = pd.DataFrame(v, index=pd.Index(COSMIC.index, name="MutationType"), columns=["S%d" % s for s in range(v.shape[1])])
        genomes.to_csv("samples.txt", sep="\t")
        with contextlib.redirect_stdout(io.StringIO()):
            decomposition.spa_analyze(
                "samples.txt", work + "/out", signatures="denovo.txt", signature_database="references.txt",
                genome_build=options["genome"], decompose_fit_option=True, denovo_refit_option=True, cosmic_fit_option=False,
                nnls_add_penalty=options["add"], nnls_remove_penalty=options["remove"], initial_remove_penalty=options["initial"],
                new_signature_thresh_hold=options["novel"], add_background_signatures=options["background"],
                connected_sigs=options["connected"], exclude_signature_subgroups=options["exclude"],
                make_plots=False, export_probabilities=False, make_metadata=False, cpu=1)
    except BaseException as exception:  # sys.exit included
        error = "%s: %s" % (type(exception).__name__, str(exception)[:100])
    finally:
        os.chdir(here)
        shutil.rmtree(work)
        sub.plt.close("all")
    options["exclude"] = [x for key in EXCLUDABLE if key in (options["exclude"] or []) for x in EXCLUDABLE[key]]
    return dict(case=case, references=stored, denovo={n: [round(x * 1e5) for x in denovo[n]] for n in denovo.columns},
                v=[[int(x) if x == int(x) else x for x in column] for column in v.T.tolist()], options=options,
                compositions=state["compositions"], decomposition=state["decomposition"], exposures=state["exposures"],
                fits=state["fits"], error=error)


with gzip.GzipFile(target, "wb", mtime=0) as out:
    for argument in sys.argv[4:]:
        begin, _, end = argument.partition(":")
        for number in range(int(begin), int(end or int(begin) + 1)):
            out.write((json.dumps(run(number), separators=(",", ":")) + "\n").encode())
