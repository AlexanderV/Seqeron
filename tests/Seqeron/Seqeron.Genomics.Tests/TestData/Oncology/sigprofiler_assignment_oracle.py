"""Oracle of OncologyAnalyzer.DecomposeAndAssignSignatures: runs the unmodified spa_analyze() of SigProfilerAssignment as
sigProfilerExtractor() calls it after the extraction (decompose_fit_option=True, denovo_refit_option=True).

usage: python3 -I sigprofiler_assignment_oracle.py <site> <COSMIC_v3.4_SBS_GRCh37.txt> <out.jsonl.gz> <case or first:end> ...

<site>: unpacked wheels sigprofilerassignment 1.1.6 and sigprofilerplotting 1.6.0, separated by ':' when they are in two
directories. Replaced by stand-ins: the plots, joblib's process pool (run in this process), the progress bar, pdf2image,
SigProfilerMatrixGenerator (not used for a matrix). The reference signatures are given as signature_database.

The cases from 10000 on are for the other channels (SBS1536, SBS288, DBS78, ID83, CNV48, SV32), with artificial signatures. They
also hold cosmic_fit (a second call, cosmic_fit_option=True), exclude_signature_subgroups for all three steps, and the
probabilities of export_probabilities and export_probabilities_per_mutation. For the latter the input is "vcf": the stand-in for
SigProfilerMatrixGeneratorFunc returns the matrix and writes the *_seqinfo.txt files that the original writes, one line per mutation.
"subgroups" writes, for every subgroup and SBS, DBS and ID, the signatures that cosmic_fit leaves out; "channels" the labels of
the channels in the order of sigProfilerPlotting, which is that of the matrices of SigProfilerMatrixGenerator.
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


# ---- other channels, cosmic_fit, probabilities (cases from 10000 on) ----
FORMATS = ["SBS96", "SBS1536", "SBS288", "DBS78", "ID83", "CNV48", "SV32"]
# channels of the samples, of the references, collapse_to_SBS96
KINDS = [("SBS96", "SBS96", True), ("DBS78", "DBS78", True), ("ID83", "ID83", True), ("CNV48", "CNV48", True), ("SV32", "SV32", True),
         ("SBS1536", "SBS96", True), ("SBS1536", "SBS1536", True), ("SBS1536", "SBS1536", False), ("SBS288", "SBS96", True),
         ("SBS288", "SBS288", False)]
FLAGS = ["MMR_deficiency_signatures", "POL_deficiency_signatures", "HR_deficiency_signatures", "BER_deficiency_signatures",
         "Chemotherapy_signatures", "Immunosuppressants_signatures", "Treatment_signatures", "APOBEC_signatures", "Tobacco_signatures",
         "UV_signatures", "AA_signatures", "Colibactin_signatures", "Artifact_signatures", "Lymphoid_signatures"]


def labels(context):
    import sigProfilerPlotting
    with open(os.path.join(os.path.dirname(sigProfilerPlotting.__file__), "reference_formats", context + ".txt")) as lines:
        return lines.read().split()


def record_probabilities(value, args, kwargs):
    if "probabilities" in state:
        columns = [x for x in value.columns if x not in ("Sample Names", "MutationType")]
        state["signatures"].append([str(x) for x in columns])
        state["probabilities"].append([[numbers(row) for row in part[columns].to_numpy()] for _, part in value.groupby("Sample Names", sort=False)])


def record_mutations(value, args, kwargs):
    per_sample = []
    for matrix, name in zip(*value):
        matrix = matrix.set_index("Sample Names").sort_values(by=["Chr", "Pos"])  # as make_final_solution does before it writes the file
        for row in matrix.itertuples(index=False):
            per_sample.append([str(name), str(row[0]), int(row[1])] + numbers(row[3:]))
    state["mutations"].append(per_sample)


spy(sub, "probabilities", record_probabilities)
spy(sub, "probabilities_per_mutation", record_mutations)


def matrix_generator(project, genome, path, **options):
    """What SigProfilerMatrixGeneratorFunc leaves behind for spa_analyze: the matrix and the *_seqinfo.txt files."""
    genomes, variants = state["input"]
    folder = path + "/output/vcf_files/SNV"
    os.makedirs(folder)
    for contig in sorted({v[1] for v in variants}):
        with open("%s/%s_seqinfo.txt" % (folder, contig), "w") as file:
            for name, _, position, label in sorted((v for v in variants if v[1] == contig), key=lambda v: (v[0], v[2])):
                print("\t".join([name, contig, str(position), label, "1"]), file=file)
    return {"96": genomes}


sys.modules["SigProfilerMatrixGenerator.scripts.SigProfilerMatrixGeneratorFunc"].SigProfilerMatrixGeneratorFunc = matrix_generator


def make_class_case(case):
    rng = np.random.default_rng([34, case])
    context, reference_context, collapse = KINDS[case % len(KINDS)]
    index, reference_index = labels(context), labels(reference_context)
    prefix = {"SBS": "SBS", "DBS": "DBS", "ID8": "ID", "CNV": "CN", "SV3": "SV"}[context[:3]]
    known = sum(GROUPS, []) + sum(EXCLUDABLE.values(), []) if prefix == "SBS" else []
    pool = list(dict.fromkeys(known + [prefix + str(i) for i in range(1, 28)]))
    count = int(rng.integers(3, 9))
    names = [str(x) for x in rng.choice(pool, count, replace=False)]
    if prefix == "SBS":
        names = list(dict.fromkeys([x for group in GROUPS if rng.random() < 0.4 for x in group] + names))
    count, size = len(names), len(reference_index)
    weights = rng.dirichlet(np.full(size, rng.choice([2.5, 6.0]) / size), count).T
    weights = np.round(weights / weights.sum(axis=0), 4)
    weights[0] += 0.002  # a reference without a channel in common with a signature stops the program
    references = pd.DataFrame(weights, index=reference_index, columns=names)
    if reference_context == context:
        profiles = weights
    else:  # every reference channel spread over the finer channels
        place = {label: i for i, label in enumerate(reference_index)}
        inner = [place[label[1:8] if context == "SBS1536" else label[2:9]] for label in index]
        parts = rng.dirichlet(np.full(len(index) // size, 0.4), size)
        order = np.zeros(size, int)
        profiles = np.zeros((len(index), count))
        for i, j in enumerate(inner):
            profiles[i] = weights[j] * parts[j, order[j]]
            order[j] += 1
    planted = int(rng.integers(1, 4))
    mixture = np.zeros((len(index), planted))
    for j in range(planted):
        chosen = rng.choice(count, min(count, int(rng.integers(1, 5))), replace=False)
        mixture[:, j] = profiles[:, chosen] @ rng.dirichlet(np.full(len(chosen), rng.choice([0.5, 2.0])))
        if rng.random() < 0.4:
            noise = rng.choice([0.05, 0.3, 0.8])
            mixture[:, j] = (1 - noise) * mixture[:, j] + noise * rng.dirichlet(np.full(len(index), 4.0 / len(index)))
    denovo = np.round(mixture / mixture.sum(axis=0), 5)
    denovo[0, denovo.sum(axis=0) == 0] = 1.0
    samples = int(rng.integers(1, 4))
    activity = rng.gamma(0.6, 1.0, (planted, samples)) + 1e-9
    totals = rng.choice([15, 40, 400, 20000], samples) * rng.uniform(0.7, 1.5, samples)
    v = rng.poisson(mixture @ (activity / activity.sum(axis=0) * totals)).astype(float)
    v[0, v.sum(axis=0) < 1] = 3.0
    options = dict(add=0.05, remove=0.01, initial=0.05, novel=0.8, background=True, connected=True, genome="GRCh37", exclude=None)
    if rng.random() < 0.3:
        options.update(add=float(rng.choice([0.0, 0.02, 0.1])), remove=float(rng.choice([0.0, 0.01, 0.1])), initial=float(rng.choice([0.0, 0.05, 0.1])))
    options["background"] = bool(rng.random() < 0.8)
    options["connected"] = bool(rng.random() < 0.8)
    if rng.random() < 0.4 and prefix not in ("CN", "SV"):  # KeyError there
        options["exclude"] = [str(x) for x in rng.choice(FLAGS, int(rng.integers(1, 4)), replace=False)]
    options["collapse"] = collapse  # of the first call
    options["cosmic_collapse"] = context != reference_context or context == "SBS96"  # the program refuses to collapse the others
    genomes = pd.DataFrame(v.astype(int), index=pd.Index(index, name="MutationType"), columns=["S%d" % s for s in range(samples)])
    variants = []
    if context in ("SBS96", "SBS1536") and v.sum() < 150:
        for name in genomes:
            for label, number in genomes[name].items():
                for _ in range(number):
                    outer = ("", "") if context == "SBS1536" else [str(x) for x in rng.choice(list("ACGT"), 2)]
                    text = str(rng.choice(list("TUNB"))) + ":" + outer[0] + label + outer[1]
                    variants.append([name, str(rng.choice(["1", "2", "10", "X"])), int(rng.integers(3, 100000)), text])
    names = [str(x) for x in sub.make_letter_ids(planted, context)]
    return references, pd.DataFrame(denovo, index=index, columns=names), genomes, variants, options, context


def sparse(frame):
    return {str(name): {str(i): float(x) for i, x in enumerate(frame[name]) if x} for name in frame}


def run_class(case):
    references, denovo, genomes, variants, options, context = make_class_case(case)
    result = dict(case=case, context=context, options=options, variants=variants)
    for step in ("extracted", "cosmic"):
        state.clear()
        state.update(stage="refit", compositions=[], exposures=[], fits=[], decomposition=None, probabilities=[], signatures=[], mutations=[],
                     input=(genomes, variants))
        work, error, here = tempfile.mkdtemp(), None, os.getcwd()
        try:
            os.chdir(work)
            references.to_csv("references.txt", sep="\t")
            denovo.to_csv("denovo.txt", sep="\t")
            genomes.to_csv("samples.txt", sep="\t")
            with contextlib.redirect_stdout(io.StringIO()):
                decomposition.spa_analyze(
                    work if variants else "samples.txt", work + "/out", input_type="vcf" if variants else "matrix", signatures="denovo.txt",
                    signature_database="references.txt", genome_build="GRCh37", decompose_fit_option=step == "extracted",
                    denovo_refit_option=step == "extracted", cosmic_fit_option=step == "cosmic", nnls_add_penalty=options["add"],
                    nnls_remove_penalty=options["remove"], initial_remove_penalty=options["initial"], new_signature_thresh_hold=options["novel"],
                    add_background_signatures=options["background"], connected_sigs=options["connected"],
                    exclude_signature_subgroups=options["exclude"], collapse_to_SBS96=options["collapse" if step == "extracted" else "cosmic_collapse"], make_plots=False,
                    export_probabilities=True, export_probabilities_per_mutation=bool(variants), make_metadata=False, cpu=1)
        except BaseException as exception:  # sys.exit included
            error = "%s: %s" % (type(exception).__name__, str(exception)[:100])
        finally:
            os.chdir(here)
            shutil.rmtree(work)
            sub.plt.close("all")
        result[step] = {key: state[key] for key in ("compositions", "decomposition", "exposures", "fits", "signatures", "probabilities", "mutations")}
        result[step]["error"] = error
    return dict(result, references=sparse(references), denovo=sparse(denovo), v=sparse(genomes))


def subgroups():
    result = {}
    for context, prefix in (("SBS96", "SBS"), ("DBS78", "DBS"), ("ID83", "ID")):
        index = labels(context)
        letters = [""] + list("abcd")
        names = [prefix + str(i) + letter for i in range(1, 121) for letter in letters]
        rng = np.random.default_rng(34)
        references = pd.DataFrame(rng.dirichlet(np.ones(len(index)), len(names)).T, index=index, columns=names)
        genomes = pd.DataFrame({"S0": rng.integers(0, 9, len(index))}, index=pd.Index(index, name="MutationType"))
        for flag in FLAGS:
            work = tempfile.mkdtemp()
            references.to_csv(work + "/references.txt", sep="\t")
            genomes.to_csv(work + "/samples.txt", sep="\t")
            state.clear()
            state.update(stage="refit", exposures=[], fits=[], compositions=[], probabilities=[], signatures=[])
            with contextlib.redirect_stdout(io.StringIO()):
                decomposition.spa_analyze(
                    work + "/samples.txt", work + "/out", signature_database=work + "/references.txt", cosmic_fit_option=True,
                    decompose_fit_option=False, denovo_refit_option=False, exclude_signature_subgroups=[flag], nnls_add_penalty=9.0,
                    collapse_to_SBS96=False, make_plots=False, make_metadata=False, cpu=1)
            shutil.rmtree(work)
            result.setdefault(flag, []).extend(x for x in names if x not in state["signatures"][0])
    return result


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
        if argument == "subgroups":
            out.write((json.dumps(dict(case=-1, subgroups=subgroups()), separators=(",", ":")) + "\n").encode())
            continue
        if argument == "channels":
            out.write((json.dumps(dict(case=-2, channels={x: labels(x) for x in FORMATS}), separators=(",", ":")) + "\n").encode())
            continue
        begin, _, end = argument.partition(":")
        for number in range(int(begin), int(end or int(begin) + 1)):
            out.write((json.dumps(run(number) if number < 10000 else run_class(number), separators=(",", ":")) + "\n").encode())
