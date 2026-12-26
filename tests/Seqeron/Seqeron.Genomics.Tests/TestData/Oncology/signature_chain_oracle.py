#!/usr/bin/env python3
"""Chained oracle of the signature units: variants -> SBS96 catalog -> normalisation -> extraction and rank ->
matching -> refit -> bootstrap -> presence rule. Steps 1, 2, 3, 5 and 6 are the original programs; the argmax of
step 4 and the 0.06 cut-off of step 7 are two lines each, written here after `cos_sim` and `whichSignatures.R`, and
the NMF factors of step 3 come from the stand-in of sigprofiler_selectrank_oracle.py (the reference factorises in
PyTorch, so both sides are given the same factors).

    python3 -I signature_chain_oracle.py <smg site> <extractor site> <MSA bin> <deconstructSigs> <sigminer> \
        <out.jsonl.gz> [first] [count]

The sites are the directories the wheels were unpacked into, as for sigprofiler_sbs96_oracle.py (<smg site>) and
sigprofiler_selectrank_oracle.py (<extractor site>); <MSA bin> is the `bin` directory of MSA and the last two
arguments are the checkouts of deconstructSigs and sigminer (the R part runs through signature_chain_oracle.R,
which needs the packages nnls and quadprog in R_LIBS).

Step by step, in this order:
  1. SigProfilerMatrixGenerator 1.6.0 `convertVCF`, `catalogue_generator_single`, `matrix_generator` turn the
     variants of every sample into its SBS96 catalog -- through sigprofiler_sbs96_oracle.py, which this script
     imports, so both oracles run the same code on the same kind of reference files.
  2. deconstructSigs 1.9.0 `getTriContextFraction(..., "exome2genome")` normalises the catalog of sample 0.
  3. SigProfilerExtractor 1.6.1 `sigProfilerExtractor()` from `check_input_samples` to `stabVsRError` extracts the
     signatures of every candidate rank and selects one -- through sigprofiler_selectrank_oracle.py, which this
     script imports for its stand-ins (PyTorch, the pools, the plots) and its NMF factors: the factors are part of
     a case, so that the C# side starts from the same ones.
  4. SigProfilerExtractor `cos_sim` labels every extracted signature of the selected rank with the COSMIC
     signature closest to it (nearest reference, first on ties).
  5. scipy `nnls` and sigminer 2.4.1 `sig_fit(method = "QP")` refit the catalog of sample 0 to those COSMIC
     signatures.
  6. MSA `bootstrap_attributions()` with `--bootstrap_method binomial` and the seeds of `run_NNLS.py --seed`
     resamples that catalog and refits every replicate; `numpy.percentile` gives the confidence interval.
  7. The deconstructSigs presence rule (weights / sum, `weights[weights < 0.06] <- 0`) on the exposures of step 5
     names the signatures that are present.

One JSON object per case; the keys are listed in the README next to the script.
"""

import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
import types

import numpy as np
import scipy.optimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
COSMIC = os.path.join(HERE, "..", "Cosmic", "COSMIC_v3.4_SBS_GRCh37.txt")
# The reference signatures the chain fits to: two clock-like, two APOBEC, one proofreading (COSMIC v3.4 columns).
REFERENCE_SIGNATURES = ["SBS1", "SBS2", "SBS5", "SBS13", "SBS10a"]
SAMPLES = 4


def read_cosmic():
    with open(COSMIC) as handle:
        header = handle.readline().split("\t")[1:]
        rows = [line.split("\t") for line in handle if line.strip()]
    labels = [row[0] for row in rows]
    columns = {name.strip(): np.array([float(row[i + 1]) for row in rows]) for i, name in enumerate(header)}
    return labels, columns


def make_case(case, contigs):
    """Reference contigs and one variant list per sample.

    Every case has two mutational "processes", each a (mutated base, substituted base) preference; a sample mixes
    them with random weights, so that the samples of a case have a common structure for the extraction to find.
    A few variants are ones the original rejects (an indel, a two-base allele, a lower-case base).
    """
    rng = random.Random(90000 + case)
    reference = {}
    for contig in contigs:
        length = rng.randrange(220, 420)
        reference[contig] = "".join(
            rng.choice("ACGT" if rng.random() > 0.04 else "N") for _ in range(length))

    processes = []
    while len(processes) < 2:
        reference_base, alternate = rng.choice("CT"), rng.choice("ACGT")
        if reference_base != alternate:
            processes.append((reference_base, alternate))

    samples = []
    for _ in range(SAMPLES):
        share = rng.random()
        variants = []
        for contig, bases in reference.items():
            positions = {base: [i + 1 for i, b in enumerate(bases) if b == base] for base in "ACGT"}
            for _ in range(rng.randrange(40, 90)):
                reference_base, alternate = processes[0] if rng.random() < share else processes[1]
                if rng.random() < 0.25:  # the purine strand of the same substitution
                    reference_base, alternate = (
                        {"A": "T", "C": "G", "G": "C", "T": "A"}[b] for b in (reference_base, alternate))
                if not positions[reference_base]:
                    continue
                position = rng.choice(positions[reference_base])
                if rng.random() < 0.05:
                    alternate = rng.choice(["-", alternate + rng.choice("ACGT"), alternate.lower()])
                variants.append((contig, position, reference_base, alternate))
        rng.shuffle(variants)
        samples.append(variants)
    return reference, samples


def catalogs(site, cases):
    """Step 1: the unmodified SigProfilerMatrixGenerator on every sample of every case."""
    import sigprofiler_sbs96_oracle as sbs

    originals = sbs.load_originals(site)
    work = tempfile.mkdtemp(prefix="chainoracle")
    try:
        for case in cases:
            for variants in case["samples"]:
                catalog, analyzed, _skipped, _why = sbs.run_original(
                    *originals, case["reference"], variants, work)
                case["catalog"].append(catalog)
                case["analyzed"].append(analyzed)
    finally:
        import shutil

        shutil.rmtree(work, ignore_errors=True)


def normalise_and_refit(deconstruct_sigs, sigminer, cases, channels, signatures):
    """Steps 2 and 5b: deconstructSigs getTriContextFraction and sigminer sig_fit, through the R script."""
    work = tempfile.mkdtemp(prefix="chainoracleR")
    try:
        source, target = os.path.join(work, "in.tsv"), os.path.join(work, "out.tsv")
        with open(source, "w") as handle:
            for case in cases:
                print("CASE", case["case"], sep="\t", file=handle)
                print("CHAN", ",".join(channels), sep="\t", file=handle)
                print("D", ",".join("%.17g" % case["catalog"][0][label] for label in channels), sep="\t", file=handle)
                for name in REFERENCE_SIGNATURES:
                    print("S", name, ",".join("%.17g" % x for x in signatures[name]), sep="\t", file=handle)
        subprocess.run(
            ["Rscript", os.path.join(HERE, "signature_chain_oracle.R"), deconstruct_sigs, sigminer, source, target],
            check=True)
        by_case = {str(case["case"]): case for case in cases}
        for line in open(target):
            kind, number, values = line.rstrip("\n").split("\t")
            by_case[number]["norm" if kind == "NORM" else "qp"] = [float(x) for x in values.split(",")]
    finally:
        import shutil

        shutil.rmtree(work, ignore_errors=True)


def extract(site, cases, channels, signatures):
    """Steps 3 and 4: the unmodified sigProfilerExtractor() and its cos_sim."""
    sys.argv = [sys.argv[0], site, os.path.join(tempfile.mkdtemp(prefix="chainoracleX"), "unused.jsonl.gz")]
    import sigprofiler_selectrank_oracle as extractor  # sets up the stand-ins and the NMF factors
    from SigProfilerExtractor import subroutines as sub

    for case in cases:
        matrix = np.array([[float(case["catalog"][s][label]) for s in range(SAMPLES)] for label in channels])
        extractor.state.clear()
        extractor.state.update(iterations=40, w=[], ranks=[], solution=None, p=None, names=None)
        frame = extractor.pd.DataFrame(matrix, columns=["S%d" % s for s in range(SAMPLES)])
        frame.insert(0, "MutationType", channels)
        work = tempfile.mkdtemp(prefix="chainoracleX")
        try:
            extractor.pd.DataFrame({"Seed": [case["seed"]]}).to_csv(work + "/Seeds.txt", sep="\t")
            with extractor.contextlib.redirect_stdout(extractor.io.StringIO()) as printed:
                extractor.sigpro.sigProfilerExtractor(
                    "matrix", work + "/out", frame, minimum_signatures=case["min"], maximum_signatures=case["max"],
                    nmf_replicates=case["runs"], resample=True, matrix_normalization="gmm", cpu=1,
                    precision="double", seeds=work + "/Seeds.txt", stop_after_extraction=True, make_dashboard=False)
            # The walk of stabVsRError can leave its list when no rank is stable; such a case is left out.
            case["unstable"] = "no signature over the thresh-hold" in printed.getvalue()
        except Exception as exception:  # noqa: BLE001 - recorded, the case is dropped below
            case["error"] = "%s: %s" % (type(exception).__name__, exception)
            continue
        finally:
            import shutil

            shutil.rmtree(work, ignore_errors=True)
            sub.plt.close("all")
        case["kept"] = [int(name[1:]) for name in extractor.state["names"]]
        case["w"] = extractor.state["w"]
        case["ranks"] = extractor.state["ranks"]
        case["solution"] = extractor.state["solution"]
        case["p"] = extractor.state["p"]
        case["fits"] = [{key: rank[key] for key in ("samples", "summary")} for rank in extractor.state["spread"]]

        selected = next(rank for rank in case["ranks"] if rank["rank"] == case["solution"])
        case["match"] = []
        for extracted in selected["signatures"]:
            similarity = [sub.cos_sim(np.array(extracted), signatures[name]) for name in REFERENCE_SIGNATURES]
            best = int(np.argmax(similarity))
            case["match"].append([best, similarity[best]])


def bootstrap(msa_bin, cases, channels, signatures):
    """Steps 5a, 6 and 7: scipy nnls, the unmodified MSA bootstrap and the deconstructSigs presence rule."""
    numba = types.ModuleType("numba")
    numba.jit = lambda *a, **k: a[0] if a and callable(a[0]) else (lambda f: f)
    sys.modules["numba"] = numba
    sys.path.insert(0, msa_bin)
    import argparse

    import pandas as pd
    import run_NNLS as msa

    matrix = np.array([signatures[name] for name in REFERENCE_SIGNATURES]).T
    options = argparse.Namespace(
        bootstrap_method="binomial", optimise_signatures=False, optimisation_strategy="removal",
        weak_threshold=0.01, strong_threshold=0.01, normalise_mutations=False, verbose=False,
        threshold_scan="trajectory", use_gpu=False)
    for case in cases:
        counts = np.array([float(case["catalog"][0][label]) for label in channels])
        case["nnls"] = list(scipy.optimize.nnls(matrix, counts)[0])
        table = pd.DataFrame({"sample": counts}, index=channels)
        frame = pd.DataFrame(matrix, columns=REFERENCE_SIGNATURES, index=channels)
        selected = list(range(len(REFERENCE_SIGNATURES)))
        central, _ = msa.attribute_at_thresholds(table, frame, selected, options, [0.01], [0.01])
        replicates = []
        for i in range(1, case["replicates"] + 1):
            np.random.seed(int(np.random.SeedSequence([case["seed"], i]).generate_state(1)[0]))
            fits = msa.bootstrap_attributions(table, frame, selected, options, [0.01], [0.01], central)
            replicates.append(list(fits[(0.01, 0.01)][1].values[0]))
        case["boot"] = replicates
        draws = np.array(replicates)
        case["ci"] = [
            [float(np.percentile(draws[:, j], 2.5)), float(np.percentile(draws[:, j], 97.5)), float(draws[:, j].mean())]
            for j in range(len(REFERENCE_SIGNATURES))]

        # deconstructSigs: weights / sum, then weights[weights < signature.cutoff] <- 0 with cutoff 0.06.
        exposures = np.array(case["nnls"])
        weights = exposures / exposures.sum() if exposures.sum() > 0 else exposures
        case["present"] = [[name, float(weight)] for name, weight in zip(REFERENCE_SIGNATURES, weights)
                           if weight >= 0.06]


def main():
    smg, extractor_site, msa_bin, deconstruct_sigs, sigminer, out_path = sys.argv[1:7]
    first = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    count = int(sys.argv[8]) if len(sys.argv) > 8 else 3
    labels, columns = read_cosmic()
    signatures = {name: columns[name] for name in REFERENCE_SIGNATURES}

    cases = []
    for case in range(first, first + count):
        rng = random.Random(case)
        cases.append(dict(
            case=case, reference={}, samples=[], catalog=[], analyzed=[], min=1, max=3,
            runs=rng.choice([3, 4]), seed=rng.randrange(2 ** 31), replicates=rng.choice([3, 5])))
        cases[-1]["reference"], cases[-1]["samples"] = make_case(case, ["1", "7"] if case % 2 else ["X"])

    catalogs(smg, cases)
    normalise_and_refit(deconstruct_sigs, sigminer, cases, labels, signatures)
    extract(extractor_site, cases, labels, signatures)
    cases = [case for case in cases if "error" not in case]
    bootstrap(msa_bin, cases, labels, signatures)

    with gzip.GzipFile(out_path, "wb", mtime=0) as target:
        for case in cases:
            case["channels"] = labels
            case["names"] = REFERENCE_SIGNATURES
            case["catalog"] = [[value[label] for label in labels] for value in case["catalog"]]
            case["variants"] = [[" ".join(str(field) for field in variant) for variant in sample]
                                for sample in case["samples"]]
            del case["samples"]
            target.write((json.dumps(case, separators=(",", ":")) + "\n").encode())


if __name__ == "__main__":
    main()
