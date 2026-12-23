"""Oracle for TRANS-SPLICE-001: runs the original SUPPA code (MIT licence, github.com/comprna/SUPPA, files lib/event.py,
lib/var_event.py, lib/diff_tools.py) on generated data. SUPPA is not part of this repository; pass the directory that holds lib/.

  splice_suppa_oracle.py SUPPA_DIR events OUT [N]   N random loci: "T" lines are isoforms, "E" lines SUPPA's events
  splice_suppa_oracle.py SUPPA_DIR diff OUT [N]     N random events with 3+3 replicates and SUPPA's dPSI and p-values
  splice_suppa_oracle.py SUPPA_DIR variable OUT [N] as "events", but variable boundaries with tolerance 10, 15, 25, 0 in turn
  splice_suppa_oracle.py SUPPA_DIR classical OUT [N] N random events per design and SUPPA's classical test
  splice_suppa_oracle.py SUPPA_DIR isoforms OUT [N] N random genes with 3+3 replicates, SUPPA's transcript usage test
  splice_suppa_oracle.py SUPPA_DIR fixtures         the values locked in the unit tests

SUPPA matches mutually exclusive exons on the SUM of the two flanking splice sites (event.py, coord_match), so it also pairs
exons with different flanks, e.g. (100, 500) with (150, 450). Those events are marked "X"; the C# code requires equal flanks.

With variable boundaries SUPPA merges neighbouring events in place (var_event.py, merge_events): lists that already took a
neighbour's transcripts are passed on, and some lists are shared between events. The result then depends on transcript order.
"E" lines hold the direct neighbours only (SUPPA's own classes and overlap rules, merged from copies); "U" marks an event for
which unmodified SUPPA gives something else.
"""
import random
import sys
import types

import numpy as np
import statsmodels.sandbox.stats.multicomp as old_location
from statsmodels.stats.multitest import multipletests

old_location.multipletests = multipletests  # SUPPA imports it from where older statsmodels versions had it
sys.path.insert(0, sys.argv[1])
from lib import diff_tools  # noqa: E402
from lib.event import ALSS, ALTL, ALTR, ARSS, MXE, RI, SE  # noqa: E402
from lib.var_event import ALSSv, ALTLv, ALTRv, ARSSv, MXEv, RIv, SEv, VariableEvent  # noqa: E402

STRICT, VARIABLE = (SE, RI, MXE, ARSS, ALSS, ALTL, ALTR), (SEv, RIv, MXEv, ARSSv, ALSSv, ALTLv, ALTRv)


def merge_from_copies(self, threshold, overlap_fun):
    ids = [i for i in self.positive_ids if self.etype != "MX" or not is_sum_artefact("G;MX:" + i)]
    before = {i: (list(self.positive_ids[i]), list(self.negative_ids[i])) for i in ids}
    for i in ids:
        near = [j for j in ids if j == i or overlap_fun(i, j, threshold)]
        self.positive_ids[i] = [t for j in near for t in before[j][0]]
        self.negative_ids[i] = [t for j in near for t in before[j][1]]


def suppa_events(transcripts, strand, kinds=STRICT, tolerance=0):
    """{event id without gene: (inclusion transcripts, all transcripts)} of [(name, exons, tpm)]."""
    gene = types.SimpleNamespace(name="G", chr="c", strand=strand)
    gene.sortedTranscripts = [t[0] for t in transcripts] if len(transcripts) > 1 else []
    gene.sortedExons = {t[0]: sorted(set(t[1])) for t in transcripts}
    found = {}
    for kind in kinds:
        for line, _ in kind(gene, tolerance).export_events_ioe():
            _, _, event_id, including, every = line.rstrip("\n").split("\t")
            found[event_id] = (sorted(set(including.split(","))), sorted(set(every.split(","))))
    return found


def is_sum_artefact(event_id):
    if ";MX:" not in event_id:
        return False
    n = event_id.split(":", 2)[2][:-2].replace("-", ":").split(":")
    return (n[0], n[3]) != (n[4], n[7])


def random_locus(rng, variants=2):
    """Isoforms made by combining a few shared splice sites, so that all event classes occur."""
    slots, position = [], rng.randint(1, 50)
    for _ in range(rng.randint(2, 6)):
        starts = sorted({position + rng.choice((0, 0, 0, 10, 25)) for _ in range(variants)})
        ends = sorted({position + 60 + rng.choice((0, 0, 0, 15, 30)) for _ in range(variants)})
        slots.append((starts, ends))
        position += 120 + rng.randint(0, 60)
    transcripts = []
    for k in range(rng.randint(2, 6 if variants == 2 else 10)):
        exons = [(rng.choice(s), rng.choice(e)) for s, e in slots if rng.random() < 0.75]
        i = 0
        while i + 1 < len(exons):  # retain some introns
            if rng.random() < 0.12:
                exons[i:i + 2] = [(exons[i][0], exons[i + 1][1])]
            i += 1
        if exons:
            transcripts.append((f"t{k}", exons, round(rng.choice((0, rng.uniform(0, 50))), 3)))
    return transcripts


def write_events(path, count):
    rng = random.Random(19)
    with open(path, "w") as out:
        for g in range(count):
            transcripts, strand = random_locus(rng), rng.choice("+-")
            tpm = {t[0]: t[2] for t in transcripts}
            for name, exons, value in transcripts:
                out.write(f"T\tG{g}\t{strand}\t{name}\t{value}\t{','.join(f'{a}-{b}' for a, b in exons)}\n")
            for event_id, (including, every) in sorted(suppa_events(transcripts, strand).items()):
                total = sum(tpm[t] for t in every)
                psi = sum(tpm[t] for t in including) / total if total else float("nan")
                tag = "X" if is_sum_artefact(event_id) else "E"
                out.write(f"{tag}\tG{g}\tG{g}{event_id[1:]}\t{','.join(including)}\t{','.join(every)}\t{psi!r}\n")


def write_variable(path, count):
    rng, original, total, different = random.Random(28), VariableEvent.merge_events, 0, 0
    with open(path, "w") as out:
        for g in range(count):
            transcripts, strand, tolerance = random_locus(rng, 5), rng.choice("+-"), (10, 15, 25, 0)[g % 4]
            tpm = {t[0]: t[2] for t in transcripts}
            for name, exons, value in transcripts:
                out.write(f"T\tG{g}\t{strand}\t{name}\t{value}\t{','.join(f'{a}-{b}' for a, b in exons)}\t{tolerance}\n")
            unmodified = suppa_events(transcripts, strand, VARIABLE, tolerance)
            VariableEvent.merge_events = merge_from_copies
            direct = suppa_events(transcripts, strand, VARIABLE, tolerance)
            VariableEvent.merge_events = original
            for event_id, (including, every) in sorted(direct.items()):
                if is_sum_artefact(event_id):
                    continue
                expressed = sum(tpm[t] for t in every)
                psi = sum(tpm[t] for t in including) / expressed if expressed else float("nan")
                total += 1
                if unmodified[event_id] != (including, every):
                    different += 1
                    out.write(f"U\tG{g}{event_id[1:]}\n")
                out.write(f"E\tG{g}\tG{g}{event_id[1:]}\t{','.join(including)}\t{','.join(every)}\t{psi!r}\n")
    print(f"{total} events, unmodified SUPPA differs in {different}")


def suppa_classical(psi, paired, median=False, missing=0.0):
    """The tests and Delta PSI of diff_tools.classical_test, which itself reads files."""
    test = diff_tools.wilcoxon if paired else diff_tools.mannwhitneyu
    p = {}
    for e, (a, b) in psi.items():
        a, b = diff_tools.nan_eliminator(a, b, paired)
        try:
            p[e] = float(test(a, b).pvalue)
        except ValueError:
            p[e] = 1.0
        if p[e] != p[e]:
            p[e] = 1.0  # all PSI equal: scipy raised an error when SUPPA was written, and SUPPA then uses 1
    _, delta, discarded = diff_tools.calculate_delta_psi(psi, median, missing)
    kept = [e for e in psi if e not in discarded]
    adjusted = dict(zip(kept, multipletests([p[e] for e in kept], method="fdr_bh")[1]))
    return {e: (float(delta[e]), p[e], float(adjusted[e])) if e in adjusted else (float("nan"),) * 3 for e in psi}


def write_classical(path, count):
    rng = np.random.default_rng(29)
    with open(path, "w") as out:
        for n1, n2, paired, median, missing, digits in (
                (3, 3, 0, 0, 0, 6), (5, 7, 0, 0, 0, 6), (8, 20, 0, 1, 0, 6), (9, 12, 0, 0, 0, 6), (6, 6, 0, 0, 0.4, 1),
                (30, 25, 0, 0, 0.2, 2), (4, 4, 1, 0, 0, 6), (12, 12, 1, 0, 0.3, 1), (13, 13, 1, 1, 0, 1), (20, 20, 1, 0, 0, 1),
                (40, 40, 1, 0, 0, 9), (60, 60, 1, 0, 0.3, 3)):
            psi = {}
            for i in range(count):
                base = rng.uniform(0.1, 0.9)
                shift = rng.choice([0, 0, 0.2]) * rng.choice([-1, 1])
                sd = rng.choice([0, 0.05, 0.1, 0.1])
                groups = [np.round(np.clip(rng.normal(m, sd, n), 0, 1), digits) for m, n in ((base, n1), (base + shift, n2))]
                for values in groups:
                    if rng.random() < 0.2:
                        values[rng.random(len(values)) < 0.2] = np.nan
                psi[f"e{i}"] = tuple(list(map(float, v)) for v in groups)
            for e, values in suppa_classical(psi, paired, median, missing).items():
                out.write("\t".join([f"{n1},{n2},{paired},{median},{missing}", e, *(",".join(map(repr, v)) for v in psi[e]),
                                     *map(repr, values)]) + "\n")


def write_isoforms(path, count):
    """Transcript usage as `generateEvents -f ioi`, `psiPerIsoform`, `diffSplice -m empirical` see it: genes with one isoform
    included, expression of an 'event' = that of its gene."""
    rng = np.random.default_rng(30)
    tpm, psi, gene_tpm = {}, {}, {}
    for g in range(count):
        k, level = rng.integers(1, 5), 10 ** rng.uniform(-1, 3)
        usage = [rng.dirichlet(np.ones(k)) for _ in range(2)]
        if rng.random() < 0.7:
            usage[1] = usage[0]
        groups = [np.round(level * u[:, None] * rng.lognormal(0, 0.25, (k, 3)), 5) for u in usage]
        if rng.random() < 0.03:
            groups[0][:, 0] = 0
        totals = [v.sum(axis=0) for v in groups]
        for t in range(k):
            name = f"G{g};t{t}"
            tpm[name] = tuple(v[t].tolist() for v in groups)
            with np.errstate(invalid="ignore"):
                psi[name] = tuple((v[t] / s).tolist() for v, s in zip(groups, totals))
            gene_tpm[name] = tuple(s.tolist() for s in totals)
    result = suppa_diff(psi, gene_tpm, 1000, 0)
    with open(path, "w") as out:
        for e in tpm:
            values = result.get(e, (float("nan"),) * 4)
            out.write("\t".join([*e.split(";"), *(repr(float(v)) for v in (*tpm[e][0], *tpm[e][1], *values))]) + "\n")


def suppa_diff(psi, tpm, area, cutoff):
    """psi, tpm: {event: ([replicates 1], [replicates 2])}. Same call order as diff_tools.empirical_test."""
    absolute, delta, _ = diff_tools.calculate_delta_psi(psi, False, 0.0)
    expression = {e: [[v[0]], [v[1]]] for e, v in tpm.items()}  # one transcript carries the event's total
    log_tpm = diff_tools.calculate_transcript_abundance(expression, 0)
    between = diff_tools.merge_dict(absolute, log_tpm)
    replicates = diff_tools.create_replicates_distribution(between, psi, expression)
    names, p = diff_tools.calculate_events_pvals(between, replicates, area, absolute, cutoff)
    corrected = diff_tools.multiple_test_correction(names, p, 0.05)
    return {n: (delta[n], log_tpm[n], v, corrected[n]) for n, v in zip(names, p)}


def random_diff(count, seed):
    rng = np.random.default_rng(seed)
    psi, tpm = {}, {}
    for i in range(count):
        base, level = rng.uniform(0.1, 0.9), 10 ** rng.uniform(-1, 3)
        noise = 0.15 / (1 + np.log10(level + 1))
        shift = rng.choice([0, 0, 0, 0.3]) * rng.choice([-1, 1])
        psi[f"e{i}"] = tuple(list(map(float, np.round(np.clip(rng.normal(m, noise, 3), 0, 1), 6))) for m in (base, base + shift))
        tpm[f"e{i}"] = tuple(list(map(float, np.round(level * rng.lognormal(0, 0.2, 3), 6))) for _ in range(2))
    return psi, tpm


def write_diff(path, count):
    with open(path, "w") as out:
        for area, cutoff, seed in ((1000, 0, 1), (101, 0.05, 2), (100, 0, 3)):
            psi, tpm = random_diff(count, seed)
            result = suppa_diff(psi, tpm, area, cutoff)
            for e in psi:
                values = [*psi[e][0], *tpm[e][0], *psi[e][1], *tpm[e][1], *result[e]]
                out.write("\t".join([str(area), str(cutoff), e, *(repr(float(v)) for v in values)]) + "\n")


FIXTURE = [("t1", [(100, 200), (300, 400), (500, 600), (700, 800)], 10.0),
           ("t2", [(100, 200), (500, 600), (700, 800)], 30.0),
           ("t3", [(100, 200), (300, 400), (500, 640), (700, 800)], 5.0),
           ("t4", [(100, 200), (300, 400), (480, 600), (700, 800)], 15.0),
           ("t5", [(100, 200), (300, 600), (700, 800)], 20.0),
           ("t6", [(100, 200), (420, 450), (500, 600), (900, 950)], 0.0),
           ("t7", [(10, 50), (300, 400), (500, 600), (700, 800)], 40.0)]


def print_fixtures():
    tpm = {t[0]: t[2] for t in FIXTURE}
    for strand in "+-":
        for event_id, (including, every) in sorted(suppa_events(FIXTURE, strand).items()):
            print(event_id, ",".join(including), ",".join(t for t in every if t not in including),
                  repr(sum(tpm[t] for t in including) / sum(tpm[t] for t in every)))
        for tolerance in (0, 20):
            for event_id, (including, every) in sorted(suppa_events(FIXTURE, strand, VARIABLE, tolerance).items()):
                print("variable", tolerance, event_id, ",".join(including), ",".join(t for t in every if t not in including),
                      repr(sum(tpm[t] for t in including) / sum(tpm[t] for t in every)))
    psi, tpm = random_diff(12, 7)
    for e, values in suppa_diff(psi, tpm, 9, 0.02).items():
        print(e, psi[e], tpm[e], *(repr(float(v)) for v in values))


if __name__ == "__main__":
    mode = sys.argv[2]
    if mode == "fixtures":
        print_fixtures()
    else:
        n = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
        {"events": write_events, "diff": write_diff, "variable": write_variable, "classical": write_classical,
         "isoforms": write_isoforms}[mode](sys.argv[3], n)
