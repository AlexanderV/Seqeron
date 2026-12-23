"""Oracle for TRANS-SPLICE-001: runs the original SUPPA code (MIT licence, github.com/comprna/SUPPA, files lib/event.py,
lib/var_event.py, lib/diff_tools.py) on generated data. SUPPA is not part of this repository; pass the directory that holds lib/.

  splice_suppa_oracle.py SUPPA_DIR events OUT [N]   N random loci: "T" lines are isoforms, "E" lines SUPPA's events
  splice_suppa_oracle.py SUPPA_DIR diff OUT [N]     N random events with 3+3 replicates and SUPPA's dPSI and p-values
  splice_suppa_oracle.py SUPPA_DIR fixtures         the values locked in the unit tests

SUPPA matches mutually exclusive exons on the SUM of the two flanking splice sites (event.py, coord_match), so it also pairs
exons with different flanks, e.g. (100, 500) with (150, 450). Those events are marked "X"; the C# code requires equal flanks.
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


def suppa_events(transcripts, strand):
    """{event id without gene: (inclusion transcripts, all transcripts)} of [(name, exons, tpm)]."""
    gene = types.SimpleNamespace(name="G", chr="c", strand=strand)
    gene.sortedTranscripts = [t[0] for t in transcripts] if len(transcripts) > 1 else []
    gene.sortedExons = {t[0]: sorted(set(t[1])) for t in transcripts}
    found = {}
    for kind in (SE, RI, MXE, ARSS, ALSS, ALTL, ALTR):
        for line, _ in kind(gene, 0).export_events_ioe():
            _, _, event_id, including, every = line.rstrip("\n").split("\t")
            found[event_id] = (sorted(set(including.split(","))), sorted(set(every.split(","))))
    return found


def is_sum_artefact(event_id):
    if ";MX:" not in event_id:
        return False
    n = event_id.split(":", 2)[2][:-2].replace("-", ":").split(":")
    return (n[0], n[3]) != (n[4], n[7])


def random_locus(rng):
    """Isoforms made by combining a few shared splice sites, so that all event classes occur."""
    slots, position = [], rng.randint(1, 50)
    for _ in range(rng.randint(2, 6)):
        starts = sorted({position + rng.choice((0, 0, 0, 10, 25)) for _ in range(2)})
        ends = sorted({position + 60 + rng.choice((0, 0, 0, 15, 30)) for _ in range(2)})
        slots.append((starts, ends))
        position += 120 + rng.randint(0, 60)
    transcripts = []
    for k in range(rng.randint(2, 6)):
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
    psi, tpm = random_diff(12, 7)
    for e, values in suppa_diff(psi, tpm, 9, 0.02).items():
        print(e, psi[e], tpm[e], *(repr(float(v)) for v in values))


if __name__ == "__main__":
    mode = sys.argv[2]
    if mode == "fixtures":
        print_fixtures()
    else:
        n = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
        (write_events if mode == "events" else write_diff)(sys.argv[3], n)
