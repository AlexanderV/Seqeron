#!/usr/bin/env python3
"""Oracle for the DEFAULT adapter index of `SequenceAssembler.TrimAdapters` / `RunCutadaptPipeline` (cutadapt 5.2 index rules; B10 R26b, F2450).
cutadapt 5.2 has no distro package, so this runs the DISTRO cutadapt 4.4 (real aligner, real edit_environment / hamming_sphere, real pipeline) with the three index
rules of 5.2 patched in, transcribed from the text of cutadapt 5.2 modifiers.py AdapterCutter._regroup_into_indexed_adapters (index from two anchored adapters on)
and adapters.py AdapterIndex._accept (at most three errors) / _make_index (affixes claimed by two adapters with equal matches are removed). Because the aligner is 4.4,
the C# test sets Cutadapt44Scoring. Nothing is downloaded or built.

Usage (python3 -I): cutadapt52_index_oracle.py SEED RUNS OUT.jsonl"""
import importlib.util, json, os, random, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('report_oracle', os.path.join(HERE, 'cutadapt44_report_oracle.py'))
report_oracle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report_oracle)

PATCH = '''import sys
from cutadapt import adapters, cli, modifiers
from cutadapt.align import edit_environment, hamming_sphere

modifiers.INDEXING_THRESHOLD = 1


def accept(cls, adapter):
    if adapter.read_wildcards:
        raise ValueError("Wildcards in the read not supported")
    if adapter.adapter_wildcards:
        raise ValueError("Wildcards in the adapter not supported")
    if int(len(adapter) * adapter.max_error_rate) > 3:
        raise ValueError("Error rate too high")


def make_index(self):
    index, lengths, ambiguous = {}, set(), {}
    for adapter in self._adapters:
        sequence = adapter.sequence
        k = int(adapter.max_error_rate * len(sequence))
        if adapter.indels:
            for s, errors, matches in edit_environment(sequence, k):
                if s in index:
                    other_adapter, other_errors, other_matches = index[s]
                    if matches < other_matches:
                        continue
                    if other_matches == matches and s not in ambiguous:
                        ambiguous[s] = True
                index[s] = (adapter, errors, matches)
                lengths.add(len(s))
        else:
            n = len(sequence)
            for errors in range(k + 1):
                matches = n - errors
                for s in hamming_sphere(sequence, errors):
                    if s in index:
                        other_adapter, other_errors, other_matches = index[s]
                        if matches < other_matches:
                            continue
                        if other_matches == matches and s not in ambiguous:
                            ambiguous[s] = True
                    index[s] = (adapter, errors, matches)
            lengths.add(n)
    for s in ambiguous:
        del index[s]
    return sorted(lengths, reverse=True), index


adapters.IndexedAdapters._accept = classmethod(accept)
adapters.IndexedAdapters._make_index = make_index
sys.exit(cli.main_cli())
'''


def case(rng, idx):
    rnd, mutate = report_oracle.rnd, report_oracle.mutate
    five = idx % 3 != 0
    paired = idx % 5 == 0
    fastq = rng.random() < 0.8
    args = []

    def family(n, length):
        out = []
        while len(out) < n:
            b = rnd(rng, length if rng.random() < 0.75 else length + rng.choice([-2, -1, 1, 3]))
            if out and rng.random() < 0.45:
                b = list(rng.choice(out))
                if rng.random() < 0.6: b[rng.randrange(len(b))] = rng.choice('ACGT')
                elif rng.random() < 0.5: b = b[1:] + [rng.choice('ACGT')]
                else: b.append(rng.choice('ACGT'))
                b = ''.join(b)
            out.append(b)                                   # duplicates included: all their affixes are ambiguous
        return out

    def add(codes, opt, is5):
        for j, c in enumerate(codes):
            spec = '^' + c if is5 else c + '$'
            if rng.random() < 0.3: spec = f'x{idx}_{opt[1]}{j}=' + spec
            if rng.random() < 0.05: spec += ';noindels'
            args.extend([opt, spec])

    length = rng.choice([4, 6, 8, 10, 12])
    codes = family(rng.choice([2, 3, 4, 5, 6, 8, 12]), length)
    add(codes, '-g' if five else '-a', five)
    sfx = []
    if rng.random() < 0.2:
        sfx = family(rng.choice([1, 2, 6]), length)
        add(sfx, '-a' if five else '-g', not five)
    if rng.random() < 0.15:
        args += [rng.choice(['-a', '-g']), rng.choice(['AGATCGGAAG', 'CCNNGATT', 'XTGCATG'])]
    codes2 = []
    if paired and rng.random() < 0.7:
        codes2 = family(rng.choice([2, 4]), length)
        add(codes2, '-G' if five else '-A', five)
    e = rng.choice(['0.1', '0.17', '0.2', '0.25', '0.3', '1', '2'])
    if length >= 10 and e == '0.3' and rng.random() < 0.5: e = '3'
    args += ['-e', e]
    if rng.random() < 0.25: args += ['--no-indels']
    if rng.random() < 0.1: args += ['--times', '2']
    if rng.random() < 0.15: args += ['--action', 'mask' if '--times' in args else rng.choice(['mask', 'lowercase', 'none', 'retain'])]
    if rng.random() < 0.08: args += ['-N']
    if rng.random() < 0.6:
        args += ['-o', 'd_{name}.1.fq'] + (['-p', 'd_{name}.2.fq'] if paired else [])
    else:
        args += ['-o', 'out.1.fq'] + (['-p', 'out.2.fq'] if paired else [])
    args += ['--info-file', 'info.tsv']

    r1, r2 = [], []
    for i in range(rng.choice([15, 30, 50])):
        def one(cs, is5):
            body = rnd(rng, rng.choice([0, 1, 2, 5, 12, 25]))
            u = rng.random()
            s = body
            if cs and u < 0.9:
                b = mutate(rng, rng.choice(cs), rng.choice([0, 0, 1, 1, 2, 3, 4]))
                s = b + body if is5 else body + b
            if sfx and rng.random() < 0.3:
                b = mutate(rng, rng.choice(sfx), rng.choice([0, 1]))
                s = s + b if is5 else b + s
            if rng.random() < 0.06: s = s.replace('A', 'N', rng.randint(1, 2))
            if rng.random() < 0.05: s = s.lower()
            return s
        def qual(s):
            return 'G' * len(s) if fastq else None
        s1 = one(codes, five)
        r1.append([f'r{i}', s1, qual(s1)])
        if paired:
            s2 = one(codes2, five)
            r2.append([f'r{i}', s2, qual(s2)])
    return dict(args=args, files={}, paired=paired, fastq=fastq, r1=r1, r2=r2 if paired else None)


def main():
    seed, runs, path = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    errors = {}
    with tempfile.TemporaryDirectory() as w, open(path, 'w') as f:
        wrapper = os.path.join(w, 'cutadapt44_with_52_index.py')
        open(wrapper, 'w').write(PATCH)
        for i in range(runs):
            row = case(rng, i)
            report_oracle.run(row, [report_oracle.PY, '-I', wrapper])
            row['id'] = i
            row.pop('ambiguous', None)
            if 'error' in row:
                errors[row['error'][-90:]] = errors.get(row['error'][-90:], 0) + 1
            f.write(json.dumps(row, separators=(',', ':')) + '\n')
    print(runs, 'runs, errors:', errors)


if __name__ == '__main__':
    main()
