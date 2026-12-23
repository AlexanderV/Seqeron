#!/usr/bin/env python3
"""Oracle for CHROM-ANEU-001 IdentifyArmLevelAneuploidy.

Rule of Taylor et al. 2018 (Cancer Cell 33:676, STAR Methods; text from the NCBI BioC API, PMC6028190): segments above / below the
rounded ploidy are joined while at most 20 % of the length between start and end is not altered in the same direction; the longest
joined segment >= 80 % of the arm is an arm-level event, < 20 % is none, anything between is "other". Written from that text as a
search over all pairs of altered segments. (The paper then replaces the share of the single tumour by the mean of its Gaussian
mixture cluster over the cohort; a single sample has no cohort.)

  aneu_arm_oracle.py                         print the values locked in the unit tests
  aneu_arm_oracle.py cases                   print random cases and their expected events (input of ArmLevelRandomCases)
  aneu_arm_oracle.py tcga SEG ARM TAB CYTO   compare with the arm calls published by the authors (open-access files):
     SEG  https://api.gdc.cancer.gov/data/0f4f5701-7b61-41ae-bda9-2805d1ca9781  TCGA_mastercalls.abs_segtabs.fixed.txt
     ARM  https://api.gdc.cancer.gov/data/4c35f34f-b0f3-4891-8794-4840dd748aad  PANCAN_ArmCallsAndAneuploidyScore_092817.txt
     TAB  https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5  TCGA_mastercalls.abs_tables_JSedit.fixed.txt
     CYTO https://api.genome.ucsc.edu/getData/track?genome=hg19;track=cytoBand
"""
import json, random, sys
from collections import Counter, defaultdict
from fractions import Fraction


def clip(states, parts):
    """states (start, end, copy number), end exclusive -> covered pieces inside the parts, with offsets that skip uncovered bases"""
    out, offset = [], 0
    for s, e, cn in sorted(states):
        for a, b in parts:
            lo, hi = max(s, a), min(e, b)
            if lo < hi:
                out.append((offset, offset + hi - lo, lo, hi, cn))
                offset += hi - lo
    return out, offset


def longest(pieces, altered, interruption=Fraction(1, 5)):
    """longest (length, start, end, copy number of most altered bases) from an altered piece to an altered piece"""
    index = [i for i, p in enumerate(pieces) if altered(p[4])]
    best = None
    for k, i in enumerate(index):
        inside, by_copies = 0, Counter()
        for j in index[k:]:
            inside += pieces[j][1] - pieces[j][0]
            by_copies[pieces[j][4]] += pieces[j][1] - pieces[j][0]
            length = pieces[j][1] - pieces[i][0]
            if length - inside <= interruption * length and (best is None or length > best[0]):
                best = (length, pieces[i][2], pieces[j][3], max(sorted(by_copies), key=lambda c: by_copies[c]))
    return best


def region_events(states, parts, normal, arm=Fraction(4, 5), partial=Fraction(1, 5)):
    pieces, covered = clip(states, parts)
    for name, altered in (('Gain', lambda c: c > normal), ('Loss', lambda c: c < normal)):
        best = longest(pieces, altered)
        if best and Fraction(best[0], covered) >= partial:
            yield (name if Fraction(best[0], covered) >= arm else 'Partial' + name,) + best[1:] + (best[0], covered)


def events(states, centromere, normal=2):
    end = max(s[1] for s in states)
    p, q = (0, centromere[0]), (centromere[1], end)
    for name, parts in (('p', [p]), ('q', [q]), ('whole', [p, q])):
        for e in region_events(states, parts, normal):
            yield (name,) + e


def bins(copies, size=10):
    return [(i * size, (i + 1) * size, c) for i, c in enumerate(copies) if c is not None]


def tcga(seg, arm, tab, cyto):
    bands = defaultdict(list)
    for name, b in json.load(open(cyto))['cytoBand'].items():
        bands[name[3:]] += [x for x in b if x['gieStain'] == 'acen']
    centromere = {c: (min(x['chromStart'] for x in b), max(x['chromEnd'] for x in b)) for c, b in bands.items() if b}
    ploidy = {}
    for line in list(open(tab))[1:]:
        f = line.rstrip('\n').split('\t')
        if f[4] not in ('', 'NA'):
            ploidy[f[0]] = int(float(f[4]) + 0.5)
    states = defaultdict(list)
    with open(seg) as rows:
        next(rows)
        for line in rows:
            f = line.split('\t')
            if f[1] and f[8] not in ('', 'NA'):
                states[f[0], str(int(float(f[1])))].append((int(float(f[2])), int(float(f[3])) + 1, int(float(f[8]))))
    table = [l.split('\t') for l in open(arm).read().replace('\r', '\n').splitlines()]
    names = [n.split(' ')[-1].strip('()') for n in table[0][3:]]      # '1p', '13 (13q)'
    counts = Counter()
    for row in table[1:]:
        for name, published in zip(names, row[3:]):
            chromosome, letter = name[:-1], name[-1]
            part = (0, centromere[chromosome][0]) if letter == 'p' else (centromere[chromosome][1], 1 << 40)
            s = states.get((row[0], chromosome))
            if s and row[0] in ploidy:
                found = {e[0] for e in region_events(s, [part], ploidy[row[0]])}
                ours = '1' if 'Gain' in found else '-1' if 'Loss' in found else '' if found else '0'
                counts[published.strip(), ours] += 1
    total = sum(counts.values())
    print(f'{total} arms; rows: published call, columns: this rule (single tumour)')
    label = {'1': 'gain', '-1': 'loss', '0': 'none', '': 'other'}
    print(f'{"":8}' + ''.join(f'{label[o]:>9}' for o in label))
    for p in label:
        print(f'{label[p]:8}' + ''.join(f'{counts[p, o]:9}' for o in label))
    print(f'equal {sum(counts[k, k] for k in label) / total:.1%}; '
          f'gain and loss swapped {counts["1", "-1"] + counts["-1", "1"]}; '
          f'both called (no "other"): {sum(counts[k, k] for k in label if k) / sum(v for (a, b), v in counts.items() if a and b):.1%} equal')


if __name__ == '__main__':
    if sys.argv[1:2] == ['tcga']:
        tcga(*sys.argv[2:6])
    elif sys.argv[1:2] == ['cases']:
        rnd = random.Random(2018)
        for _ in range(60):
            n = rnd.randint(4, 40)
            copies, c = [], 2
            for _ in range(n):
                c = rnd.choice((0, 1, 2, 2, 3, 3, 4, None)) if rnd.random() < 0.3 else c
                copies.append(c)
            if all(x is None for x in copies):
                continue
            a = rnd.randint(0, n * 10)
            b = rnd.randint(a, n * 10)
            text = ''.join('.' if x is None else str(x) for x in copies)
            print(f'{text}|{a}|{b}|' + ' '.join(','.join(map(str, e)) for e in events(bins(copies), (a, b))))
    else:
        for name, copies, centromere in (
                ('5q partial loss', [2] * 5 + [2] * 3 + [1] * 5 + [2] * 2, (50, 50)),
                ('gain joined over 20 %', [3] * 4 + [2] * 2 + [3] * 4 + [2] * 10, (100, 100)),
                ('not joined over more', [3] * 3 + [2] * 2 + [3] * 3 + [2] * 12, (100, 100)),
                ('arm 80 %', [3] * 8 + [2] * 2 + [2] * 10, (100, 100)),
                ('whole', [3] * 20, (95, 105)),
                ('isochromosome', [1] * 10 + [3] * 10, (100, 100))):
            print(name, list(events(bins(copies), centromere)))
