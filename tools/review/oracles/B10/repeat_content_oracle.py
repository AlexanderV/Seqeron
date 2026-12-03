"""R1-WP9 (A12-5): literal transcription of the coverage accounting of RepeatMasker ProcessRepeats
(Dfam-consortium/RepeatMasker master) generateOutput(): annotations sorted by _sortByNameBeginEndrevSWrev
(name asc, start asc, end DESC, score DESC), `pastAnnot` = last non-contained annotation,
  overlap & end > pastEnd -> length = end - start + 1 - (pastEnd - start + 1); contained -> 0; else full length;
  totlength{class} += length with `$CN =~ s/\\?$//` (uncertain-class suffix dropped when group_q).
Usage: python3 -I repeat_content_oracle.py SEED N cases.json expected.json
"""
import json, random, sys


def summary(anns, group_q):
    # anns: list of (seq, start, end, cls, score); stable sort like Perl's mergesort
    order = sorted(anns, key=lambda a: (a[0], a[1], -a[2], -a[4]))
    past = None
    tot = {}
    annotated = 0
    for a in order:
        cn = a[3]
        if group_q and cn.endswith('?'):
            cn = cn[:-1]
        length = 0
        contained = False
        if past is not None and a[0] == past[0] and a[1] <= past[2]:
            if a[2] > past[2]:
                length = a[2] - a[1] + 1 - (past[2] - a[1] + 1)
            else:
                contained = True
        else:
            length = a[2] - a[1] + 1
        tot[cn] = tot.get(cn, 0) + length
        annotated += length
        if not contained:
            past = a
    return annotated, tot


def gen(rng):
    nseq = rng.randint(1, 3)
    anns = []
    for _ in range(rng.randint(0, 14)):
        s = rng.randint(0, 80); e = s + rng.randint(0, 30)
        anns.append(["q%d" % rng.randrange(nseq), s, e, rng.choice(['LINE', 'SINE', 'LTR', 'LINE?', 'DNA']), 0])
    return {'anns': anns, 'group_q': rng.random() < 0.4}


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1])); n = int(sys.argv[2])
    cases = [gen(rng) for _ in range(n)]
    exp = []
    for c in cases:
        t, cl = summary(c['anns'], c['group_q'])
        exp.append({'total': t, 'classes': cl})
    json.dump(cases, open(sys.argv[3], 'w')); json.dump(exp, open(sys.argv[4], 'w'))
    print(n, 'cases', sum(e['total'] for e in exp), 'bases')
