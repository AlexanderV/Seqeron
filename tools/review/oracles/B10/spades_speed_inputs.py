"""Inputs of spades_speed_driver.cs: small random datasets (communities, genomes with repeats / homopolymers / tandem repeats / palindromes, plasmid-like circles, strains, N and lower case).

    python3 -I spades_speed_inputs.py A B        # writes rand<seed>.json for seeds A..B-1 into the current directory (F4200-F4203 used 0..60)
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode = True
import spades_meta_real as m
for seed in range(int(sys.argv[1]), int(sys.argv[2])):
    r = random.Random(seed)
    kind = seed % 4
    if kind == 0:
        _, _, (p1, p2) = m.small(seed + 2000)
    else:
        rep = m.rand(r, r.randint(60, 600))
        parts = []
        for _ in range(r.randint(2, 6)):
            parts.append(m.rand(r, r.randint(200, 2500)))
            x = r.random()
            if x < .4: parts.append(rep)
            elif x < .55: parts.append(r.choice('ACGT') * r.randint(15, 120))
            elif x < .65: parts.append(m.rand(r, r.randint(2, 6)) * r.randint(10, 60))
            elif x < .75: s = m.rand(r, r.randint(30, 150)); parts.append(s + m.rc(s))
        g = ''.join(parts)
        gs = [(g, r.choice([4, 10, 25, 60]))]
        if kind == 2:                         # chromosome and circular plasmids
            for _ in range(r.randint(1, 2)):
                c = m.rand(r, r.randint(400, 3000)); gs.append((c + c[:400], r.choice([60, 120])))
        if kind == 3:                         # strain and uneven coverage
            gs.append((m.mutate(r, g, r.choice([.001, .01])), r.choice([3, 8])))
        L = r.choice([75, 100, 150]); ins = max(r.choice([220, 300, 450]), int(L * 1.6))
        p1, p2 = m.reads(r, gs, L=L, ins=ins, sd=r.choice([10, 25]), err=r.choice([0, .003, .01, .02]))
    if seed % 5 == 1:                          # some N and lower-case
        p1 = [s[:40] + 'N' + s[41:] if r.random() < .05 else s for s in p1]
        p2 = [s.lower() if r.random() < .03 else s for s in p2]
    q = lambda p: [''.join(chr(33 + r.choice([2,12,20,30,35,37,38,40,40,40])) for _ in s) for s in p]
    json.dump(dict(name='rand%d' % seed, r1=p1, r2=p2, q1=q(p1), q2=q(p2)), open('rand%d.json' % seed, 'w'))
