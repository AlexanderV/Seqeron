#!/usr/bin/env python3
"""B15 H1: oracle data for DisorderPredictor.Espritz.cs from the BRNN 3.01 library compiled from the public Porter5 source.
Usage: gen_oracle.py <workdir with espritz_oracle (build_and_run.sh)> <outdir> [<ESpritz dir>]
Writes into <outdir>: synA.model, synB.model (random-weight networks in the real topology, committed test models),
atchley.txt (copy of the published Atchley table, taken from the ESpritz dir), espritz_driver_oracle.tsv
(synthetic ensemble, always tested) and, with an ESpritz dir, espritz_real_oracle.tsv (flavours D/N/X; tested when the caller
points SEQERON_ESPRITZ_DATA at the same directory). Scores are the mean over the ensemble of the second-stage class-1
probability printed by the driver (17 significant digits)."""
import os, random, subprocess, sys, shutil
W, OUT = sys.argv[1], sys.argv[2]
ESP = sys.argv[3] if len(sys.argv) > 3 else None
AA = 'ACDEFGHIKLMNPQRSTVWY'
SEQS = {
 'polyA': 'A' * 60,
 'asyn': 'MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA',
 'withXUBZ': 'MKTAYIAKQRXQISFVKSHFSRQ' + 'UBZXE' + 'DEPSGSGSPPQQ',
 'hydrophobic': 'LLIVVAFLLIVAAGLLVIFFLLAVVIL' * 2,
 'disorderedMix': 'GSGSPPQQEEKKSSGGPPSSQQEEGSGSKKPPSSEEQQGGSPSP' * 2,
 'short3': 'MKV',
 'single': 'G',
}
random.seed(20261225)
r = random.Random(7)
for _ in range(1): pass
SEQS['random160'] = ''.join(r.choice(AA) for _ in range(160))
ATCH = None
if ESP:
    ATCH = [list(map(float, l.split())) for l in open(ESP + '/atchley') if l.strip()]
    open(OUT + '/atchley.txt', 'w').write(''.join(' '.join(f'{x:g}' for x in row) + '\n' for row in ATCH) if False else open(ESP + '/atchley').read())
else:
    ATCH = [list(map(float, l.split())) for l in open(OUT + '/atchley.txt') if l.strip()]

def layer(ny, nk_plain, nur, rng, scale):
    """Layer text: NY NU NUr, NK list, rows of weights + bias."""
    nu = len(nk_plain)
    tot = sum(nk_plain) + nur
    s = f"{ny}\n{nu}\n{nur}\n" + ' '.join(map(str, nk_plain + [1] * nur)) + "\n"
    for _ in range(ny):
        s += ' '.join(f'{rng.gauss(0, scale):.6g}' for _ in range(tot + 1)) + "\n"
    return s

def brnn(nu, ny, nh, context, moore, nf, nb, nh2, cof, cob, step, shortcut, rng, scale):
    groups = [nu] * (2 * context + 1)
    nir_out = (2 * cof + 1) * nf + (2 * cob + 1) * nb
    s = f"{nu} {ny} {nh} {context} {moore}\n{nf} {nb} {nh2} {cof} {cob} {step} {shortcut} 0\n"
    ni = len(groups) if moore else 0
    s += f"{ny} {nh} {ni} {nir_out} 1 1 1\n" + layer(ny, [], nh, rng, scale) + layer(nh, groups if moore else [], nir_out, rng, scale)
    for nn, nout in ((nf, nf), (nb, nb)):
        nr = max(shortcut, 1) * nout
        s += f"{nout} {nh2} {len(groups)} {nr} 0 0 1\n" + layer(nout, [], nh2, rng, scale) + layer(nh2, groups, nr, rng, scale)
    return s

def model(nu, context, shortcut, cseg, cwin, seed, nh=4, nf=3, nb=3, nh2=4, cof=1, cob=1):
    rng = random.Random(seed)
    ny = 2
    head = f"{nu} {ny} {nh} {context}\n{nf} {nb} {nh2} {cof} {cob} {cseg} {cwin}\n1 {shortcut} 1 2\n0.5\n"
    s1 = brnn(nu, ny, nh, context, 1, nf, nb, nh2, cof, cob, 1, shortcut, rng, 0.6)
    s2 = brnn(ny * (2 * cseg + 2), ny, nh, 0, 1, nf, nb, nh2, cof, cob, 1, shortcut, rng, 0.6)
    return head + s1 + s2

def encode(seq, nu, scale=1.0):
    u = []
    for c in seq:
        i = AA.find(c)
        if nu == 20: u += [1.0 if k == i else 0.0 for k in range(20)] if i >= 0 else [0.0] * 20
        else: u += [x * scale for x in ATCH[i]] if i >= 0 else [0.0] * 5
    return u

def run_driver(modelpath, nu, order=None):
    names = list(SEQS)
    lines = [f"{len(names)} {nu} 2"]
    for n in names:
        u = encode(SEQS[n], nu)
        lines += [f"{n} {len(SEQS[n])}", ' '.join(f'{x:.17g}' for x in u), ' '.join('0' for _ in SEQS[n])]
    inp = os.path.join(W, 'in.txt'); open(inp, 'w').write('\n'.join(lines) + '\n')
    out = subprocess.run([os.path.join(W, 'espritz_oracle'), modelpath, inp], capture_output=True, text=True, check=True).stdout
    res = {}; cur = None
    for l in out.splitlines():
        if l.startswith('>'): cur = l[1:].split()[0]; res[cur] = []
        elif l: res[cur].append(float(l.split('\t')[1]))
    return res

def ensemble(models, tag, rows):
    runs = [run_driver(m, nu) for m, nu in models]
    for n in SEQS:
        for i in range(len(SEQS[n])):
            rows.append(f"{tag}\t{n}\t{i}\t{SEQS[n][i]}\t{sum(r[n][i] for r in runs) / len(runs):.17g}")

# synthetic ensemble: A (one-hot, context 1, shortcut 2, Cseg 2, Cwin 1) and B (Atchley, context 0, shortcut 0, Cseg 3, Cwin 2)
open(OUT + '/synA.model', 'w').write(model(20, 1, 2, 2, 1, 11))
open(OUT + '/synB.model', 'w').write(model(5, 0, 0, 3, 2, 12))
if ESP is None and not os.path.exists(OUT + '/atchley.txt'): sys.exit('atchley.txt missing: pass the ESpritz dir once')
rows = ["# flavour\tsequence\tposition\tresidue\tscore (mean over the ensemble of the stage-2 class-1 probability of the BRNN 3.01 library, driver espritz_oracle.cxx)"]
ensemble([(OUT + '/synA.model', 20), (OUT + '/synB.model', 5)], 'synthetic', rows)
open(OUT + '/espritz_driver_oracle.tsv', 'w').write('\n'.join(rows) + '\n')
if ESP:
    rr = ["# flavour\tsequence\tposition\tresidue\tscore (ESpritz model files of MobiDB-lite bin/ESpritz, same driver; one-hot ACDEFGHIKLMNPQRSTVWY, Atchley factors unscaled, X/U/B/Z = zero vector)"]
    for fl in 'DNX':
        toks = open(f'{ESP}/model_definition/ensemble{fl}').read().split()
        files = [os.path.normpath(os.path.join(ESP, p)) for p in toks[1:1 + int(toks[0])]]
        ms = []
        for f in files:
            nu = int(open(f).read().split()[0]); ms.append((f, nu))
        ensemble(ms, fl, rr)
    open(OUT + '/espritz_real_oracle.tsv', 'w').write('\n'.join(rr) + '\n')
