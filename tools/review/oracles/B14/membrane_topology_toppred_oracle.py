#!/usr/bin/env python3
"""Oracle for PROTMOTIF-TM-001 (ProteinMotifFinder.PredictMembraneTopology / PredictTransmembraneHelices).

Reference program: TopPred 1.10 (Debian/Ubuntu package `toppred`), GES scale and defaults, -N 1024 so that every
topology is printed. Biopython `protein_scale` is the reference for the Kyte-Doolittle profile.

  membrane_topology_toppred_oracle.py compare FASTA CSHARP.tsv [-e]
        CSHARP.tsv: one line per record written from the C# results (1-based coordinates):
          KD   id start0 end0 peak
          SEG  id start end score Certain|Putative
          TOP  id segment-starts bias dcytext dncharge probability start-end:kr:cytext:side;...  rank
  membrane_topology_toppred_oracle.py accuracy UNIPROT.tsv CSHARP.tsv
        UNIPROT.tsv: UniProt TSV with accession, ft_transmem, ft_topo_dom, ft_signal, sequence.

TopPred deletes letters other than the 20 residues, so FASTA must hold standard residues only.
Differences counted by `compare`, all deliberate in the C# code:
  flank  a skipped putative segment at a chain end: TopPred leaves out the K/R of its outer flank from the bias
  shift  TopPred counts the charge after the first segment from stop-1-q to stop-1+15 (0-based, stop exclusive);
         the expected value is moved to stop-q .. stop+15 before comparing
"""
import collections
import re
import subprocess
import sys
import tempfile

Q = 5


def read_fasta(path):
    name, out = None, {}
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            out[name] = ''
        else:
            out[name] += line.strip().upper()
    return out


def read_records(path):
    recs = collections.defaultdict(lambda: collections.defaultdict(list))
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        recs[f[1]][f[0]].append(f[2:])
    return recs


def toppred(name, seq, euk):
    with tempfile.TemporaryDirectory() as d:
        open(d + '/s.fa', 'w').write(f'>{name}\n{seq}\n')
        cmd = ['toppred', '-g', 'none', '-t', 'none', '-y', '-N', '1024'] + (['-e'] if euk else [])
        out = subprocess.run(cmd + ['-o', d + '/o', d + '/s.fa'], capture_output=True, text=True, cwd=d)
        text = open(d + '/o').read()
    segs = re.findall(r'^ +\d+ +(\d+) - (\d+) +(-?[\d.]+) *(Certain|Putative)', text, re.M)
    tops = []
    for block in text.split('HEADER')[1:]:
        m = re.search(r'^TOPOLOGY +\d+ +([\d.]+) +(-?[\d.]+) +(-?[\d.]+) +(-?[\d.]+)', block, re.M)
        starts = re.findall(r'^TRANSMEM +(\d+)', block, re.M)
        loops = re.findall(r'^ *(CYT_LOOP|EXT_LOOP|LOOP) +(\d+) +(\d+) +\d+ +\(? *(-?[\d.]+)\)? +\(? *(-?[\d.]+)', block, re.M)
        tops.append((','.join(starts), float(m[1]), int(float(m[2])), float(m[3]), int(float(m[4])), loops))
    return segs, tops, out.stderr


def charge(c):
    return (c in 'KR') - (c in 'DE')


def compare(fasta, tsv, euk):
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    from Bio.SeqUtils.ProtParamData import kd
    recs, n = read_records(tsv), collections.Counter()
    side = {'CYT_LOOP': 'Cytoplasmic', 'EXT_LOOP': 'Extracytoplasmic', 'LOOP': 'Undecided'}
    for name, seq in read_fasta(fasta).items():
        mine = recs[name]
        # Kyte-Doolittle: Biopython profile, runs of windows > 1.6 (Kyte & Doolittle 1982, p. 119)
        if len(seq) >= 19 and not set(seq) - set(kd):
            prof, runs, cur = ProteinAnalysis(seq).protein_scale(kd, 19), [], None
            for i, v in enumerate(prof + [-99]):
                if v - 1.6 > 1e-9:
                    cur = cur or [i, i, v]
                    cur[1], cur[2] = i, max(cur[2], v)
                elif cur:
                    runs.append((cur[0], cur[1] + 18, cur[2]))
                    cur = None
            got = [(int(a), int(b), float(c)) for a, b, c in mine['KD']]
            same = len(got) == len(runs) and all(g[:2] == r[:2] and abs(g[2] - r[2]) < 1e-5 for g, r in zip(got, runs))
            n['kd proteins ' + ('ok' if same else 'DIFF')] += 1
            n['kd segments'] += len(runs)
            if not same:
                print('KD', name, got, runs)
        if len(seq) < 21:
            continue
        segs, tops, err = toppred(name, seq, euk)
        same = [tuple(s) for s in mine['SEG']] == segs
        n['toppred proteins ' + ('ok' if same else 'DIFF')] += 1
        n['toppred segments'] += len(segs)
        if not same:
            print('SEG', name, mine['SEG'], segs)
            continue
        if 'too many putative' in err:
            n['too many putative ' + ('ok' if not mine['TOP'] else 'DIFF')] += 1
        by = {t[0]: t for t in mine['TOP']}
        if set(by) != {t[0] for t in tops}:
            n['topology sets DIFF'] += 1
            print('SET', name)
            continue
        if tops:
            # best |bias| of the reference has to be our rank 1 (unless the flank rule changed a bias)
            n['best ok' if abs(int(mine['TOP'][0][1])) == abs(tops[0][2]) else 'best differs'] += 1
        ends = {s[0] for s in segs if int(s[0]) == 1 or int(s[1]) == len(seq)}
        for starts, prob, bias, dcyt, dn, loops in tops:
            g = by[starts]
            stop = int(starts.split(',')[0]) + 20
            expected_dn = dn + charge(seq[stop - 1 - Q]) - (charge(seq[stop + 14]) if stop + 14 < len(seq) else 0)
            ok = int(g[3]) == expected_dn and abs(float(g[4]) - prob) < .0101
            gl = [x.split(':') for x in g[5].split(';') if x]
            if int(g[1]) == bias:
                ok = ok and abs(float(g[2]) - dcyt) < .0101
                ok = ok and len(gl) == len(loops) and all(
                    a[0] == f'{b[1]}-{b[2]}' and int(a[1]) == int(float(b[3])) and abs(float(a[2]) - float(b[4])) < .0101
                    and a[3] == side[b[0]] for a, b in zip(gl, loops))
                n['topologies ' + ('ok' if ok else 'DIFF')] += 1
                if not ok:
                    print('TOP', name, g, (starts, prob, bias, dcyt, expected_dn, loops))
            elif ends - set(starts.split(',')):
                n['topologies flank'] += 1
            else:
                n['topologies DIFF bias'] += 1
                print('BIAS', name, g, bias)
    for k in sorted(n):
        print(f'{k}\t{n[k]}')


def accuracy(uniprot, tsv):
    recs, n = read_records(tsv), collections.Counter()
    for line in list(open(uniprot))[1:]:
        acc, tm, topo, signal, seq = line.rstrip('\n').split('\t')
        true = [(int(a), int(b)) for a, b in re.findall(r'TRANSMEM (\d+)\.\.(\d+)', tm)]
        r = recs[acc]
        n['proteins'] += 1
        kd = [(int(a) + 1, int(b) + 1) for a, b, _ in r['KD']]
        n['kd: any segment'] += bool(kd)
        n['toppred: any certain'] += any(s[3] == 'Certain' for s in r['SEG'])
        best = min(r['TOP'], key=lambda t: int(t[6])) if r['TOP'] else None
        tp = [(int(s), int(s) + 20) for s in best[0].split(',')] if best else []
        n['toppred: any segment'] += bool(r['SEG'])
        if not true or '?' in topo:
            continue
        n['true helices'] += len(true)
        for label, pred in (('kd', kd), ('toppred', tp)):
            hit = lambda t, p: min(t[1], p[1]) - max(t[0], p[0]) >= 8  # at least 9 shared residues
            n[label + ': helices found'] += sum(any(hit(t, p) for p in pred) for t in true)
            n[label + ': exact helix count'] += len(pred) == len(true)
            n[label + ': all helices one to one'] += len(pred) == len(true) and all(hit(t, p) for t, p in zip(true, pred))
        dom = [(int(a), s) for a, s in re.findall(r'TOPO_DOM (\d+)\S*; +/note="(\w+)', topo)]
        first = [s for a, s in dom if a < true[0][0]]
        if first and best:
            n['orientation known'] += 1
            want = 'Cytoplasmic' if first[0] == 'Cytoplasmic' else 'Extracytoplasmic'
            bias = int(best[1])
            n['toppred: N-terminus side right'] += want == ('Cytoplasmic' if bias > 0 else 'Extracytoplasmic' if bias < 0 else '')
    for k, v in n.items():
        print(f'{k}\t{v}')


if __name__ == '__main__':
    if sys.argv[1] == 'compare':
        compare(sys.argv[2], sys.argv[3], '-e' in sys.argv)
    else:
        accuracy(sys.argv[2], sys.argv[3])
