#!/usr/bin/env python3
"""HLA-DB-001 oracle: independent expectations for an IMGT/HLA distribution reader.

Computes (from the real IPD-IMGT/HLA release files, never from the C# code; independent of the C# code):
  1. allele-name parse + resolution reduction (2/3 fields, suffix) from Allelelist.txt (own regex parser);
  2. G / P group membership from wmda/hla_nom_g.txt and wmda/hla_nom_p.txt (own parser) and the same
     reductions through the reference implementation py-ard (pip py-ard 2.4.6: ard.redux(allele,'G'|'P'|'lg'|'lgx'));
     records agreement/disagreement between the two;
  3. hla.dat (EMBL) entry facts: ID/DE/CDS join()/translation/SQ length for a deterministic sample;
  4. the 37-position MHCflurry pseudosequence mapping: for every HLA-A/B/C/E/F/G allele of
     mhcflurry allele_sequences.csv (release 20200610) re-derive the 37 residues from the IMGT hla_prot.fasta
     (Biopython PairwiseAligner against A*02:01:01:01, mature numbering G of "GSHS" = 1) and compare.

Inputs (downloaded by the caller, not committed; IMGT/HLA licence CC BY-ND, no mirroring):
  <imgt_dir>/Allelelist.txt, hla_prot.fasta, dat/hla.dat, wmda/hla_nom_g.txt, wmda/hla_nom_p.txt
  <mhcflurry_csv> = mhcflurry.allele_sequences.csv (Apache-2.0)
Requires: pip install py-ard==2.4.6 biopython==1.89 (py-ard downloads IMGT 'Latest' itself; set --pyard-data-dir).
Usage:  python -I hla_db_oracle.py <imgt_dir> <mhcflurry_csv> <out.jsonl.gz> [--pyard-data-dir DIR] [--no-pyard]
"""
import argparse, collections, gzip, json, random, re, sys

NAME = re.compile(r'^(?P<gene>[A-Za-z0-9]+)\*(?P<f>\d+(?::\d+){0,3})(?P<suf>[NLSCAQ]?)$')
POS37 = [7,9,24,45,59,62,63,66,67,69,70,73,74,76,77,80,81,84,91,95,97,99,102,114,116,118,143,147,150,152,156,158,159,163,167,171,199]

def parse_name(n):
    m = NAME.match(n)
    if not m: return None
    f = m['f'].split(':')
    return {'gene': m['gene'], 'fields': f, 'suffix': m['suf'], 'n_fields': len(f),
            'r2': f"{m['gene']}*{':'.join(f[:2])}", 'r3': f"{m['gene']}*{':'.join(f[:3])}" if len(f) >= 3 else None}

def read_alleles(d):
    out = {}
    for l in open(f'{d}/Allelelist.txt'):
        if l.startswith('#') or l.startswith('AlleleID'): continue
        i, a = l.rstrip('\n').split(','); out[i] = a
    return out

def read_groups(path):
    """lines 'GENE*;m1/m2/...;GROUPCODE' (group code empty for ungrouped alleles) -> {allele: code}"""
    amap = {}
    for l in open(path):
        if l.startswith('#') or not l.strip(): continue
        locus, members, code = l.rstrip('\n').split(';')
        for m in members.split('/'):
            amap[locus + m] = (locus + code) if code else None
    return amap

def read_fasta(p):
    d = {}; k = None
    for l in open(p):
        l = l.rstrip('\n')
        if l.startswith('>'):
            parts = l.split(); k = parts[2 - 1 + 0] if False else parts[1]; d[k] = []
        else: d[k].append(l)
    return {k: ''.join(v) for k, v in d.items()}

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('imgt'); ap.add_argument('csv'); ap.add_argument('out')
    ap.add_argument('--pyard-data-dir'); ap.add_argument('--no-pyard', action='store_true')
    a = ap.parse_args(); rnd = random.Random(20261223); rec = []
    al = read_alleles(a.imgt); names = sorted(al.values())
    parsed = {n: parse_name(n) for n in names}
    bad = [n for n, p in parsed.items() if p is None]
    rec.append({'kind': 'allelelist_summary', 'count': len(names), 'unparsed': bad[:20], 'n_unparsed': len(bad),
                'suffix_counts': dict(collections.Counter(p['suffix'] for p in parsed.values() if p)),
                'field_counts': dict(collections.Counter(p['n_fields'] for p in parsed.values() if p))})
    g = read_groups(f'{a.imgt}/wmda/hla_nom_g.txt'); p = read_groups(f'{a.imgt}/wmda/hla_nom_p.txt')
    sample = sorted(rnd.sample(names, 400)) + ['A*02:01:01:01','A*01:01:01:02N','A*24:02:01:02L','B*07:02:01:01','DRB1*15:01:01:01','C*07:02:01:03']
    ard = None
    if not a.no_pyard:
        import pyard
        ard = pyard.init('Latest', data_dir=a.pyard_data_dir, load_mac=False)
    for n in sample:
        pn = parsed[n]; full = 'HLA-' + n
        r = {'kind': 'reduction', 'allele': n, **{k: pn[k] for k in ('gene', 'fields', 'suffix', 'n_fields', 'r2', 'r3')}}
        # group membership by own parse, keyed by the shortest unambiguous listed form
        keys = [n, pn['r3'] and n.split('*')[0] + '*' + ':'.join(pn['fields'][:3]), n.split('*')[0] + '*' + ':'.join(pn['fields'][:2])]
        for nm, table in (('G', g), ('P', p)):
            for k in keys:
                if k and k in table: r[f'{nm}_own'] = table[k]; r[f'{nm}_own_key'] = k; break
            else: r[f'{nm}_own'] = None
        if ard:
            for lv in ('G', 'P', 'lg', 'lgx'):
                try: r[f'pyard_{lv}'] = ard.redux(full if not n.startswith(('MIC', 'HFE', 'TAP')) else n, lv)
                except Exception as e: r[f'pyard_{lv}'] = f'ERR:{type(e).__name__}'
        rec.append(r)
    # hla.dat sample
    wanted = {i for i, n in al.items() if n in set(sample)}; cur = None; seq = []; ents = {}
    for l in open(f'{a.imgt}/dat/hla.dat'):
        if l.startswith('ID   '):
            cur = {'id': l[5:13], 'idline': l.rstrip('\n'), 'cds': [], 'seqlen': 0}; seq = []; keep = cur['id'] in wanted; in_cds = False
        elif keep:
            if l.startswith('DE   '): cur['de'] = l[5:].rstrip('\n')
            elif l.startswith('FT   CDS'): cur['cds'] = [l[21:].rstrip('\n')]; in_cds = True
            elif in_cds and l.startswith('FT                   ') and not l[21:22] == '/': cur['cds'].append(l[21:].rstrip('\n'))
            elif l.startswith('FT                   /allele='): cur['allele'] = l.split('"')[1]; in_cds = False
            elif l.startswith('SQ   '): cur['sq'] = l.rstrip('\n')
            elif l.startswith('     '): cur['seqlen'] += len(l[:70].replace(' ', ''))
            elif l.startswith('//'): ents[cur['id']] = cur
    for i, e in sorted(ents.items()):
        e['cds'] = ''.join(e['cds']); rec.append({'kind': 'dat_entry', **e})
    # pseudosequence
    from Bio import Align
    prot = read_fasta(f'{a.imgt}/hla_prot.fasta')
    ref = prot['A*02:01:01:01']; sp = ref.index('GSHSMRYF')
    al_ = Align.PairwiseAligner(); al_.mode = 'global'; al_.end_gap_score = 0
    al_.substitution_matrix = Align.substitution_matrices.load('BLOSUM62'); al_.open_gap_score = -10; al_.extend_gap_score = -1
    two = {}
    for k in prot:
        pk = parse_name(k)
        if pk: two.setdefault(pk['r2'] + pk['suffix'] if False else pk['r2'], k)
    stats = collections.Counter(); ex = []
    for l in open(a.csv):
        if l.startswith('#') or l.startswith('allele,'): continue
        nm, s = l.strip().split(','); 
        if not nm.startswith('HLA-') or nm[4:] not in two or nm[4:].split('*')[0] not in 'A B C E F G'.split(): continue
        q = prot[two[nm[4:]]]
        if len(q) < 30: continue
        m = {}
        for (rs, re_), (qs, qe) in zip(*al_.align(ref, q)[0].aligned):
            for i in range(re_ - rs): m[rs + i - sp + 1] = qs + i
        out = ''.join(q[m[x]] if x in m else 'X' for x in POS37)
        stats['total'] += 1
        if out == s: stats['exact'] += 1
        elif all(s[i] in ('X', out[i]) for i in range(37)): stats['table_X_only'] += 1
        else:
            stats['diff'] += 1; ex.append((nm, s, out))
        if len(ex) < 0 or (nm in ('HLA-A*02:01', 'HLA-B*07:02', 'HLA-C*07:02', 'HLA-A*01:01', 'HLA-E*01:01')):
            rec.append({'kind': 'pseudoseq', 'allele': nm, 'table': s, 'derived': out})
    rec.append({'kind': 'pseudoseq_summary', 'positions_mature_A0201': POS37, 'signal_peptide_len_A0201': sp, **stats, 'diff_examples': ex[:10]})
    with gzip.open(a.out, 'wt') as f:
        for r in rec: f.write(json.dumps(r, sort_keys=True) + '\n')
    print('records', len(rec), dict(stats))

if __name__ == '__main__': main()
