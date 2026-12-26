# Oracle generator for `macs3 callvar --fermi auto|on` (MACS3 3.1.0, PyPI; the local assembly of fermi-lite, swalign.c, UnitigRACollection.py).
# Usage: python3 macs3_callvar_fermi_simulate.py OUT.jsonl.gz   (needs macs3 3.1.0 and samtools on PATH)
# The simulation helpers (reference, two haplotypes with SNVs / indels, reads with errors, qualities, duplicates, samtools sort / calmd, BAM + BAI, macs3 runner) are those of
# macs3_callvar_simulate.py (the part before its `OUT = sys.argv[1]` line is executed here); this file only adds the datasets and the `--fermi` runs. Output lines:
#   {"file": name, "text": ...}  an input shared by several cases;  {"id", "kind": "callvar", "args": [macs3 options incl. --fermi], "peaks", "treatment", "control", "status": "ok"|"error", "vcf": data lines}
import sys, os, json, gzip, random, tempfile
_here = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(_here, 'macs3_callvar_simulate.py')).read().split('OUT = sys.argv[1]')[0]
_argv = sys.argv; sys.argv = ['x', '/dev/null']
exec(_src)
sys.argv = _argv
OUT = sys.argv[1]
files = {}; cases = []

def data_lines(vcf):
    return '\n'.join(l for l in (vcf or '').split('\n') if l and not l.startswith('#'))

def dataset(seed, **kw):
    rng = random.Random(seed); W = tempfile.mkdtemp(prefix='cvf_'); sim = Sim(rng, W)
    kw2 = dict(cover=(18, 45), ccover=(5, 18), peaks_per=(2, 3), chrlen=(450, 650)); kw2.update(kw)
    chroms, peaks, t, c = build_dataset(rng, **kw2)
    tb = add_md(sim, to_sam(sim, 't0', chroms, t), chroms, 't0')
    cb = add_md(sim, to_sam(sim, 'c0', chroms, c), chroms, 'c0') if c is not None else None
    ptxt = ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks)
    return sim, ptxt, view(sim, tb), (view(sim, cb) if cb else None)

def foreign_dataset(seed, **kw):
    # reads whose alignment is claimed (CIGAR nM) but whose bases come from an unrelated random genome: the unitigs cannot be aligned to the peak reference
    # (verify_alns rejects them all: "Too many mismatches found while assembling the sequence, we will skip this region entirely")
    rng = random.Random(seed); W = tempfile.mkdtemp(prefix='cvf_'); sim = Sim(rng, W)
    kw2 = dict(cover=(18, 45), ccover=(5, 18), peaks_per=(2, 3), chrlen=(450, 650), indel=False, softclip=0.0, hardclip=0.0); kw2.update(kw)
    chroms, peaks, t, c = build_dataset(rng, **kw2)
    foreign = {k: make_ref(rng, len(v)) for k, v in chroms.items()}
    def swap(recs):
        out = []
        for r in recs:
            if r[5].endswith('M') and r[5][:-1].isdigit():
                r = list(r); r[9] = foreign[r[2]][r[3] - 1:r[3] - 1 + len(r[9])]; out.append(r)
        return out
    t, c = swap(t), swap(c)
    tb = add_md(sim, to_sam(sim, 't0', chroms, t), chroms, 't0'); cb = add_md(sim, to_sam(sim, 'c0', chroms, c), chroms, 'c0')
    return sim, ''.join(f'{a}\t{b}\t{d}\n' for a, b, d in peaks), view(sim, tb), view(sim, cb)

def run_case(cid, sim, tsam, csam, ptxt, args, tname, cname, pname):
    for n, tx in (('t.sam', tsam), ('c.sam', csam)):
        if tx is None: continue
        open(os.path.join(sim.W, n), 'w').write(tx)
        b = n.replace('.sam', '.bam')
        sim.sh(['samtools', 'view', '-b', '-o', b, n]); sim.sh(['samtools', 'index', b])
    r, vcf = run_macs(sim, 't.bam', 'c.bam' if csam is not None else None, ptxt, args, out='o.vcf')
    status = 'ok' if r.returncode == 0 else 'error'
    cases.append({'id': cid, 'kind': 'callvar', 'args': args, 'peaks': pname, 'treatment': tname, 'control': cname, 'status': status,
                  'vcf': data_lines(vcf) if status == 'ok' else ''})

profiles = [
    ('f01', 1, dict(nchrom=1, rl_choices=(50, 76))),
    ('f02', 2, dict(nchrom=1, rl_choices=(76, 100), cover=(30, 70))),
    ('f03', 3, dict(nchrom=1, rl_choices=(50,), control=False, cover=(30, 80))),
    ('f04', 4, dict(nchrom=1, rl_choices=(36, 40, 50), bias=0.8, cover=(30, 80))),
    ('f05', 5, dict(nchrom=1, rl_choices=(100,), cover=(40, 90), dup_p=0.2)),
    ('f06', 6, dict(nchrom=1, rl_choices=(50, 76), errp=0.03, lowq_p=0.3)),
    ('f07', 7, dict(nchrom=1, rl_choices=(60, 61, 75), softclip=0.3, hardclip=0.2)),
    ('f08', 8, dict(nchrom=1, rl_choices=(50, 76), edge=6, peaks_per=(3, 4))),
    ('f09', 9, dict(nchrom=1, rl_choices=(50, 76), cover=(20, 50), chrlen=(600, 800))),
    ('f10', 10, dict(nchrom=1, rl_choices=(50, 76), indel=False)),
    ('f11', 11, dict(nchrom=1, rl_choices=(76,), bias=0.9, cover=(40, 90))),
    ('f12', 12, dict(nchrom=1, rl_choices=(36, 40), cover=(40, 90))),
    ('f13', 13, dict(nchrom=1, rl_choices=(76,), errp=0.12, cover=(30, 70))),
    ('f14', 14, dict(nchrom=1, rl_choices=(100,), errp=0.2, cover=(30, 70))),
    ('f15', 15, dict(nchrom=1, rl_choices=(50, 76), lowq_p=0.6, cover=(30, 70))),
    ('f16', 16, dict(nchrom=1, rl_choices=(50, 76), cover=(120, 200), ccover=(20, 40))),
    ('f17', 17, dict(nchrom=1, rl_choices=(50,), control=False, cover=(6, 14))),
    ('f18', 18, dict(nchrom=1, rl_choices=(50, 76), bias=0.95, cover=(30, 70), dup_p=0.3)),
]
bases = {}
for did, seed, kw in profiles:
    sim, ptxt, tsam, csam = dataset(seed, **kw)
    bases[did] = (sim, ptxt, tsam, csam)
    files[f'{did}.bed'] = ptxt; files[f'{did}.t.sam'] = tsam
    if csam is not None: files[f'{did}.c.sam'] = csam
    for mode in ('auto', 'on'):
        run_case(f'{did}_{mode}', sim, tsam, csam, ptxt, ['--fermi', mode], f'{did}.t.sam', f'{did}.c.sam' if csam is not None else None, f'{did}.bed')

for did, seed, kw in [('g01', 101, dict(nchrom=1, rl_choices=(50, 76), cover=(30, 60))), ('g02', 102, dict(nchrom=1, rl_choices=(100,), cover=(20, 40)))]:
    sim, ptxt, tsam, csam = foreign_dataset(seed, **kw)
    files[f'{did}.bed'] = ptxt; files[f'{did}.t.sam'] = tsam; files[f'{did}.c.sam'] = csam
    for mode in ('auto', 'on'):
        run_case(f'{did}_{mode}', sim, tsam, csam, ptxt, ['--fermi', mode], f'{did}.t.sam', f'{did}.c.sam', f'{did}.bed')

sweeps = [['--fermi-overlap', '20'], ['--fermi-overlap', '25'], ['--fermi-overlap', '31'], ['--fermi-overlap', '40'], ['--fermi-overlap', '33'], ['--fermi-overlap', '3'],
          ['-Q', '10'], ['-Q', '30'], ['-D', '0'], ['-D', '3'], ['--altallele-count', '0'], ['--altallele-count', '4'], ['--max-ar', '0.8'], ['--top2alleles-mratio', '0.6'],
          ['-g', '30', '-G', '20']]
for did in ('f01', 'f02', 'f05'):
    sim, ptxt, tsam, csam = bases[did]
    for mode in ('auto', 'on'):
        for a in sweeps:
            run_case(f'{did}_{mode}_' + '_'.join(x.strip('-') for x in a), sim, tsam, csam, ptxt, ['--fermi', mode] + a, f'{did}.t.sam', f'{did}.c.sam', f'{did}.bed')

with gzip.open(OUT, 'wt') as o:
    for name, text in files.items():
        o.write(json.dumps({'file': name, 'text': text}) + '\n')
    for c in cases:
        o.write(json.dumps(c) + '\n')
print(len(files), 'files', len(cases), 'cases', sum(1 for c in cases if c['status'] == 'error'), 'errors')
