#!/usr/bin/env python3
"""R1-WP13 hand-off helper (A12-7): drive REAL TRF 4.10 / MUMmer 4 `mgaps` binaries against the repository oracles.

Nothing here is run by the repository's tests; it needs binaries built by a human
(see docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md). Run with `python3 -I`.

  mgaps-gen  SEED N OUTDIR               write OUTDIR/mgaps_in_<i>.txt (mgaps stdin, 1-based) + OUTDIR/mgaps_expected.json
  mgaps-run  OUTDIR MGAPS_BIN            run `mgaps -l 65 -s 90 -d 5 -f 0.12` on every input -> OUTDIR/mgaps_out_<i>.txt
  mgaps-cmp  OUTDIR                      compare the binary output with the literal-port oracle (compare_oracle.mgaps)
  trf-gen    SEED N OUTDIR               write OUTDIR/trf_<i>.fa + OUTDIR/trf_cases.json (repeat_trf_wdp_oracle.gen_params)
  trf-run    OUTDIR TRF_BIN              run `trf trf_<i>.fa M X G 80 10 50 <maxperiod> -h -ngs`-style (see doc) per case
  trf-cmp    OUTDIR GOT_JSON             compare TRF rows with the Seqeron rows (got.json, format in the doc)

R4-WP5 additions (two-stage comparators: a Python parser writes <tool>_cmp.json, the C# `compare-driver` runs the Seqeron side on
the SAME inputs and prints `<tool> cases identical N different M` + `DIFF` lines; see docs/Validation/review-2026-09/B10-binaries-handoff.md):
  cutadapt-run DIR [BIN]             run every case of cutadapt_in/cutadapt_cases.json -> cutadapt_out/<case>.fq|.log, commands.txt
  nucmer-run   DIR                   nucmer + delta-filter modes + dnadiff on nucmer_in -> nucmer_out/ (+ commands.txt)
  parse-<tool> DIR                   musket | bowtie2 | miniprot | cutadapt | nucmer  -> DIR/<tool>_cmp.json (also done in the container)
  parse-all    DIR                   every parse-<tool> whose outputs exist (non-fatal per tool)
  <tool>-cmp   DIR                   parse-<tool> + C# driver: musket-cmp bowtie2-cmp miniprot-cmp cutadapt-cmp nucmer-cmp delta-filter-cmp dnadiff-cmp
  all-cmp      DIR                   every comparator above
  selftest-make DIR                  write synthetic binary-output fixtures (real formats, hand-computed) + selftest_expect.json
  selftest-parse                     assert the parsers on inline fixtures (stdlib only)
  selftest-check DIR LOG             check the driver output LOG against DIR/selftest_expect.json
Driver command: env DRIVER (default `dotnet run -c Release --project tools/review/b10-binaries-handoff/compare-driver --`).
"""
import importlib.util, json, os, random, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


MGAPS_ARGS = ['-l', '65', '-s', '90', '-d', '5', '-f', '0.12']   # nucmer -c 65 -g 90 -D 5 -d 0.12


def mgaps_gen(seed, n, out):
    co = load('compare_oracle')
    os.makedirs(out, exist_ok=True)
    rng = random.Random(seed)
    expected = []
    for i in range(n):
        base = co.rand_seq(rng, rng.randint(200, 900))
        q = co.mutate(rng, base, rng.choice([0.0, 0.02, 0.08]))
        if rng.random() < 0.5:
            q = q[:100] + co.rand_seq(rng, rng.randint(10, 150)) + q[100:]
        ms = co.mums(co.norm(base, '#'), co.norm(q, '$'), 12, False)
        with open(os.path.join(out, 'mgaps_in_%d.txt' % i), 'w') as f:
            f.write('> case%d\n' % i)
            for a, b, l in ms:
                f.write('%d %d %d\n' % (a + 1, b + 1, l))          # mummer output is 1-based
        expected.append(co.mgaps(ms, 5, 90, 65, 0.12))   # 0-based, Start+Simple_Adj / Len-Simple_Adj
    json.dump(expected, open(os.path.join(out, 'mgaps_expected.json'), 'w'))


def mgaps_run(out, binary):
    for fn in sorted(os.listdir(out)):
        m = re.fullmatch(r'mgaps_in_(\d+)\.txt', fn)
        if m:
            with open(os.path.join(out, fn)) as fin, open(os.path.join(out, 'mgaps_out_%s.txt' % m.group(1)), 'w') as fo:
                subprocess.run([binary] + MGAPS_ARGS, stdin=fin, stdout=fo, check=True)


def parse_mgaps(path):
    clusters, cur = [], None
    for line in open(path):
        if line.startswith('>') or line.startswith('#'):
            cur = []
            clusters.append(cur)
            continue
        p = line.split()
        if len(p) >= 3 and cur is not None:
            cur.append((int(p[0]) - 1, int(p[1]) - 1, int(p[2])))   # printed values are Start+Simple_Adj, Len-Simple_Adj
    return [c for c in clusters if c]


def mgaps_cmp(out):
    expected = json.load(open(os.path.join(out, 'mgaps_expected.json')))
    same = bad = 0
    for i, exp in enumerate(expected):
        got = parse_mgaps(os.path.join(out, 'mgaps_out_%d.txt' % i))
        exp = [[tuple(m) for m in c] for c in exp]
        if got == exp:
            same += 1
        else:
            bad += 1
            print('DIFF case', i, 'expected', exp[:2], 'got', got[:2])
    print('mgaps cases identical', same, 'different', bad)


def trf_gen(seed, n, out):
    tw = load('repeat_trf_wdp_oracle')
    os.makedirs(out, exist_ok=True)
    rng = random.Random(seed)
    cases = [tw.gen_params(rng) for _ in range(n)]
    for i, c in enumerate(cases):
        with open(os.path.join(out, 'trf_%d.fa' % i), 'w') as f:
            f.write('>case%d\n%s\n' % (i, c['seqs'][0]))
    json.dump(cases, open(os.path.join(out, 'trf_cases.json'), 'w'))


def trf_run(out, binary):
    cases = json.load(open(os.path.join(out, 'trf_cases.json')))
    for i, c in enumerate(cases):
        # -h: no HTML; -ngs not used. Writes trf_<i>.fa.<M>.<X>.<G>.80.10.50.<MaxPeriod>.dat in the CWD.
        subprocess.run([os.path.abspath(binary), 'trf_%d.fa' % i, str(c['M']), str(c['X']), str(c['G']),
                        '80', '10', '50', '500', '-h', '-d'], cwd=out, check=False)


def parse_trf(path):
    rows = []
    for line in open(path):
        p = line.split()
        if len(p) >= 15 and p[0].isdigit() and p[1].isdigit():
            # start end period copies consensusSize %matches %indels score A C G T entropy consensus repeat
            rows.append(dict(start=int(p[0]) - 1, end=int(p[1]) - 1, period=int(p[2]), copies=float(p[3]),
                             cons=p[13], pm=int(p[5]), pi=int(p[6]), score=int(p[7])))
    return rows


def rot_eq(a, b):
    return len(a) == len(b) and a in b + b


def trf_cmp(out, got_json):
    cases = json.load(open(os.path.join(out, 'trf_cases.json')))
    got = json.load(open(got_json))       # per case: [[start0, end0, consensus, copies, purity, score], ...]
    tot = ident = 0
    for i, (c, g) in enumerate(zip(cases, got)):
        path = [f for f in os.listdir(out) if f.startswith('trf_%d.fa.' % i) and f.endswith('.dat')]
        rows = parse_trf(os.path.join(out, path[0])) if path else []
        for r in rows:
            tot += 1
            if any(r['start'] == x[0] and r['end'] == x[1] and r['score'] == x[5] and rot_eq(r['cons'], x[2]) for x in g):
                ident += 1
            else:
                print('case', i, 'TRF row not reproduced:', r)
    print('TRF rows', tot, 'reproduced', ident)



# ======================================================================================================================
# R4-WP5: parsers of the returned binary outputs (-> <tool>_cmp.json) and the two-stage comparison driver call
# ======================================================================================================================
import shlex, shutil


def read_fastx(path):
    """FASTA (multi-line) or FASTQ -> [(name, seq, qual|None)]; name = first word of the header."""
    recs, lines = [], [l.rstrip('\n') for l in open(path)]
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith('@') and i + 3 < len(lines) + 0 and i + 2 < len(lines) and lines[i + 2].startswith('+'):
            recs.append((l[1:].split()[0], lines[i + 1], lines[i + 3] if i + 3 < len(lines) else ''))
            i += 4
        elif l.startswith('>'):
            j, seq = i + 1, []
            while j < len(lines) and not lines[j].startswith('>'):
                seq.append(lines[j].strip()); j += 1
            recs.append((l[1:].split()[0], ''.join(seq), None))
            i = j
        else:
            i += 1
    return recs


def read_fastq_full(path):
    """FASTQ -> [(full header line without '@', seq, qual)] (cutadapt --revcomp adds ' rc' to the header)."""
    lines = [l.rstrip('\n') for l in open(path)]
    return [(lines[i][1:], lines[i + 1], lines[i + 3]) for i in range(0, len(lines) - 3, 4)]


def parse_sam(path):
    out = {}
    for line in open(path):
        if line.startswith('@') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        tags = {}
        for t in f[11:]:
            k, ty, v = t.split(':', 2)
            tags[k] = int(v) if ty == 'i' else v
        out[f[0]] = dict(flag=int(f[1]), pos=int(f[3]), mapq=int(f[4]), cigar=f[5], AS=tags.get('AS'), XS=tags.get('XS'))
    return out


def parse_paf(path):
    out = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) < 12:
            continue
        tags = {}
        for t in f[12:]:
            k, ty, v = t.split(':', 2)
            tags[k] = int(v) if ty == 'i' else v
        out.setdefault(f[0], []).append(dict(qlen=int(f[1]), qstart=int(f[2]), qend=int(f[3]), strand=f[4], tname=f[5], tlen=int(f[6]),
                                             tstart=int(f[7]), tend=int(f[8]), tp=tags.get('tp'), AS=tags.get('AS'), cg=tags.get('cg'), cs=tags.get('cs')))
    return out


def parse_gff(path):
    """miniprot GFF3 -> {protein: [{id, strand, start, end, cds:[[s,e],...], stop:[s,e]|None}]} (1-based inclusive, as in the file)."""
    mrnas, order = {}, []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9:
            continue
        attr = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        if f[2] == 'mRNA':
            mrnas[attr['ID']] = dict(id=attr['ID'], strand=f[6], start=int(f[3]), end=int(f[4]), target=attr.get('Target', '').split()[0] if attr.get('Target') else None,
                                     cds=[], stop=None)
            order.append(attr['ID'])
        elif f[2] == 'CDS' and attr.get('Parent') in mrnas:
            mrnas[attr['Parent']]['cds'].append([int(f[3]), int(f[4])])
        elif f[2] == 'stop_codon' and attr.get('Parent') in mrnas:
            mrnas[attr['Parent']]['stop'] = [int(f[3]), int(f[4])]
    res = {}
    for k in order:
        m = mrnas[k]
        m['cds'].sort()
        res.setdefault(m['target'], []).append(m)
    return res


def parse_delta(path):
    """MUMmer delta file -> [{ref,qry,rlen,qlen,rs,re,qs,qe,err,sim,nonalpha,delta:[...]}] in file order."""
    lines = [l.strip() for l in open(path) if l.strip()]
    alns, i, ref = [], 2, None            # line 0: file names, line 1: NUCMER / PROMER
    while i < len(lines):
        l = lines[i]
        if l.startswith('>'):
            p = l[1:].split()
            ref = dict(ref=p[0], qry=p[1], rlen=int(p[2]), qlen=int(p[3]))
            i += 1
            continue
        p = l.split()
        a = dict(ref, rs=int(p[0]), re=int(p[1]), qs=int(p[2]), qe=int(p[3]), err=int(p[4]), sim=int(p[5]), nonalpha=int(p[6]), delta=[])
        i += 1
        while i < len(lines) and lines[i] != '0':
            a['delta'].append(int(lines[i])); i += 1
        i += 1                                                       # the terminating 0
        alns.append(a)
    return alns


def _num(tok):
    m = re.match(r'-?\d+(?:\.\d+)?', tok)
    return float(m.group(0)) if m else None


def parse_dnadiff_report(path):
    """dnadiff .report -> {'Section/Sub/Key': [ref_value, qry_value]} (percentages in parentheses dropped; Sub only inside [Alignments])."""
    out, section, sub = {}, '', ''
    for line in open(path):
        t = line.strip()
        if not t:
            continue
        m = re.match(r'\[(.+)\]$', t)
        if m and not t.startswith('[REF]'):
            section, sub = m.group(1), ''
            continue
        toks = t.split()
        if len(toks) < 3:
            continue
        key = toks[0]
        vals = [_num(x) for x in toks[1:3]]
        if None in vals:
            continue
        if section == 'Alignments' and key in ('1-to-1', 'M-to-M'):
            sub = key
        out['%s/%s/%s' % (section, sub if section == 'Alignments' else '', key)] = vals
    return out


def parse_musket_cutoff(logpath):
    if not os.path.exists(logpath):
        return None
    txt = open(logpath, errors='replace').read()
    for pat in (r'[Mm]in(?:imum)?\s*multi(?:plicity)?[^0-9\-]*(-?\d+)', r'(?i)(?:cut-?off|watershed|threshold)[^0-9\-]*(-?\d+)'):
        m = re.search(pat, txt)
        if m:
            return int(m.group(1))
    return None


def parse_musket(d):
    cases = json.load(open(os.path.join(d, 'musket_in', 'musket_cases.json')))
    res = []
    for c in cases:
        n = c['name']
        reads = [x[1] for x in read_fastx(os.path.join(d, 'musket_in', n + '.fq'))]
        runs = {}
        for mode in ('auto', 'min1', 'maxtrim4'):
            fq = os.path.join(d, 'musket_out', '%s.%s.fq' % (n, mode))
            out = [x[1] for x in read_fastx(fq)] if os.path.exists(fq) else None
            runs[mode] = dict(out=out, cutoff=parse_musket_cutoff(os.path.join(d, 'musket_out', '%s.%s.log' % (n, mode))))
        res.append(dict(name=n, k=c['k'], reads=reads, runs=runs))
    json.dump(dict(cases=res), open(os.path.join(d, 'musket_cmp.json'), 'w'))
    return len(res)


def parse_bowtie2(d):
    b = os.path.join(d, 'bt2_in')
    ref = ''.join(x[1] for x in read_fastx(os.path.join(b, 'ref.fa')))
    reads = [dict(name=n, seq=s, qual=q) for n, s, q in read_fastx(os.path.join(b, 'reads.fq'))]
    runs = {}
    for key, sam, mode, quals in (('e2e', 'e2e.sam', 'end-to-end', True), ('local', 'local.sam', 'local', True), ('e2e_noquals', 'e2e_noquals.sam', 'end-to-end', False)):
        p = os.path.join(b, sam)
        if os.path.exists(p):
            runs[key] = dict(mode=mode, quals=quals, sam=parse_sam(p))
    json.dump(dict(ref=ref, reads=reads, runs=runs), open(os.path.join(d, 'bowtie2_cmp.json'), 'w'))
    return len(reads)


def parse_miniprot(d):
    b = os.path.join(d, 'mp_in')
    genome = ''.join(x[1] for x in read_fastx(os.path.join(b, 'genome.fa')))
    prots = [dict(name=n, seq=s) for n, s, _ in read_fastx(os.path.join(b, 'proteins.fa'))]
    paf = parse_paf(os.path.join(b, 'out.paf')) if os.path.exists(os.path.join(b, 'out.paf')) else {}
    gffp = os.path.join(b, 'out.gff')
    gff = parse_gff(gffp) if os.path.exists(gffp) else {}
    json.dump(dict(genome=genome, proteins=prots, paf=paf, gff=gff), open(os.path.join(d, 'miniprot_cmp.json'), 'w'))
    return len(prots)


def parse_cutadapt(d):
    spec = json.load(open(os.path.join(d, 'cutadapt_in', 'cutadapt_cases.json')))
    res = []
    for c in spec['cases']:
        reads = [dict(name=n, seq=s, qual=q) for n, s, q in read_fastx(os.path.join(d, 'cutadapt_in', c['input']))]
        outp = os.path.join(d, 'cutadapt_out', c['name'] + '.fq')
        out = None
        if os.path.exists(outp):
            out = [dict(name=n.split()[0], seq=s, rc=n.rstrip().endswith(' rc')) for n, s, q in read_fastq_full(outp)]
        res.append(dict(c, reads=reads, out=out))
    json.dump(dict(cases=res), open(os.path.join(d, 'cutadapt_cmp.json'), 'w'))
    return len(res)


def parse_nucmer(d):
    spec = json.load(open(os.path.join(d, 'nucmer_in', 'nucmer_cases.json')))
    res = []
    for n in spec['cases']:
        ref = [(a, b) for a, b, _ in read_fastx(os.path.join(d, 'nucmer_in', n + '_ref.fa'))]
        qry = [(a, b) for a, b, _ in read_fastx(os.path.join(d, 'nucmer_in', n + '_qry.fa'))]
        o = os.path.join(d, 'nucmer_out')
        delta = parse_delta(os.path.join(o, n + '.delta')) if os.path.exists(os.path.join(o, n + '.delta')) else None
        filters = {}
        for f in spec['filters']:
            p = os.path.join(o, '%s.%s.delta' % (n, f['name']))
            filters[f['name']] = dict(opts=f['opts'], delta=parse_delta(p) if os.path.exists(p) else None)
        reports = {}
        for key in ('dd', 'ddfull'):
            p = os.path.join(o, '%s_%s.report' % (n, key))
            reports[key] = parse_dnadiff_report(p) if os.path.exists(p) else None
        res.append(dict(name=n, ref=ref, qry=qry, delta=delta, filters=filters, reports=reports))
    json.dump(dict(cases=res), open(os.path.join(d, 'nucmer_cmp.json'), 'w'))
    return len(res)


PARSERS = dict(musket=(parse_musket, 'musket_in/musket_cases.json'), bowtie2=(parse_bowtie2, 'bt2_in/reads.fq'),
               miniprot=(parse_miniprot, 'mp_in/proteins.fa'), cutadapt=(parse_cutadapt, 'cutadapt_in/cutadapt_cases.json'),
               nucmer=(parse_nucmer, 'nucmer_in/nucmer_cases.json'))


def parse_all(d):
    rc = 0
    for t, (fn, marker) in PARSERS.items():
        if not os.path.exists(os.path.join(d, marker)):
            print('parse-%s: skipped (no %s)' % (t, marker)); continue
        try:
            print('parse-%s: %d cases -> %s_cmp.json' % (t, fn(d), t))
        except Exception as e:                      # one tool never blocks the others
            print('parse-%s FAILED: %r' % (t, e)); rc = 1
    return rc


def run_cmds(d, name, cmds, cwd):
    """Run [(label, argv, stdout_path|None)] with cwd; log the exact command lines; never raise."""
    with open(os.path.join(d, name), 'a') as log:
        for label, argv, so in cmds:
            log.write('(cd %s && %s%s)\n' % (cwd, ' '.join(shlex.quote(a) for a in argv), (' > ' + so) if so else ''))
            try:
                with (open(os.path.join(cwd, so), 'w') if so else open(os.devnull, 'w')) as fo:
                    r = subprocess.run(argv, cwd=cwd, stdout=fo, stderr=subprocess.STDOUT if so else subprocess.PIPE, check=False)
                if r.returncode:
                    log.write('# %s exited %d %s\n' % (label, r.returncode, (r.stderr or b'').decode(errors='replace')[-300:].replace('\n', ' | ')))
            except OSError as e:
                log.write('# %s failed: %s\n' % (label, e))


def cutadapt_run(d, binary='cutadapt'):
    spec = json.load(open(os.path.join(d, 'cutadapt_in', 'cutadapt_cases.json')))
    os.makedirs(os.path.join(d, 'cutadapt_out'), exist_ok=True)
    open(os.path.join(d, 'cutadapt_out', 'commands.txt'), 'w').close()
    for c in spec['cases']:
        o = 'cutadapt_out/%s.fq' % c['name']
        argv = [binary] + c['args'] + ['-o', o, 'cutadapt_in/' + c['input']]
        with open(os.path.join(d, 'cutadapt_out', 'commands.txt'), 'a') as log:
            log.write(' '.join(shlex.quote(a) for a in argv) + ' > cutadapt_out/%s.log 2>&1\n' % c['name'])
        try:
            with open(os.path.join(d, 'cutadapt_out', c['name'] + '.log'), 'w') as lf:
                subprocess.run(argv, cwd=d, stdout=lf, stderr=subprocess.STDOUT, check=False)
        except OSError as e:
            print('cutadapt failed to start:', e); return 1
    return 0


def nucmer_run(d):
    spec = json.load(open(os.path.join(d, 'nucmer_in', 'nucmer_cases.json')))
    o = os.path.join(d, 'nucmer_out'); os.makedirs(o, exist_ok=True)
    open(os.path.join(o, 'commands.txt'), 'w').close()
    for n in spec['cases']:
        ref, qry = '../nucmer_in/%s_ref.fa' % n, '../nucmer_in/%s_qry.fa' % n
        cmds = [('nucmer', ['nucmer', '--prefix=' + n, ref, qry], None)]
        for f in spec['filters']:
            cmds.append(('delta-filter ' + f['name'], ['delta-filter'] + f['args'] + [n + '.delta'], '%s.%s.delta' % (n, f['name'])))
        cmds.append(('dnadiff -d', ['dnadiff', '-d', n + '.delta', '-p', n + '_dd'], None))      # report on the SAME nucmer alignments
        cmds.append(('dnadiff', ['dnadiff', '-p', n + '_ddfull', ref, qry], None))               # dnadiff's own nucmer run
        run_cmds(d, 'nucmer_out/commands.txt', cmds, o)
    return 0


def driver_argv():
    env = os.environ.get('DRIVER')
    if env:
        return shlex.split(env)
    proj = os.path.join(HERE, '..', '..', 'b10-binaries-handoff', 'compare-driver')
    return ['dotnet', 'run', '-c', 'Release', '--project', os.path.abspath(proj), '--']


def run_driver(cmd, d):
    argv = driver_argv() + [cmd, os.path.abspath(d)]
    print('+', ' '.join(argv), flush=True)
    return subprocess.run(argv).returncode


CMP = dict(musket=('musket', 'musket'), bowtie2=('bowtie2', 'bowtie2'), miniprot=('miniprot', 'miniprot'), cutadapt=('cutadapt', 'cutadapt'),
           nucmer=('nucmer', 'nucmer'))
DRIVER_CMDS = {'musket-cmp': ('musket', 'musket'), 'bowtie2-cmp': ('bowtie2', 'bowtie2'), 'miniprot-cmp': ('miniprot', 'miniprot'),
               'cutadapt-cmp': ('cutadapt', 'cutadapt'), 'nucmer-cmp': ('nucmer', 'nucmer'), 'delta-filter-cmp': ('nucmer', 'delta-filter'),
               'dnadiff-cmp': ('nucmer', 'dnadiff')}


def tool_cmp(cmdname, d):
    parser, drv = DRIVER_CMDS[cmdname]
    fn, marker = PARSERS[parser]
    if not os.path.exists(os.path.join(d, marker)):
        print(cmdname, 'skipped: no', marker); return 0
    fn(d)
    return run_driver(drv, d)


# ---------------------------------------------------------------------------------------------------------------------
# synthetic fixtures (real output formats, tiny, hand-checkable) so that the package can be exercised without the binaries
# ---------------------------------------------------------------------------------------------------------------------
def _w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').write(text)


def _fa(recs, width=60):
    return ''.join('>%s\n%s\n' % (k, '\n'.join(v[i:i + width] for i in range(0, len(v), width))) for k, v in recs)


def selftest_make(d):
    rng = random.Random(4242)
    rs = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    expect = {}
    # ---- cutadapt: 6 reads, 3' adapter AGATCGGAAGAGC, hand-computed outputs (the last record is deliberately wrong -> DIFF)
    ad = 'AGATCGGAAGAGC'
    core = [rs(30) for _ in range(6)]
    reads = [core[0] + ad, core[1] + ad[:6], core[2], core[3] + ad[:5] + 'T' + ad[6:], core[4] + 'A' + ad, core[5] + ad]
    #   r0 full adapter; r1 partial 6 nt; r2 none; r3 one mismatch (13 nt, 1 error <= 1.3); r4 stray base before the adapter (stays: 31 nt); r5 full adapter (wrong expectation below)
    outs = [core[0], core[1], core[2], core[3], core[4] + 'A', core[5][:-1]]
    case = dict(name='selftest_a', input='reads_selftest.fq', adapters=[['a', ad]], e=0.1, O=3, times=1, indels=True, aw=True, rw=False,
                action='trim', revcomp=False)
    case['args'] = ['-a', ad, '-e', '0.1', '-O', '3']
    _w(os.path.join(d, 'cutadapt_in', 'cutadapt_cases.json'), json.dumps(dict(adapters={'a1': ad}, cases=[case])))
    _w(os.path.join(d, 'cutadapt_in', 'reads_selftest.fq'), ''.join('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)) for i, s in enumerate(reads)))
    _w(os.path.join(d, 'cutadapt_out', 'selftest_a.fq'), ''.join('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)) for i, s in enumerate(outs)))
    expect['cutadapt'] = 'cutadapt[selftest_a] reads identical 5 different 1'
    # ---- bowtie2: unique exact end-to-end hit (MAPQ 42, AS 0) + a deliberately wrong MAPQ
    ref = rs(600)
    r1, r2 = ref[100:150], ref[300:350]
    _w(os.path.join(d, 'bt2_in', 'ref.fa'), _fa([('ref', ref)]))
    _w(os.path.join(d, 'bt2_in', 'reads.fq'), '@x1\n%s\n+\n%s\n@x2\n%s\n+\n%s\n' % (r1, 'I' * 50, r2, 'I' * 50))
    sam = '@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:ref\tLN:600\n'
    sam += 'x1\t0\tref\t101\t42\t50M\t*\t0\t0\t%s\t%s\tAS:i:0\tXN:i:0\tNM:i:0\tYT:Z:UU\n' % (r1, 'I' * 50)
    sam += 'x2\t0\tref\t301\t40\t50M\t*\t0\t0\t%s\t%s\tAS:i:0\tXN:i:0\tNM:i:0\tYT:Z:UU\n' % (r2, 'I' * 50)
    for f in ('e2e.sam', 'e2e_noquals.sam'):
        _w(os.path.join(d, 'bt2_in', f), sam)
    expect['bowtie2'] = 'bowtie2[e2e] reads identical 1 different 1'
    # ---- miniprot: one unspliced gene on the plus strand: protein of 20 codons
    codons = [rng.choice(['GCT', 'AAA', 'GAA', 'CTG', 'GGT', 'CGT', 'ACC', 'GAT', 'CAG', 'TTC', 'ATC', 'CCG']) for _ in range(40)]
    cds = ''.join(codons)
    CODON1 = {'GCT': 'A', 'AAA': 'K', 'GAA': 'E', 'CTG': 'L', 'GGT': 'G', 'CGT': 'R', 'ACC': 'T', 'GAT': 'D', 'CAG': 'Q', 'TTC': 'F', 'ATC': 'I', 'CCG': 'P'}
    prot = ''.join(CODON1[c] for c in codons)
    pre = rs(150)
    genome = pre + cds + 'TAA' + rs(150)
    _w(os.path.join(d, 'mp_in', 'genome.fa'), _fa([('chr', genome)]))
    _w(os.path.join(d, 'mp_in', 'proteins.fa'), '>p0\n%s\n' % prot)
    ts, te = len(pre), len(pre) + len(cds)
    _w(os.path.join(d, 'mp_in', 'out.paf'), 'p0\t%d\t0\t%d\t+\tchr\t%d\t%d\t%d\t%d\t%d\t60\tAS:i:%d\ttp:A:P\n' % (len(prot), len(prot), len(genome), ts, te, len(cds), len(cds), 200))
    _w(os.path.join(d, 'mp_in', 'out.gff'), '##gff-version 3\nchr\tminiprot\tmRNA\t%d\t%d\t200\t+\t.\tID=MP000001;Rank=1;Identity=1.0;Target=p0 1 %d\n'
       'chr\tminiprot\tCDS\t%d\t%d\t.\t+\t0\tParent=MP000001;Rank=1;Target=p0 1 %d\n' % (ts + 1, te, len(prot), ts + 1, te, len(prot)))
    expect['miniprot'] = 'miniprot cases identical 1 different 0'
    expect['miniprot-score'] = 'miniprot[score] loci identical 0 different 1'          # hand-written AS:i 200 deliberately differs from the DP score
    # ---- musket: error-free tiled reads (every k-mer seen >= 2x): correction is the identity
    g = rs(240)
    rd = [g[i:i + 50] for i in range(0, 191) for _ in range(2)]
    _w(os.path.join(d, 'musket_in', 'musket_cases.json'), json.dumps([dict(name='musket_selftest_k15', k=15, reads=len(rd))]))
    fq = ''.join('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)) for i, s in enumerate(rd))
    _w(os.path.join(d, 'musket_in', 'musket_selftest_k15.fq'), fq)
    for mode in ('auto', 'min1', 'maxtrim4'):
        _w(os.path.join(d, 'musket_out', 'musket_selftest_k15.%s.fq' % mode), fq)
        _w(os.path.join(d, 'musket_out', 'musket_selftest_k15.%s.log' % mode), 'Musket 1.1\nMin multi: 2\n')
    expect['musket'] = 'musket[min1] reads identical %d different 0' % len(rd)
    expect['musket-cutoff'] = 'musket[cutoff] cases identical 0 different 1'          # the invented log line says 2, the estimate is 4: exercises the DIFF path
    # ---- nucmer: query == reference (one alignment over the full length) -> delta line "1 N 1 N 0 0 0" + "0"
    n = 600
    seq = rs(n)
    _w(os.path.join(d, 'nucmer_in', 'nucmer_cases.json'), json.dumps(dict(cases=['nucself'], filters=[
        dict(name='one', args=['-1'], opts=dict(OneToOne=True)), dict(name='many', args=['-m'], opts=dict(ManyToMany=True))])))
    _w(os.path.join(d, 'nucmer_in', 'nucself_ref.fa'), _fa([('r1', seq)]))
    _w(os.path.join(d, 'nucmer_in', 'nucself_qry.fa'), _fa([('q1', seq)]))
    dl = 'ref.fa qry.fa\nNUCMER\n>r1 q1 %d %d\n1 %d 1 %d 0 0 0\n0\n' % (n, n, n, n)
    for f in ('nucself.delta', 'nucself.one.delta', 'nucself.many.delta'):
        _w(os.path.join(d, 'nucmer_out', f), dl)
    rep = ('ref.fa qry.fa\nNUCMER\n\n                               [REF]                [QRY]\n[Sequences]\nTotalSeqs                          1                    1\n'
           'AlignedSeqs                1(100.00%%)          1(100.00%%)\nUnalignedSeqs               0(0.00%%)            0(0.00%%)\n\n[Bases]\n'
           'TotalBases                       %d                  %d\nAlignedBases        %d(100.00%%)       %d(100.00%%)\nUnalignedBases              0(0.00%%)            0(0.00%%)\n\n'
           '[Alignments]\n1-to-1                            1                    1\nTotalLength                      %d                  %d\nAvgLength                   %d.00               %d.00\n'
           'AvgIdentity                   100.00               100.00\n\nM-to-M                            1                    1\nTotalLength                      %d                  %d\n'
           'AvgLength                   %d.00               %d.00\nAvgIdentity                   100.00               100.00\n\n[Feature Estimates]\n'
           'Breakpoints                        0                    0\nRelocations                        0                    0\nTranslocations                     0                    0\n'
           'Inversions                         0                    0\n\nInsertions                         0                    0\nInsertionSum                       0                    0\n'
           'InsertionAvg                    0.00                 0.00\n\nTandemInsertions                   0                    0\nTandemInsertionSum                 0                    0\n'
           'TandemInsertionAvg              0.00                 0.00\n\n[SNPs]\nTotalSNPs                          0                    0\nTotalGSNPs                         0                    0\n\n'
           '[Indels]\nTotalIndels                        0                    0\nTotalGIndels                       0                    0\n') % ((n,) * 12)
    _w(os.path.join(d, 'nucmer_out', 'nucself_dd.report'), rep)
    expect['nucmer'] = 'nucmer cases identical 1 different 0'
    expect['delta-filter'] = 'delta-filter[one] cases identical 1 different 0'
    expect['dnadiff'] = 'dnadiff cases identical 1 different 0'
    json.dump(expect, open(os.path.join(d, 'selftest_expect.json'), 'w'), indent=1)


def selftest_check(d, log):
    expect = json.load(open(os.path.join(d, 'selftest_expect.json')))
    text = open(log).read()
    bad = [(k, v) for k, v in expect.items() if v not in text]
    for k, v in bad:
        print('SELFTEST MISSING', k, '->', v)
    print('selftest checks', len(expect) - len(bad), 'of', len(expect), 'passed')
    return 1 if bad else 0


def selftest_parse():
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        p = os.path.join(t, 'a.sam')
        open(p, 'w').write('@HD\tVN:1.0\nr1\t16\tref\t5\t42\t10M\t*\t0\t0\tACGT\tIIII\tAS:i:-6\tXS:i:-12\tYT:Z:UU\n')
        assert parse_sam(p) == {'r1': dict(flag=16, pos=5, mapq=42, cigar='10M', AS=-6, XS=-12)}
        p = os.path.join(t, 'a.paf')
        open(p, 'w').write('p0\t10\t0\t10\t-\tchr\t500\t100\t130\t30\t30\t60\tAS:i:51\ttp:A:P\tcg:Z:10M\n')
        r = parse_paf(p)['p0'][0]
        assert (r['strand'], r['tstart'], r['tend'], r['AS'], r['tp'], r['cg']) == ('-', 100, 130, 51, 'P', '10M')
        p = os.path.join(t, 'a.gff')
        open(p, 'w').write('##gff-version 3\nchr\tminiprot\tmRNA\t101\t160\t10\t+\t.\tID=MP1;Target=p0 1 20\nchr\tminiprot\tCDS\t101\t130\t.\t+\t0\tParent=MP1\n'
                           'chr\tminiprot\tCDS\t151\t160\t.\t+\t0\tParent=MP1\nchr\tminiprot\tstop_codon\t161\t163\t.\t+\t0\tParent=MP1\n')
        g = parse_gff(p)['p0'][0]
        assert g['cds'] == [[101, 130], [151, 160]] and g['stop'] == [161, 163] and g['start'] == 101
        p = os.path.join(t, 'a.delta')
        open(p, 'w').write('a b\nNUCMER\n>r q 1000 900\n1 100 5 104 3 3 0\n-5\n7\n0\n300 200 900 1000 1 1 0\n0\n')
        a = parse_delta(p)
        assert len(a) == 2 and a[0]['delta'] == [-5, 7] and a[1]['qs'] == 900 and a[1]['re'] == 200 and a[0]['rlen'] == 1000
        p = os.path.join(t, 'a.fa')
        open(p, 'w').write('>x desc\nAC\nGT\n>y\nTT\n')
        assert read_fastx(p) == [('x', 'ACGT', None), ('y', 'TT', None)]
        p = os.path.join(t, 'a.fq')
        open(p, 'w').write('@r1 rc\nAC\n+\nII\n@r2\nGT\n+\n@@\n')
        assert read_fastq_full(p) == [('r1 rc', 'AC', 'II'), ('r2', 'GT', '@@')] and read_fastx(p)[1] == ('r2', 'GT', '@@')
        p = os.path.join(t, 'a.report')
        open(p, 'w').write('[Alignments]\n1-to-1   3   3\nTotalLength   100   90\nM-to-M   4   4\nTotalLength   120   110\n[Bases]\nAlignedBases   95(95.00%)  88(97.7%)\n')
        rp = parse_dnadiff_report(p)
        assert rp['Alignments/1-to-1/TotalLength'] == [100, 90] and rp['Alignments/M-to-M/TotalLength'] == [120, 110] and rp['Bases//AlignedBases'] == [95, 88]
        p = os.path.join(t, 'm.log')
        open(p, 'w').write('x\nMin multi: 7\n')
        assert parse_musket_cutoff(p) == 7
    print('selftest-parse OK')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    if cmd == 'mgaps-gen': mgaps_gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif cmd == 'mgaps-run': mgaps_run(sys.argv[2], sys.argv[3])
    elif cmd == 'mgaps-cmp': mgaps_cmp(sys.argv[2])
    elif cmd == 'trf-gen': trf_gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif cmd == 'trf-run': trf_run(sys.argv[2], sys.argv[3])
    elif cmd == 'trf-cmp': trf_cmp(sys.argv[2], sys.argv[3])
    elif cmd == 'cutadapt-run': sys.exit(cutadapt_run(sys.argv[2], *(sys.argv[3:4])))
    elif cmd == 'nucmer-run': sys.exit(nucmer_run(sys.argv[2]))
    elif cmd.startswith('parse-') and cmd[6:] in PARSERS: print(PARSERS[cmd[6:]][0](sys.argv[2]))
    elif cmd == 'parse-all': sys.exit(parse_all(sys.argv[2]))
    elif cmd in DRIVER_CMDS: sys.exit(tool_cmp(cmd, sys.argv[2]))
    elif cmd == 'all-cmp':
        rc = 0
        for c in ('musket-cmp', 'bowtie2-cmp', 'miniprot-cmp', 'cutadapt-cmp', 'nucmer-cmp', 'delta-filter-cmp', 'dnadiff-cmp'):
            rc |= tool_cmp(c, sys.argv[2])
        sys.exit(rc)
    elif cmd == 'selftest-make': selftest_make(sys.argv[2])
    elif cmd == 'selftest-parse': selftest_parse()
    elif cmd == 'selftest-check': sys.exit(selftest_check(sys.argv[2], sys.argv[3]))
    else: print(__doc__)
