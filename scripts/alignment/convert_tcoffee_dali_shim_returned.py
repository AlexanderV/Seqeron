#!/usr/bin/env python3
"""B09 WP96 (F387): converts the returned run of the Docker package docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim (the REAL DaliLite 3.3 behind the shim `dali_shim.py`, which prints the Query / Sbjct lines
of the program's own index.html to standard output, driven by the REAL t_coffee 13.41.0.28bdc39 on the 60 `dali_pair` sets of run 10, every set run twice) into
tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/tcoffee_dali_shim_oracle.tsv.gz. One row per set that was equal in both runs (merge_deterministic.py: out/s7/tcoffee_external_oracle.tsv):
  idx  flags  seqs  rows (aligned FASTA rows in input order, or FAIL:<rc> = t_coffee's exit status)  extra
  idx   = the position of the set in the job list of the generator (the same sets, flags and seeds as section s4f of tcoffee_sap_dali_runs_oracle.tsv.gz; the test compares with it)
  extra (compact JSON) = {"pdb": [...], "tm": {pair: TM-align text}  (sets with TMalign_pair),
        "calls": [{"args", "rc", "cwd" (digits -> N), "out" (the standard output the SHIM gave = what the glue's `>tmp1` holds: the real standard output + the Query / Sbjct lines), "real_out" (the standard output of DaliLite itself),
                   "err" (its standard error), "block" (the lines the shim appended), "unmatched" (lines that start with Query / Sbjct and were not printed), "index_state" (read / absent / stale-not-read / unreadable),
                   "index_bytes", "index_sha256" (of the index.html DaliLite wrote; the page text itself is NOT kept), "files" ([[name, bytes], ...] of the files left in the working directory)}]  (in the order of the calls = the pair jobs),
        "err": [normalised key lines of t_coffee's standard error], "stop": the block t_coffee wrote at a stop (temporary paths replaced by <p>)  (only for rows FAIL:<rc>)}
The shim logs (out/s7a, out/s7b: extra.shim) and the logging wrapper's logs (extra.dali) are paired call by call (arguments, return code, standard output and error of DaliLite must be equal: asserted).
The sets that differ between the two runs are listed in the provenance comment (not in the data).
Usage: python3 -I convert_tcoffee_dali_shim_returned.py OUT.tsv.gz RUN_DIR      (RUN_DIR = the unzipped archive directory that holds out/)"""
import gzip, json, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from convert_tcoffee_sap_dali_returned import calls_full, err_lines, load  # noqa: E402  (the readers of the run-10 conversion are shared, not copied)


def shim_logs(extra):
    names = sorted(extra.get('shim', {}), key=lambda n: (int(n.split('_')[1]), int(n.split('_')[2].split('.')[0])))      # nanosecond clock of the shim: the order the pair jobs ran
    return [json.loads(extra['shim'][n]) for n in names]


def calls_of(extra):
    wrapper, shim = calls_full(extra), shim_logs(extra)
    assert len(wrapper) == len(shim), 'the logging wrapper and the shim logged %d and %d calls' % (len(wrapper), len(shim))
    res = []
    for w, s in zip(wrapper, shim):
        assert (w['args'], w['rc'], w['out'], w['err']) == (s['args'], s['rc'], s['real_stdout'], s['real_stderr']), 'the shim and the wrapper disagree about a call: %r' % s['args']
        assert s['shim_stdout'] == s['real_stdout'] + ''.join(l + '\n' for l in s['block']), 'the shim stdout is not the real stdout + the block lines'
        res.append({'args': s['args'], 'rc': s['rc'], 'cwd': re.sub(r'\d+', 'N', s['cwd'] or ''), 'out': s['shim_stdout'], 'real_out': s['real_stdout'], 'err': s['real_stderr'], 'block': s['block'], 'unmatched': s['unmatched'],
                    'index_state': s['index_state'], 'index_bytes': s['index_bytes'], 'index_sha256': s['index_sha256'],
                    'files': [[m.group(1), int(m.group(2))] for m in re.finditer(r'^=== REMAINING (\S+) \((\d+) bytes\)', w['saved'], re.M)]})
    return res


def main(outfile, run_dir):
    rows = load(f'{run_dir}/out/s7/tcoffee_external_oracle.tsv')
    nondet = load(f'{run_dir}/out/s7/nondeterministic.tsv')
    env = open(f'{run_dir}/out/ENV.txt').read().strip().split('\n')
    lines = []
    for r in rows:
        e = json.loads(r['extra'])
        x = {'pdb': e['pdb']}
        if 'TMalign_pair' in r['flags']: x['tm'] = e['out'].get('TMalign_pair', {})
        x['calls'] = calls_of(e)
        text = e.get('stderr', '')
        x['err'] = err_lines(text)
        if r['rows'].startswith('FAIL:'):
            k = text.find('******************ERROR')
            x['stop'] = re.sub(r'/tmp/\S+', '<p>', text[k:] if k >= 0 else text[-2000:])
        lines.append('\t'.join([r['idx'], r['flags'], r['seqs'], r['rows'], json.dumps(x, separators=(',', ':'))]))
    prov = ['# Seqeron review B09 WP96 / F387 (converted by WP98 / F389): Docker package A2-12b-s7-dali-shim (Ubuntu 24.04 linux/amd64 on the user\'s machine): the REAL DaliLite 3.3 behind the shim dali_shim.py (the Query / Sbjct lines of its own index.html on the standard output),',
            '# driven by t_coffee 13.41.0.28bdc39 on the 60 `dali_pair` sets (same seeds as section s4f of tcoffee_sap_dali_runs_oracle.tsv.gz); every set was run twice, %d of %d sets are equal in both runs (recorded), %d differ (idx %s).' % (len(rows), len(rows) + len(nondet), len(nondet), ' '.join(n['idx'] for n in nondet) or '-')]
    prov += ['# ENV: ' + l for l in env if l.startswith(('t_coffee', 'DaliLite tarball', 'shim', 'first DaliLite'))]
    smoke = f'{run_dir}/out/smoke/summary.txt'                                                                                              # the two real structures of the DaliLite tarball through the shim (about 300 residues: several chunks and alignments)
    if os.path.exists(smoke): prov.append('# ' + open(smoke).read().strip().split('\n')[0])
    merge = f'{run_dir}/out/merge.log'
    if os.path.exists(merge): prov.append('# ' + [l for l in open(merge).read().split('\n') if l.startswith('MERGE:')][0])
    prov += ['# columns: idx flags seqs rows extra   (see scripts/alignment/convert_tcoffee_dali_shim_returned.py)']
    data = ('\n'.join(prov) + '\n' + '\n'.join(lines) + '\n').encode()
    with open(outfile, 'wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', compresslevel=9, mtime=0, filename='') as f:
        f.write(data)
    print(len(lines), 'rows', len(data), 'bytes;', len(nondet), 'nondeterministic sets not recorded')


if __name__ == '__main__':
    main(*sys.argv[1:3])
