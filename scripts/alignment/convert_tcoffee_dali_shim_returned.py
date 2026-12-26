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
Usage: python3 -I convert_tcoffee_dali_shim_returned.py OUT.tsv.gz RUN_DIR      (RUN_DIR = the unzipped archive directory that holds out/)

LIBRARY MODE (B09 WP99, F390; archive of `./run.sh lib`): python3 -I convert_tcoffee_dali_shim_returned.py --lib OUT.tsv.gz RUN_DIR
-> tests/.../TestData/Alignment/tcoffee_dali_shim_library_oracle.tsv.gz, one row per set that was equal in both runs (out/lib/tcoffee_external_oracle.tsv of merge_deterministic.py --lib; idx = the position of the set in the job list, the same
sets as above and the same idx as in tcoffee_dali_shim_oracle.tsv.gz):  idx  flags  seqs  rows (the final alignment of the run WITH `-out_lib`, or FAIL:<rc>)  extra
  extra (compact JSON) = {"pdb": [...], "tm": {pair: TM-align text}  (sets with TMalign_pair, as above),
        (`tm` = the TM-align texts the GENERATOR made of the same files; in this run t_coffee's own TMalign failed on its empty extracts, so they were not used by t_coffee.)
        "full": {"rc" (exit status of the full run), "lib" (the library file `-out_lib` wrote in that run, as the program wrote it, or null = no file), "calls": [...], "err": [...], "stop": (stops only)},
        "only": the same for the run `t_coffee -seq .. -template_file .. -lib_only -out_lib <file> <flags>` (the primary library, the form of the other library oracles)}
  calls = per DaliLite call, in the order of the pair jobs: {"args", "rc", "pdb_bytes" ([size of pdb1.pdb, size of pdb2.pdb] in the wrapper's listing after the call), "block" (the Query / Sbjct lines the shim appended: the only part of the shim output that the glue reads), "unmatched", "index_state"}; the converter checks that the shim and the
  logging wrapper agree call by call (as above). The merge step already asserted that every final alignment and every shim output equals the run without -out_lib (REFERENCE line of the provenance); the library text holds only residue names /
  pair scores of the generated test structures, no DaliLite text.

SUCCESS-PATH LIBRARY MODE (B09 WP102, F393; archive of `./run.sh lib3` in which DaliLite really ran): python3 -I convert_tcoffee_dali_shim_returned.py --lib-success OUT.tsv.gz RUN_DIR [SUPPLEMENT_DIR]
-> tests/.../TestData/Alignment/tcoffee_dali_shim_library_success_oracle.tsv.gz (a SEPARATE file; the failure-path oracle of `--lib` stays as it is). One row per set of out/lib/tcoffee_external_oracle.tsv of RUN_DIR (merge_deterministic.py --lib), plus the rows of
SUPPLEMENT_DIR/out/lib/tcoffee_external_oracle.tsv if given (WP102: the one set, idx 18, that the merge of the archive had listed as nondeterministic only because of the `! CPU <ms>` footer line of the library text; the merge rule `lib_norm` ignores that line, and the
supplement archive holds the row the fixed merge keeps), sorted by idx. Same columns as `--lib`; `extra` = {"pdb", "tm" (sets with TMalign_pair: the TM-align texts the generator made of the same files, which equal what t_coffee's own TMalign read: checked by the tests against the first run),
  "full" / "only": as `--lib` (rc, lib, calls with the real sizes of pdb1.pdb / pdb2.pdb, err, stop), "ctl" / "leak": {"rc", "rows" (their final alignment), "calls"} = the control runs of the first run's command (switches hidden / left in the environment)}.
The HEALTH numbers of the provenance are recomputed from the rows that are written (not copied from merge.log, which does not know the supplement)."""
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


def pdb_bytes(saved):
    """[size of pdb1.pdb, size of pdb2.pdb] in the directory listing the logging wrapper wrote after the call (None = not listed)."""
    return [int(m.group(1)) if (m := re.search(r'^\S+\s+\d+\s+\S+\s+\S+\s+(\d+)\s+\S+\s+\d+\s+\S+\s+%s$' % re.escape(n), saved, re.M)) else None for n in ('pdb1.pdb', 'pdb2.pdb')]


def lib_variant(extra, rc_key, lib_key, err_key, dali_key, shim_key, rows_failed):
    """One t_coffee run of a library set (the full run or the `-lib_only` run) as it is recorded: exit status, library text, DaliLite calls (compact), key stderr lines, and for a run that wrote no library the block of the stop."""
    view = {'dali': extra[dali_key], 'shim': extra[shim_key]}
    saved = [w['saved'] for w in calls_full(view)]                                                         # the wrapper's listing of the working directory of every call (the sizes of pdb1.pdb / pdb2.pdb)
    calls = [{'args': c['args'], 'rc': c['rc'], 'pdb_bytes': pdb_bytes(sv), 'block': c['block'], 'unmatched': c['unmatched'], 'index_state': c['index_state']} for c, sv in zip(calls_of(view), saved)]
    text = extra.get(err_key, '')
    v = {'rc': extra['lib'][rc_key], 'lib': extra['lib'][lib_key], 'calls': calls, 'err': err_lines(text)}
    if rows_failed:
        k = text.find('******************ERROR')
        v['stop'] = re.sub(r'/tmp/\S+', '<p>', text[k:] if k >= 0 else text[-2000:])
    return v


def main_lib(outfile, run_dir):
    rows = load(f'{run_dir}/out/lib/tcoffee_external_oracle.tsv')
    nondet = load(f'{run_dir}/out/lib/nondeterministic.tsv')
    env = open(f'{run_dir}/out/ENV.txt').read().strip().split('\n')
    lines = []
    for r in rows:
        e = json.loads(r['extra'])
        failed = r['rows'].startswith('FAIL:')
        x = {'pdb': e['pdb']}
        if 'TMalign_pair' in r['flags']: x['tm'] = e['out'].get('TMalign_pair', {})                                   # the TM-align texts of the sets with the method TMalign_pair (the other method of the merged library)
        x.update({
             'full': lib_variant(e, 'rc_full', 'full', 'stderr', 'dali', 'shim', failed),
             'only': lib_variant(e, 'rc_only', 'only', 'stderr_only', 'dali_only', 'shim_only', e['lib']['only'] is None)})
        lines.append('\t'.join([r['idx'], r['flags'], r['seqs'], r['rows'], json.dumps(x, separators=(',', ':'))]))
    allcalls = [c for x in (json.loads(l.split('\t')[4]) for l in lines) for v in ('full', 'only') for c in x[v]['calls']]
    bad = [c for c in allcalls if c['rc'] != 0 or c['pdb_bytes'] != [1, 1]]
    prov = ['# Seqeron review B09 WP99 / F390, analysed by WP100 / F391: Docker package A2-12b-s7-dali-shim, `./run.sh lib` (Ubuntu 24.04 linux/amd64 on the user\'s machine): t_coffee 13.41.0.28bdc39 with the shim dali_shim.py as `DaliLite` on 20 sets of',
            '# tcoffee_dali_shim_oracle.tsv.gz (the 17 with a Query / Sbjct block plus 3 controls), WITH the library t_coffee writes (`-out_lib`, and in a second run `-lib_only -out_lib`); every set was run twice, %d of %d sets are equal in both runs (recorded), %d differ (idx %s).' % (len(rows), len(rows) + len(nondet), len(nondet), ' '.join(n['idx'] for n in nondet) or '-'),
            '# FINDING (WP100 / F391): NOT the success path. In this run t_coffee handed EMPTY structure files to its structure aligners: %d of %d DaliLite calls (both t_coffee runs of all sets) exited with status %s and a pdb1.pdb and pdb2.pdb of %s (the first run: 272 of 272 calls exited 0 with files of at least 3793 bytes);' % (len(bad), len(allcalls), '/'.join(sorted({str(c['rc']) for c in bad})) or '-', '1 byte each' if bad and all(c['pdb_bytes'] == [1, 1] for c in bad) else 'other sizes'),
            '# TMalign of the sets with `TMalign_pair` failed the same way (Fortran "End of file" on pdb1.pdb). So the final alignments and the libraries below are those of t_coffee when DaliLite / TMalign fail: they are an oracle for that path of the port, not for the library of a DaliLite alignment (the next run of the package, WP100 follow-up).']
    prov += ['# ENV: ' + l for l in env if l.startswith(('t_coffee', 'DaliLite tarball', 'shim', 'first DaliLite'))]
    merge = f'{run_dir}/out/merge.log'
    if os.path.exists(merge): prov += ['# ' + l for l in open(merge).read().split('\n') if l.startswith(('MERGE:', 'REFERENCE:'))]
    prov += ['# columns: idx flags seqs rows extra   (see scripts/alignment/convert_tcoffee_dali_shim_returned.py --lib)']
    write_gz(outfile, '\n'.join(prov) + '\n' + '\n'.join(lines) + '\n')
    print(len(lines), 'rows;', len(nondet), 'nondeterministic sets not recorded')


def run_calls(extra, dali_key, shim_key):
    """The DaliLite calls of one t_coffee run (compact: arguments, return code, sizes of pdb1.pdb / pdb2.pdb, the Query / Sbjct block, state); shim and wrapper logs are paired call by call (asserted)."""
    view = {'dali': extra[dali_key], 'shim': extra[shim_key]}
    saved = [w['saved'] for w in calls_full(view)]
    return [{'args': c['args'], 'rc': c['rc'], 'pdb_bytes': pdb_bytes(sv), 'block': c['block'], 'unmatched': c['unmatched'], 'index_state': c['index_state']} for c, sv in zip(calls_of(view), saved)]


def main_lib_success(outfile, run_dir, supplement_dir=None):
    rows = load(f'{run_dir}/out/lib/tcoffee_external_oracle.tsv')
    nondet = load(f'{run_dir}/out/lib/nondeterministic.tsv')
    if supplement_dir:
        extra_rows = load(f'{supplement_dir}/out/lib/tcoffee_external_oracle.tsv')
        assert not ({r['idx'] for r in rows} & {r['idx'] for r in extra_rows}), 'a supplement row repeats a set of the archive'
        assert {r['idx'] for r in extra_rows} == {n['idx'] for n in nondet}, 'the supplement must hold exactly the sets that the archive listed as nondeterministic'
        rows = sorted(rows + extra_rows, key=lambda r: int(r['idx']))
    env = open(f'{run_dir}/out/ENV.txt').read().strip().split('\n')
    lines = []
    for r in rows:
        e = json.loads(r['extra'])
        failed = r['rows'].startswith('FAIL:')
        x = {'pdb': e['pdb']}
        if 'TMalign_pair' in r['flags']: x['tm'] = e['out'].get('TMalign_pair', {})
        x['full'] = lib_variant(e, 'rc_full', 'full', 'stderr', 'dali', 'shim', failed)
        x['only'] = lib_variant(e, 'rc_only', 'only', 'stderr_only', 'dali_only', 'shim_only', e['lib']['only'] is None)
        for key in ('ctl', 'leak'):
            x[key] = {'rc': e[key]['rc'], 'rows': e[key]['rows'], 'calls': run_calls(e, 'dali_' + key, 'shim_' + key)}
        lines.append('\t'.join([r['idx'], r['flags'], r['seqs'], r['rows'], json.dumps(x, separators=(',', ':'))]))
    parsed = [json.loads(l.split('\t')[4]) for l in lines]
    stops = sum(1 for r in rows if r['rows'].startswith('FAIL:'))
    health = []
    for key in ('ctl', 'full', 'leak', 'only'):
        cs = [c for x in parsed for c in x[key]['calls']]
        health.append('HEALTH %s run: %d DaliLite calls, %d with a return code != 0, %d with a Query / Sbjct block, smallest extract %d bytes' % (key, len(cs), sum(1 for c in cs if c['rc'] != 0), sum(1 for c in cs if c['block']), min(b for c in cs for b in c['pdb_bytes'])))
    prov = ['# Seqeron review B09 WP102 / F393: Docker package A2-12b-s7-dali-shim, `./run.sh lib3` (Ubuntu 24.04 linux/amd64 on the user\'s machine; the cause of the dead runs of WP99 / WP100, the package\'s own variable MODE, is fixed): the SUCCESS path of dali_pair. t_coffee 13.41.0.28bdc39 with the shim dali_shim.py',
            '# as `DaliLite` (the REAL DaliLite 3.3 behind it) on 20 sets of tcoffee_dali_shim_oracle.tsv.gz (the 17 with a Query / Sbjct block plus 3 controls), WITH the library t_coffee writes (`-out_lib`; and `-lib_only -out_lib` in a second run), and two control runs of the first run\'s command',
            '# (ctl: no library switches; leak: the package\'s switches left in the environment). Every set was run twice; sets equal in both runs are recorded.']
    prov += ['# ENV: ' + l for l in env if l.startswith(('t_coffee', 'DaliLite tarball', 'shim', 'first DaliLite', 'MODE'))]
    prov += ['# ' + l for l in health]
    merge = f'{run_dir}/out/merge.log'
    if os.path.exists(merge): prov += ['# archive ' + l for l in open(merge).read().split('\n') if l.startswith(('MERGE:', 'LEAK:', 'REFERENCE:'))]
    if supplement_dir and os.path.exists(f'{supplement_dir}/out/lib/merge.log'): prov += ['# fixed merge (lib_norm) of the raw runs, %s' % l for l in open(f'{supplement_dir}/out/lib/merge.log').read().split('\n') if l.startswith(('MERGE:', 'LEAK:', 'REFERENCE:'))]
    note = '; the set(s) %s listed as nondeterministic by the archive\'s merge differ only in the `! CPU <ms>` footer of the library text of the -lib_only run (merge rule lib_norm, supplement archive)' % ' '.join(n['idx'] for n in nondet) if supplement_dir else ''
    prov += ['# recorded: %d sets (%d alignments, %d stops)%s' % (len(rows), len(rows) - stops, stops, note)]
    prov += ['# columns: idx flags seqs rows extra   (see scripts/alignment/convert_tcoffee_dali_shim_returned.py --lib-success)']
    write_gz(outfile, '\n'.join(prov) + '\n' + '\n'.join(lines) + '\n')
    print(len(lines), 'rows;', len(nondet), 'sets of the archive listed as nondeterministic' + (', recorded through the supplement' if supplement_dir else ', not recorded'))


def write_gz(outfile, text):
    with open(outfile, 'wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', compresslevel=9, mtime=0, filename='') as f:
        f.write(text.encode())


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
    data = '\n'.join(prov) + '\n' + '\n'.join(lines) + '\n'
    write_gz(outfile, data)
    print(len(lines), 'rows', len(data.encode()), 'bytes;', len(nondet), 'nondeterministic sets not recorded')


if __name__ == '__main__':
    if sys.argv[1] == '--lib': main_lib(*sys.argv[2:4])
    elif sys.argv[1] == '--lib-success': main_lib_success(*sys.argv[2:5])
    else: main(*sys.argv[1:3])
