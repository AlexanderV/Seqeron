# Oracle generator for the text files of `macs3 callpeak` (R5-A5): _peaks.xls, _peaks.narrowPeak, _summits.bed, _peaks.broadPeak,
# _peaks.gappedPeak, _model.r, _treat_pileup.bdg, _control_lambda.bdg, _cutoff_analysis.txt, byte for byte.
# Usage: python3 macs3_callpeak_files_simulate.py DIR OUT.jsonl.gz
#   DIR = the directory of the three read oracles (macs3_callpeak_oracle.tsv.gz, macs3_callpeak_modes_oracle.tsv.gz,
#         macs3_callpeak_scaling_oracle.tsv.gz: columns name, args, paired, treatment reads, control reads, ...);
#   needs macs3 3.1.0 on PATH. Every row is re-run as `macs3 callpeak -t o/t.bed [-c o/c.bed] -f BED|BEDPE -n x --outdir o -B <args>`
#   and the files it writes are stored as text (the two bedGraph tracks only for the cases in BDG, to keep the oracle small). Rows named `<case>+trackline` re-run <case> with --trackline; rows named
#   `<case>+haswell` re-run <case> with OPENBLAS_CORETYPE=Haswell (the last digits of _model.r's ycorr depend on the BLAS kernel of the CPU; only
#   _model.r and _peaks.xls are stored for them).
import gzip, json, os, shutil, subprocess, sys, time

D, OUT = sys.argv[1], sys.argv[2]
SOURCES = ['callpeak', 'modes', 'scaling']
BDG = {'se_control_nomodel', 'se_nocontrol', 'se_model_control', 'se_nolambda_nocontrol', 'pe_control', 'br_se_control', 'br_pe_nocontrol',
       'ds_se_treat_larger', 'ratio_se_pvalue', 'spmr_se_treat_larger', 'spmr_pe_no_control', 'spmr_se_shift'}
HASWELL = ['se_model_control', 'se_model_nocontrol', 'cs_se_model']
TRACK = ['se_control_nomodel', 'cs_se_control', 'br_se_control', 'ca_se_broad', 'spmr_se_treat_larger', 'pe_control', 'br_pe_control']

def rows(source):
    name = 'macs3_callpeak_oracle.tsv.gz' if source == 'callpeak' else f'macs3_callpeak_{source}_oracle.tsv.gz'
    for line in gzip.open(os.path.join(D, name), 'rt'):
        if not line.startswith('#'):
            yield line.rstrip('\n').split('\t')

def bed(path, reads, pe):
    with open(path, 'w') as f:
        for r in reads.split(';'):
            ch, s, e, rev = r.split(',')
            f.write(f'{ch}\t{s}\t{e}\n' if pe else f'{ch}\t{s}\t{e}\t.\t0\t{"-" if rev == "1" else "+"}\n')

todo = []
for source in SOURCES:
    for r in rows(source):
        todo.append((source, r[0], r[1], r[2] == '1', r[3], r[4], ''))
        if r[0] in TRACK:
            todo.append((source, r[0] + '+trackline', r[1], r[2] == '1', r[3], r[4], ' --trackline'))
        if r[0] in HASWELL:
            todo.append((source, r[0] + '+haswell', r[1], r[2] == '1', r[3], r[4], ''))

with gzip.open(OUT, 'wt', newline='\n') as out:
    for source, name, args, pe, treat, control, extra in todo:
        shutil.rmtree('o', ignore_errors=True); os.mkdir('o')
        bed('o/t.bed', treat, pe)
        cmd = ['macs3', 'callpeak', '-t', 'o/t.bed', '-f', 'BEDPE' if pe else 'BED', '-n', 'x', '--outdir', 'o', '-B']
        if control != '-':
            bed('o/c.bed', control, pe); cmd[4:4] = ['-c', 'o/c.bed']
        cmd += args.split() + extra.split()
        env = dict(os.environ, OPENBLAS_CORETYPE='Haswell') if name.endswith('+haswell') else None
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if r.returncode: raise SystemExit(name + r.stderr[-3000:])
        keep_bdg = name.split('+')[0] in BDG and not name.endswith('+haswell')
        files = {f: open('o/' + f).read() for f in sorted(os.listdir('o')) if f.startswith('x_') and (keep_bdg or not f.endswith('.bdg')) and (not name.endswith('+haswell') or f in ('x_model.r', 'x_peaks.xls'))}
        out.write(json.dumps({'source': source, 'name': name, 'argv': ' '.join(cmd[1:]), 'format': 'BEDPE' if pe else 'BED',
                              'treatmentFile': 'o/t.bed', 'controlFile': None if control == '-' else 'o/c.bed',
                              'trackDate': time.strftime('%x'), 'files': files}) + '\n')
        print(name, sorted(files))
