#!/usr/bin/env python3
"""Real-binary oracle for `velvetg -clean yes` / `-very_clean yes` (F3806, frozen in round 16): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8).

The assemblies are the rows of the frozen velvet_files_real_oracle.jsonl (same inputs and options, plus -exportFiltered yes -unused_reads yes); each is run three times
(no switch, -clean yes, -very_clean yes), each in a fresh directory. One output row (jsonl) per assembly: name, files = {switch: sorted directory listing after velvetg},
same = {switch: files of that run whose bytes equal the run without a switch}, differ = {switch: the others}.

Usage: python3 -I velvet_clean_real_oracle.py velvet_files_real_oracle.jsonl[.gz] OUT.jsonl"""
import gzip, json, os, subprocess, sys, tempfile


def wr(path, seqs, headers=None):
    open(path, 'w').write(''.join(f'>{headers[i] if headers else "r" + str(i)}\n{s}\n' for i, s in enumerate(seqs)))


def assemble(row, switch):
    with tempfile.TemporaryDirectory() as w:
        cmd = ['velveth', 'o', str(row['k'])]
        n1, n2, reads = 2 * row['pairs1'], 2 * row['pairs2'], row['reads']
        if row['refs']:
            wr(f'{w}/ref.fa', row['refs'], [h.split()[0] for h in row['refheaders']]); cmd += ['-reference', '-fasta', 'ref.fa']
        if n1 and n2:
            wr(f'{w}/r1.fa', reads[:n1]); wr(f'{w}/r2.fa', reads[n1:n1 + n2]); cmd += ['-shortPaired', '-fasta', 'r1.fa', '-shortPaired2', '-fasta', 'r2.fa']
        else:
            wr(f'{w}/r1.fa', reads); cmd += ['-shortPaired' if n1 else '-short', '-fasta', 'r1.fa']
        if row['longs']:
            wr(f'{w}/l.fa', row['longs'], [f'long{i}' for i in range(len(row['longs']))]); cmd += ['-long', '-fasta', 'l.fa']
        subprocess.run(cmd, cwd=w, capture_output=True, check=True)
        args = ['-exp_cov', 'auto', '-cov_cutoff', row['cut'], '-coverage_mask', '0', '-amos_file', 'yes', '-alignments', 'yes', '-exportFiltered', 'yes', '-unused_reads', 'yes']
        if row['ins1']: args += ['-ins_length', str(row['ins1']), '-ins_length_sd', str(row['sd1'])]
        if row['ins2']: args += ['-ins_length2', str(row['ins2']), '-ins_length2_sd', str(row['sd2'])]
        if row['minlen']: args += ['-min_contig_lgth', str(row['minlen'])]
        if switch != 'none': args += ['-' + switch, 'yes']
        subprocess.run(['velvetg', 'o'] + args, cwd=w, capture_output=True, check=True)
        return {f: open(f'{w}/o/{f}', 'rb').read() for f in os.listdir(f'{w}/o')}


def main():
    src = gzip.open(sys.argv[1], 'rt') if sys.argv[1].endswith('.gz') else open(sys.argv[1])
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    out = open(sys.argv[2], 'w')
    for line in src:
        row = json.loads(line)
        runs = {s: assemble(row, s) for s in ('none', 'clean', 'very_clean')}
        rec = dict(name=row['name'], files={s: sorted(r) for s, r in runs.items()}, binary='velvet ' + ver)
        for key, want in (('same', True), ('differ', False)):
            rec[key] = {s: sorted(f for f in runs[s] if (runs[s][f] == runs['none'].get(f)) is want) for s in ('clean', 'very_clean')}
        out.write(json.dumps(rec) + '\n')


if __name__ == '__main__':
    main()
