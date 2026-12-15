#!/usr/bin/env python3
"""B09 WP112 (F442): generates src/.../Seqeron.Genomics.Emboss.Motifs/EmbossRebaseData.g.cs from the EMBOSS 6.6.0 data directory: the two data files of the installation that
the restriction programs find when the work directory has no file of the name: REBASE/embossre.equ (the prototype of every equivalent enzyme) and Emethylsites.dat (the
recognition sites of the DNA methylases). Only the words of the data lines are kept (the comment lines are left out).

B09 WP112b (F449): the files of the data directory that showseq reads as `-mfile NAME` without a signal are not held as text (no third-party text is committed): the installed program is run on each
and its result (status, output, error stream, report) is compared with the result for a methylation file that is EMPTY (the data lines of such a file hold a letter that a nucleic sequence never
has, so no methylation site results) or that holds the one line `m C` for the character C of the warning `Illegal character 'C'` (a pattern with a character outside the letters, which the program
dies on). A file whose result neither text reproduces (the warning quotes a line of the file) is listed as not reproducible (owner decision O-14).

    python3 scripts/alignment/generate_emboss_rebase_data.py [--data /usr/share/EMBOSS/data]
"""
import argparse, os, re, shutil, subprocess, tempfile

ap = argparse.ArgumentParser()
ap.add_argument('--data', default='/usr/share/EMBOSS/data')
a = ap.parse_args()
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
cs_path = os.path.join(root, 'src', 'Seqeron', 'Algorithms', 'Seqeron.Genomics.Emboss.Motifs', 'EmbossRebaseData.g.cs')


def lines(name):
    out = []
    for l in open(os.path.join(a.data, name), encoding='latin-1'):
        if not l.strip() or l.lstrip().startswith(('#', '!')):
            continue
        out.append(' '.join(l.split()))
    return out


PROBES = [('GCGGATCCATGAAAGCTTGG', '7'), ('GATCGATCGGATCCAAGCTTGAATTCGGATCGATC', '7'), ('acgtnacgtgatcgatcRYKMgaattcggatccaagcttnnnn', '8'), ('A', '7'), ('GGCCTTAAGGCCCCGGGAATTCCTGCAGGTCGACTCTAGAGGATCC' * 3, '7')]


def probe(exe, d, mfile):
    """the results of the installed showseq on the probe sequences with -mfile: [(status, stdout, stderr, report)]"""
    out = []
    for k, (seq, fmt) in enumerate(PROBES):
        open(os.path.join(d, 'in%d.fa' % k), 'w').write('>s%d\n%s\n' % (k, seq))
        runs = []
        for _ in range(2):
            if os.path.exists(os.path.join(d, 'o.txt')):
                os.remove(os.path.join(d, 'o.txt'))
            r = subprocess.run([exe, '-auto', '-sequence', 'in%d.fa' % k, '-format', fmt, '-methylation', '-mfile', mfile, '-outfile', 'o.txt'], cwd=d, capture_output=True, timeout=60)
            rep = open(os.path.join(d, 'o.txt'), 'rb').read() if os.path.exists(os.path.join(d, 'o.txt')) else None
            runs.append((r.returncode, r.stdout, r.stderr, rep))
        if runs[0] != runs[1]:
            raise SystemExit('not deterministic: ' + mfile)
        out.append(runs[0])
    return out


def survey():
    """the files of the data directory that showseq / restrict read as `-mfile` of `-methylation`: (crash, silent, illegal, quoting): the files the program dies on by a signal (the reader of the methylation sites overflows its buffers);
    the files that act as an empty methylation file; {name: character} of the files that act as the one line `m C`; the files whose result neither text reproduces. Every run twice."""
    exe = shutil.which('showseq')
    if not exe:
        raise SystemExit('showseq is not installed: the survey of the methylation files needs the reference program')
    names = sorted(n for n in os.listdir(a.data) if os.path.isfile(os.path.join(a.data, n)) and n != 'Emethylsites.dat')
    crash, silent, quoting, illegal = [], [], [], {}
    with tempfile.TemporaryDirectory() as d:
        os.mkdir(os.path.join(d, 'REBASE'))
        open(os.path.join(d, 'REBASE', 'embossre.enz'), 'w').write(''.join('%s\t%s\t%d\t2\t0\t1\t5\t0\t0\n' % (n, s, len(s)) for n, s in [('EcoRI', 'GAATTC'), ('BamHI', 'GGATCC'), ('HindIII', 'AAGCTT'), ('MboI', 'GATC'), ('SmaI', 'CCCGGG'), ('PstI', 'CTGCAG'), ('HaeIII', 'GGCC')]))
        open(os.path.join(d, 'empty.m'), 'w').write('')
        want_empty = probe(exe, d, 'empty.m')
        for n in names:
            got = probe(exe, d, n)
            if any(g[0] < 0 for g in got):
                crash.append(n)
            elif got == want_empty:
                silent.append(n)
            else:
                m = re.search(rb"Illegal character '(.)'", got[0][2])
                if m:
                    c = m.group(1).decode()
                    open(os.path.join(d, 'c.m'), 'w').write('m %s\n' % c)
                    if probe(exe, d, 'c.m') == got:
                        illegal[n] = c
                        continue
                quoting.append(n)
    print('silent:', silent, 'illegal:', illegal, 'quoting:', quoting)
    return crash, silent, illegal, quoting


def table(rows):
    return '\n'.join('        "%s",' % r for r in rows)


crash, silent, illegal, quoting = survey()
out = ['// SPDX-License-Identifier: GPL-2.0-or-later',
       '// Port of EMBOSS 6.6.0 (the data files of the restriction programs; the GNU General Public License, version 2 or later).',
       '// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).',
       '// This file is NOT covered by the MIT licence of the other Seqeron assemblies.',
       '// <auto-generated> by scripts/alignment/generate_emboss_rebase_data.py from the EMBOSS 6.6.0 data directory; do not edit </auto-generated>',
       '#nullable enable', 'namespace Seqeron.Genomics.Emboss.Motifs;', '',
       '/// <summary>The two data files of the EMBOSS installation that the restriction programs read from the data directory when the work directory has no file of the name (the words of their data lines), and what the program does with the other files of the data directory as the methylation file.</summary>',
       'internal static class EmbossRebaseData', '{',
       '    /// <summary>The text of REBASE/embossre.equ: a line of an enzyme and its prototype for every equivalent enzyme.</summary>',
       '    internal static string EquivalentsText => string.Join(\'\\n\', Equivalents) + "\\n";', '',
       '    /// <summary>The text of Emethylsites.dat: a line of the name and the recognition site of a methylase for every site.</summary>',
       '    internal static string MethylSitesText => string.Join(\'\\n\', MethylSites) + "\\n";', '',
       '    private static readonly string[] Equivalents =', '    [', table(lines('REBASE/embossre.equ')), '    ];', '',
       '    /// <summary>The files of the data directory that the program dies on (a signal) when it reads them as the methylation file: <c>showseq -methylation -mfile NAME</c>.</summary>',
       '    internal static readonly string[] MethylCrashFiles =', '    [', table(crash), '    ];', '',
       '    /// <summary>The files of the data directory that the program reads as the methylation file with the result of an empty file (B09 WP112b, F449: the result of the installed program on each, compared with the result for an empty file).</summary>',
       '    internal static readonly string[] MethylEmptyFiles =', '    [', table(silent), '    ];', '',
       '    /// <summary>The files of the data directory that the program reads as the methylation file with the result of the one line <c>m C</c> (a pattern of the illegal character C: the program dies on it): the name and the line (B09 WP112b, F449).</summary>',
       '    internal static readonly (string Name, string Text)[] MethylIllegalFiles =', '    [', '\n'.join('        ("%s", "m %s\\n"),' % (k, v) for k, v in sorted(illegal.items())), '    ];', '',
       '    /// <summary>The files of the data directory whose result as the methylation file quotes a line of the file in a warning: not reproduced (owner decision O-14: the text of the file would have to be held).</summary>',
       '    internal static readonly string[] MethylQuotingFiles =', '    [', table(quoting), '    ];', '',
       '    /// <summary>The text that stands for the file NAME of the data directory as the methylation file (an empty text, or the one line of an illegal pattern), null for any other file.</summary>',
       '    internal static string? MethylFileText(string name)',
       '    {',
       '        if (Array.IndexOf(MethylEmptyFiles, name) >= 0)',
       '            return "";',
       '        foreach (var (file, text) in MethylIllegalFiles)',
       '            if (file == name)',
       '                return text;',
       '        return null;',
       '    }', '',
       '    private static readonly string[] MethylSites =', '    [', table(lines('Emethylsites.dat')), '    ];', '}', '']
open(cs_path, 'w', encoding='utf-8', newline='\n').write('\n'.join(out))
print('wrote', cs_path)
