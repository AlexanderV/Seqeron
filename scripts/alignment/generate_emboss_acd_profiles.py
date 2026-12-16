#!/usr/bin/env python3
"""A6-2 (B09 F177): the qualifier universe of the ported EMBOSS 6.6.0 programs, read from `<program> -help -verbose`, as the C# table
src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossAcdProfiles.g.cs.

The ACD command-line resolver (ajacd.c acdArgsParse / acdIsQual / acdFindQualDetail / acdFindQualAssoc / acdFindQualMaster) matches a qualifier against EVERY qualifier of the program (parameters,
standard / additional / advanced qualifiers, the associated qualifiers of each parameter with their number, the general qualifiers): an abbreviation is only valid when it is unique among all of them
(`-se` is ambiguous between `-send` and `-sequence` in fuzznuc, not in needle). So the port needs the whole list of each program, not only the sequence qualifiers.
Line format of the table:  P name pnum type  (a parameter)  |  Q name type  (a standard / additional / advanced qualifier)  |  A master name pnum type  (an associated qualifier of `master`, pnum 0 = unnumbered)  |  G name type  (a general qualifier).
Usage: python3 scripts/alignment/generate_emboss_acd_profiles.py > src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossAcdProfiles.g.cs   (needs the EMBOSS 6.6.0 programs on PATH)
"""
import re, subprocess, sys

PROGRAMS = ['needle', 'water', 'stretcher', 'matcher', 'supermatcher', 'needleall', 'merger', 'megamerger', 'seqmatchall', 'fuzznuc', 'fuzzpro', 'fuzztran', 'etandem', 'equicktandem', 'dotmatcher', 'distmat', 'diffseq', 'wordmatch', 'est2genome', 'seqret', 'extractfeat', 'showfeat', 'featreport', 'twofeat', 'maskfeat', 'coderet', 'union', 'descseq', 'seqretsplit', 'entret',
            'getorf', 'sixpack', 'showorf', 'checktrans', 'tcode', 'plotorf', 'showseq', 'prettyseq', 'revseq', 'transeq', 'extractseq', 'cutseq', 'degapseq', 'trimseq', 'trimspace', 'trimest', 'vectorstrip', 'skipseq',
            'nthseq', 'nthseqset', 'notseq', 'pasteseq', 'listor', 'msbar', 'shuffleseq', 'maskseq', 'maskambignuc', 'maskambigprot', 'nospace', 'notab', 'noreturn', 'makenucseq', 'makeprotseq', 'newseq', 'infoseq',
            'seqcount', 'wordcount', 'wordfinder', 'splitter', 'yank', 'seqxref', 'patmatmotifs', 'patmatdb', 'preg', 'dreg', 'tfscan', 'marscan', 'prosextract', 'plotcon', 'drfinddata', 'dbtell', 'showdb',
            'aligncopy', 'aligncopypair', 'extractalign', 'infoalign', 'cons', 'consambig', 'tranalign', 'emma',
            'palindrome', 'einverted', 'dottup', 'dotpath', 'polydot', 'profit', 'prophecy', 'prophet', 'prettyplot',
            'seqretsetall', 'sizeseq', 'splitsource']
BINARIES = {'cons': 'em_cons'}          # Debian installs cons as em_cons


def acd_order(prog):
    """the names of the items of the ACD file of the program in file order (`type: name [`; the sections and variables are no items)"""
    names = {}
    path = '/usr/share/EMBOSS/acd/%s.acd' % prog
    for line in open(path, encoding='latin-1'):
        m = re.match(r'^\s*([a-z0-9]+):\s+([A-Za-z0-9_]+)\s*(\[|$)', line)
        if m and m.group(1) not in ('application', 'section', 'variable', 'endsection') and m.group(2) not in names:
            names[m.group(2)] = len(names)
    return names


def profile(prog):
    text = subprocess.run([BINARIES.get(prog, prog), '-help', '-verbose'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    out = []
    section = None
    master = None
    for line in text.split('\n'):
        if re.match(r'^\s+(Standard|Additional|Advanced)', line): section = 'Q'; master = None; continue
        if re.match(r'^\s+Associated qualifiers', line): section = 'A'; master = None; continue
        if re.match(r'^\s+General qualifiers', line): section = 'G'; master = None; continue
        m = re.match(r'^\s+"-(\w+)" associated qualifiers', line)
        if m: master = m.group(1); continue
        if section == 'Q':
            m = re.match(r'^[ *]*\[-(?:\[no\])?(\w+)\]\s+(\w+)', line)
            if m:
                out.append(('P', m.group(1), m.group(2))); continue
            m = re.match(r'^[ *]  -(?:\[no\])?(\w+)\s+(\w+)', line)
            if m: out.append(('Q', m.group(1), m.group(2)))
        elif section == 'A' and master:
            m = re.match(r'^   -([a-z]+)(\d*)\s+(\w+)', line)
            if m: out.append(('A', master, m.group(1), int(m.group(2) or 0), m.group(3)))
        elif section == 'G':
            m = re.match(r'^   -(?:\[no\])?(\w+)\s+(\w+)', line)
            if m: out.append(('G', m.group(1), m.group(2)))
    # the items in the order of the ACD file (acdList: the order in which an abbreviation lists the items it matches), not of the help (standard, additional, advanced)
    order = acd_order(prog)
    main_items = sorted((it for it in out if it[0] in ('P', 'Q')), key=lambda it: order.get(it[1], len(order)))
    it_main = iter(main_items)
    out = [next(it_main) if it[0] in ('P', 'Q') else it for it in out]
    # the parameter number is the order of the parameters
    lines, n = [], 0
    for item in out:
        if item[0] == 'P':
            n += 1
            lines.append('P %s %d %s' % (item[1], n, item[2]))
        elif item[0] == 'A':
            lines.append('A %s %s %d %s' % item[1:])
        else:
            lines.append('%s %s %s' % item)
    # the items of acdList that are no qualifiers: acdTestQualC (does the next token name a qualifier?) counts every item but the sections
    # (B09 WP112l, F458): the application, the automatic variable today, the variables of the ACD file, acdprotein (the first sequence or features input)
    hidden = [prog, 'today']
    seqish = False
    for line in open('/usr/share/EMBOSS/acd/%s.acd' % prog, encoding='latin-1'):
        m = re.match(r'^\s*variable:\s+([A-Za-z0-9_]+)', line)
        if m:
            hidden.append(m.group(1))
        if re.match(r'^\s*(sequence|seqall|seqset|seqsetall|features):\s+[A-Za-z0-9_]+', line):
            seqish = True
    if seqish:
        hidden.append('acdprotein')
    lines.extend('H ' + h for h in hidden)
    # the line of the ACD file of every item (acdError: `File <acd file> line N: ...`; B09 WP112n, F460): `N name line` for the application, the variables and the items (an associated qualifier is reported with the line of its master)
    for number, line in enumerate(open('/usr/share/EMBOSS/acd/%s.acd' % prog, encoding='latin-1'), 1):
        m = re.match(r'^\s*([a-z0-9]+):\s+([A-Za-z0-9_]+)\s*(\[|$)', line) or re.match(r'^\s*(variable):\s+([A-Za-z0-9_]+)\s+["\']', line)      # a variable with its value on the line (B09 WP112u: the ACD parser found the ones the first regular expression missed)
        if m and m.group(1) not in ('section', 'endsection'):
            lines.append('N %s %d' % (m.group(2), number))
    return lines


def main():
    print('// SPDX-License-Identifier: LGPL-2.1-or-later')
    print('// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).')
    print('// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).')
    print('// This file is NOT covered by the MIT licence of the other Seqeron assemblies.')
    print('// <auto-generated> by scripts/alignment/generate_emboss_acd_profiles.py from `<program> -help -verbose` (EMBOSS 6.6.0.0); do not edit </auto-generated>')
    print('namespace Seqeron.Genomics.Emboss.SequenceFormats;')
    print()
    print('using Seqeron.Genomics.Infrastructure;')
    print()
    print('public static partial class EmbossAcdProfiles')
    print('{')
    print('    private static readonly (string Program, string Items)[] Table =')
    print('    [')
    for p in PROGRAMS:
        print('        ("%s", """' % p)
        for l in profile(p):
            print('            ' + l)
        print('            """),')
    print('    ];')
    print('}')


if __name__ == '__main__':
    main()
