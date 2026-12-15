#!/usr/bin/env python3
"""B09 WP112f (F454 -) oracle of the cross-references of the sequence readers of EMBOSS 6.6.0, read through `seqxref`:
    seqxref.genbank seqxref.embl seqxref.swiss seqxref.gff seqxref.other
    seqxref -auto ARGS ...      every row: arguments, input files, standard output, error stream, exit status, written files (see emboss_prog_oracle_lib.py)
The readers of the installed library (ajseqread.c, seqRead*) that fill the cross-reference list of a sequence are only three: seqReadSwiss (the DR lines, the cross-references of the DE line
(EC, Allergen, CD_Antigen), OX / OH NCBI_TaxID and the RX lines of the references), seqReadEmbl (DR, OX, the db_xref qualifiers of the feature table, the RX lines) and seqReadGenbank (the db_xref
qualifiers of the feature table; seqReadRefseq calls it); every other reader leaves the list empty. The sets name the groups:
    genbank  genbank gb ddbj refseq (nucleotide entries), genpept refseqp (protein entries)         embl  embl em           swiss  swiss sw swissprot uniprot
    gff      gff gff2 gff3 (the tags Dbxref / db_xref of the feature lines)      other  every other format of the library, with feature files (-ufo, -fformat, -fopenfile) that hold db_xref qualifiers
The inputs are our own generated entries (random names, accessions, organisms, locations, qualifiers), damaged in some rows; no text of any data file is used.
The clock of the run is fixed (time() = the epoch of the row), every row is run twice and a row whose two runs differ is dropped; a row whose run reads or writes invalid memory (valgrind) or dies
by a signal is stored with the status -11 (the port refuses it).
Usage: python3 scripts/alignment/generate_emboss_prog_wp112f_oracle.py SET OUT.jsonl.gz [n] [seed]      (needs EMBOSS 6.6.0)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_seq_oracle as G  # noqa: E402
import generate_emboss_prog_random_oracle as R  # noqa: E402
import generate_seqret_oracle as S  # noqa: E402

NUC, PROT = 'ACGT', 'ACDEFGHIKLMNPQRSTVWY'
WORDS = ['kinase', 'protein', 'putative', 'hypothetical', 'transporter', 'receptor', 'binding', 'DNA', 'ribosomal', 'subunit', 'alpha', 'beta', 'factor', 'synthase', 'domain', 'precursor', 'chain', 'mitochondrial', 'membrane', 'ligase']
ORGS = [('Homo sapiens', 'human', '9606'), ('Mus musculus', 'mouse', '10090'), ('Escherichia coli', 'E. coli', '562'), ('Saccharomyces cerevisiae', 'yeast', '4932'), ('Bacillus subtilis', '', '1423'), ('Arabidopsis thaliana', 'thale cress', '3702')]
DBS = ['GeneID', 'GI', 'InterPro', 'UniProtKB/Swiss-Prot', 'EMBL', 'PDB', 'GO', 'Pfam', 'PROSITE', 'HGNC', 'MGI', 'SGD', 'ENSEMBL', 'RefSeq', 'KEGG', 'taxon', 'CDD', 'BOLD', 'ASAP', 'ECOCYC', 'PIR', 'Ensembl', 'ENA']
IDS = ['%d', 'X%05d', 'IPR%06d', 'P%05d', 'AB%06d', 'GO:%07d', 'PF%05d', 'ENSG%011d', 'NP_%06d.%d', '1ABC', 'a b', '%d.1', 'x-%d', 'abc/%d', '%d;', "%d'"]


def idval(rnd):
    t = rnd.choice(IDS)
    return t % tuple(rnd.randint(1, 99999) for _ in range(t.count('%'))) if '%' in t else t


def seq_of(rnd, prot, lens=(1, 90)):
    return ''.join(rnd.choice(PROT if prot else NUC) for _ in range(rnd.randint(*lens)))


def organism(rnd):
    return rnd.choice(ORGS)


def xref_value(rnd, taxon=True):
    """the value of a db_xref qualifier / Dbxref attribute: mostly well formed, some forms the reader has to handle (no colon, several, empty parts, taxon with and without number)"""
    r = rnd.random()
    db = rnd.choice(DBS)
    if r < 0.04:
        return rnd.choice(['nocolon', ':lead', 'trail:', ':', 'a:b:c', 'taxon:abc', 'taxon:0', 'TAXON:5', 'Taxon:12', 'taxon:4294967296', 'taxon:-3', 'taxon: 7', 'taxon:9606x', 'taxon:', 'taxon', ' x:y', 'x: y', 'db:id with space', 'a:b,c:d', 'A:B', 'a:b', 'taxon:%d' % rnd.randint(1, 99999)])
    if r < 0.12 and taxon:
        return 'taxon:' + organism(rnd)[2]
    if r < 0.2:
        return rnd.choice(DBS).lower() + ':' + idval(rnd)           # the same database in another case
    return db + ':' + idval(rnd)


# ---------------------------------------------------------------------------------------------------------------- GenBank

def gb_loc(rnd, n, prot):
    if prot:
        a = rnd.randint(1, n)
        return '%d..%d' % (a, rnd.randint(a, n))
    r = rnd.random()
    a = rnd.randint(1, n)
    b = rnd.randint(a, n)
    if r < 0.5:
        return '%d..%d' % (a, b)
    if r < 0.65:
        return 'complement(%d..%d)' % (a, b)
    if r < 0.75:
        c = rnd.randint(1, n)
        d = rnd.randint(c, n)
        return 'join(%d..%d,%d..%d)' % (a, b, c, d)
    if r < 0.82:
        return '<%d..>%d' % (a, b)
    if r < 0.88:
        return str(a)
    if r < 0.93:
        return '%d^%d' % (a, min(n, a + 1))
    return 'complement(join(%d..%d,%d..%d))' % (a, a, b, b)


def gb_qual(rnd, name, value, quoted=True, col=21, width=79):
    """a qualifier of the feature table: /name="value" wrapped like the entries of the library (continuation lines at the column of the qualifiers)"""
    text = '/%s=%s' % (name, ('"%s"' % value) if quoted else value) if value is not None else '/' + name
    out = []
    room = width - col
    while len(text) > room:
        cut = text.rfind(' ', 0, room)
        if cut <= 0 or rnd.random() < 0.3:
            cut = room
        out.append(text[:cut])
        text = text[cut:].lstrip(' ') if text[cut:cut + 1] == ' ' else text[cut:]
    out.append(text)
    return out


def feature_lines(rnd, n, prot, fmt, nfeat):
    """the feature table in the format of GenBank ('genbank') or EMBL ('embl') as a list of lines"""
    keys = ['Protein', 'Region', 'Site', 'CDS', 'source', 'mat_peptide', 'misc_feature'] if prot else ['gene', 'CDS', 'mRNA', 'misc_feature', 'source', 'exon', 'variation', 'repeat_region', 'STS', 'tRNA', 'rRNA', 'promoter', 'misc_RNA', 'intron']
    lines = []
    for _ in range(nfeat):
        key = rnd.choice(keys)
        loc = gb_loc(rnd, n, prot)
        head = ('     %-15s %s' % (key, loc)) if fmt == 'genbank' else ('FT   %-16s%s' % (key, loc))
        lines.append(head)
        pad = ' ' * 21 if fmt == 'genbank' else 'FT' + ' ' * 19
        for _ in range(rnd.choice([0, 1, 1, 1, 2, 3, 5])):
            r = rnd.random()
            if r < 0.7:
                q = gb_qual(rnd, 'db_xref', xref_value(rnd), quoted=rnd.random() < 0.9, col=21, width=79)
            elif r < 0.8:
                q = gb_qual(rnd, rnd.choice(['DB_XREF', 'Db_xref', 'dbxref', 'db_xrefs', 'db_xref ']), xref_value(rnd))
            elif r < 0.9:
                q = gb_qual(rnd, 'note', rnd.choice(['db_xref:ZZZ:1', 'see GeneID:77', ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 14)))]))
            else:
                q = gb_qual(rnd, rnd.choice(['gene', 'product', 'locus_tag', 'organism', 'mol_type', 'pseudo']), None if rnd.random() < 0.3 else rnd.choice(WORDS), quoted=True)
            lines.extend(pad + x for x in q)
    return lines


def gb_entry(rnd, prot=False, refseq=False, ddbj=False, nfeat=None):
    n = rnd.randint(1, 90)
    s = seq_of(rnd, prot, (n, n))
    name = rnd.choice(['TEST1', 'AB123456', 'NC_000001', 'NM_001', 'XYZ', 'sample%d' % rnd.randint(1, 99)])
    org = organism(rnd)
    acc = rnd.choice(['X%05d' % rnd.randint(1, 99999), 'NC_%06d' % rnd.randint(1, 999999), 'NM_%06d' % rnd.randint(1, 99999), 'P%05d' % rnd.randint(1, 99999)])
    o = ['LOCUS       %-16s %d %s    %s  linear   UNA 01-JAN-2000' % (name, n, 'aa' if prot else 'bp', '' if prot else 'DNA'),
         'DEFINITION  %s.' % ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 5))),
         'ACCESSION   ' + acc, 'VERSION     %s.%d' % (acc, rnd.randint(1, 3))]
    if rnd.random() < 0.5:
        o.append('DBSOURCE    ' + rnd.choice(['REFSEQ: accession NM_000001.1', 'accession X1.1']))
    if rnd.random() < 0.5:
        o.append('KEYWORDS    ' + rnd.choice(['.', 'RefSeq.', 'a; b.']))
    o += ['SOURCE      ' + org[0], '  ORGANISM  ' + org[0], '            Eukaryota; Metazoa.']
    for k in range(rnd.choice([0, 0, 1, 2, 3])):
        o += ['REFERENCE   %d  (residues 1 to %d)' % (k + 1, n), '  AUTHORS   A.B. and C.D.', '  TITLE     ' + ' '.join(rnd.choice(WORDS) for _ in range(5)), '  JOURNAL   J. Test 1:1-2 (2000)']
        if rnd.random() < 0.8:
            o.append('   MEDLINE   %d' % rnd.randint(1, 99999999))
        if rnd.random() < 0.8:
            o.append('   PUBMED    %d' % rnd.randint(1, 99999999))
    if rnd.random() < 0.3:
        o += ['COMMENT     ' + ' '.join(rnd.choice(WORDS) for _ in range(6))]
    o.append('FEATURES             Location/Qualifiers')
    o += feature_lines(rnd, n, prot, 'genbank', nfeat if nfeat is not None else rnd.choice([0, 1, 2, 3, 4, 6]))
    o.append('ORIGIN')
    for j in range(0, n, 60):
        o.append('%9d %s' % (j + 1, ' '.join(s[k:k + 10].lower() for k in range(j, min(n, j + 60), 10))))
    o.append('//')
    return '\n'.join(o) + '\n'


# ---------------------------------------------------------------------------------------------------------------- EMBL

def dr_line(rnd):
    db = rnd.choice(DBS)
    k = rnd.choice([1, 2, 2, 3, 3, 4, 5])
    parts = [db, idval(rnd)] + [rnd.choice(['-', 'X-ray', '1.9 A', 'A/B=1-100', 'secondary', 'PRO_0000001', '', 'x.', 'a b']) for _ in range(k - 1)]
    sep = rnd.choice(['; ', '; ', ';', ' ; ', ';  '])
    text = sep.join(parts[:k + 1])
    return 'DR   ' + text + rnd.choice(['.', '.', '', ';', ' .'])


def rx_lines(rnd, pre):
    """the RX line(s) of a reference: MEDLINE, PUBMED, DOI, AGRICOLA and others"""
    out = []
    for _ in range(rnd.choice([1, 1, 2, 3])):
        r = rnd.random()
        db = 'MEDLINE' if r < 0.25 else 'PUBMED' if r < 0.5 else 'DOI' if r < 0.65 else 'AGRICOLA' if r < 0.7 else rnd.choice(['medline', 'pubmed', 'Doi', 'PubMed', 'OTHER', 'agricola', 'X'])
        val = rnd.choice(['%d' % rnd.randint(1, 99999999), '10.%d/abc.%d' % (rnd.randint(1000, 9999), rnd.randint(1, 99)), 'IND%d' % rnd.randint(1, 99999), '', ' '])
        out.append('%sRX   %s; %s%s' % (pre, db, val, rnd.choice(['.', '.', '', ';'])))
    return out


def embl_entry(rnd, nfeat=None):
    n = rnd.randint(1, 90)
    s = seq_of(rnd, False, (n, n))
    org = organism(rnd)
    acc = 'X%05d' % rnd.randint(1, 99999)
    o = ['ID   %s; SV 1; linear; genomic DNA; STD; HUM; %d BP.' % (rnd.choice(['TEST1', 'X12345', 'abc', 'seq%d' % rnd.randint(1, 99)]), n), 'XX', 'AC   %s;' % acc, 'XX', 'DE   ' + ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 6))), 'XX']
    if rnd.random() < 0.5:
        o += ['KW   ' + rnd.choice(['.', 'a; b.']), 'XX']
    o += ['OS   ' + org[0], 'OC   Eukaryota; Metazoa.']
    if rnd.random() < 0.7:
        o.append(rnd.choice(['OX   NCBI_TaxID=%s;' % org[2], 'OX   NCBI_TaxID=%s' % org[2], 'OX   NCBI_TaxID=;', 'OX   Other=%s;' % org[2]]))
    o.append('XX')
    for k in range(rnd.choice([0, 1, 2, 3])):
        o += ['RN   [%d]' % (k + 1), 'RP   1-%d' % n]
        if rnd.random() < 0.85:
            o += rx_lines(rnd, '')
        o += ['RA   A.B.;', 'RT   "' + ' '.join(rnd.choice(WORDS) for _ in range(4)) + '";', 'RL   J. Test 1:1-2(2000).', 'XX']
    for _ in range(rnd.choice([0, 0, 1, 2, 4, 6])):
        o.append(dr_line(rnd))
    if rnd.random() < 0.3:
        o += ['CC   ' + ' '.join(rnd.choice(WORDS) for _ in range(5))]
    o.append('XX')
    o.append('FH   Key             Location/Qualifiers')
    o.append('FH')
    o += feature_lines(rnd, n, False, 'embl', nfeat if nfeat is not None else rnd.choice([0, 1, 2, 3, 4, 6]))
    o.append('XX')
    o.append('SQ   Sequence %d BP; %d A; %d C; %d G; %d T; 0 other;' % (n, s.count('A'), s.count('C'), s.count('G'), s.count('T')))
    for j in range(0, n, 60):
        chunk = s[j:j + 60].lower()
        o.append('     %-66s %9d' % (' '.join(chunk[k:k + 10] for k in range(0, len(chunk), 10)), min(n, j + 60)))
    o.append('//')
    return '\n'.join(o) + '\n'


# ---------------------------------------------------------------------------------------------------------------- Swiss-Prot

def swiss_entry(rnd):
    n = rnd.randint(1, 90)
    s = seq_of(rnd, True, (n, n))
    org = organism(rnd)
    o = ['ID   %s_%s    Reviewed;    %d AA.' % (rnd.choice(['TEST1', 'ABC', 'P%d' % rnd.randint(1, 99)]), rnd.choice(['HUMAN', 'MOUSE', 'ECOLI']), n), 'AC   P%05d;' % rnd.randint(1, 99999)]
    r = rnd.random()
    if r < 0.5:
        o.append('DE   RecName: Full=%s;' % ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 4))))
        if rnd.random() < 0.5:
            o.append('DE            EC=%s;' % rnd.choice(['1.1.1.1', '2.7.11.1', '3.4.-.-', '1.2.3.%d' % rnd.randint(1, 99), 'x', '']))
        if rnd.random() < 0.3:
            o.append('DE            Short=%s;' % rnd.choice(WORDS))
        if rnd.random() < 0.3:
            o.append('DE   AltName: Allergen=%s;' % rnd.choice(['Fel d 1', 'Bet v 1', 'x', '']))
        if rnd.random() < 0.3:
            o.append('DE   AltName: CD_antigen=%s;' % rnd.choice(['CD4', 'CD8a', 'CD1', '']))
        if rnd.random() < 0.2:
            o.append('DE   AltName: Full=%s;' % rnd.choice(WORDS))
            o.append('DE            EC=%s;' % rnd.choice(['5.5.1.1', '4.2.1.-']))
        if rnd.random() < 0.2:
            o.append('DE   SubName: Full=%s;' % rnd.choice(WORDS))
        if rnd.random() < 0.2:
            o += ['DE   Includes:', 'DE     RecName: Full=%s;' % rnd.choice(WORDS), 'DE              EC=3.1.1.1;']
        if rnd.random() < 0.15:
            o += ['DE   Contains:', 'DE     RecName: Full=%s;' % rnd.choice(WORDS), 'DE              CD_antigen=CD5;']
        if rnd.random() < 0.2:
            o.append('DE   Flags: ' + rnd.choice(['Precursor;', 'Fragment;', 'Fragments;']))
    else:
        o.append('DE   %s (EC %s) (%s).' % (' '.join(rnd.choice(WORDS) for _ in range(3)), rnd.choice(['1.1.1.1', '2.3.4.5']), rnd.choice(['Fragment', 'Precursor'])))
    if rnd.random() < 0.7:
        o.append('GN   Name=%s; Synonyms=%s;' % (rnd.choice(WORDS), rnd.choice(WORDS)))
    o += ['OS   %s (%s).' % (org[0], org[1] or 'x'), 'OC   Eukaryota; Metazoa.']
    if rnd.random() < 0.8:
        o.append(rnd.choice(['OX   NCBI_TaxID=%s;' % org[2], 'OX   NCBI_TaxID=%s' % org[2], 'OX   NCBI_TaxID=;', 'OX   Other=%s;' % org[2], 'OX   NCBI_TaxID=%s {ECO:0000313};' % org[2]]))
    if rnd.random() < 0.3:
        o.append(rnd.choice(['OH   NCBI_TaxID=%s; %s.' % (org[2], org[0]), 'OH   NCBI_TaxID=9606; Homo sapiens (Human).', 'OH   NCBI_TaxID=;', 'OH   Other=3;']))
    if rnd.random() < 0.15:
        o.append('OG   ' + rnd.choice(['Mitochondrion.', 'Plastid; Chloroplast.', 'Plasmid R6-5.']))
    for k in range(rnd.choice([0, 1, 2, 3])):
        o += ['RN   [%d]' % (k + 1), 'RP   NUCLEOTIDE SEQUENCE.']
        if rnd.random() < 0.85:
            o += rx_lines(rnd, '')
        o += ['RA   A.B.;', 'RT   "' + ' '.join(rnd.choice(WORDS) for _ in range(4)) + '";', 'RL   J. Test 1:1-2(2000).']
    if rnd.random() < 0.4:
        o += ['CC   -!- FUNCTION: ' + ' '.join(rnd.choice(WORDS) for _ in range(6))]
    for _ in range(rnd.choice([0, 1, 2, 4, 7])):
        o.append(dr_line(rnd))
    if rnd.random() < 0.3:
        o.append('FT   CHAIN         1    %d       %s.' % (n, rnd.choice(WORDS)))
    o.append('SQ   SEQUENCE   %d AA;  1000 MW;  ABCD CRC64;' % n)
    for j in range(0, n, 60):
        chunk = s[j:j + 60]
        o.append('     ' + ' '.join(chunk[k:k + 10] for k in range(0, len(chunk), 10)))
    o.append('//')
    return '\n'.join(o) + '\n'


# ---------------------------------------------------------------------------------------------------------------- GFF

def gff_text(rnd, version):
    """a GFF file with a sequence (the ##FASTA section), the feature lines with the attributes Dbxref / db_xref"""
    n = rnd.randint(5, 80)
    s = seq_of(rnd, False, (n, n))
    sid = rnd.choice(['chr1', 'seqA', 'a', 'ctg_%d' % rnd.randint(1, 9)])
    o = []
    if version == 3:
        o.append('##gff-version 3')
        if rnd.random() < 0.5:
            o.append('##sequence-region %s 1 %d' % (sid, n))
    elif version == 2:
        o.append('##gff-version 2')
    for k in range(rnd.choice([0, 1, 2, 3, 5])):
        a = rnd.randint(1, n)
        b = rnd.randint(a, n)
        feat = rnd.choice(['gene', 'CDS', 'mRNA', 'exon', 'region', 'repeat_region', 'misc_feature', 'ncRNA', 'tRNA'])
        strand = rnd.choice('+-.')
        if version == 3:
            attrs = []
            if rnd.random() < 0.7:
                attrs.append('ID=%s%d' % (feat, k))
            for _ in range(rnd.choice([0, 1, 1, 2])):
                r = rnd.random()
                if r < 0.6:
                    attrs.append('Dbxref=' + ','.join(xref_value(rnd) for _ in range(rnd.choice([1, 1, 2, 3]))))
                elif r < 0.75:
                    attrs.append('db_xref=' + xref_value(rnd))
                elif r < 0.85:
                    attrs.append('dbxref=' + xref_value(rnd))
                elif r < 0.92:
                    attrs.append('Ontology_term=' + rnd.choice(['GO:0000001', 'SO:0000704']))
                else:
                    attrs.append('Note=' + rnd.choice(WORDS))
            col9 = ';'.join(attrs) or '.'
        else:
            parts = []
            for _ in range(rnd.choice([0, 1, 1, 2])):
                r = rnd.random()
                if r < 0.6:
                    parts.append('db_xref "%s"' % xref_value(rnd))
                elif r < 0.75:
                    parts.append('Dbxref "%s"' % xref_value(rnd))
                else:
                    parts.append('Note "%s"' % rnd.choice(WORDS))
            col9 = ' ; '.join(parts) if rnd.random() < 0.6 else '; '.join(parts)
        o.append('\t'.join([sid, 'test', feat, str(a), str(b), '.', strand, '.' if feat != 'CDS' else str(rnd.choice([0, 1, 2])), col9]))
    if version == 3:
        o.append('##FASTA')
    o.append('>' + sid)
    o += [s[j:j + 60] for j in range(0, n, 60)]
    return '\n'.join(o) + '\n'


# ---------------------------------------------------------------------------------------------------------------- the rows

OUTFILE = ['out.txt', 'stdout'] * 6 + ['sub/out.txt', 'o', 'sub', 'sub/', 'nosub/out.txt']


def finish(rnd, text, fmt, files, args_extra=None, p=0.12):
    """the common arguments: the sequence qualifiers, the output file"""
    files['in.dat'] = text
    args = ['-sequence', rnd.choice(['in.dat', 'in.dat', '%s::in.dat' % fmt, 'in.dat'])]
    args += G.seq_quals(rnd, fmt, p=p)
    if args_extra:
        args += args_extra
    if rnd.random() < 0.92:
        args += ['-outfile', rnd.choice(OUTFILE)]
        if rnd.random() < 0.06:
            args += ['-odirectory', rnd.choice(['sub', 'sub/', 'nosub', '.'])]
    files['sub/keep'] = 'x'
    return args


def maybe_damage(rnd, text, p=0.08):
    if rnd.random() < p:
        text = S.damaged(rnd, text)
    return text


def gen_genbank(rnd, i, d):
    fmt = rnd.choice(['genbank', 'genbank', 'genbank', 'gb', 'ddbj', 'refseq', 'refseq', 'genpept', 'refseqp', 'genpept', 'refseqp'])
    prot = fmt in ('genpept', 'refseqp')
    text = ''.join(gb_entry(rnd, prot=prot, refseq=fmt == 'refseq') for _ in range(rnd.choice([1, 1, 1, 2, 3])))
    text = maybe_damage(rnd, text)
    files = {}
    args = finish(rnd, text, fmt, files)
    if rnd.random() < 0.12:
        args = args + ['-sformat1', fmt] if '-sformat1' not in args else args
    return args, files, {'vg': True}


def gen_embl(rnd, i, d):
    fmt = rnd.choice(['embl', 'embl', 'embl', 'em', 'embl'])
    text = ''.join(embl_entry(rnd) for _ in range(rnd.choice([1, 1, 1, 2, 3])))
    text = maybe_damage(rnd, text)
    files = {}
    args = finish(rnd, text, fmt, files)
    return args, files, {'vg': True}


def gen_swiss(rnd, i, d):
    fmt = rnd.choice(['swiss', 'swiss', 'swiss', 'sw', 'swissprot', 'uniprot'])
    text = ''.join(swiss_entry(rnd) for _ in range(rnd.choice([1, 1, 1, 2, 3])))
    text = maybe_damage(rnd, text)
    files = {}
    args = finish(rnd, text, fmt, files)
    return args, files, {'vg': True}


def gen_gff(rnd, i, d):
    fmt = rnd.choice(['gff3', 'gff3', 'gff', 'gff2', 'gff2', 'gff'])
    version = 3 if fmt == 'gff3' else 2 if fmt == 'gff2' else rnd.choice([2, 3])
    text = gff_text(rnd, version)
    text = maybe_damage(rnd, text)
    files = {}
    args = finish(rnd, text, fmt, files)
    return args, files, {'vg': True}


OTHER_FORMATS = ['fasta', 'fasta', 'nbrf', 'pir', 'codata', 'gcg', 'ig', 'ncbi', 'raw', 'text', 'fastq', 'staden', 'strider', 'mase', 'msf', 'clustal', 'phylip', 'selex', 'stockholm', 'nexus', 'mega', 'experiment', 'gifasta', 'dbid', 'pearson', 'fitch', 'hennig86', 'treecon', 'acedb', 'ace', 'gde', 'jackknifer', 'sam', 'pdb', 'unknown', 'swissprot', 'embl', 'genbank']
FEATURE_FILES = ['embl', 'genbank', 'gff3', 'gff2', 'swiss']


def feature_file(rnd, d, n, prot):
    """a feature file (the file of -ufo / -fformat / -fopenfile) that holds db_xref qualifiers: the feature table of a GenBank / EMBL / GFF entry"""
    k = rnd.choice(['genbank', 'embl', 'gff3', 'gff2', 'swiss'] if not prot else ['genbank', 'swiss', 'gff3'])
    if k == 'genbank':
        return gb_entry(rnd, prot=prot), 'genbank'
    if k == 'embl':
        return embl_entry(rnd), 'embl'
    if k == 'swiss':
        return swiss_entry(rnd), 'swiss'
    return gff_text(rnd, 3 if k == 'gff3' else 2), k


def gen_other(rnd, i, d):
    fmt = rnd.choice(OTHER_FORMATS)
    prot = rnd.random() < 0.35
    items = G.seqs_for(rnd, 'x', 'p' if prot else 'n', rnd.randint(1, 3), (1, 70))
    if fmt in ('embl', 'genbank', 'swissprot'):
        text = {'embl': embl_entry, 'genbank': gb_entry, 'swissprot': swiss_entry}[fmt](rnd) if fmt != 'swissprot' else swiss_entry(rnd)
        fmt = {'swissprot': 'swiss'}.get(fmt, fmt)
        # an entry of a reader that fills the list, read with a feature file of another format: the cross-references of the entry itself plus the features of the file
    else:
        text, fmt2 = G.seq_file(rnd, d, items, fmt if fmt not in ('unknown',) else None)
        fmt = fmt2 if fmt2 else fmt
    text = maybe_damage(rnd, text, 0.06)
    files = {}
    extra = []
    r = rnd.random()
    if r < 0.55:
        ft, kind = feature_file(rnd, d, 60, prot)
        files['feat.dat'] = ft
        form = rnd.random()
        if form < 0.45:
            extra += ['-ufo1', rnd.choice(['%s::feat.dat' % kind, 'feat.dat', '%s::feat.dat' % rnd.choice(FEATURE_FILES)])]
        elif form < 0.75:
            extra += ['-fformat1', rnd.choice([kind, kind, 'gff3', 'embl', 'genbank', 'zzz']), '-fopenfile1', rnd.choice(['feat.dat', 'in.dat', 'nothere'])]
        else:
            extra += ['-ufo1', rnd.choice(['%s::feat.dat' % kind, 'feat.dat']), '-fformat1', kind]
    elif r < 0.62:
        extra += ['-sformat1', rnd.choice(['fasta', 'genbank', 'embl', 'swiss', 'gff3'])]
    args = finish(rnd, text, fmt, files, extra)
    return args, files, {'vg': True}


GENS = {
    'seqxref.genbank': ('seqxref', gen_genbank, 420, None),
    'seqxref.embl': ('seqxref', gen_embl, 360, None),
    'seqxref.swiss': ('seqxref', gen_swiss, 420, None),
    'seqxref.gff': ('seqxref', gen_gff, 360, None),
    'seqxref.other': ('seqxref', gen_other, 480, None),
}

_run = L.run


def run_unbounded(prog, args, files, work, **kw):
    """a run that does not end in 8 s is run again with 40 s (the programs of the sets end in milliseconds): one that still runs (100% of a CPU, no output) is a loop without an end in the
    reference (seqReadHennig86 reads past the sequence lines); it is stored as a row that hangs (status -25, no output) and the port refuses it with InvalidOperationException"""
    r = _run(prog, args, files, work, **kw)
    if r[4] and r[0] == -9:
        r2 = _run(prog, args, files, work, **dict(kw, timeout=40))
        if r2[4] and r2[0] == -9:
            return -25, '', '', {}, True
        return r2
    return r


if __name__ == '__main__':
    L.run = run_unbounded
    name = sys.argv.pop(1)
    prog, gen, n, binary = GENS[name]
    L.main(prog, gen, n, binary=binary)
