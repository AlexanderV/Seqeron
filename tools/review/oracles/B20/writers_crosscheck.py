"""Cross-check of the Seqeron BGZF / tabix / CSI / BCF / bigBed writers against independent implementations.

References: htslib 1.24 (pysam 0.24.1: pysam.tabix_index, VariantFile, bcftools), bgzip/tabix/bcftools on PATH,
UCSC bedToBigBed / bigBedToBed / bigBedInfo (environment variable KENT = their directory) and pyBigWig.

Usage: python3 -I writers_crosscheck.py <new work directory> [bgzf|tabix|bcf|bigbed|bedinput ...]
"""
import gzip, io, os, random, shutil, struct, subprocess, sys, zipfile, zlib
import pysam, pysam.bcftools

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.abspath(sys.argv[1])
PARTS = sys.argv[2:] or ['bgzf', 'tabix', 'bcf', 'bigbed', 'bedinput']
os.makedirs(WORK, exist_ok=True)
FAILURES = []
BUILT = []


def check(ok, message):
    if not ok:
        FAILURES.append(message)
        print('FAIL', message)


def path(name):
    return os.path.join(WORK, name)


def harness(commands):
    listing = path('commands.tsv')
    with open(listing, 'w') as f:
        for c in commands:
            f.write('\t'.join(map(str, c)) + '\n')
    # The file-based app cache does not notice changes in the referenced library: rebuild on the first call.
    fresh = [] if BUILT else ['--no-cache']
    subprocess.run(['dotnet', 'run', *fresh, os.path.join(HERE, 'writers_harness.cs'), '--', listing],
                   check=True, cwd=WORK)
    BUILT.append(True)


def bgzf_blocks(name):
    """(compressed offset, block size, uncompressed bytes) of every BGZF block, checked against the specification."""
    data = open(name, 'rb').read()
    at, blocks = 0, []
    while at < len(data):
        assert data[at:at + 4] == b'\x1f\x8b\x08\x04', 'gzip magic'
        assert data[at + 10:at + 16] == b'\x06\x00BC\x02\x00', 'BC subfield'
        size = struct.unpack_from('<H', data, at + 16)[0] + 1
        raw = gzip.decompress(data[at:at + size])  # verifies CRC32 and ISIZE
        assert len(raw) <= 65536
        blocks.append((at, size, len(raw)))
        at += size
    return blocks


def bgzf():
    random.seed(1)
    inputs = {'empty': b'', 'one': b'x', 'exact': b'a' * 65280, 'exact1': b'b' * 65281, 'two': b'c' * 130560,
              'random': random.randbytes(400000),
              'text': ''.join('line %d\t%s\n' % (i, 'ACGT' * random.randint(0, 40)) for i in range(30000)).encode()}
    for name, data in inputs.items():
        open(path(name), 'wb').write(data)
    harness([('bgzf', path(n), path(n + '.gz')) for n in inputs])
    for name, data in inputs.items():
        out = path(name + '.gz')
        blocks = bgzf_blocks(out)
        eof = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
        check(open(out, 'rb').read().endswith(eof), name + ': EOF marker')
        sizes = [b[2] for b in blocks]
        want = [65280] * (len(data) // 65280) + ([len(data) % 65280] if len(data) % 65280 else []) + [0]
        check(sizes == want, name + ': block sizes %s' % sizes[:5])
        ref = path(name + '.ref.gz')
        subprocess.run(['bgzip', '-c', path(name)], stdout=open(ref, 'wb'), check=True)
        check(subprocess.run(['bgzip', '-d', '-c', out], capture_output=True, check=True).stdout == data, name + ': bgzip -d')
        with pysam.BGZFile(out) as f:
            check(f.read(len(data) + 10) == data, name + ': pysam')
        check(gzip.decompress(open(out, 'rb').read()) == data, name + ': gzip')
    print('bgzf: %d files' % len(inputs))


def parse_index(name):
    d = gzip.decompress(open(name, 'rb').read())
    at = 4

    def take(fmt):
        nonlocal at
        v = struct.unpack_from('<' + fmt, d, at)
        at += struct.calcsize('<' + fmt)
        return v[0]

    csi = d[:4] == b'CSI\x01'
    head, refs = [d[:4]], []
    if csi:
        head += [take('i'), take('i')]
        n = take('i')
        head.append(d[at:at + n])
        at += n
        count = take('i')
    else:
        count = take('i')
        head += [take('i') for _ in range(6)]
        n = take('i')
        head.append(d[at:at + n])
        at += n
    for _ in range(count):
        bins = {}
        for _ in range(take('i')):
            number = take('I')
            loff = take('Q') if csi else None
            bins[number] = (loff, [(take('Q'), take('Q')) for _ in range(take('i'))])
        linear = None if csi else [take('Q') for _ in range(take('i'))]
        refs.append((bins, linear))
    rest = d[at:]
    return head, refs, rest


def compare_index(label, ours, theirs):
    a, b = parse_index(ours), parse_index(theirs)
    check(a[0] == b[0], label + ': header %s != %s' % (a[0], b[0]))
    check(len(a[1]) == len(b[1]), label + ': reference count')
    for i, (x, y) in enumerate(zip(a[1], b[1])):
        if x != y:
            diff = [(k, x[0].get(k), y[0].get(k)) for k in set(x[0]) | set(y[0]) if x[0].get(k) != y[0].get(k)]
            check(False, label + ': reference %d bins %s linear %s' % (i, diff[:3], x[1] != y[1]))
            break
    check(a[2] == b[2], label + ': trailer')


def write_text(name, lines, end='\n', final=True):
    open(name, 'wb').write((end.join(lines) + (end if final else '')).encode())


def table(kind, seed, count, span, contigs):
    random.seed(seed)
    out = []
    for chrom in contigs:
        pos = 0 if kind != 'vcf' else 1
        for i in range(count):
            pos += random.choice([0, 1, 3, 50, 700, 20000, span])
            length = random.choice([1, 2, 10, 100, 5000, 70000, span * 3])
            if kind == 'bed':
                out.append('%s\t%d\t%d\tn%d' % (chrom, pos, pos + length - random.choice([0, 1, 1]), i))
            elif kind == 'gff':
                out.append('%s\tsrc\tgene\t%d\t%d\t.\t+\t.\tID=g%d' % (chrom, pos + 1, pos + length, i))
            elif kind == 'sam':
                out.append('r%d\t0\t%s\t%d\t60\t%dM2D3S\t*\t0\t0\tACGT\t*' % (i, chrom, pos + 1, length))
            elif kind == 'vcf':
                alt, info, ref = 'G', 'DP=1', 'A'
                what = random.randrange(5)
                if what == 0:
                    alt, info = '<DEL>', 'SVLEN=-%d' % length
                elif what == 1:
                    alt, info = '<DEL>', 'END=%d' % (pos + length)
                elif what == 2:
                    ref = 'A' * min(length, 3000)
                out.append('%s\t%d\t.\t%s\t%s\t.\t.\t%s' % (chrom, pos, ref, alt, info))
            else:
                out.append('n%d\t%s\t%d\t%d' % (i, chrom, pos + 1, pos + length))
    return out


def tabix():
    headers = {
        'bed': ['# comment', '#another'],
        'gff': ['##gff-version 3'],
        'sam': ['@HD\tVN:1.6', '@SQ\tSN:chr1\tLN:900000000', '@SQ\tSN:chr2\tLN:1000'],
        'vcf': ['##fileformat=VCFv4.4', '##contig=<ID=chr1,length=536870912>', '##contig=<ID=chr2,length=1000>',
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'],
    }
    generic = 'g:2,3,4,0,#,1'
    presets = {'bed': 'bed', 'gff': 'gff', 'sam': 'sam', 'vcf': 'vcf'}
    cases, commands = [], []
    seed = 0
    for kind in ['bed', 'gff', 'sam', 'vcf', 'gen']:
        for count, span in [(0, 1), (1, 1), (50, 200), (4000, 300), (30000, 20), (600, 90000)]:
            for csi, shift in [(0, 14), (1, 14), (1, 9), (1, 17)]:
                seed += 1
                if csi and shift != 14 and count not in (600, 4000):
                    continue
                if not csi and count * span > 20000000:
                    span_used = 20000000 // count
                else:
                    span_used = span
                contigs = ['chr1'] if seed % 3 == 0 else ['chr1', 'chr2', 'z']
                lines = headers.get(kind, ['name\tseq\tbegin\tend']) + table(kind, count * 31 + span_used, count, span_used, contigs)
                name = path('t%d.%s' % (seed, kind))
                write_text(name, lines, final=seed % 7 != 0)
                gz = name + '.gz'
                pysam.tabix_compress(name, gz, force=True)
                if seed % 2:
                    commands.append(('bgzf', name, gz))
                ext = '.csi' if csi else '.tbi'
                commands.append(('tabix', gz, presets.get(kind, generic), csi, shift, gz + '.ours' + ext))
                cases.append((kind, gz, csi, shift, ext, count, contigs))
    harness(commands)
    for kind, gz, csi, shift, ext, count, contigs in cases:
        label = '%s count=%d csi=%d shift=%d' % (os.path.basename(gz), count, csi, shift)
        theirs = gz + '.ref' + ext
        kwargs = dict(force=True, keep_original=True, csi=bool(csi), index=theirs)
        if csi:
            kwargs['min_shift'] = shift
        if kind in presets:
            kwargs['preset'] = presets[kind]
        else:
            kwargs.update(seq_col=1, start_col=2, end_col=3, meta_char='#', line_skip=1, zerobased=False)
        pysam.tabix_index(gz, **kwargs)
        compare_index(label, gz + '.ours' + ext, theirs)
        # Region queries through our index give what they give through htslib's.
        random.seed(len(label))
        for _ in range(8):
            chrom = random.choice(contigs)
            start = random.randrange(0, max(1, count * 3000))
            end = start + random.choice([1, 100, 100000, 10 ** 7])
            results = []
            for index in (gz + '.ours' + ext, theirs):
                with pysam.TabixFile(gz, index=index) as f:
                    results.append(list(f.fetch(chrom, start, end)) if chrom in f.contigs else [])
            check(results[0] == results[1], label + ': query %s:%d-%d' % (chrom, start, end))
    print('tabix: %d indexes' % len(cases))


HEADER = """##fileformat=%s
##contig=<ID=chr1,length=3000000>
##contig=<ID=chr2,length=200000>
##contig=<ID=empty,length=100>
##FILTER=<ID=q10,Description="Quality below 10, see \\"IDX=7\\"">
##FILTER=<ID=s50,Description="Fewer samples">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=NON_REF,Description="Any other allele">
##source=crosscheck
##source=crosscheck
##FILTER=<ID=PASS,Description="A PASS line of the input">
##contig=<ID=chr1,length=3000000>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">
##INFO=<ID=NS,Number=.,Type=String,Description="Names">
##INFO=<ID=CH,Number=1,Type=Character,Description="Char">
##INFO=<ID=DB,Number=0,Type=Flag,Description="Flag">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">
##FORMAT=<ID=GL,Number=G,Type=Float,Description="Likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">
##FORMAT=<ID=ST,Number=.,Type=String,Description="Strings">
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description="Block length">
"""


def integer():
    return random.choice(['.', str(random.randint(-100, 100)), str(random.randint(-33000, 33000)), '127', '128', '-120',
                          '-121', '32767', '32768', '-32760', '-32761', '2147483647', '-2147483640', '-2147483641', '3000000000'])


def number():
    return random.choice(['.', '0', '-0', '1e-07', '0.5', 'inf', '-inf', 'nan', '1e+40', '12345.678', '%.4f' % random.uniform(-50, 50)])


def several(make, limit=4):
    return ','.join(make() for _ in range(random.randint(1, limit)))


def genotype(prefixes):
    ploidy = random.choice([1, 2, 2, 2, 3])
    text = random.choice(prefixes)
    for k in range(ploidy):
        if k:
            text += random.choice('/|')
        text += random.choice(['.', '0', '1', '2', '70'])
    return text


def vcf_text(version, samples, seed, count):
    random.seed(seed)
    lines = [HEADER % version]
    names = ['S%d' % i for i in range(samples)]
    lines[0] += '\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO'] + (['FORMAT'] + names if samples else [])) + '\n'
    for chrom in ['chr1', 'chr2']:
        pos = 0
        for i in range(count):
            pos += random.randint(0, 120)
            ref = random.choice(['A', 'C', 'G', 'T', 'ACGT', 'A' * random.choice([14, 15, 16, 127, 128, 200, 33000 if i % 97 == 0 else 3])])
            alt = random.choice(['.', 'G', 'G,T', '<DEL>', '<NON_REF>', '<*>', 'A,*,<NON_REF>', '<DUP:TANDEM>,T', '<INS>'])
            info = []
            if random.random() < .6: info.append('DP=' + integer())
            if random.random() < .5: info.append('AC=' + several(integer, 20 if i % 31 == 0 else 3))
            if random.random() < .5: info.append('AF=' + several(number))
            if random.random() < .3: info.append('NS=' + random.choice(['a', 'alpha,beta,.', 'x' * 20, '.']))
            if random.random() < .2: info.append('CH=' + random.choice(['x', '.']))
            if random.random() < .2: info.append(random.choice(['DB', 'DP']) if not any(x.startswith('DP=') for x in info) else 'DB')
            if random.random() < .25: info.append('END=%s' % random.choice([pos + random.randint(1, 100000), pos, 1, '.']))
            if random.random() < .35: info.append('SVLEN=' + several(lambda: str(random.choice([-50000, 7, -3, '.', 0, 300])), 3))
            random.shuffle(info)
            row = [chrom, str(pos), random.choice(['.', 'rs%d' % i, 'a;b']), ref, alt,
                   random.choice(['.', '0', '29.1', '3.4e38', '-0', 'inf', 'nan', '%.3f' % random.uniform(0, 5000)]),
                   random.choice(['.', 'PASS', 'q10', 'q10;s50', 's50;']), ';'.join(info) or '.']
            if samples:
                keys = [k for k in ['DP', 'AD', 'GL', 'FT', 'ST', 'LEN'] if random.random() < .5]
                if random.random() < .8: keys.insert(0, 'GT')
                if not keys or random.random() < .05:
                    row += ['.'] + ['.'] * samples
                else:
                    row.append(':'.join(keys))
                    for s in range(samples):
                        values = []
                        for k in keys:
                            values.append({'GT': lambda: genotype(['', '', '', '/', '|'] if version >= 'VCFv4.4' else ['']), 'DP': integer, 'AD': lambda: several(integer), 'GL': lambda: several(number, 6),
                                           'FT': lambda: random.choice(['PASS', '.', 'q10', 'a_long_filter_name_here']),
                                           'ST': lambda: random.choice(['.', 'x,y', 'abcdefghijklmnopq']),
                                           'LEN': lambda: random.choice(['.', '5', '70000'])}[k]())
                        if random.random() < .2:
                            values = values[:random.randint(1, len(values))]
                        row.append(':'.join(values))
            lines.append('\t'.join(row) + '\n')
    return ''.join(lines)


def raw_bcf(name):
    data = open(name, 'rb').read()
    return gzip.decompress(data) if data[:2] == b'\x1f\x8b' else data


def split_bcf(data):
    length = struct.unpack_from('<I', data, 5)[0]
    records, at = [], 9 + length
    while at < len(data):
        shared, indiv = struct.unpack_from('<II', data, at)
        records.append(data[at:at + 8 + shared + indiv])
        at += 8 + shared + indiv
    return data[:9 + length], records


def bcf():
    cases, commands = [], []
    seed = 100
    for version in ['VCFv4.2', 'VCFv4.3', 'VCFv4.4', 'VCFv4.5']:
        for samples, count in [(0, 600), (1, 800), (3, 1500), (17, 300), (130, 40)]:
            seed += 1
            vcf = path('b%d.vcf' % seed)
            open(vcf, 'w').write(vcf_text(version, samples, seed, count))
            commands += [('bcf', vcf, vcf + '.lines.bcf', 'lines', 1), ('bcf', vcf, vcf + '.records.bcf', 'records', 1),
                         ('bcf', vcf, vcf + '.u.bcf', 'lines', 0)]
            cases.append((vcf, count * 2))
    harness(commands)
    total = 0
    for vcf, expected in cases:
        label = os.path.basename(vcf)
        ref = vcf + '.ref.bcf'
        # bcftools view (htslib 1.24); pysam's VariantFile.write would add INFO/END of its own.
        pysam.bcftools.view('--no-version', '-Ob', '-o', ref, vcf, catch_stdout=False)
        theirs, ours = split_bcf(raw_bcf(ref)), split_bcf(raw_bcf(vcf + '.lines.bcf'))
        check(len(ours[1]) == expected == len(theirs[1]), label + ': record counts %d %d %d' % (len(ours[1]), len(theirs[1]), expected))
        check(ours[0] == theirs[0], label + ': header differs')
        differing = [i for i, (x, y) in enumerate(zip(ours[1], theirs[1])) if x != y]
        check(not differing, label + ': %d records differ, first %s' % (len(differing), differing[:3]))
        if differing:
            i = differing[0]
            print(ours[1][i][:300]); print(theirs[1][i][:300])
        total += len(theirs[1])
        check(raw_bcf(vcf + '.u.bcf') == raw_bcf(vcf + '.lines.bcf'), label + ': uncompressed output differs')
        # The path through VcfRecord (all FORMAT fields written out) reads as the same VCF.
        def view(name):
            return [str(r).rstrip('\n') for r in pysam.VariantFile(name)]

        def padded(line):
            f = line.split('\t')
            # A value-less Integer key (invalid VCF) is "true" in VcfRecord, hence missing on the record path.
            f[7] = ';'.join('DP=.' if x == 'DP' else x for x in f[7].split(';'))
            keys = f[8].split(':') if len(f) > 8 else []
            out = f[:9]
            for sample in f[9:]:
                values = sample.split(':')
                out.append(':'.join(values + ['.'] * (len(keys) - len(values))))
            return '\t'.join(out)

        a, b = view(vcf + '.records.bcf'), view(ref)
        different = [(x, y) for x, y in zip(a, b) if padded(x) != padded(y)]
        check(len(a) == len(b) and not different, label + ': record path view differs %d %s' % (len(different), different[:1]))
        cli = subprocess.run(['bcftools', 'view', '-H', vcf + '.lines.bcf'], capture_output=True, check=True)
        check(cli.stdout.count(b'\n') == expected, label + ': bcftools view ' + cli.stderr.decode()[:200])
        # CSI index of our BCF: identical to htslib's.
        harness([('bcfidx', vcf + '.lines.bcf', shift, vcf + '.ours%d.csi' % shift) for shift in (14, 9)])
        for shift in (14, 9):
            theirs_index = vcf + '.ref%d.csi' % shift
            pysam.bcftools.index('-f', '--csi', '-m', str(shift), '-o', theirs_index, vcf + '.lines.bcf', catch_stdout=False)
            compare_index(label + ' csi %d' % shift, vcf + '.ours%d.csi' % shift, theirs_index)
    print('bcf: %d files, %d records' % (len(cases), total))


AS_CUSTOM = """table custom "six standard and four custom columns"
(
string chrom; "c"
uint chromStart; "s"
uint chromEnd; "e"
string name; "n"
uint score; "s"
char[1] strand; "s"
float value; "v"
int n; "count of list"
int[n] list; "l"
string symbol; "g"
)
"""


def bed_row(rng, chrom, start, end, kind):
    row = [chrom, start, end]
    name = rng.choice(['', 'g%d' % rng.randrange(20), 'a_longer_name_%d' % rng.randrange(10 ** 6)]) if kind != 3 else 'n'
    if kind == 'custom':
        n = rng.randrange(1, 4)
        return row + ['g%d' % rng.randrange(30), rng.randrange(1001), rng.choice('+-.'),
                      rng.choice(['1.5', '-2e3', 'nan', '7']), n, ''.join('%d,' % rng.randrange(-9, 99) for _ in range(n)),
                      'sym%d' % rng.randrange(1000)]
    blocks = [end - start]
    starts = [0]
    if end - start >= 3 and rng.random() < .7:
        first = rng.randrange(1, end - start - 1)
        second = rng.randrange(first + 1, end - start)
        blocks, starts = [first, end - start - second], [0, second]
    full = ['g%d' % rng.randrange(50), rng.randrange(1001), rng.choice('+-.'), start, end,
            rng.choice(['0', '255,0,0']), len(blocks), ''.join('%d,' % b for b in blocks),
            ''.join('%d,' % b for b in starts), 1, '0,', '1.5']
    return row + full[:kind - 3]


def make_bed(rng, chroms, count, kind, style):
    rows = []
    for chrom, size in chroms:
        here = []
        for _ in range(count):
            if style == 'dense':
                start = rng.randrange(0, min(size, 2000))
                length = rng.choice([0, 1, 5, 40, 200, 1000])
            elif style == 'sparse':
                start = rng.randrange(0, size)
                length = rng.randrange(1, 100)
            else:
                start = rng.choice([0, 10, 10, 500, size - 1, size, rng.randrange(0, size)])
                length = rng.choice([0, 0, 1, 3, 10, 100000, size])
            end = min(size, start + length)
            if kind == 'custom' or kind >= 12:
                end = max(end, start + 1) if start < size else end
                if end <= start:
                    start, end = size - 1, size
            here.append((start, end))
        here.sort(key=lambda x: x[0])
        rows += [bed_row(rng, chrom, a, b, kind) for a, b in here]
    return rows


def kent(name):
    return os.path.join(os.environ['KENT'], name)


def run(*args):
    return subprocess.run(list(map(str, args)), capture_output=True)


def bigbed_info(name):
    out = run(kent('bigBedInfo'), '-chroms', '-zooms', '-extraIndex', '-as', name)
    assert out.returncode == 0, out.stderr
    drop = ('fileSize', 'primaryDataSize', 'primaryIndexSize')
    return [l for l in out.stdout.decode().splitlines() if not l.startswith(drop)]


def bigbed():
    import pyBigWig
    rng = random.Random(7)
    size_sets = {'one': [('chr1', 100000)], 'three': [('chr2', 5000), ('chr10', 3000000), ('chr1', 2000)],
                 'many': [('s%d' % i, 3000 + i) for i in range(300)], 'huge': [('chrH', 2000000000), ('chrI', 400000000)]}
    # chroms, items per chromosome, kind, style, blockSize, itemsPerSlot, extraIndex
    cases = []
    for kind in (3, 4, 5, 6, 8, 9, 12, 15, 'custom'):
        cases.append(('three', 700, kind, 'dense', 256, 512, None))
    for count in (1, 2, 511, 512, 513, 1025, 20000):
        cases.append(('one', count, 6, 'sparse', 256, 512, None))
        cases.append(('one', count, 3, 'dense', 256, 512, None))
    for block, slot in ((2, 1), (3, 2), (4, 8), (7, 64), (256, 1)):
        cases.append(('three', 300, 4, 'edges', block, slot, 'name'))
        cases.append(('many', 3, 6, 'sparse', block, slot, None))
    for kind, style in ((3, 'edges'), (6, 'edges'), (12, 'dense'), ('custom', 'sparse')):
        cases.append(('many', 9, kind, style, 256, 512, 'name' if kind != 3 else None))
        cases.append(('huge', 4000, kind, 'sparse' if style == 'edges' else style, 16, 32, None))
    cases.append(('three', 5000, 'custom', 'dense', 8, 16, 'name,symbol'))
    cases.append(('one', 100000, 3, 'sparse', 256, 512, None))
    identical = total = 0
    for number_, (sizes, count, kind, style, block, slot, extra) in enumerate(cases):
        label = 'bb%d %s %d %s %s b%d s%d %s' % (number_, sizes, count, kind, style, block, slot, extra)
        chroms = size_sets[sizes]
        rows = make_bed(rng, chroms, count, kind, style)
        base = path('bb%d' % number_)
        write_text(base + '.bed', ['\t'.join(map(str, r)) for r in rows])
        write_text(base + '.sizes', ['%s\t%d' % c for c in chroms])
        bed_n = 6 if kind == 'custom' else kind
        options = ['-blockSize=%d' % block, '-itemsPerSlot=%d' % slot]
        as_file = '-'
        if kind == 'custom':
            as_file = base + '.as'
            write_text(as_file, AS_CUSTOM.splitlines())
            options += ['-as=' + as_file, '-type=bed6+4', '-tab']
        elif number_ % 2:
            options += ['-type=bed%d' % bed_n, '-tab']
        else:
            # Without -type bedToBigBed only counts columns in white-space mode: no empty names here.
            rows = [r[:3] + [x if x != '' else 'e' for x in r[3:]] for r in rows]
            write_text(base + '.bed', ['\t'.join(map(str, r)) for r in rows])
        if extra:
            options += ['-extraIndex=' + extra]
        commands = []
        for compress in (0, 1):
            ref = base + '.ref%d.bb' % compress
            done = run(kent('bedToBigBed'), *(options + ([] if compress else ['-unc'])), base + '.bed', base + '.sizes', ref)
            assert done.returncode == 0, (label, done.stderr)
            passed_n = 6 if kind == 'custom' else '-'
            commands.append(('bigbed', base + '.bed', base + '.sizes', base + '.ours%d.bb' % compress, compress, block,
                             slot, passed_n, as_file, extra or '-'))
        commands += [('bigbed-dump', base + '.%s1.bb' % who, base + '.%s.dump' % who) for who in ('ours', 'ref')]
        harness(commands)
        total += 1
        ours, ref = open(base + '.ours0.bb', 'rb').read(), open(base + '.ref0.bb', 'rb').read()
        first = next((i for i, (a, b) in enumerate(zip(ours, ref)) if a != b), min(len(ours), len(ref)))
        check(ours == ref, label + ': uncompressed differs at %d (%d / %d bytes)' % (first, len(ours), len(ref)))
        identical += ours == ref
        # Compressed: only the zlib streams may differ.
        a, b = base + '.ours1.bb', base + '.ref1.bb'
        check(bigbed_info(a) == bigbed_info(b), label + ': bigBedInfo')
        outputs = []
        for name in (a, b):
            done = run(kent('bigBedToBed'), name, name + '.bed')
            assert done.returncode == 0, done.stderr
            outputs.append(open(name + '.bed').read())
        check(outputs[0] == outputs[1], label + ': bigBedToBed')
        check(open(base + '.ours.dump').read() == open(base + '.ref.dump').read(), label + ': items / zoom records')
        x, y = pyBigWig.open(a), pyBigWig.open(b)
        check(x.isBigBed() and x.chroms() == y.chroms() and x.SQL() == y.SQL(), label + ': pyBigWig header')
        for chrom, length in chroms[:5]:
            check(x.entries(chrom, 0, length) == y.entries(chrom, 0, length), label + ': pyBigWig entries ' + chrom)
        x.close()
        y.close()
        if extra:
            field = extra.split(',')[0]
            names = sorted({r[3] for r in rows if r[3]})[:5]
            for key in names:
                got = [run(kent('bigBedNamedItems'), f, key, 'stdout') for f in (a, b)] \
                    if os.path.exists(kent('bigBedNamedItems')) else None
                check(got is None or got[0].stdout == got[1].stdout, label + ': named items ' + field)
    # kent loadAndValidateBed splits BED15 expScores in place and stores only the first value; the writer keeps all.
    base = path('bed15')
    row = 'chr1\t0\t10\tg\t1\t+\t0\t10\t0\t1\t10,\t0,\t2\t0,1,\t1.5,-2,'
    write_text(base + '.bed', [row])
    write_text(base + '.sizes', ['chr1\t100'])
    harness([('bigbed', base + '.bed', base + '.sizes', base + '.ours.bb', 1, 256, 512, '-', '-', '-')])
    run(kent('bedToBigBed'), '-type=bed15', '-tab', base + '.bed', base + '.sizes', base + '.ref.bb')
    ours, ref = (run(kent('bigBedToBed'), base + n, 'stdout').stdout.decode().rstrip('\n') for n in ('.ours.bb', '.ref.bb'))
    check(ours == row, 'bed15: stored verbatim ' + ours)
    check(ref == row[:-len(',-2,')], 'bed15: kent truncation ' + ref)
    # Items as long as a 2 Gb chromosome: kent's int reduction wraps in the fourth zoom level.
    base = path('wrap')
    write_text(base + '.bed', ['chrH\t%d\t2000000000' % i for i in range(1000)])
    write_text(base + '.sizes', ['chrH\t2000000000'])
    harness([('bigbed', base + '.bed', base + '.sizes', base + '.ours.bb', 0, 256, 16, '-', '-', '-')])
    run(kent('bedToBigBed'), '-unc', '-itemsPerSlot=16', base + '.bed', base + '.sizes', base + '.ref.bb')
    levels = {}
    for who in ('ours', 'ref'):
        data = open('%s.%s.bb' % (base, who), 'rb').read()
        levels[who] = [struct.unpack_from('<I', data, 64 + 24 * i)[0] for i in range(struct.unpack_from('<H', data, 6)[0])]
    check(levels['ours'] == [x for x in levels['ref'][:len(levels['ours'])]] and len(levels['ref']) > len(levels['ours']),
          'wrap: zoom levels %s' % levels)
    print('wrap: zoom levels', levels)
    print('bigbed: %d cases, %d uncompressed files byte-identical to bedToBigBed' % (total, identical))


def twobit(sequences, version=0, big=False):
    """A .2bit file (UCSC FAQ layout) holding sequences of T bases."""
    e = '>' if big else '<'
    offset = 16 + sum(1 + len(n) + (8 if version else 4) for n, _ in sequences)
    index, data = b'', b''
    for name, length in sequences:
        index += bytes([len(name)]) + name.encode() + struct.pack(e + ('Q' if version else 'I'), offset + len(data))
        data += struct.pack(e + 'IIII', length, 0, 0, 0) + bytes((length + 3) // 4)
    return struct.pack(e + 'IIII', 0x1A412743, version, len(sequences), 0) + index + data


ALIAS_AS = """table chromAlias
"aliases"
(
string chrom; "c"
uint chromStart; "s"
uint chromEnd; "e"
string ucsc; "u"
string ensembl; "n"
string other; "o"
)
"""


def gzip_named(body):
    """A gzip member with FEXTRA, FNAME, FCOMMENT and FHCRC (RFC 1952)."""
    plain = gzip.compress(body, mtime=0)
    header = b'\x1f\x8b\x08\x1e' + plain[4:10] + b'\x02\x00ab' + b'name.bed\x00' + b'comment\x00'
    return header + struct.pack('<H', zlib.crc32(header) & 0xffff) + plain[10:]


def bedinput():
    """Input handling and options of bedToBigBed: same files rejected, accepted ones byte-identical (-unc)."""
    sizes = b'chr1\t1000\nchr2\t500\nchr10\t100\n'
    write_text(path('alias.as'), ALIAS_AS.splitlines())
    write_text(path('alias.bed'), ['NC_1\t0\t1000\tchr1\t1\tone', 'NC_2\t0\t500\tchr2\t2\ttwo'])
    write_text(path('alias.sizes'), ['NC_1\t1000', 'NC_2\t500'])
    for name, extra in (('alias.bb', ['-extraIndex=ucsc,ensembl']), ('noidx.bb', [])):
        done = run(kent('bedToBigBed'), '-type=bed3+3', '-as=' + path('alias.as'), '-tab', *extra, path('alias.bed'),
                   path('alias.sizes'), path(name))
        assert done.returncode == 0, done.stderr
    alias = open(path('alias.bb'), 'rb').read()
    cases = []  # label, BED bytes, sizes bytes, sizes kind, flags, bedN

    def add(label, bed, flags=(), bed_n=None, sizes_=sizes, kind='text', suffix='.bed'):
        cases.append((label, bed, sizes_, kind, list(flags), bed_n, suffix))

    texts = {
        'trailingtab4': b'chr1\t0\t10\ta\t\n', 'trailingtab3': b'chr1\t0\t10\t\n',
        'emptyname': b'chr1\t0\t10\t\nchr1\t1\t10\t\n', 'emptynamemix': b'chr1\t0\t10\t\nchr1\t1\t10\tb\n',
        'bed3then4': b'chr1\t0\t10\nchr1\t1\t10\t\n', 'emptyfile': b'', 'comments': b'#x\n\n',
        'track': b'track name=x\nchr1\t0\t10\n', 'browser': b'browser position chr1\nchr1\t0\t10\n',
        'onlytrack': b'track x\n', 'trackchrom': b'trackA\t0\t10\nchr1\t0\t5\n',
        'blank': b'chr1\t0\t10\n\nchr1\t1\t10\n', 'wsline': b'chr1\t0\t10\n   \nchr1\t1\t10\n',
        'indentcomment': b'chr1\t0\t10\n  # c\nchr1\t1\t10\n', 'indented': b'  chr1\t0\t10\nchr1\t1\t10\n',
        'spaces': b'chr1 0 10 a\n', 'spacename': b'chr1\t0\t10\ta b\n', 'crlf': b'chr1\t0\t10\ta\r\nchr1\t1\t10\tb\r\n',
        'mixed': b'chr1\t0\t10\ta\nchr1\t1\t10\tb\r\n', 'mixed2': b'chr1\t0\t10\ta\r\nchr1\t1\t10\tb\n',
        'cr': b'chr1\t0\t10\ta\rchr1\t1\t10\tb\r', 'nofinal': b'chr1\t0\t10\ta', 'vtff': b'chr1\x0b0\x0c10\ta\n',
        'zeros': b'chr1\t007\t010\ta\n', 'plus': b'chr1\t+1\t10\n', 'suffix': b'chr1\t1x\t10\n', 'neg': b'chr1\t-1\t10\n',
        'bom': b'\xef\xbb\xbfchr1\t0\t10\n', 'noncontig': b'chr1\t0\t10\nchr2\t0\t10\nchr1\t2\t3\n',
        'chromorder': b'chr2\t0\t10\nchr10\t0\t10\nchr1\t0\t10\n', 'columns2': b'chr1\t0\n',
        'unsorted': b'chr2\t5\t10\nchr1\t20\t30\nchr10\t1\t2\nchr1\t3\t30\n# c\n\nchr1\t3\t4\n',
        'ties': b'chr1\t05\t30\tb\nchr1\t5\t30\ta\nchr1\t5\t20\tz\nchr1\t1\t9\tq\n',
        'sorttrack': b'chr1\t0\t10\ntrack x y\n', 'macsort': b'chr1\t5\t10\rchr1\t1\t10\r',
    }
    for label, bed in texts.items():
        for flags in ((), ('tab',), ('sort',), ('tab', 'sort')):
            for bed_n in (None, 3, 4):
                add(label, bed, flags, bed_n)
    rng = random.Random(11)
    for i in range(40):
        kind = rng.choice([3, 4, 5, 6, 9, 12])
        rows = make_bed(rng, [('chr2', 500), ('chr10', 100), ('chr1', 1000)], rng.randrange(1, 60), kind, 'dense')
        rows = [[x if x != '' else 'e' for x in r] for r in rows]
        rng.shuffle(rows)
        separator = rng.choice(['\t', ' ', '  \t'])
        flags = ('sort',) if separator != '\t' or i % 2 else ('sort', 'tab')
        add('random%d' % i, ''.join(separator.join(map(str, r)) + '\n' for r in rows).encode(), flags,
            kind if i % 3 else None)
    for name, blocks, starts in (('ov1', '5,5,', '0,4,'), ('ov2', '5,6,', '0,3,'), ('adjacent', '4,6,', '0,4,'),
                                 ('zero', '0,10,', '0,0,'), ('samestart', '1,10,', '0,0,'), ('beyond', '11,1,', '0,9,'),
                                 ('end', '5,5,', '0,5,'), ('three', '4,4,4,', '0,3,6,')):
        row = 'chr1\t0\t10\tn\t0\t+\t0\t10\t0\t%d\t%s\t%s\n' % (blocks.count(','), blocks, starts)
        for flags in ((), ('overlap',)):
            add(name, row.encode(), flags, 12)
    body = b'chr1\t0\t10\nchr2\t0\t500\n'
    for version in (0, 1):
        for big in (False, True):
            add('2bit', body, sizes_=twobit([('chr2', 500), ('chr1', 1000)], version, big), kind='2bit')
    add('2bitdup', b'chr1\t0\t300\n', sizes_=twobit([('chr1', 500), ('chr1', 100)]), kind='2bit')
    add('2bitmissing', b'chrX\t0\t10\n', sizes_=twobit([('chr1', 500)]), kind='2bit')
    for label, bed in (('native', 'NC_1'), ('ucsc', 'chr1,chr2'), ('ensembl', '1'), ('unindexed', 'one'),
                       ('aliasnative', 'chr1,NC_1'), ('nativealias', 'NC_1,chr1'), ('twoaliases', 'chr1,1'),
                       ('aliasunindexed', 'chr1,one'), ('chrstrip', 'chrNC_1'), ('missing', 'zz'), ('two', '1,2')):
        add('alias' + label, ''.join('%s\t0\t10\n' % n for n in bed.split(',')).encode(), sizes_=alias, kind='alias')
    add('aliasend', b'chr2\t0\t501\n', sizes_=alias, kind='alias')
    add('aliasnoidx', b'NC_1\t0\t10\n', sizes_=open(path('noidx.bb'), 'rb').read(), kind='alias')

    # -fixScores, where column 5 is followed by another column (kent stores a last column unchanged).
    scores = ['foo', '5000', '-5', '+7', '1.5', '0007', '1000', '1001', '', '99999999999999999999', '2147483647']
    for i, score in enumerate(scores):
        row = ('chr1\t0\t10\ta\t%s\t+\n' % score).encode()
        for bed_n in (None, 5, 6):
            add('fix%d' % i, row, ('fix', 'tab'), bed_n)
        add('nofix%d' % i, row, ('tab',), 6)

    # Compressed input, chosen by the file name (kent getDecompressor).
    body = b''.join(b'chr1\t%d\t900\tn%d\n' % (i, i) for i in range(700))
    packed = gzip.compress(body, mtime=0)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('in.bed', body)
    single = buffer.getvalue()
    with zipfile.ZipFile(buffer, 'a', zipfile.ZIP_DEFLATED) as z:
        z.writestr('other.bed', body)
    compressed = {
        'gz': packed, 'multi': gzip.compress(body[:99], mtime=0) + gzip.compress(body[99:], mtime=0),
        'emptymember': gzip.compress(b'') + packed + gzip.compress(b''), 'fname': gzip_named(body),
        'zeropad': packed + bytes(513), 'garbage': packed + b'garbage', 'cut': packed[:len(packed) // 2],
        'notrailer': packed[:-8], 'halftrailer': packed[:-3], 'badcrc': packed[:-8] + bytes(8), 'plainnamedgz': body,
        'emptygz': gzip.compress(b'', mtime=0), 'zerobytes': b'',
    }
    for label, data in compressed.items():
        add('gz ' + label, data, suffix='.bed.gz')
        add('gzsort ' + label, data, ('sort',), suffix='.bed.gz')
    add('gzip content, other name', packed)
    add('zip one', single, suffix='.bed.zip')
    add('zip two', buffer.getvalue(), suffix='.bed.zip')

    # Bytes that are not UTF-8 are copied.
    latin = b'chr1\t0\t10\tn\xe9\xff\nchr\xfc\t0\t10\t\xc3\xa9\xed\xb2\x80\n'
    latin_sizes = b'chr1\t1000\nchr\xfc\t500\n'
    for flags in ((), ('tab',), ('sort',)):
        add('latin1', latin, flags, sizes_=latin_sizes)

    commands, results = [], []
    for i, (label, bed, sizes_, kind, flags, bed_n, suffix) in enumerate(cases):
        base = path('in%d' % i)
        open(base + suffix, 'wb').write(bed)
        open(base + '.sizes', 'wb').write(sizes_)
        for old in ('.ref.bb', '.ours.bb', '.ours.bb.error'):
            if os.path.exists(base + old):
                os.remove(base + old)
        options = ['-unc'] + ['-' + {'overlap': 'allow1bpOverlap', 'fix': 'fixScores'}.get(x, x) for x in flags]
        if bed_n:
            # DefinedFieldCount is the n of -type=bedN+m: state the m of the first line, as bedToBigBed needs it.
            first = next((l for l in bed.replace(b'\r', b'\n').split(b'\n') if l and l[:1] != b'#'), b'')
            extra = len(first.split(b'\t') if 'tab' in flags else first.split()) - bed_n
            options += ['-type=bed%d' % bed_n + ('+%d' % extra if extra > 0 else '')]
        options += {'2bit': ['-sizesIs2Bit'], 'alias': ['-sizesIsChromAliasBb']}.get(kind, [])
        done = subprocess.run([kent('bedToBigBed'), *options, base + suffix, base + '.sizes', base + '.ref.bb'],
                              capture_output=True, env=dict(os.environ, LC_ALL='C'))
        results.append(done)
        commands.append(('bedToBigBed', base + suffix, base + '.sizes', base + '.ours.bb', 0, bed_n or '-', kind,
                         ','.join(flags) or '-'))
    harness(commands)
    accepted = rejected = 0
    for i, ((label, _, _, kind, flags, bed_n, _), done) in enumerate(zip(cases, results)):
        base = path('in%d' % i)
        text = '%s %s %s bed%s' % (label, kind, ','.join(flags), bed_n)
        failed = os.path.exists(base + '.ours.bb.error')
        if done.returncode != 0:
            check(failed, text + ': kent fails (%s), we accept' % done.stderr.decode().strip()[-90:])
            rejected += 1
            continue
        check(not failed, text + ': kent accepts, we fail: ' + (open(base + '.ours.bb.error').read() if failed else ''))
        if not failed:
            check(open(base + '.ours.bb', 'rb').read() == open(base + '.ref.bb', 'rb').read(), text + ': bytes differ')
        accepted += 1
    print('bedinput: %d cases (%d accepted by bedToBigBed, %d rejected)' % (len(cases), accepted, rejected))


for part in PARTS:
    globals()[part]()
print('differences:', len(FAILURES))
sys.exit(1 if FAILURES else 0)
