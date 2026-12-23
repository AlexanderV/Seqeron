#!/usr/bin/env python3
"""DATA-RESOURCES-001 oracle: independent expectations for the resource-provider layer.

Computes, with Python hashlib / base64 / xml.etree / json / re and GNU coreutils (md5sum, sha256sum), never from the
C# code (independent of the C# code):

  A. data_resources_checksum_formats.jsonl.gz
     1. known-answer digests (md5, sha1, sha256) of small synthetic bodies (hashlib, cross-checked with md5sum/sha256sum);
     2. checksum-manifest fixtures in the exact published layout of every publisher of the Evidence file
        (GENCODE untagged two-space `MD5SUMS`; GNU binary-mode ` *name`; IPD-IMGT/HLA BSD-tagged `MD5 (name) = hex`
        including the self-listed empty-md5 line; ClinVar untagged with a server path; dbSNP untagged bare name;
        UniProt Metalink 3.0 XML; COSMIC JSON checksum list; GNU escaped names), each with the expected parsed entries.
        Real published lines (quoted verbatim in docs/Evidence/DATA-RESOURCES-001-Evidence.md S1,S4,S5,S7,S3) are parse
        fixtures; the synthetic manifests list synthetic bodies whose digests are computed here, so a verifier can be run
        end-to-end on them; the layouts are produced with md5sum / md5sum --tag where coreutils can emit them;
     3. gnomAD `x-goog-hash` base64 md5 -> hex (base64.b64decode(...).hex()), real header of S6.3 and synthetic ones.
  B. data_resources_http_range_tables.jsonl.gz
     RFC 9110 hand tables written from the verbatim extracts of Evidence S12: strong entity-tag comparison (8.8.3.2),
     Content-Range validity (14.4), server-side Range / If-Range evaluation (14.1.2, 13.1.5, 14.2, 15.5.17), the client
     resume request plan (If-Range rules 13.1.5; datacache resume policy S11) and the response-handling table
     (206 / 200 / 416 / other; S12.6, S11.2).

Inputs: none (no network). Output: two gzip JSON-lines files (mtime 0, deterministic) under the directory given.
Usage:  python3 -I data_resources_oracle.py <out_dir>   (default out_dir: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Resources)
"""
import base64, gzip, hashlib, json, os, re, subprocess, sys, tempfile
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(
    HERE, '..', '..', '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Resources'))


# ---------------------------------------------------------------- helpers
def digests(b):
    return {'length': len(b), 'md5': hashlib.md5(b).hexdigest(), 'sha1': hashlib.sha1(b).hexdigest(),
            'sha256': hashlib.sha256(b).hexdigest()}


def coreutils(cmd, data):
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'x')
        open(p, 'wb').write(data)
        return subprocess.run([cmd, p], capture_output=True, check=True).stdout.decode().split()[0]


def md5sum_line(name, body, tag=False, binary=False):
    """Produce the line md5sum itself prints for a file `name` with content `body` (cross-check of the layout)."""
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.dirname(os.path.join(d, name)) or d, exist_ok=True)
        open(os.path.join(d, name), 'wb').write(body)
        args = ['md5sum'] + (['--tag'] if tag else ['-b'] if binary else []) + [name]
        return subprocess.run(args, capture_output=True, check=True, cwd=d).stdout.decode().rstrip('\n')


def entry(name, digest, algorithm='md5', binary=False, is_self=False):
    return {'name': name, 'algorithm': algorithm, 'digest': digest, 'binary': binary, 'isSelf': is_self}


# ---------------------------------------------------------------- A. checksum formats
BODIES = {
    'empty': b'',
    'abc': b'abc',
    'fasta': b'>sp|P0TEST|SYN_HUMAN synthetic\nMKTAYIAKQR\n',
    'bytes256': bytes(range(256)),
    'gtf': b'chr1\tHAVANA\tgene\t11869\t14409\t.\t+\t.\tgene_id "SYN1";\n',
    'vcf': b'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n1\t100\trs1\tA\tG\n',
}


def build_rows():
    rows = []
    # A1 known answers (published known answers: MD5("")=d41d8..., MD5("abc")=900150983cd24fb0d6963f7d28e17f72 RFC 1321)
    for k, b in BODIES.items():
        d = digests(b)
        assert coreutils('md5sum', b) == d['md5'] and coreutils('sha256sum', b) == d['sha256'], k
        rows.append({'kind': 'digest', 'id': k, 'body_hex': b.hex(), **d})
    assert digests(b'')['md5'] == 'd41d8cd98f00b204e9800998ecf8427e'          # Evidence S7.1 / S13
    assert digests(b'abc')['md5'] == '900150983cd24fb0d6963f7d28e17f72'        # RFC 1321 test suite

    # A2 manifests -------------------------------------------------------------------------------------------
    # GENCODE untagged, two spaces; verbatim real lines (S1.2) + synthetic file lines
    real_gencode = [
        ('2d273848c6068682fabea72fae4896a9', 'gencode.v50.annotation.gtf.gz'),
        ('da1a11258be075cfa7af718162c894e7', 'GRCh38.primary_assembly.genome.fa.gz'),
        ('780c013e525df4fcbe8ef85644f5e37c', 'GRCh38.p14.genome.fa.gz'),
        ('509a89a4c3bb8c594baac50d4d57e589', 'gencode.v50.pc_translations.fa.gz'),
        ('f25f0f9bd705f8374a9993382cb424b3', 'gencode.v50.tRNAs.gtf.gz')]
    text = ''.join(f'{h}  {n}\n' for h, n in real_gencode)
    rows.append({'kind': 'manifest', 'id': 'gencode_real_lines', 'format': 'untagged', 'manifestName': 'MD5SUMS',
                 'source': 'Evidence S1.2 verbatim', 'text': text, 'files': [],
                 'entries': [entry(n, h) for h, n in real_gencode]})
    synth = [('gencode.vS.annotation.gtf.gz', BODIES['gtf']), ('gencode.vS.pc_translations.fa.gz', BODIES['fasta'])]
    text = ''.join(md5sum_line(n, b) + '\n' for n, b in synth)
    assert text.splitlines()[0] == f"{hashlib.md5(synth[0][1]).hexdigest()}  {synth[0][0]}"
    rows.append({'kind': 'manifest', 'id': 'gencode_synthetic', 'format': 'untagged', 'manifestName': 'MD5SUMS',
                 'source': 'md5sum output', 'text': text,
                 'files': [{'name': n, 'body_hex': b.hex(), 'size': len(b)} for n, b in synth],
                 'entries': [entry(n, hashlib.md5(b).hexdigest()) for n, b in synth]})
    # GNU binary mode " *name"
    n, b = 'reads.bin', BODIES['bytes256']
    text = md5sum_line(n, b, binary=True) + '\n'
    assert text == f"{hashlib.md5(b).hexdigest()} *{n}\n"
    rows.append({'kind': 'manifest', 'id': 'untagged_binary_star', 'format': 'untagged', 'manifestName': 'MD5SUMS',
                 'source': 'GNU coreutils md5sum -b (Evidence S13.1)', 'text': text,
                 'files': [{'name': n, 'body_hex': b.hex(), 'size': len(b)}],
                 'entries': [entry(n, hashlib.md5(b).hexdigest(), binary=True)]})
    # IMGT BSD-tagged: real lines + self-listed empty md5 line (S7.1)
    imgt_real = [('hla_prot.fasta', 'd760405788f614bb43fc90e59228eab7'), ('hla_nuc.fasta', 'd439f282973168f0b2c12508e277c870'),
                 ('Allelelist.txt', 'a12bfb4eba8525ce89884c5bb944c178'), ('hla.dat.zip', 'd854cf6b3b63a12e3de178aa411c7d35'),
                 ('LICENCE.md', 'cdf14fc241b51d7bdab12bbba0791e78'), ('md5checksum.txt', 'd41d8cd98f00b204e9800998ecf8427e')]
    text = ''.join(f'MD5 ({n}) = {h}\n' for n, h in imgt_real)
    rows.append({'kind': 'manifest', 'id': 'imgt_real_lines', 'format': 'tagged', 'manifestName': 'md5checksum.txt',
                 'source': 'Evidence S7.1 verbatim', 'text': text, 'files': [],
                 'entries': [entry(n, h, is_self=(n == 'md5checksum.txt')) for n, h in imgt_real]})
    synth = [('hla_prot.fasta', BODIES['fasta']), ('Allelelist.txt', BODIES['abc'])]
    lines = [md5sum_line(n, b, tag=True) for n, b in synth]
    assert lines[0] == f"MD5 (hla_prot.fasta) = {hashlib.md5(synth[0][1]).hexdigest()}"
    text = ''.join(l + '\n' for l in lines) + f"MD5 (md5checksum.txt) = {hashlib.md5(b'').hexdigest()}\n"
    real_self = hashlib.md5(text.encode()).hexdigest()
    assert real_self != 'd41d8cd98f00b204e9800998ecf8427e'   # the self line can never verify (S7.1)
    rows.append({'kind': 'manifest', 'id': 'imgt_synthetic_with_self', 'format': 'tagged', 'manifestName': 'md5checksum.txt',
                 'source': 'md5sum --tag output + self line', 'text': text,
                 'files': [{'name': n, 'body_hex': b.hex(), 'size': len(b)} for n, b in synth],
                 'selfActualMd5': real_self,
                 'entries': [entry(n, hashlib.md5(b).hexdigest()) for n, b in synth] +
                            [entry('md5checksum.txt', 'd41d8cd98f00b204e9800998ecf8427e', is_self=True)]})
    # ClinVar: untagged, second column is a server path (S4.2); verbatim line, plus a synthetic file verifiable by digest alone
    clinvar_path = '/netmnt/vast01/clinvar_gtr/ftp_test_MGG_REPORT/vcv_xml_product/vcf_GRCh38/clinvar_20261221_papu.vcf.gz'
    rows.append({'kind': 'manifest', 'id': 'clinvar_real_line', 'format': 'untagged', 'manifestName': 'clinvar_20261221_papu.vcf.gz.md5',
                 'source': 'Evidence S4.2 verbatim', 'text': f'3ff83d17c5065a9383467ffe9baa48dc  {clinvar_path}\n', 'files': [],
                 'entries': [entry(clinvar_path, '3ff83d17c5065a9383467ffe9baa48dc')],
                 'localNameAccepted': 'clinvar_papu.vcf.gz', 'basename': 'clinvar_20261221_papu.vcf.gz'})
    b = BODIES['vcf']
    rows.append({'kind': 'manifest', 'id': 'clinvar_synthetic', 'format': 'untagged', 'manifestName': 'clinvar_syn.vcf.gz.md5',
                 'source': 'synthetic body, ClinVar layout', 'text': f'{hashlib.md5(b).hexdigest()}  {clinvar_path}\n',
                 'files': [{'name': 'clinvar_syn.vcf.gz', 'body_hex': b.hex(), 'size': len(b)}],
                 'entries': [entry(clinvar_path, hashlib.md5(b).hexdigest())]})
    # dbSNP: untagged bare local name (S5.3), verbatim; the aggregate CHECKSUMS file has the same lines
    dbsnp = [('6a6f313e92a39c337571174dad12cfe1', 'GCF_000001405.40.gz'), ('ba10bcbae4f0ad9b01244efdd564d6e2', 'GCF_000001405.40.gz.tbi')]
    rows.append({'kind': 'manifest', 'id': 'dbsnp_real_lines', 'format': 'untagged', 'manifestName': 'CHECKSUMS',
                 'source': 'Evidence S5.3 verbatim', 'text': ''.join(f'{h}  {n}\n' for h, n in dbsnp), 'files': [],
                 'entries': [entry(n, h) for h, n in dbsnp]})
    # GNU escaped names (S13.3): produced by the real md5sum for names containing backslash / newline
    esc = []
    with tempfile.TemporaryDirectory() as d:
        for fname, body in [('a\\b.txt', b'x'), ('c\nd.txt', b'y')]:
            open(os.path.join(d, fname), 'wb').write(body)
            out = subprocess.run(['md5sum', fname], capture_output=True, check=True, cwd=d).stdout.decode()
            esc.append((out, fname, hashlib.md5(body).hexdigest(), body))
    text = ''.join(o for o, *_ in esc)
    assert all(o.startswith('\\') for o, *_ in esc)
    rows.append({'kind': 'manifest', 'id': 'untagged_escaped_names', 'format': 'untagged', 'manifestName': 'MD5SUMS',
                 'source': 'GNU coreutils md5sum escaping (Evidence S13.3)', 'text': text,
                 'files': [{'name': f, 'body_hex': b.hex(), 'size': len(b)} for _, f, _, b in esc],
                 'entries': [entry(f, h) for _, f, h, _ in esc]})
    # UniProt Metalink 3.0 (S3): a real <file> element of RELEASE.metalink (read 2026-12-23) inside the real wrapper layout
    f_real = ('<file name="UP000005640_9606.fasta.gz">\n      <size>7740211</size>\n      <verification>\n'
              '        <hash type="md5">90bbb81def853de76e402571f730d27c</hash>\n      </verification>\n      <resources>\n'
              '        <url type="ftp" location="us" preference="100">ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/'
              'knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz</url>\n      </resources>\n    </file>')
    b = BODIES['fasta']
    f_syn = (f'<file name="SYN.fasta.gz">\n      <size>{len(b)}</size>\n      <verification>\n'
             f'        <hash type="md5">{hashlib.md5(b).hexdigest()}</hash>\n      </verification>\n    </file>')
    xml = ('<metalink xmlns="http://www.metalinker.org/" version="3.0">\n  <publisher>\n    <name>UniProt Consortium</name>\n'
           '    <url>http://www.uniprot.org/</url>\n  </publisher>\n  <version>2026_04</version>\n  <files>\n    '
           + f_real + '\n  ' + f_syn + '\n  </files>\n</metalink>\n')
    ns = {'m': 'http://www.metalinker.org/'}
    ents = []
    for f in ET.fromstring(xml).find('m:files', ns).findall('m:file', ns):      # independent XML parse
        ents.append({**entry(f.get('name'), f.find('m:verification/m:hash', ns).text), 'size': int(f.find('m:size', ns).text)})
    assert ents[0]['size'] == 7740211 and ents[0]['digest'] == '90bbb81def853de76e402571f730d27c'
    rows.append({'kind': 'manifest', 'id': 'uniprot_metalink', 'format': 'metalink', 'manifestName': 'RELEASE.metalink',
                 'source': 'Evidence S3.2 (real <file> element) + synthetic element', 'text': xml,
                 'files': [{'name': 'SYN.fasta.gz', 'body_hex': b.hex(), 'size': len(b)}], 'entries': ents})
    # COSMIC JSON checksum list (S8.3): sha256 preferred over sha1/md5
    body = BODIES['gtf']
    cj = {'file_name': 'Cosmic_Breakpoints_Tsv_v105_GRCh37.tar', 'checksums': [
        {'algorithm': 'sha1', 'hash': hashlib.sha1(body).hexdigest()},
        {'algorithm': 'sha256', 'hash': hashlib.sha256(body).hexdigest()},
        {'algorithm': 'md5', 'hash': hashlib.md5(body).hexdigest()}]}
    rows.append({'kind': 'cosmic_json', 'id': 'cosmic_checksums', 'source': 'Evidence S8.3 layout, synthetic body',
                 'json': json.dumps(cj, sort_keys=True), 'body_hex': body.hex(),
                 'preferred': {'algorithm': 'sha256', 'digest': hashlib.sha256(body).hexdigest()}})
    rows.append({'kind': 'cosmic_json', 'id': 'cosmic_real_sha256', 'source': 'Evidence S8.3 verbatim',
                 'json': json.dumps({'checksums': [{'algorithm': 'sha256', 'hash': 'd66ee698e6b9fddb07fbb4ead294d3dabbba8dce3e661da7e5555c7eb4fba787'}]}),
                 'preferred': {'algorithm': 'sha256', 'digest': 'd66ee698e6b9fddb07fbb4ead294d3dabbba8dce3e661da7e5555c7eb4fba787'}})
    # A3 gnomAD x-goog-hash (S6.3)
    real = 'hIvk2FyVO8c6jk8MlwJqcg=='
    assert base64.b64decode(real).hex() == '848be4d85c953bc73a8e4f0c97026a72'
    rows.append({'kind': 'goog_hash', 'id': 'gnomad_real', 'header': f'md5={real}', 'md5_hex': base64.b64decode(real).hex(),
                 'source': 'Evidence S6.3 (equals the object ETag)'})
    for k in ('empty', 'abc', 'vcf'):
        raw = hashlib.md5(BODIES[k]).digest()
        rows.append({'kind': 'goog_hash', 'id': f'synthetic_{k}', 'header': f'md5={base64.b64encode(raw).decode()}',
                     'md5_hex': raw.hex(), 'body_hex': BODIES[k].hex(), 'source': 'hashlib + base64'})
    rows.append({'kind': 'goog_hash', 'id': 'with_crc32c_first', 'header': 'crc32c=ImkCQA==,md5=' + real,
                 'md5_hex': base64.b64decode(real).hex(), 'source': 'Evidence S6.3 (both hashes in the header)'})
    return rows


# ---------------------------------------------------------------- B. RFC 9110 tables
def strong_equal(a, b):
    """RFC 9110 8.8.3.2: equivalent iff both not weak and opaque-tags match character-by-character."""
    return not a.startswith('W/') and not b.startswith('W/') and a == b


CR = re.compile(r'^bytes (?:(\d+)-(\d+)/(\d+|\*)|\*/(\d+))$')       # RFC 9110 14.4 ABNF (range-resp / unsatisfied-range)


def content_range(value, offset, expected):
    """Parse a Content-Range value and decide whether a resumable client may append (RFC 9110 14.4 + S11.2 exact match)."""
    m = CR.match(value) if value is not None else None
    if not m:
        return {'syntax': False, 'first': None, 'last': None, 'complete': None, 'valid': False, 'accept': False}
    if m.group(4) is not None:
        return {'syntax': True, 'first': None, 'last': None, 'complete': int(m.group(4)), 'valid': True, 'accept': False}
    first, last = int(m.group(1)), int(m.group(2))
    comp = None if m.group(3) == '*' else int(m.group(3))
    valid = last >= first and (comp is None or comp > last)           # "invalid if last < first, or complete <= last"
    accept = valid and first == offset and comp == expected and last == expected - 1
    return {'syntax': True, 'first': first, 'last': last, 'complete': comp, 'valid': valid, 'accept': accept}


def server_response(range_hdr, if_range, etag, size):
    """RFC 9110 server evaluation of a single byte range for a representation of `size` bytes with strong `etag`."""
    honoured = range_hdr is not None
    if honoured and if_range is not None and not strong_equal(if_range, etag):
        honoured = False                                                # If-Range false -> ignore Range (13.1.5)
    if not honoured:
        return {'status': 200, 'contentRange': None, 'start': 0, 'end': size - 1, 'length': size}
    m = re.match(r'^bytes=(\d*)-(\d*)$', range_hdr)
    a, b = m.group(1), m.group(2)
    if a == '':                                                        # suffix-range (14.1.2)
        n = int(b)
        if n == 0:
            return {'status': 416, 'contentRange': f'bytes */{size}', 'start': None, 'end': None, 'length': 0}
        start, end = max(size - n, 0), size - 1
    else:
        start = int(a)
        end = size - 1 if b == '' or int(b) >= size else int(b)        # absent or >= length -> remainder
        if start >= size or (b != '' and int(b) < start):
            return {'status': 416, 'contentRange': f'bytes */{size}', 'start': None, 'end': None, 'length': 0}
    return {'status': 206, 'contentRange': f'bytes {start}-{end}/{size}', 'start': start, 'end': end, 'length': end - start + 1}


def request_plan(offset, expected, etag, last_modified, sha256_pinned, accept_ranges):
    """Client plan. If-Range: strong ETag only (13.1.5 MUST NOT weak); Last-Modified only when no ETag and sha256 pinned
    (13.1.5 date rule + S11.3 safety net); a partial is resumed only with a strong ETag or a pinned sha256 and a known size."""
    strong = etag is not None and not etag.startswith('W/')
    if offset == 0:
        return {'mode': 'full', 'range': None, 'ifRange': None, 'reason': 'no partial'}
    if expected is None:
        return {'mode': 'full', 'range': None, 'ifRange': None, 'reason': 'unknown size'}
    if offset >= expected:
        return {'mode': 'full', 'range': None, 'ifRange': None, 'reason': 'partial not shorter than size'}
    if accept_ranges == 'none':
        return {'mode': 'full', 'range': None, 'ifRange': None, 'reason': 'Accept-Ranges none'}
    if strong:
        return {'mode': 'range', 'range': f'bytes={offset}-', 'ifRange': etag, 'reason': 'strong ETag'}
    if sha256_pinned:
        iff = last_modified if (etag is None and last_modified is not None) else None
        return {'mode': 'range', 'range': f'bytes={offset}-', 'ifRange': iff, 'reason': 'pinned sha256'}
    return {'mode': 'full', 'range': None, 'ifRange': None, 'reason': 'no strong ETag and no pinned sha256'}


def response_action(offset, expected, status, cr):
    """What the client does with the answer to `Range: bytes=offset-` (S12.6, S11.2)."""
    if status == 206:
        return 'append' if content_range(cr, offset, expected)['accept'] else 'discard_restart'
    if status == 200:
        return 'replace_with_full'                                      # server ignored Range: truncate, take whole body
    if status == 416:
        return 'discard_restart'
    return 'fail'


def build_range_rows():
    rows = []
    for a, b in [('"1"', '"1"'), ('"1"', '"2"'), ('W/"1"', '"1"'), ('W/"1"', 'W/"1"'), ('W/"1"', 'W/"2"'),
                 ('"e45c82-65de2506a7f7e"', '"e45c82-65de2506a7f7e"'), ('"e45c82-65de2506a7f7e"', '"stale-etag"')]:
        rows.append({'kind': 'strong_compare', 'a': a, 'b': b, 'match': strong_equal(a, b), 'source': 'RFC 9110 8.8.3.2 table'})
    N = 14965890
    for v, off in [('bytes 100-199/14965890', 100), ('bytes 0-99/14965890', 0), ('bytes 100-14965889/14965890', 100),
                   ('bytes 101-199/14965890', 100), ('bytes 199-100/14965890', 199), ('bytes 100-199/199', 100),
                   ('bytes 100-199/100', 100), ('bytes 100-199/*', 100), ('bytes 100-199/14965891', 100),
                   ('bytes 100-14965888/14965890', 100), ('bytes */14965890', 100), ('bytes 42-1233/1234', 42),
                   ('bytes 42-1233/*', 42), ('items 100-199/14965890', 100), ('bytes100-199/14965890', 100),
                   ('bytes 100-/14965890', 100), ('', 100), (None, 100)]:
        rows.append({'kind': 'content_range', 'value': v, 'offset': off, 'expected': N,
                     **content_range(v, off, N), 'source': 'RFC 9110 14.4 + S11.2'})
    E = '"e45c82-65de2506a7f7e"'
    for rng, ifr in [('bytes=0-99', None), ('bytes=100-199', E), ('bytes=100-199', '"stale-etag"'), ('bytes=999999999-', None),
                     ('bytes=100-', E), ('bytes=14965889-', None), ('bytes=14965890-', None), ('bytes=0-', None),
                     ('bytes=100-99999999999', None), ('bytes=-500', None), ('bytes=-0', None), ('bytes=100-199', 'W/' + E),
                     (None, None), (None, E)]:
        r = server_response(rng, ifr, E, N)
        rows.append({'kind': 'server', 'range': rng, 'ifRange': ifr, 'etag': E, 'size': N, **r,
                     'source': 'RFC 9110 14.1.2/13.1.5/14.2; live IMGT transcript for the first four rows (Evidence S7.4)'})
    for off, exp, et, lm, sha, ar in [
            (0, N, E, None, False, 'bytes'), (100, N, E, None, False, 'bytes'), (100, N, 'W/"x"', None, False, 'bytes'),
            (100, N, 'W/"x"', None, True, 'bytes'), (100, N, None, 'Thu, 15 Oct 2026 15:00:53 GMT', False, None),
            (100, N, None, 'Thu, 15 Oct 2026 15:00:53 GMT', True, None), (100, N, None, None, True, None),
            (100, N, None, None, False, None), (100, None, E, None, False, 'bytes'), (N, N, E, None, False, 'bytes'),
            (N + 5, N, E, None, False, 'bytes'), (100, N, E, None, False, 'none'), (100, N, 'W/"x"', 'Thu, 15 Oct 2026 15:00:53 GMT', True, 'bytes')]:
        rows.append({'kind': 'plan', 'offset': off, 'expected': exp, 'etag': et, 'lastModified': lm, 'sha256Pinned': sha,
                     'acceptRanges': ar, **request_plan(off, exp, et, lm, sha, ar), 'source': 'RFC 9110 13.1.5, 14.3; Evidence S11.1-11.3'})
    for st, cr in [(206, 'bytes 100-14965889/14965890'), (206, 'bytes 0-14965889/14965890'), (206, 'bytes 100-199/14965890'),
                   (206, 'bytes 100-14965889/*'), (206, 'bytes 100-14965889/14965891'), (206, None), (206, 'bytes 14965889-100/14965890'),
                   (200, None), (416, 'bytes */14965890'), (404, None), (500, None), (304, None), (412, None)]:
        rows.append({'kind': 'response', 'offset': 100, 'expected': N, 'status': st, 'contentRange': cr,
                     'action': response_action(100, N, st, cr), 'source': 'RFC 9110 14.4/15.3.7/15.5.17; Evidence S11.2'})
    return rows


def write_gz(path, rows):
    with open(path, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=9) as g:
        for r in rows:
            g.write((json.dumps(r, sort_keys=True, separators=(',', ':')) + '\n').encode())


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_OUT
    os.makedirs(out, exist_ok=True)
    a, b = build_rows(), build_range_rows()
    write_gz(os.path.join(out, 'data_resources_checksum_formats.jsonl.gz'), a)
    write_gz(os.path.join(out, 'data_resources_http_range_tables.jsonl.gz'), b)
    print(f'wrote {len(a)} + {len(b)} rows to {out}')


if __name__ == '__main__':
    main()
