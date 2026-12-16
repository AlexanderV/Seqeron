#!/usr/bin/env python3
"""Kill rehearsal of the S2.17 package: a FASTA build is killed with a real `kill -9` (from outside, no hook in the product) at every named stage, run AGAIN with the same command, and the container is compared
with the uninterrupted one byte for byte (SHA-256 of the file and of every section). Python 3 standard library only; nothing is sent anywhere; no file outside --work and --out is written.

  kill_rehearsal.py prep      --data DIR --emproto DLL --sizes 10m[,100m]
        makes the texts (dna: s1b_gen.py; genome-like with N runs: e8-gen of the program) and, per text, the FASTA files DIR/fa/<size>/<kind>-many.fa (s2_fasta.py make: K records, an empty one, UTF-8 name, CRLF,
        lower case, widths 60/70/80/unwrapped) and DIR/fa/<size>/<kind>-one.fa (one record, width 80, LF). `reject` variants use the dna file (ACGT only), `keep` variants the genome-like one (N runs).
  kill_rehearsal.py rehearse  --bench DLL --data DIR --work DIR --sizes 10m[,100m] [--psi on|off] [--variants all|NAME,..] [--markers all|NAME,..] [--timed yes|no] [--jobs J] [--append] --out FILE.tsv
        the grid of F1 / F2: per size and variant (16 + the no-case-fold one) an uninterrupted reference build with --resume false and one with --resume true (they must be equal), then per kill point: the build
        `sesa resume build --format fasta ... --markers true --stop-at <marker>` is frozen at the marker by the program itself (the existing --stop-at of `sesa resume build`) and killed with SIGKILL, and the same
        command (without --stop-at) is run again. Three timed kills per variant hit the two passes over the FASTA (25 % and 75 % of the scan seconds, 50 % of the pack seconds of the reference run).
        A cell passes when the second call exits 0, the container's SHA-256 and every section's equal the reference, and the resume is real: the `skipped` row has at least the stages that the kill point commits and
        not a stage that it does not. One TSV row per cell; the last line printed is `CELLS run=<n> pass=<n> fail=<n>`. On a binary that refuses the command (the head: no --format on `sesa resume build`) every
        cell is red and says so: that is the red of F1. A kill that lands after the end of the build is not a cell (it is rerun, up to 4 times).
  kill_rehearsal.py head-today --bench DLL --data DIR --work DIR --size 10m --out FILE.tsv
        what the head does today: `sesa build --format fasta` (the public builder, no resume) killed inside PH2/3, inside PH4/5 and in the seal (timed from the progress rows) and run again: the rerun skips nothing
        (every phase runs again, the seconds are those of an uninterrupted build); prints rerun seconds / uninterrupted seconds. The uninterrupted seconds are the median of --ref-runs (3) builds (attempt 1 of the
        registered row F1(b) took the first, cold build and read 0.884 in one cell at 10^8).
  kill_rehearsal.py refusals  --bench DLL --data DIR --work DIR --size 10m --out FILE.tsv
        F3: a build killed at `sa-built` (frozen by --stop-at, kill -9), then the FASTA changed in nine ways (a letter in place, a header byte, a letter appended, a record added, the last record removed, another FASTA of the same size,
        CRLF turned into LF, one soft-mask change, the file cut by one byte), an option of the ingest changed in four ways, and the state of a text build found by a FASTA build: the same command must end with exit code 5, the row `resume
        refused` naming the file and the field, no container, and the scratch directory, the temporary container and the state byte for byte as before (the lock file is not state); then the file or the option is put back and the same
        command must resume (exit 0, `skipped` holds packed and sa) and give the container of the uninterrupted build.
  kill_rehearsal.py damage    --bench DLL --data DIR --work DIR --size 10m --out FILE.tsv
        F4: a build killed at `lcp-child-built` (at `ph23` for the rank file), then the state or what it vouches for damaged (state.json cut at 0, 1, half and length - 1 bytes; one byte flipped; deleted; another writer with a valid CRC; one byte of
        the SA section flipped; ranks.bin cut by one byte; the temporary container cut in half; a half-written state.json.tmp beside a good state): the same command must end with exit code 0 and the container of the uninterrupted build.
  kill_rehearsal.py identity  --head DLL --bench DLL --data DIR --work DIR --sizes 10m[,100m] [--variants all|NAME,..] --out FILE.tsv
        F6(c): the container of `sesa build --format fasta` of the HEAD (no resume) against the container of `sesa resume build --format fasta` of the change with Resume off and on, file and every section, per variant.
  kill_rehearsal.py pins      --bench DLL --pins DIR --files DIR --work DIR --out FILE.tsv
        F6(c): the FASTA containers that S2.16 pinned (DIR = analysis/bench/results_s216_runs_h6: run.s2.json names the FASTA file and whether it had a record table, container.sha256 is the pin) built from the files in --files by
        `sesa resume build --format fasta` with Resume off and on: the container SHA-256 must be the pin (files that are not in --files are listed as not available).
  kill_rehearsal.py cost      --bench DLL --data DIR --work DIR --size 100m --out FILE.tsv
        F15: seconds from the start of the attempt to the refusal (a changed option, a changed file), and the seconds of a resumed attempt (and of its first pass over the file) against the uninterrupted build, killed at ph23, sa-built, lcp-child-built.
The kill points that the registered rows name are in MARKERS_PSI / MARKERS_CORE below; the stages that each one commits are in COMMITTED (ADR-004 section 4.3: the state of a stage is written before the hook
that follows it).
exit code: 0 all cells pass (or head-today ran), 1 a cell failed, 2 usage."""
import argparse
import concurrent.futures
import hashlib
import importlib.util
import os
import shutil
import signal
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HANDOFF = os.path.normpath(os.path.join(HERE, '..', '..', 's1b-handoff'))

MARKERS_PSI = ['start', 'scanned', 'created', 'packed', 'ph1', 'rank-written', 'ph23', 'sa-built', 'lcp-placed', 'b1', 'b2', 'b3', 'lcp-child-built', 'bwt-built', 'psi-built',
               'info-written', 'checksummed', 'header-written', 'header-synced', 'magic-written']
MARKERS_CORE = [m for m in MARKERS_PSI if m not in ('bwt-built', 'psi-built')]

# per marker: (stages that the state certainly holds, stages that it may hold at most); `skipped` of the second call must lie between the two
P, R, S, L, B, I = 'packed', 'ranks', 'sa', 'lcp', 'bwt', 'psi'
COMMITTED = {
    'start': ([], []), 'scanned': ([], []), 'created': ([], []),
    'packed': ([P], [P]), 'ph1': ([P], [P]), 'rank-written': ([P], [P, R]), 'ph23': ([P], [P, R]),
    'sa-built': ([P, S], [P, S]), 'lcp-placed': ([P, S], [P, S]), 'b1': ([P, S], [P, S]), 'b2': ([P, S], [P, S]), 'b3': ([P, S], [P, S]),
    'lcp-child-built': ([P, S, L], [P, S, L]), 'bwt-built': ([P, S, L, B], [P, S, L, B]), 'psi-built': ([P, S, L, I], [P, S, L, I]),
}
for _m in ('info-written', 'checksummed', 'header-written', 'header-synced', 'magic-written'):
    COMMITTED[_m] = ([P, S, L], [P, S, L, B, I])

TIMED = [('scan25', 'start', 'scan_s', 0.25, 'scanned'), ('scan75', 'start', 'scan_s', 0.75, 'scanned'), ('pack50', 'created', 'pack_s', 0.50, 'packed')]  # name, marker to wait for, row giving the seconds, fraction, marker that must NOT have appeared


def load_sections():
    spec = importlib.util.spec_from_file_location('s2_sections', os.path.join(HANDOFF, 's2_sections.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Variant:
    def __init__(self, table, recs, npol, recmode, nocf=False):
        self.table, self.recs, self.npol, self.recmode, self.nocf = table, recs, npol, recmode, nocf
        self.name = f"t{int(table)}-{recs}-{npol}-{recmode}" + ('-nocf' if nocf else '')
        self.kind = 'genome' if npol == 'keep' else 'dna'

    def flags(self):
        f = ['--n-policy', self.npol, '--records', self.recmode]
        if not self.table:
            f.append('--no-record-table')
        if self.nocf:
            f.append('--no-case-fold')
        return f


def all_variants():
    out = [Variant(t, r, n, c) for t in (True, False) for r in ('one', 'many') for n in ('keep', 'reject') for c in ('concatenate', 'first')]
    out.append(Variant(True, 'many', 'keep', 'concatenate', nocf=True))
    return out


def sh(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


# ------------------------------------------------------------------------------------------------ prep
def prep(a):
    for size in a.sizes.split(','):
        n = {'10m': 10_000_000, '100m': 100_000_000, '1m': 1_000_000, '20m': 20_000_000, '500m': 500_000_000}[size]
        tdir, fdir = os.path.join(a.data, 'text'), os.path.join(a.data, 'fa', size)
        os.makedirs(tdir, exist_ok=True)
        os.makedirs(fdir, exist_ok=True)
        texts = {'dna': os.path.join(tdir, f'dna-{size}.txt'), 'genome': os.path.join(tdir, f'genome-{size}.txt')}
        if not os.path.exists(texts['dna']):
            sh([sys.executable, '-I', os.path.join(HANDOFF, 's1b_gen.py'), '--kind', 'dna', '--n', str(n), '--out', texts['dna'], '--force'], stdout=subprocess.DEVNULL)
        if not os.path.exists(texts['genome']):
            sh(['dotnet', a.emproto, 'e8-gen', '--n', str(n), '--out', texts['genome'], '--force', '--case', 'gen.genome'], stdout=subprocess.DEVNULL)
        for kind, text in texts.items():
            many, one = os.path.join(fdir, f'{kind}-many.fa'), os.path.join(fdir, f'{kind}-one.fa')
            if not os.path.exists(many):
                sh([sys.executable, '-I', os.path.join(HANDOFF, 's2_fasta.py'), 'make', '--text', text, '--out', many, '--records', '6', '--seed', '20261216'], stdout=subprocess.DEVNULL)
            if not os.path.exists(one) and a.one == 'yes':
                with open(text, 'rb') as fi, open(one, 'wb') as fo:
                    fo.write(f'>one record of {kind}-{size}\n'.encode())
                    while True:
                        b = fi.read(80 * 1024)
                        if not b:
                            break
                        for p in range(0, len(b), 80):
                            fo.write(b[p:p + 80] + b'\n')
            print(f'prep {size} {kind}: {os.path.getsize(many)} / {os.path.getsize(one) if os.path.exists(one) else 0} bytes')


# ------------------------------------------------------------------------------------------------ one process
def parse_rows(path):
    rows, markers = {}, []
    try:
        with open(path, 'rb') as fh:
            for line in fh.read().decode('utf-8', 'replace').split('\n'):
                p = line.split('\t')
                if p[0] == 'M' and len(p) >= 3:
                    markers.append((p[1], float(p[2])))
                elif p[0] == 'R' and len(p) >= 5:
                    rows[p[2]] = p[3]
    except FileNotFoundError:
        pass
    return rows, markers


def has_marker(path, name):
    try:
        with open(path, 'rb') as fh:
            return ('M\t' + name + '\t').encode() in fh.read()
    except FileNotFoundError:
        return False


def last_marker(path):
    _, ms = parse_rows(path)
    return ms[-1][0] if ms else None


def command(bench, fa, work, label, v, psi, resume, stop_at=None, threads=4):
    c = ['dotnet', bench, 'sesa', 'resume', 'build', '--input', fa, '--format', 'fasta', '--work', work, '--label', label, '--threads', str(threads), '--psi', 'true' if psi else 'false',
         '--fsync', 'true', '--resume', 'true' if resume else 'false', '--markers', 'true', '--keep', 'true', '--hash', 'true'] + v.flags()
    if stop_at:
        c += ['--stop-at', stop_at]
    return c


def run_to_end(cmd, tag, logdir, timeout=7200):
    out, err = os.path.join(logdir, tag + '.out'), os.path.join(logdir, tag + '.err')
    with open(out, 'wb') as fo, open(err, 'wb') as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, stdin=subprocess.DEVNULL)
        try:
            rc = p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            p.kill()
            rc = p.wait()
    return rc, out, err


def run_and_kill(cmd, tag, logdir, wait_marker, delay, timeout=7200):
    """start the build, wait until `wait_marker` is printed, sleep `delay` seconds (0 for a frozen build: --stop-at holds it there), kill -9. Returns (returncode, out path, err path, ended_by_itself)"""
    out, err = os.path.join(logdir, tag + '.out'), os.path.join(logdir, tag + '.err')
    with open(out, 'wb') as fo, open(err, 'wb') as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, stdin=subprocess.DEVNULL)
    t0 = time.monotonic()
    while True:
        if p.poll() is not None:
            return p.returncode, out, err, True
        if has_marker(out, wait_marker):
            break
        if time.monotonic() - t0 > timeout:
            p.kill()
            p.wait()
            return -1, out, err, True
        time.sleep(0.002)
    if delay > 0:
        time.sleep(delay)
    if p.poll() is not None:
        return p.returncode, out, err, True
    os.kill(p.pid, signal.SIGKILL)
    p.wait()
    return p.returncode, out, err, False


def file_sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        while True:
            b = fh.read(1 << 22)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def container_ids(path, sec):
    """(sha of the file, [section sha ...] in table order)"""
    _, rows = sec.section_hashes(path)
    return file_sha(path), [(s['name'], h) for s, h, _ in rows]


# ------------------------------------------------------------------------------------------------ rehearse
class Out:
    def __init__(self, path, header, append=False):
        self.lock = threading.Lock()
        self.done = set()   # (size, psi, variant, kill) of the cells that passed in an earlier call (--append: a machine restart kills the job, the cells that are done are not run again)
        self.n = self.passed = 0
        if append and os.path.exists(path) and os.path.getsize(path) > 0:
            with open(path) as old:
                for line in list(old)[1:]:
                    c = line.rstrip('\n').split('\t')
                    if len(c) >= 15 and c[14] == 'ok':
                        self.done.add((c[0], c[1], c[2], c[3]))
                        self.n += 1
                        self.passed += 1
            self.fh = open(path, 'a', buffering=1)
        else:
            self.fh = open(path, 'w', buffering=1)
            self.fh.write('\t'.join(header) + '\n')

    def row(self, cols, ok):
        with self.lock:
            self.n += 1
            self.passed += 1 if ok else 0
            self.fh.write('\t'.join(str(c) for c in cols) + '\n')
            print(('PASS ' if ok else 'FAIL ') + ' '.join(str(c) for c in cols[:8]), flush=True)


HEADER = ['size', 'psi', 'variant', 'kill', 'killed_after_marker', 'kill_rc', 'second_rc', 'skipped', 'state_found', 'file_equal', 'sections_equal', 'resume_real', 'second_total_s', 'ref_total_s', 'verdict', 'note']


def need_text(a, size, v):
    fa = os.path.join(a.data, 'fa', size, f'{v.kind}-{v.recs}.fa')
    if not os.path.exists(fa):
        sys.exit(f'{fa} is missing: kill_rehearsal.py prep first')
    return fa


def reference(a, size, v, psi, sec, base):
    """two uninterrupted builds (resume off and on); returns dict or an error string"""
    fa = need_text(a, size, v)
    ref = {}
    for resume in (False, True):
        w = os.path.join(base, f'ref-{"on" if resume else "off"}')
        shutil.rmtree(w, ignore_errors=True)
        os.makedirs(w)
        rc, out, err = run_to_end(command(a.bench, fa, w, 'ref', v, psi, resume), f'ref-{"on" if resume else "off"}', base)
        if rc != 0:
            first = (open(err, 'rb').read().decode('utf-8', 'replace').strip().split('\n') or [''])[0][:160]
            return f'reference build (resume {"on" if resume else "off"}) exit {rc}: {first}'
        rows, markers = parse_rows(out)
        ids = container_ids(os.path.join(w, 'out.sesa'), sec)
        ref[resume] = {'rows': rows, 'markers': [m for m, _ in markers], 'ids': ids}
        shutil.rmtree(w, ignore_errors=True)
    if ref[False]['ids'] != ref[True]['ids']:
        return 'the uninterrupted containers with resume off and on differ'
    return ref


def one_cell(a, size, v, psi, sec, base, ref, kill, marker, wait_for, seconds_row, fraction, must_not, out):
    fa = need_text(a, size, v)
    w = os.path.join(base, 'cell-' + kill)
    note = ''
    for attempt in range(5):
        shutil.rmtree(w, ignore_errors=True)
        os.makedirs(w)
        if kill.startswith('M:'):
            cmd = command(a.bench, fa, w, 'cell', v, psi, True, stop_at=marker)
            delay = 0.0
        else:
            cmd = command(a.bench, fa, w, 'cell', v, psi, True)
            delay = fraction * float(ref[True]['rows'].get(seconds_row, '0')) * (0.6 ** attempt)
        krc, kout, kerr, ended = run_and_kill(cmd, f'kill-{kill}', base, wait_for, delay)
        after = last_marker(kout)
        landed = (not ended) and ((kill.startswith('M:') and after == marker) or (not kill.startswith('M:') and after == wait_for and not has_marker(kout, must_not)))
        if landed:
            break
        note = f'attempt {attempt + 1}: the kill did not land (rc {krc}, last marker {after}); rerun'
    else:
        out.row([size, 'on' if psi else 'off', v.name, kill, after, krc, '', '', '', '', '', '', '', '', 'NOT A CELL', note], False)
        shutil.rmtree(w, ignore_errors=True)
        return
    rc, sout, serr = run_to_end(command(a.bench, fa, w, 'cell', v, psi, True), f'second-{kill}', base)
    rows, _ = parse_rows(sout)
    skipped = [s for s in rows.get('skipped', '').split(',') if s]
    ok_file = ok_sec = False
    if rc == 0 and os.path.exists(os.path.join(w, 'out.sesa')):
        fsha, secs = container_ids(os.path.join(w, 'out.sesa'), sec)
        ok_file = fsha == ref[True]['ids'][0] and rows.get('sha256', '') == fsha
        ok_sec = secs == ref[True]['ids'][1]
    if kill.startswith('M:'):
        lo, hi = COMMITTED[marker]
    else:
        lo, hi = [], []
    real = all(s in skipped for s in lo) and all(s in hi for s in skipped)
    if rc != 0:
        verdict = 'second call exit ' + str(rc)
    elif not ok_file or not ok_sec:
        verdict = 'CONTAINER DIFFERS'
    elif not real:
        verdict = f'not a resume: skipped {skipped}, expected {lo} .. {hi}'
    else:
        verdict = 'ok'
    out.row([size, 'on' if psi else 'off', v.name, kill, after, krc, rc, ','.join(skipped), rows.get('state_found', ''), ok_file, ok_sec, real, rows.get('total_s', ''), ref[True]['rows'].get('total_s', ''), verdict, note], verdict == 'ok')
    shutil.rmtree(w, ignore_errors=True)


def rehearse(a):
    sec = load_sections()
    sizes = a.sizes.split(',')
    psi = a.psi == 'on'
    variants = [v for v in all_variants() if a.variants == 'all' or v.name in a.variants.split(',')]
    expected = MARKERS_PSI if psi else MARKERS_CORE
    markers_wanted = expected if a.markers == 'all' else a.markers.split(',')
    out = Out(a.out, HEADER, append=a.append)
    jobs = []
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs)

    def per_variant(size, v):
        base = os.path.join(a.work, f'{size}-{"psi" if psi else "core"}-{v.name}')
        shutil.rmtree(base, ignore_errors=True)
        os.makedirs(base)
        cells = [('M:' + m, m, m, None, None, None, None) for m in markers_wanted] + ([(f'T:{n}', None, w, s, f, nm, None) for n, w, s, f, nm in TIMED] if a.timed == 'yes' else [])
        cells = [c for c in cells if (size, 'on' if psi else 'off', v.name, c[0]) not in out.done]
        if not cells:
            shutil.rmtree(base, ignore_errors=True)
            return
        ref = reference(a, size, v, psi, sec, base)
        if isinstance(ref, str):
            for kill, marker, *_ in cells:
                out.row([size, 'on' if psi else 'off', v.name, kill, '', '', '', '', '', '', '', '', '', '', 'RED: ' + ref, ''], False)
            shutil.rmtree(base, ignore_errors=True)
            return
        printed = ref[True]['markers']
        uniq = [m for i, m in enumerate(printed) if m not in printed[:i]]
        if set(uniq) != set(expected):
            out.row([size, 'on' if psi else 'off', v.name, 'markers', '', '', '', ','.join(uniq), '', '', '', '', '', '', 'FAIL: the run prints other markers than registered', f'registered {len(expected)}, printed {len(uniq)}: extra {sorted(set(uniq) - set(expected))} missing {sorted(set(expected) - set(uniq))}'], False)
        for kill, marker, wait_for, seconds_row, fraction, must_not, _ in cells:
            if kill.startswith('M:'):
                if marker not in uniq:
                    out.row([size, 'on' if psi else 'off', v.name, kill, '', '', '', '', '', '', '', '', '', '', 'NOT A CELL: the marker is not printed', ''], False)
                    continue
                one_cell(a, size, v, psi, sec, base, ref, kill, marker, marker, None, None, None, out)
            else:
                one_cell(a, size, v, psi, sec, base, ref, kill, None, wait_for, seconds_row, fraction, must_not, out)
        shutil.rmtree(base, ignore_errors=True)

    for size in sizes:
        for v in variants:
            jobs.append(pool.submit(per_variant, size, v))
    for j in jobs:
        j.result()
    print(f'CELLS run={out.n} pass={out.passed} fail={out.n - out.passed}')
    return 0 if out.n == out.passed and out.n > 0 else 1


# ------------------------------------------------------------------------------------------------ head today
def head_today(a):
    size = a.size
    v = Variant(True, 'many', 'keep', 'concatenate')
    fa = need_text(a, size, v)
    base = a.work
    shutil.rmtree(base, ignore_errors=True)
    os.makedirs(base)
    out = Out(a.out, ['size', 'kill_in', 'killed_after_row', 'kill_rc', 'rerun_rc', 'rerun_total_s', 'uninterrupted_total_s', 'ratio', 'rerun_phases_ran', 'skipped_row', 'verdict'])

    def cmd(w):
        return ['dotnet', a.bench, 'sesa', 'build', '--input', fa, '--format', 'fasta', '--work', w, '--label', 'head', '--threads', '4', '--keep', 'true', '--psi', 'true', '--fsync', 'true', '--rss', 'true', '--progress-rows', 'true'] + v.flags()

    refs = []
    for k in range(a.ref_runs):
        w0 = os.path.join(base, f'ref{k}')
        os.makedirs(w0)
        rc, rout, _ = run_to_end(cmd(w0), f'ref{k}', base)
        rr, _ = parse_rows(rout)
        if rc != 0:
            print('the reference build failed', rc)
            return 1
        refs.append(rr)
        shutil.rmtree(w0, ignore_errors=True)
    refs.sort(key=lambda r: float(r['total_s']))
    rrows = refs[len(refs) // 2]  # the median uninterrupted build (attempt 1 of F1(b) used the first, cold one)
    ref_total = float(rrows['total_s'])
    for name, begin_phase, seconds_row in (('PH2/3', 'SuffixArray', 'ph23_s'), ('PH4/5', 'LcpChild', 'ph45_s'), ('seal', 'Checksums', 'crc_s')):
        w = os.path.join(base, 'cell-' + name.replace('/', ''))
        shutil.rmtree(w, ignore_errors=True)
        os.makedirs(w)
        outp, errp = os.path.join(base, 'k1.out'), os.path.join(base, 'k1.err')
        with open(outp, 'wb') as fo, open(errp, 'wb') as fe:
            p = subprocess.Popen(cmd(w), stdout=fo, stderr=fe, stdin=subprocess.DEVNULL)
        needle = f'\tsesa-progress\t{begin_phase}\t0\t'.encode()
        t0 = time.monotonic()
        while p.poll() is None and needle not in open(outp, 'rb').read():
            time.sleep(0.002)
            if time.monotonic() - t0 > 7200:
                break
        if p.poll() is None:
            time.sleep(0.5 * float(rrows.get(seconds_row, '0')))
        killed = p.poll() is None
        if killed:
            os.kill(p.pid, signal.SIGKILL)
        p.wait()
        rows_k, _ = parse_rows(outp)
        last = [l for l in open(outp, 'rb').read().decode('utf-8', 'replace').split('\n') if '\tsesa-progress\t' in l]
        last_row = last[-1].split('\t')[2:4] if last else ['', '']
        rc2, out2, _ = run_to_end(cmd(w), 'rerun-' + name.replace('/', ''), base)
        rows2, _ = parse_rows(out2)
        total2 = float(rows2.get('total_s', '0'))
        ran = all(float(rows2.get(r, '0')) >= 0.5 * float(rrows.get(r, '0')) for r in ('scan_s', 'pack_s', 'ph1_s', 'ph23_s', 'ph45_s', 'psi_s'))
        ratio = total2 / ref_total
        skipped = rows2.get('skipped', '(no such row)')
        ok = killed and rc2 == 0 and ran and ratio >= 0.9 and skipped == '(no such row)'
        out.row([size, name, '/'.join(last_row), p.returncode, rc2, f'{total2:.3f}', f'{ref_total:.3f}', f'{ratio:.3f}', ran, skipped, 'a full rebuild (as the head does today)' if ok else 'UNEXPECTED: ' + ('the kill missed' if not killed else f'rc {rc2}, ratio {ratio:.2f}, phases ran {ran}, skipped {skipped}')], ok)
        shutil.rmtree(w, ignore_errors=True)
    shutil.rmtree(base, ignore_errors=True)
    return 0


# ------------------------------------------------------------------------------------------------ refusals, damage, identity, cost (the green side of the rehearsal)
def crc32c(data):
    table = getattr(crc32c, 'table', None)
    if table is None:
        table = []
        for i in range(256):
            c = i
            for _ in range(8):
                c = (c >> 1) ^ 0x82F63B78 if c & 1 else c >> 1
            table.append(c)
        crc32c.table = table
    c = 0xFFFFFFFF
    for b in data:
        c = table[(c ^ b) & 0xFF] ^ (c >> 8)
    return c ^ 0xFFFFFFFF


def reseal(body):
    """a state.json whose body (everything before the CRC member) is `body`: the CRC-32C of the body, as the writer's own Seal makes it"""
    return body + b',"crc32c":"%08x"}\n' % crc32c(body)


def state_body(state_bytes):
    return state_bytes[:state_bytes.rindex(b',"crc32c"')]


def snapshot(work):
    out = []
    for root, _, files in os.walk(work):
        for f in sorted(files):
            if f.endswith('.lock'):
                continue
            p = os.path.join(root, f)
            out.append((os.path.relpath(p, work), os.path.getsize(p), file_sha(p)))
    return sorted(out)


def interrupt(a, fa, work, v, psi, marker, label='cell'):
    """a build of `fa` frozen at `marker` by --stop-at and killed with SIGKILL; returns (killed, last marker)"""
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    logs = work + '.logs'
    os.makedirs(logs, exist_ok=True)
    krc, kout, kerr, ended = run_and_kill(command(a.bench, fa, work, label, v, psi, True, stop_at=marker), 'kill-' + marker, logs, marker, 0.0)
    return (not ended) and last_marker(kout) == marker, last_marker(kout)


def second_call(a, fa, work, v, psi, tag):
    rc, out, err = run_to_end(command(a.bench, fa, work, 'cell', v, psi, True), tag, work + '.logs')
    rows, _ = parse_rows(out)
    text = open(out, 'rb').read().decode('utf-8', 'replace')
    refused = [l.split('\t')[3] for l in text.split('\n') if l.startswith('R\tresume\trefused\t')]
    return rc, rows, (refused[0] if refused else ''), open(err, 'rb').read().decode('utf-8', 'replace')


def ref_ids(a, fa, base, v, psi, sec):
    w = os.path.join(base, 'ref')
    shutil.rmtree(w, ignore_errors=True)
    os.makedirs(w)
    rc, out, _ = run_to_end(command(a.bench, fa, w, 'ref', v, psi, True), 'ref', base)
    if rc != 0:
        return None
    ids = container_ids(os.path.join(w, 'out.sesa'), sec)
    shutil.rmtree(w, ignore_errors=True)
    return ids


def mutate_fasta(data, kind):
    """the nine changes of F3 applied to the bytes of a many-record file made by s2_fasta.py make (its first record is upper case, LF, width 80; its last is lower case, CRLF)"""
    text = data
    eol = b'\r\n' if text.endswith(b'\r\n') else b'\n'
    pos = text.index(b'\n') + 1 + 5            # the sixth letter of the first line of the first record (upper case)
    other = lambda ch: b'C' if ch == b'A' else b'A'
    if kind == 'letter':
        return text[:pos] + other(text[pos:pos + 1]) + text[pos + 1:]
    if kind == 'header':
        return text.replace(b'>chr1', b'>chr2', 1)
    if kind == 'appended':
        return text[:-len(eol)] + b'A' + eol
    if kind == 'record added':
        return text + b'>extra record\nACGT\n'
    if kind == 'record removed':
        return text[:text.rindex(b'\n>') + 1]
    if kind == 'crlf':
        return text.replace(b'\r\n', b'\n')
    if kind == 'softmask':
        assert text[pos:pos + 1] in b'ACGTN'
        return text[:pos] + text[pos:pos + 1].lower() + text[pos + 1:]
    if kind == 'cut':
        return text[:-len(eol) - 1] + eol          # one letter fewer: the file is one byte shorter and still valid
    raise ValueError(kind)


def refusals(a):
    sec = load_sections()
    psi = True
    v = Variant(True, 'many', 'keep', 'concatenate')
    fa_orig = need_text(a, a.size, v)
    other_fa = os.path.join(a.data, 'fa', a.size, 'dna-many.fa')   # the same size and records as genome-many.fa, other letters
    base = a.work
    shutil.rmtree(base, ignore_errors=True)
    os.makedirs(base)
    out = Out(a.out, ['size', 'change', 'killed_at', 'second_rc', 'names_the_file', 'names_the_field', 'no_container', 'state_untouched', 'message', 'restored_rc', 'restored_skipped', 'restored_equal', 'verdict'])
    ids = ref_ids(a, fa_orig, base, v, psi, sec)
    if ids is None:
        print('the reference build failed')
        return 1
    data = open(fa_orig, 'rb').read()
    work = os.path.join(base, 'w')
    fa = os.path.join(base, 'in.fa')
    kinds = [('letter changed in place', 'letter', 'SHA-256'), ('header byte changed', 'header', 'SHA-256'), ('letter appended', 'appended', 'size'), ('record added', 'record added', 'size'),
             ('last record removed', 'record removed', 'size'), ('another FASTA of the same size', 'other', 'SHA-256'), ('CRLF turned into LF', 'crlf', 'size'), ('one soft-mask change', 'softmask', 'SHA-256'), ('one letter removed (one byte shorter)', 'cut', 'size')]
    options = [('--n-policy', Variant(True, 'many', 'reject', 'concatenate'), '--n-policy'), ('--records', Variant(True, 'many', 'keep', 'first'), '--records'), ('--no-case-fold', Variant(True, 'many', 'keep', 'concatenate', nocf=True), '--no-case-fold'),
               ('--no-record-table', Variant(False, 'many', 'keep', 'concatenate'), '--no-record-table')]
    cases = [(name, kind, field, v) for name, kind, field in kinds] + [(f'option {name}', 'option', field, ov) for name, ov, field in options] + [('state of a text build', 'text', 'does not say which file', Variant(False, 'many', 'keep', 'concatenate'))]
    # `--n-policy reject` refuses a FASTA with an N at the first pass (a grammar error, before any state is looked at), so that case is made on the ACGT-only FASTA, built with reject and called again with keep
    dna_v = Variant(True, 'many', 'reject', 'concatenate')
    dna_ids = ref_ids(a, other_fa, base, dna_v, psi, sec)
    for name, kind, field, vv in cases:
        shutil.rmtree(work, ignore_errors=True)
        shutil.rmtree(work + '.logs', ignore_errors=True)
        shutil.copy(fa_orig, fa)
        if kind == 'text':
            # the state of a text build of the same letters (no record table: the same layout) is in the work directory
            os.makedirs(work)
            os.makedirs(work + '.logs')
            text = os.path.join(a.data, 'text', f'genome-{a.size}.txt')
            cmd = ['dotnet', a.bench, 'sesa', 'resume', 'build', '--input', text, '--work', work, '--label', 'cell', '--threads', '4', '--psi', 'true', '--fsync', 'true', '--resume', 'true', '--markers', 'true', '--keep', 'true', '--hash', 'false', '--stop-at', 'sa-built']
            krc, kout, _, ended = run_and_kill(cmd, 'kill-text', work + '.logs', 'sa-built', 0.0)
            killed, at = (not ended), last_marker(kout)
            v_second, fa_use, ref_for = vv, fa, ref_ids(a, fa_orig, base, vv, psi, sec)
        else:
            first_v = dna_v if name == 'option --n-policy' else v
            if name == 'option --n-policy':
                shutil.copy(other_fa, fa)
            killed, at = interrupt(a, fa, work, first_v, psi, 'sa-built')
            v_second, fa_use, ref_for = (Variant(True, 'many', 'keep', 'concatenate') if name == 'option --n-policy' else vv if kind == 'option' else v), fa, ids
            if kind == 'option':
                ref_for = None
            elif kind == 'other':
                shutil.copy(other_fa, fa)
            else:
                open(fa, 'wb').write(mutate_fasta(data, kind))
        if not killed:
            out.row([a.size, name, at, '', '', '', '', '', 'the kill did not land', '', '', '', 'NOT A CELL'], False)
            continue
        before = snapshot(work)
        rc, rows, refused, err = second_call(a, fa_use, work, v_second, psi, 'refused')
        no_container = not os.path.exists(os.path.join(work, 'out.sesa'))
        untouched = snapshot(work) == before
        names_file, names_field = fa_use in refused, field in refused
        # put the file or the option back and call again
        restore_fa, restore_v = (other_fa, dna_v) if name == 'option --n-policy' else (fa_orig, v)
        shutil.copy(restore_fa, fa)
        rc2, rows2, refused2, _ = second_call(a, fa, work, restore_v, psi, 'restored') if kind != 'text' else (None, {}, '', '')
        restored_equal = ''
        skipped = ''
        if kind == 'text':
            # the text state is of another kind of input: the way out is to start over
            shutil.rmtree(work)
            os.makedirs(work)
            rc2, rows2, refused2, _ = second_call(a, fa, work, v, psi, 'restored')
            skipped = '(started over)'
        else:
            skipped = rows2.get('skipped', '')
        if rc2 == 0 and os.path.exists(os.path.join(work, 'out.sesa')):
            restored_equal = container_ids(os.path.join(work, 'out.sesa'), sec) == (dna_ids if name == 'option --n-policy' else ids)
        ok = rc == 5 and names_file and names_field and no_container and untouched and rc2 == 0 and restored_equal is True and (kind == 'text' or ('packed' in skipped.split(',') and 'sa' in skipped.split(',')))
        out.row([a.size, name, at, rc, names_file, names_field, no_container, untouched, refused[:200], rc2, skipped, restored_equal, 'ok' if ok else 'FAIL'], ok)
    shutil.rmtree(base, ignore_errors=True)
    print(f'CELLS run={out.n} pass={out.passed} fail={out.n - out.passed}')
    return 0 if out.n == out.passed else 1


def damage(a):
    sec = load_sections()
    psi = True
    v = Variant(True, 'many', 'keep', 'concatenate')
    fa = need_text(a, a.size, v)
    base = a.work
    shutil.rmtree(base, ignore_errors=True)
    os.makedirs(base)
    out = Out(a.out, ['size', 'damage', 'killed_at', 'second_rc', 'state_found', 'skipped', 'equal', 'verdict'])
    ids = ref_ids(a, fa, base, v, psi, sec)
    if ids is None:
        print('the reference build failed')
        return 1
    work = os.path.join(base, 'w')
    tmpd = os.path.join(work, 'out.sesa.tmp.d')
    state = os.path.join(tmpd, 'state.json')

    def flip_in_container(w):
        s = json_load(os.path.join(w, 'out.sesa.tmp.d', 'state.json'))
        sa = next(f for st in s['stages'] if st['name'] == 'sa' for f in st['files'] if f['role'] == 'sa')
        at = sa['offset'] + sa['length'] // 2
        with open(os.path.join(w, 'out.sesa.tmp'), 'r+b') as fh:
            fh.seek(at)
            b = fh.read(1)
            fh.seek(at)
            fh.write(bytes([b[0] ^ 0x01]))

    def truncate(path, new_len):
        with open(path, 'r+b') as fh:
            fh.truncate(new_len)

    def cut(w, n):
        d = open(os.path.join(w, 'out.sesa.tmp.d', 'state.json'), 'rb').read()
        open(os.path.join(w, 'out.sesa.tmp.d', 'state.json'), 'wb').write(d[:n] if n >= 0 else d[:len(d) + n])

    def flip_state(w):
        p = os.path.join(w, 'out.sesa.tmp.d', 'state.json')
        d = bytearray(open(p, 'rb').read())
        d[len(d) // 3] ^= 0x01
        open(p, 'wb').write(bytes(d))

    def other_writer(w):
        p = os.path.join(w, 'out.sesa.tmp.d', 'state.json')
        body = state_body(open(p, 'rb').read())
        assert b'"writer":"SuffixTree.Esa.External.SesaBuilder 1"' in body
        open(p, 'wb').write(reseal(body.replace(b'SesaBuilder 1', b'SesaBuilder 9')))

    def half_state_tmp(w):
        open(os.path.join(w, 'out.sesa.tmp.d', 'state.json.tmp'), 'wb').write(open(os.path.join(w, 'out.sesa.tmp.d', 'state.json'), 'rb').read()[:50])

    cases = [
        ('state.json cut to 0 bytes', 'lcp-child-built', lambda w: cut(w, 0)),
        ('state.json cut to 1 byte', 'lcp-child-built', lambda w: cut(w, 1)),
        ('state.json cut to half', 'lcp-child-built', lambda w: cut(w, len(open(os.path.join(w, 'out.sesa.tmp.d', 'state.json'), 'rb').read()) // 2)),
        ('state.json cut by one byte', 'lcp-child-built', lambda w: cut(w, -1)),
        ('one byte of state.json flipped', 'lcp-child-built', flip_state),
        ('state.json deleted', 'lcp-child-built', lambda w: os.remove(os.path.join(w, 'out.sesa.tmp.d', 'state.json'))),
        ('another writer with a valid CRC', 'lcp-child-built', other_writer),
        ('one byte of the SA section flipped', 'lcp-child-built', flip_in_container),
        ('ranks.bin cut by one byte', 'ph23', lambda w: truncate(os.path.join(w, 'out.sesa.tmp.d', 'ranks.bin'), os.path.getsize(os.path.join(w, 'out.sesa.tmp.d', 'ranks.bin')) - 1)),
        ('the temporary container cut in half', 'lcp-child-built', lambda w: truncate(os.path.join(w, 'out.sesa.tmp'), os.path.getsize(os.path.join(w, 'out.sesa.tmp')) // 2)),
        ('a half-written state.json.tmp beside a good state', 'lcp-child-built', half_state_tmp),
    ]
    for name, marker, damage_fn in cases:
        killed, at = interrupt(a, fa, work, v, psi, marker)
        if not killed:
            out.row([a.size, name, at, '', '', '', '', 'NOT A CELL: the kill did not land'], False)
            continue
        damage_fn(work)
        rc, rows, _, _ = second_call(a, fa, work, v, psi, 'second')
        equal = rc == 0 and os.path.exists(os.path.join(work, 'out.sesa')) and container_ids(os.path.join(work, 'out.sesa'), sec) == ids
        out.row([a.size, name, at, rc, rows.get('state_found', ''), rows.get('skipped', ''), equal, 'ok' if equal else 'FAIL: a wrong container or no container'], equal)
    shutil.rmtree(base, ignore_errors=True)
    print(f'CELLS run={out.n} pass={out.passed} fail={out.n - out.passed}')
    return 0 if out.n == out.passed else 1


def json_load(path):
    import json
    with open(path) as fh:
        return json.load(fh)


def identity(a):
    sec = load_sections()
    out = Out(a.out, ['size', 'variant', 'head_sha256', 'off_equal', 'on_equal', 'sections_equal', 'verdict'])
    variants = [v for v in all_variants() if a.variants == 'all' or v.name in a.variants.split(',')]
    for size in a.sizes.split(','):
        for v in variants:
            fa = need_text(a, size, v)
            base = os.path.join(a.work, f'{size}-{v.name}')
            shutil.rmtree(base, ignore_errors=True)
            os.makedirs(base)
            ids = {}
            wh = os.path.join(base, 'head')
            os.makedirs(wh)
            cmd = ['dotnet', a.head, 'sesa', 'build', '--input', fa, '--format', 'fasta', '--work', wh, '--label', 'head', '--threads', '4', '--keep', 'true', '--psi', 'true', '--fsync', 'true', '--rss', 'true'] + v.flags()
            rc, _, _ = run_to_end(cmd, 'head', base)
            ids['head'] = container_ids(os.path.join(wh, 'out.sesa'), sec) if rc == 0 else None
            for resume in (False, True):
                w = os.path.join(base, 'on' if resume else 'off')
                os.makedirs(w)
                rc, _, _ = run_to_end(command(a.bench, fa, w, 'b', v, True, resume), 'b' + str(resume), base)
                ids[resume] = container_ids(os.path.join(w, 'out.sesa'), sec) if rc == 0 else None
            ok = ids['head'] is not None and ids[False] == ids['head'] and ids[True] == ids['head']
            out.row([size, v.name, ids['head'][0] if ids['head'] else '', ids[False] == ids['head'], ids[True] == ids['head'], (ids[True][1] == ids['head'][1]) if ids[True] and ids['head'] else '', 'ok' if ok else 'FAIL'], ok)
            shutil.rmtree(base, ignore_errors=True)
    print(f'CELLS run={out.n} pass={out.passed} fail={out.n - out.passed}')
    return 0 if out.n == out.passed else 1


def cost(a):
    sec = load_sections()
    psi = True
    v = Variant(True, 'many', 'keep', 'concatenate')
    fa = need_text(a, a.size, v)
    base = a.work
    shutil.rmtree(base, ignore_errors=True)
    os.makedirs(base)
    out = Out(a.out, ['size', 'what', 'seconds', 'first_pass_scan_s', 'uninterrupted_total_s', 'note'])
    w = os.path.join(base, 'ref')
    os.makedirs(w)
    t0 = time.monotonic()
    rc, rout, _ = run_to_end(command(a.bench, fa, w, 'ref', v, psi, True), 'ref', base)
    wall = time.monotonic() - t0
    rrows, _ = parse_rows(rout)
    shutil.rmtree(w, ignore_errors=True)
    out.row([a.size, 'uninterrupted build with Resume on', f'{wall:.2f}', rrows.get('scan_s', ''), rrows.get('total_s', ''), 'wall of the process'], True)
    work = os.path.join(base, 'w')
    for marker in ('ph23', 'sa-built', 'lcp-child-built'):
        killed, at = interrupt(a, fa, work, v, psi, marker)
        if not killed:
            out.row([a.size, f'resumed after {marker}', '', '', '', 'the kill did not land'], False)
            continue
        t0 = time.monotonic()
        rc, rows, _, _ = second_call(a, fa, work, v, psi, 'resumed')
        wall = time.monotonic() - t0
        out.row([a.size, f'resumed after {marker}', f'{wall:.2f}', rows.get('scan_s', ''), rrows.get('total_s', ''), f'skipped {rows.get("skipped", "")}; verify_s {rows.get("verify_s", "")}; wall of the process'], rc == 0)
    for what, vv, change in (('refused: --n-policy changed', Variant(True, 'many', 'reject', 'concatenate'), None), ('refused: the file changed (one letter)', v, 'letter')):
        killed, at = interrupt(a, fa, work, v, psi, 'sa-built')
        if not killed:
            out.row([a.size, what, '', '', '', 'the kill did not land'], False)
            continue
        fa2 = fa
        if change:
            fa2 = os.path.join(base, 'changed.fa')
            open(fa2, 'wb').write(mutate_fasta(open(fa, 'rb').read(), change))
        t0 = time.monotonic()
        rc, rows, refused, _ = second_call(a, fa2, work, vv, psi, 'refused')
        wall = time.monotonic() - t0
        out.row([a.size, what, f'{wall:.2f}', '', rrows.get('total_s', ''), f'exit {rc}; from the start of the process to its end'], rc == 5)
    shutil.rmtree(base, ignore_errors=True)
    return 0


def pins(a):
    out = Out(a.out, ['run', 'fasta', 'record_table', 'pinned_sha256', 'resume_off', 'resume_on', 'verdict'])
    for d in sorted(os.listdir(a.pins)):
        meta = os.path.join(a.pins, d, 'run.s2.json')
        sha_path = os.path.join(a.pins, d, 'container.sha256')
        if not os.path.exists(meta) or not os.path.exists(sha_path):
            continue
        fa = json_load(meta).get('fasta')
        if not fa:
            continue
        path = os.path.join(a.files, fa['name'])
        pinned = open(sha_path).read().split()[0]
        if not os.path.exists(path):
            print(f'{d}: {fa["name"]} is not in --files: not run')
            continue
        got = {}
        for resume in (False, True):
            w = os.path.join(a.work, d + ('-on' if resume else '-off'))
            shutil.rmtree(w, ignore_errors=True)
            os.makedirs(w)
            v = Variant(bool(fa['record_table']), 'many', 'keep', 'concatenate')
            rc, o, _ = run_to_end(command(a.bench, path, w, d, v, True, resume), 'pins-' + d + str(resume), a.work)
            rows, _ = parse_rows(o)
            got[resume] = rows.get('sha256', '') if rc == 0 else f'exit {rc}'
            shutil.rmtree(w, ignore_errors=True)
        ok = got[False] == pinned and got[True] == pinned
        out.row([d, fa['name'], fa['record_table'], pinned[:16] + '...', got[False][:16] + '...', got[True][:16] + '...', 'ok' if ok else 'FAIL'], ok)
    print(f'CELLS run={out.n} pass={out.passed} fail={out.n - out.passed}')
    return 0 if out.n == out.passed and out.n > 0 else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='mode', required=True)
    p = sub.add_parser('prep')
    p.add_argument('--data', required=True)
    p.add_argument('--emproto', required=True)
    p.add_argument('--sizes', default='10m')
    p.add_argument('--one', choices=['yes', 'no'], default='yes', help='also make the one-record FASTA of every text (no: only the many-record one)')
    p = sub.add_parser('rehearse')
    p.add_argument('--bench', required=True)
    p.add_argument('--data', required=True)
    p.add_argument('--work', required=True)
    p.add_argument('--sizes', default='10m')
    p.add_argument('--psi', choices=['on', 'off'], default='on')
    p.add_argument('--variants', default='all')
    p.add_argument('--markers', default='all')
    p.add_argument('--timed', choices=['yes', 'no'], default='yes')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--append', action='store_true', help='keep the rows of the cells that passed in the file --out and run only the others (after a restart of the machine)')
    p.add_argument('--out', required=True)
    for name in ('refusals', 'damage', 'cost'):
        p = sub.add_parser(name)
        p.add_argument('--bench', required=True)
        p.add_argument('--data', required=True)
        p.add_argument('--work', required=True)
        p.add_argument('--size', default='10m')
        p.add_argument('--out', required=True)
    p = sub.add_parser('pins')
    p.add_argument('--bench', required=True)
    p.add_argument('--pins', required=True)
    p.add_argument('--files', required=True)
    p.add_argument('--work', required=True)
    p.add_argument('--out', required=True)
    p = sub.add_parser('identity')
    p.add_argument('--head', required=True)
    p.add_argument('--bench', required=True)
    p.add_argument('--data', required=True)
    p.add_argument('--work', required=True)
    p.add_argument('--sizes', default='10m')
    p.add_argument('--variants', default='all')
    p.add_argument('--out', required=True)
    p = sub.add_parser('head-today')
    p.add_argument('--bench', required=True)
    p.add_argument('--data', required=True)
    p.add_argument('--work', required=True)
    p.add_argument('--size', default='10m')
    p.add_argument('--ref-runs', type=int, default=3)
    p.add_argument('--out', required=True)
    a = ap.parse_args()
    if a.mode == 'prep':
        prep(a)
        return 0
    if a.mode == 'rehearse':
        return rehearse(a)
    if a.mode in ('refusals', 'damage', 'identity', 'cost', 'pins'):
        return {'refusals': refusals, 'damage': damage, 'identity': identity, 'cost': cost, 'pins': pins}[a.mode](a)
    return head_today(a)


if __name__ == '__main__':
    sys.exit(main())
