#!/usr/bin/env python3
"""B09 WP88 (item A2-19c-dash): converts the returned archive of the Docker package docs/Validation/review-2026-09/handoff/A2-19c-dash (returned/A2-19c-dash-out.run3.zip = run 3 of 2026-11-26: the upstream MAFFT 7.505 source built
WITH the Go program dash_client (core/dash_client.go, sha256 of the binary in out/versions.txt), `mafft --dash ...` run through a LOGGING PROXY (dashproxy.py) against the real DASH REST server, linux/amd64) into the test oracle
tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/mafft_dash_oracle.jsonl.gz.

Format (one JSON object per line, UTF-8, gzip):
  {"k":"x", "id":"x17", "m":"GET", "u":"/dash/REST1.0/domains?format=JSON&filter=pdbid=1A2P_A", "q":"<request body>", "s":200, "ct":"text/plain; charset=utf-8", "r":"<response body>"}
      one distinct HTTP exchange of the client with the server (the 4 210 logged exchanges are 427 distinct ones; bodies are UTF-8 text, never altered; status 599 = the proxy could not reach / read the server: the client sees a status that is not 200 and retries);
  {"k":"s", "id":"mafft/dash.mix-00", "g":<group>, "kind":"mafft"|"client", "args":[...], "input":"<in.fa>", "files":{name: text}, "rc":0, "stdout":"", "stderr":"", "out":{name: text}, "x":["x1","x2",...], "replay":true, "why":""}
      one run: kind "mafft" = `mafft <args> in.fa` (the options of out/sets/<line>.<set>/options.txt; --dashserver of the logging proxy is part of them), kind "client" = `dash_client -url URL -i dashin -sequences dashsequences -hat3 hat3.seed` on the sequences of the set
      (args = the command line of the client, input = `dashin`, out = dashsequences, hat3.seed); "x" = the ORDERED ids of the exchanges the run made; "replay" = false for the runs that cannot be replayed (the reason is in "why").
Groups: mafft-ok (rc 0, structure information used), mafft-nucleotide (rc 1, the script stops: nucleotide input, no exchange), mafft-client-error (rc 1, "Error in DASH": the server answered an HTML page, "invalid character '<' ..." of the client; deterministic given the answers), mafft-error (rc 1: a program after the structure step stops: illegal character, --merge with a sequence number that does not exist, nucleotide letters in a protein run),
mafft-loop (rc 124, the 404 of a --dashserver address without the final slash: the client retries a status that is not 200 for ever - source dash_client.go `http_query`: retry_count counts down only for transport errors - the run was killed by the timeout; REFUSED, proof in `why`),
live-unlogged (mafft runs that talked to sysimm.org WITHOUT the logging proxy - the default address, and the first attempt of run 3: the answers of the server were not logged; they are compared with the replay of the logged sibling run in the tests, the difference is the server's),
client-ok (dash_client itself rc 0), client-ok-retry (the same, the run contains an answer with a status that is not 200 - 599 of the proxy - and the client sent the request again), client-hang (rc 124: the POST of domain_alignments never answered in 1800 s, killed by the timeout; REFUSED, proof in `why`).
Only the random names / process numbers would be normalised: nothing in this archive needs it (no temporary names, no pids in any text); the temporary `/tmp/...` names never reach the output of the script.
The archive is untrusted data: it is parsed, never executed.

WP91 (F382): PART 4 of the package (returned/A2-19c-dash-out.part4.zip, DASH_PART=4: 20 more option lines on 5 sets in out/sets, 12 flag sets of dash_client on 3 sets in out/clientflags, out/http/exchanges.jsonl) is merged into the SAME oracle file
(the exchanges are de-duplicated across both archives):
  mafft runs of part 4:  id "mafft4/<line>.<set>", group "p4-" + the group of run 3 (+ "-retry" when an exchange of the run has a status that is not 200: the proxy's 599 "proxy error: ..." that the client sees as a status != 200 and answers with a new request WITHOUT body);
      `p4-mafft-error` also covers the stops of the script itself before any request ("Iterative refinment is not supported for --large or --memsavetree", no exchange);
  client flag runs:      id "clientflags/<flagset>.<set>", kind "client", args = the fixed call + the flags, group "cf-ok" (rc 0), "cf-ok-retry" (rc 0, a 599 answered), "cf-fatal-retry" (rc 1: the retried POST had an empty body and the server answered status 21:
      lookaround2.mix-00 ended so after the proxy answered 599 on the first POST of chain_search_sequence), "cf-flag-error" (rc 2: Go's flag package, `flag provided but not defined`), "cf-help" (rc 0, -help). "program" = the path the Go program was started as
      (os.Args[0], printed in the usage text of the flag package).
Usage: python3 -I scripts/alignment/convert_dash_returned.py <run3.zip> [<part4.zip>]"""
import base64, gzip, io, json, os, re, sys, tarfile, tempfile, urllib.parse, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment')


def text(b):
    return b.decode('utf-8')  # raises on invalid UTF-8: the oracle keeps text only


def read_tar(path):
    files = {}
    with tarfile.open(path, 'r:gz') as t:
        for m in t.getmembers():
            assert m.isfile() and not m.name.startswith('/') and '..' not in m.name, m.name
            files[m.name] = t.extractfile(m).read()
    return files


class Exchanges:
    def __init__(self):
        self.ids, self.rows, self.rows_by_id = {}, [], {}

    def add(self, e):
        rq = text(base64.b64decode(e['request_b64']))
        rs = text(base64.b64decode(e['response_b64']))
        key = (e['method'], e['path'], rq, e['status'], e['content_type'], rs)
        if key not in self.ids:
            self.ids[key] = 'x%d' % len(self.ids)
            row = {'k': 'x', 'id': self.ids[key], 'm': e['method'], 'u': e['path'], 'q': rq, 's': e['status'], 'ct': e['content_type'], 'r': rs}
            self.rows.append(row)
            self.rows_by_id[row['id']] = row
        return self.ids[key]


def exchange_list(blob, xs, url, dropped):
    """The exchanges of one run, in order. The proxy log is shared by everything that ran at the time, and two kinds of exchanges do not belong to the run whose slice of the log they are in (found by reading the logs against the client's source):
    (1) a GET of `domains` / `chains` for a PDB id that the template search of THIS run did not name (the one case: client/family-00, `chains` of 5HR2_A, a request of another client process that used the proxy at that moment);
    (2) a request whose path does not start with the path of the server address of the run: the clients of the five `--dashserver .../REST1.0` runs (no final slash) retry the 404 for ever and survive the timeout that kills mafft, and one more of their requests
    falls into the log of the next run (dash-merge.single-ubiquitin: POST /dash/REST1.0chain_search_sequence, 404). Both are dropped and counted in `dropped`."""
    rows = [json.loads(l) for l in text(blob).splitlines() if l.strip()]
    allowed = set()
    for e in rows:
        if 'chain_search_sequence' in e['path'] and e['status'] == 200:
            try:
                allowed |= {json.loads(x)['ID'] for x in text(base64.b64decode(e['response_b64'])).splitlines() if x.strip()}
            except Exception:
                pass
    prefix = urllib.parse.urlsplit(url).path if url else None
    r = []
    for e in rows:
        m = re.search(r'/(domains|chains)\?format=JSON&filter=pdbid=(\S+)$', e['path'])
        foreign = bool(m and allowed and m.group(2) not in allowed) or bool(prefix and not e['path'].startswith(prefix))
        if foreign:
            dropped.append({'n': e['n'], 'm': e['method'], 'u': e['path'], 's': e['status']})
        else:
            r.append(xs.add(e))
    return r


def classify_mafft(rc, stderr, live):
    if rc == 1 and 'This data seems to be nucleotide' in stderr:
        return 'mafft-nucleotide'  # the script stops before the client is called: no exchange, deterministic
    if live:
        return 'live-unlogged'
    if rc == 124:
        return 'mafft-loop'
    if rc == 1 and 'Error in DASH' in stderr:
        return 'mafft-client-error'
    if rc == 1:
        return 'mafft-error'  # a program after the structure step stops (illegal character, --merge with a sequence that does not exist ...)
    if rc == 0:
        return 'mafft-ok'
    raise SystemExit('unclassified mafft run rc=%s' % rc)


def main(archive, archive4=None):
    xs = Exchanges()
    sets = []
    with tempfile.TemporaryDirectory() as td:
        with zipfile.ZipFile(archive) as z:
            for n in z.namelist():
                assert not n.startswith('/') and '..' not in n, n
            z.extractall(td)
        out = os.path.join(td, 'out')
        merge = open(os.path.join(out, 'merge_table.txt'), encoding='utf-8').read()
        # 1. the direct runs of the client
        for fn in sorted(os.listdir(os.path.join(out, 'direct'))):
            sid = fn[:-len('.tar.gz')]
            f = read_tar(os.path.join(out, 'direct', fn))
            rc = int(text(f['rc.txt']).strip())
            dropped = []
            ex = exchange_list(f['exchanges.jsonl'], xs, 'http://127.0.0.1:8765/dash/REST1.0/', dropped)
            retried = any(xs.rows_by_id[i]['s'] != 200 for i in ex)
            args = None
            url = re.search(r'Querying from (\S+)', text(f['stdout.txt']))
            g = 'client-hang' if rc == 124 else ('client-ok-retry' if retried else 'client-ok')
            why = ''
            if rc == 124:
                why = 'the client was killed by the timeout of 1800 s: its last request has no logged answer (the proxy logs an exchange when the server has answered; the client has no timeout of its own); the run stopped in the phase of %s' % re.findall(r'(Querying DASH for \w+|Downloading alignments|Combining domain alignments)', text(f['stdout.txt']))[-1]
            sets.append({'k': 's', 'id': 'client/' + sid, 'g': g, 'kind': 'client', 'args': ['-url', 'http://127.0.0.1:8765/dash/REST1.0/', '-i', 'dashin', '-sequences', 'dashsequences', '-hat3', 'hat3.seed'],
                         'input': text(f['dashin']), 'files': {}, 'rc': rc, 'stdout': text(f['stdout.txt']), 'stderr': text(f['stderr.txt']),
                         'out': {'dashsequences': text(f['dashsequences']), 'hat3.seed': text(f['hat3.seed'])}, 'x': ex, 'replay': rc != 124, 'why': why, 'dropped': dropped})
        # 2. the mafft runs
        def mafft_runs(sub, live_logged_none, label):
            for fn in sorted(x for x in os.listdir(os.path.join(out, sub)) if x.endswith('.tar.gz')):
                key = fn[:-len('.tar.gz')]
                oid, sid = key.split('.', 1)
                f = read_tar(os.path.join(out, sub, fn))
                rc = int(text(f['rc.txt']).strip())
                args = text(f['options.txt']).split() if 'options.txt' in f else None
                dropped = []
                murl = None
                for i, a in enumerate(args):
                    if a == '--dashserver' and i + 1 < len(args):
                        murl = args[i + 1]
                if murl is None and oid != 'dash-default-address':
                    murl = 'http://127.0.0.1:8765/dash/REST1.0/'
                ex = exchange_list(f['exchanges.jsonl'], xs, murl, dropped) if 'exchanges.jsonl' in f else []
                live = live_logged_none or oid == 'dash-default-address'
                stderr = text(f['stderr.txt'])
                g = classify_mafft(rc, stderr, live)
                why = ''
                if g == 'mafft-loop':
                    why = ('the client retried the status 404 (the address without the final slash gives /dash/REST1.0chain_search_sequence) for ever: dash_client.go http_query decrements retry_count only when the transport fails, so a status that is not 200 never ends the loop '
                           '(10 s sleep each); the run was killed by the timeout (rc 124, "Terminated"); %d logged 404 answers' % len(ex))
                if g == 'live-unlogged':
                    why = 'the run talked to sysimm.org directly (%s): its exchanges were not logged, the answers of the server of that moment are unknown' % label
                extra = {n: text(b) for n, b in f.items() if n not in ('in.fa', 'options.txt', 'stdout.txt', 'stderr.txt', 'rc.txt', 'exchanges.jsonl')}
                files = {'in.fa': text(f['in.fa'])}
                if any(a.endswith('merge_table.txt') for a in args):
                    files['merge_table.txt'] = merge
                sets.append({'k': 's', 'id': 'mafft/' + key if sub == 'sets' else 'mafft-%s/%s' % (label, key), 'g': g, 'kind': 'mafft', 'args': args, 'input': files['in.fa'], 'files': {n: v for n, v in files.items() if n != 'in.fa'},
                             'rc': rc, 'stdout': text(f['stdout.txt']), 'stderr': stderr, 'out': extra, 'x': ex, 'replay': g != 'mafft-loop' and g != 'live-unlogged', 'why': why, 'set': sid, 'line': oid, 'dropped': dropped})
        mafft_runs('sets', False, 'run3')
        mafft_runs('sets-without-proxy', True, 'noproxy')
        mafft_runs('sets-globalpair-outage', False, 'outage')
    if archive4:
        part4(archive4, xs, sets)
    # the first attempt of the same (line, set) of the outage is a different run: keep both under their own ids
    ids = [s['id'] for s in sets]
    assert len(ids) == len(set(ids)), 'duplicate ids'
    counts = {}
    for s in sets:
        counts[s['g']] = counts.get(s['g'], 0) + 1
    with gzip.GzipFile(os.path.join(DATA, 'mafft_dash_oracle.jsonl.gz'), 'wb', 9, mtime=0) as gz:
        w = io.TextIOWrapper(gz, encoding='utf-8', newline='\n')
        for r in xs.rows:
            w.write(json.dumps(r, ensure_ascii=False, separators=(',', ':')) + '\n')
        for s in sets:
            w.write(json.dumps(s, ensure_ascii=False, separators=(',', ':')) + '\n')
        w.flush()
    print('exchanges', len(xs.rows), 'sets', len(sets), counts, file=sys.stderr)


def part4(archive, xs, sets):
    """WP91: the runs of part 4 (out/sets: the new option lines, out/clientflags: the flags of dash_client)."""
    server = 'http://127.0.0.1:8765/dash/REST1.0/'
    program = '/usr/local/libexec/mafft/dash_client'  # versions.txt of the archive: ls -l /usr/local/libexec/mafft/dash_client
    with tempfile.TemporaryDirectory() as td:
        with zipfile.ZipFile(archive) as z:
            for n in z.namelist():
                assert not n.startswith('/') and '..' not in n, n
            z.extractall(td)
        out = os.path.join(td, 'out')
        assert '/usr/local/libexec/mafft/dash_client' in open(os.path.join(out, 'versions.txt'), encoding='utf-8').read()
        merge = open(os.path.join(out, 'merge_table.txt'), encoding='utf-8').read()
        for fn in sorted(x for x in os.listdir(os.path.join(out, 'sets')) if x.endswith('.tar.gz')):
            key = fn[:-len('.tar.gz')]
            oid, sid = key.split('.', 1)
            f = read_tar(os.path.join(out, 'sets', fn))
            rc = int(text(f['rc.txt']).strip())
            args = text(f['options.txt']).split()
            dropped = []
            ex = exchange_list(f['exchanges.jsonl'], xs, server, dropped)
            retried = any(xs.rows_by_id[i]['s'] != 200 for i in ex)
            stderr4 = text(f['stderr.txt'])
            g = 'p4-' + classify_mafft(rc, stderr4, False) + ('-retry' if retried else '')
            assert 'mafft-loop' not in g and 'live' not in g, g
            why = ''
            replay = True
            if rc == 1 and 'Segmentation fault' in stderr4:
                # --excludehomologs --merge: the script renames the templates (>DASH| ) in the same pipeline that drops the homologs, so `grep -c '>DASH_'` counts 0, the templates are NOT put in front of the input and hat3.seed (written for the template numbering)
                # names sequences behind the table of tbfast: valgrind on the installed tbfast 7.505-1 (same input, `--seedtable hat3.seed --merge`): "Invalid write of size 1 ... 0 bytes after a block of size 4". The message of the shell carries the process id (NONDET).
                g = 'p4-mafft-segfault'
                replay = False
                why = ('tbfast writes behind the table of the pairs (hat3.seed names sequence numbers that the alignment does not have; installed tbfast under valgrind: "Invalid write of size 1, 0 bytes after a block of size 4") and the shell prints the process id in the '
                       'message of the segmentation fault (differs from run to run: installed mafft, three runs 3163 / 3276 / 3390): undefined behaviour and a non-deterministic text - refused')
            files = {'in.fa': text(f['in.fa'])}
            if any(a.endswith('merge_table.txt') for a in args):
                files['merge_table.txt'] = merge
            extra = {n: text(b) for n, b in f.items() if n not in ('in.fa', 'options.txt', 'stdout.txt', 'stderr.txt', 'rc.txt', 'exchanges.jsonl')}
            sets.append({'k': 's', 'id': 'mafft4/' + key, 'g': g, 'kind': 'mafft', 'args': args, 'input': files['in.fa'], 'files': {n: v for n, v in files.items() if n != 'in.fa'}, 'rc': rc, 'stdout': text(f['stdout.txt']),
                         'stderr': text(f['stderr.txt']), 'out': extra, 'x': ex, 'replay': replay, 'why': why, 'set': sid, 'line': oid, 'dropped': dropped})
        for fn in sorted(x for x in os.listdir(os.path.join(out, 'clientflags')) if x.endswith('.tar.gz')):
            key = fn[:-len('.tar.gz')]
            fid, sid = key.split('.', 1)
            f = read_tar(os.path.join(out, 'clientflags', fn))
            rc = int(text(f['rc.txt']).strip())
            flags = text(f['flags.txt']).split()
            dropped = []
            ex = exchange_list(f['exchanges.jsonl'], xs, server, dropped)
            retried = any(xs.rows_by_id[i]['s'] != 200 for i in ex)
            stderr = text(f['stderr.txt'])
            if rc == 2:
                assert 'flag provided but not defined' in stderr
                g = 'cf-flag-error'
            elif rc == 1:
                assert retried
                g = 'cf-fatal-retry'
            elif rc == 0:
                g = 'cf-help' if flags == ['-help'] else ('cf-ok-retry' if retried else 'cf-ok')
            else:
                raise SystemExit('unclassified client run rc=%s' % rc)
            sets.append({'k': 's', 'id': 'clientflags/' + key, 'g': g, 'kind': 'client', 'args': ['-url', server, '-i', 'dashin', '-sequences', 'dashsequences', '-hat3', 'hat3.seed'] + flags, 'input': text(f['dashin']), 'files': {}, 'rc': rc,
                         'stdout': text(f['stdout.txt']), 'stderr': stderr, 'out': {n: text(f[n]) for n in ('dashsequences', 'hat3.seed') if n in f}, 'x': ex, 'replay': True, 'why': '', 'dropped': dropped, 'program': program})


if __name__ == '__main__':
    main(*sys.argv[1:3])
