#!/usr/bin/python3 -I
"""DaliLite shim (Seqeron review B09 WP96, F387; our own script, MIT like the repository; DaliLite itself is only used inside the user's container).

`DaliLite -pairwise pdb1.pdb pdb2.pdb` of DaliLite 3.3 writes its alignment into HTML result files and prints no `Query` / `Sbjct` line to standard output; the glue of T-Coffee 13.41
(`tc_generic_method.pl`, `seq2pdb_pair`: `DaliLite -pairwise pdb1.pdb pdb2.pdb >tmp1`, then `/Query\\s+(\\S+)/` and `/Sbjct\\s+(\\S+)/` over `tmp1` only) reads them from standard output.
This shim is installed as `DaliLite` (first in PATH and in t_coffee's plugin directory) and does exactly this:
  1. it runs the REAL program (`/opt/dalilite3/DaliLite.wrap` = the logging wrapper of fetch_dali3.py around DaliLite 3.3) with the same arguments, in the same directory, unchanged;
  2. it passes the real standard output and standard error on and exits with the real return code;
  3. AFTER the real standard output it prints the `Query ...` / `Sbjct ...` lines of the file `index.html` that DaliLite wrote into the working directory during THIS call
     (index.html = the header + the concatenation of the molXA.html pages of every query chain; every `No n: Query=.. Sbjct=..` alignment is a `<PRE>` block of the lines
     `DSSP / Query <letters> <count> / ident / Sbjct <letters> <count> / DSSP`, wrapped in chunks, one chunk after the other, blocks in the order of the file).
     Rule: every line of index.html, with its HTML tags removed (`<[^>]*>`) and its entities unescaped (html.unescape), that reads `Query <letters and '-' or '.'> <residue count>` or
     `Sbjct <letters and '-' or '.'> <residue count>` is printed unchanged, in the file's order, one per line. Nothing is added, reordered, joined, corrected or removed: all chunks of all alignments
     of all chains appear (the glue then concatenates every Query token and every Sbjct token, as it does for any program that prints them). The real line has NO name column: the first token after
     `Query` is the aligned letters (lowercase = residues outside the structural equivalence, '-' = gap), the second the residue count.
     A line that starts with `Query` / `Sbjct` but does not have this shape is NOT printed and is listed under `unmatched` in the log.
     index.html is read only if it exists after the call and is not the very file (inode, mtime, size) that existed before the call (no stale page of an earlier call); otherwise nothing is added.
Every call is logged as JSON into $DALI_LOG_DIR (default /tmp/dali_log) as shim_<ns>_<pid>.json: arguments, working directory, return code, the real standard output / error, the state and the bytes
of index.html, the lines read, the lines not printed and the whole standard output the shim gave to the caller. The shim never fails because of its log.
Usage inside the image: DaliLite -pairwise pdb1.pdb pdb2.pdb   (env DALI_SHIM_REAL = the real program for the self-test, default /opt/dalilite3/DaliLite.wrap)."""
import hashlib, html, json, os, re, subprocess, sys, time

TAG = re.compile(r'<[^>]*>')
STRICT = re.compile(r'(Query|Sbjct) +[A-Za-z.-]+ +\d+ *')
LOOSE = re.compile(r'(Query|Sbjct)[ \t]')


def block_lines(text):
    """(printed, unmatched): the Query / Sbjct lines of an index.html text, tags removed, entities unescaped (see the module text)."""
    printed, unmatched = [], []
    for raw in text.split('\n'):
        line = html.unescape(TAG.sub('', raw)).rstrip('\r')
        if STRICT.fullmatch(line): printed.append(line)
        elif LOOSE.match(line): unmatched.append(line)
    return printed, unmatched


def file_key(path):
    try:
        st = os.stat(path)
        return (st.st_ino, st.st_mtime_ns, st.st_size)
    except OSError:
        return None


def main(argv):
    real = os.environ.get('DALI_SHIM_REAL', '/opt/dalilite3/DaliLite.wrap')
    before = file_key('index.html')
    try:
        r = subprocess.run([real] + argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out, err, rc = r.stdout, r.stderr, r.returncode
    except OSError as e:
        out, err, rc = b'', ('DaliLite shim: cannot run %s: %s\n' % (real, e)).encode('latin-1', 'replace'), 127
    after = file_key('index.html')
    state, text, printed, unmatched = 'absent', '', [], []
    if after is not None:
        if after == before: state = 'stale-not-read'
        else:
            try:
                with open('index.html', 'rb') as f: text = f.read().decode('latin-1')
                state = 'read'
                printed, unmatched = block_lines(text)
            except OSError:
                state = 'unreadable'
    shim_out = out + ''.join(l + '\n' for l in printed).encode('latin-1')
    sys.stdout.buffer.write(shim_out); sys.stdout.buffer.flush()
    sys.stderr.buffer.write(err); sys.stderr.buffer.flush()
    try:
        d = os.environ.get('DALI_LOG_DIR', '/tmp/dali_log')
        os.makedirs(d, exist_ok=True)
        try: cwd = os.getcwd()
        except OSError: cwd = None
        rec = {'args': ' '.join(argv), 'cwd': cwd, 'rc': rc, 'index_state': state, 'index_bytes': len(text), 'index_sha256': hashlib.sha256(text.encode('latin-1')).hexdigest() if text else None,
               'index_html': text[:1000000], 'block': printed, 'unmatched': unmatched, 'real_stdout': out.decode('latin-1'), 'real_stderr': err.decode('latin-1'), 'shim_stdout': shim_out.decode('latin-1')}
        with open('%s/shim_%d_%d.json' % (d, time.time_ns(), os.getpid()), 'w') as f: json.dump(rec, f)
    except Exception:  # noqa: BLE001 - a log failure must never change the program's behaviour
        pass
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
