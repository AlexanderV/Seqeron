#!/usr/bin/env python3
"""The offline check of the image's file list (work package S2.16): WITHOUT a Docker daemon it checks that everything the image needs is in the repository at the head and is let in by the allow-list.
  1  every source of a `COPY` instruction of the Dockerfile (not `COPY --from`) exists in the repository (tracked by git) and at least one file of it survives Dockerfile.dockerignore (the rules of the Docker client: the patterns in
     order, a later pattern wins, a pattern that matches a parent directory applies to its files, `!` re-includes, `**` crosses directories); a single file that the list drops is named; `COPY . .` is the whole context that survives
  2  every project that the image publishes (the `for proj in ...` loop of the Dockerfile) exists and survives
  3  every file that the scripts of the package use (found by reading them: `$HERE/x`, `$S1B_HERE/x`, `$E8_DIR/x` in the shell scripts, `os.path.join(HERE, 'x', ...)` in the Python files) exists, survives the allow-list, and is in the image
     at the place where the script looks for it: the image copies the package to /opt/s1b/analysis/s1b-handoff, so `$HERE/../e8/e8lib.sh` must be at /opt/s1b/analysis/e8/e8lib.sh; the entry point (ENTRYPOINT) is there and the
     package's shell scripts are made executable; the wrapper's Dockerfile path exists
  The numbers (files, bytes) are printed; exit code 0 = nothing missing, 3 = a file is missing or dropped (named), 2 = usage. It does NOT test Docker itself (BuildKit, the base images, the apt step): that is the image build.
usage: s2_filelist.py [--root DIR] [--package-dir REL] [--dockerfile REL] [--ignore REL] [--closure]
  --closure  also run analysis/e8/check_docker_context.py --static-only over the same Dockerfile (the projects' references and linked sources); needs git and python only"""
import os
import re
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
IMAGE_PACKAGE = '/opt/s1b/analysis/s1b-handoff'


def glob_re(pat):
    out, i = '', 0
    while i < len(pat):
        c = pat[i]
        if pat.startswith('**/', i):
            out += '(?:.*/)?'
            i += 3
            continue
        if pat.startswith('**', i):
            out += '.*'
            i += 2
            continue
        out += {'*': '[^/]*', '?': '[^/]'}.get(c, re.escape(c))
        i += 1
    return re.compile('^' + out + '$')


def load_patterns(text):
    pats = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        neg = line.startswith('!')
        pats.append((neg, glob_re(os.path.normpath(line[1:] if neg else line).replace(os.sep, '/').lstrip('/'))))
    return pats


def excluded(path, pats):
    parents = ['/'.join(path.split('/')[:k]) for k in range(1, path.count('/') + 1)]
    state = False
    for neg, rx in pats:
        if rx.match(path) or any(rx.match(p) for p in parents):
            state = not neg
    return state


def tracked_files(root):
    out = subprocess.run(['git', '-C', root, 'ls-files', '-z'], capture_output=True, check=True).stdout.decode()
    return [f for f in out.split('\0') if f]


def logical_lines(text):
    """the instructions of a Dockerfile, with continuation lines joined and comments dropped"""
    out, cur = [], ''
    for raw in text.splitlines():
        line = raw.rstrip()
        if not cur and line.lstrip().startswith('#'):
            continue
        if line.endswith('\\'):
            cur += line[:-1] + ' '
            continue
        cur += line
        if cur.strip():
            out.append(cur.strip())
        cur = ''
    if cur.strip():
        out.append(cur.strip())
    return out


def parse_dockerfile(text):
    """-> {'stages': [{'name', 'copies': [(sources, dest, from_stage)], 'cps': [(src, dest)], 'workdir', 'entrypoint', 'chmod': [pattern], 'publish': [project]}]}; a simplified reading, enough for this package's Dockerfile"""
    stages, cur = [], None
    for line in logical_lines(text):
        word, _, rest = line.partition(' ')
        word = word.upper()
        if word == 'FROM':
            cur = {'name': (re.search(r'\bAS\s+(\S+)', rest, re.I) or [None, f'stage{len(stages)}'])[1], 'copies': [], 'cps': [], 'workdir': '/', 'entrypoint': None, 'chmod': [], 'publish': []}
            stages.append(cur)
        elif cur is None:
            continue
        elif word == 'WORKDIR':
            cur['workdir'] = os.path.normpath(os.path.join(cur['workdir'], rest.strip())).replace(os.sep, '/')
        elif word == 'COPY':
            toks = shlex.split(rest)
            frm = None
            while toks and toks[0].startswith('--'):
                opt = toks.pop(0)
                if opt.startswith('--from='):
                    frm = opt[len('--from='):]
            if len(toks) >= 2:
                dest = toks[-1] if toks[-1].startswith('/') else os.path.normpath(os.path.join(cur['workdir'], toks[-1])).replace(os.sep, '/')
                cur['copies'].append((toks[:-1], dest, frm))
        elif word == 'ENTRYPOINT':
            m = re.search(r'"([^"]+)"', rest)
            cur['entrypoint'] = m.group(1) if m else None
        elif word == 'RUN':
            for part in re.split(r'&&|;', rest):
                toks = part.split()
                if toks[:1] == ['cp']:
                    args = [t for t in toks[1:] if not t.startswith('-')]
                    if len(args) == 2:
                        cur['cps'].append((args[0], args[1]))
                elif toks[:2] == ['chmod', '+x']:
                    cur['chmod'].extend(toks[2:])
            m = re.search(r'for proj in (.+?); do', rest)
            if m:
                cur['publish'].extend(m.group(1).split())
    return stages


def matches(src, tracked):
    """tracked files named by a COPY source: a file, a directory (every file below), `.` (everything), a pattern with * or ?"""
    src = os.path.normpath(src).replace(os.sep, '/')
    if src == '.':
        return list(tracked)
    if '*' in src or '?' in src:
        rx = glob_re(src)
        return [f for f in tracked if rx.match(f) or rx.match(os.path.dirname(f))]
    return [f for f in tracked if f == src or f.startswith(src + '/')]


def image_map(stage, tracked, pats):
    """{path in the image: repository path} of the files that a stage puts there itself (COPY from the context, `cp` of /src), for the files that survive the allow-list"""
    out = {}
    for sources, dest, frm in stage['copies']:
        if frm:
            continue
        for src in sources:
            hits = [f for f in matches(src, tracked) if not excluded(f, pats)]
            base = os.path.normpath(src).replace(os.sep, '/')
            for f in hits:
                rel = f if base == '.' else (f[len(base):].lstrip('/') if f != base else '')
                if src.endswith('/') or base == '.' or f != base:
                    out[os.path.normpath(os.path.join(dest, rel)).replace(os.sep, '/')] = f
                else:
                    out[dest if not dest.endswith('/') else os.path.join(dest, os.path.basename(f))] = f
    for src, dest in stage['cps']:
        prefix = src.rstrip('/') + '/'
        for img, repo in list(out.items()):
            if img == src.rstrip('/') or img.startswith(prefix):
                out[os.path.normpath(os.path.join(dest, img[len(src.rstrip('/')):].lstrip('/'))).replace(os.sep, '/')] = repo
    return out


# scripts that never run in the image: the host-side wrapper, the self-tests and unit tests (they guard what they need with a test for the checkout), this checker
NOT_IN_IMAGE_SCAN = ('s1b-docker.sh', 's2_filelist.py')
EXTENSIONS = ('.sh', '.py', '.tsv', '.csproj', '.cs', '.json', '.md')
SH_REF = re.compile(r'\$\{?(HERE|S1B_HERE|E8_DIR)\}?"?/([A-Za-z0-9_./-]+)')
PY_JOIN = re.compile(r"os\.path\.join\((?:os\.path\.abspath\(__file__\)|HERE|os\.path\.dirname\(os\.path\.abspath\(__file__\)\)),\s*((?:'[^']+'(?:,\s*)?)+)\)")


def is_runtime_script(name):
    return not (name in NOT_IN_IMAGE_SCAN or name.startswith('selftest_') or name.startswith('test_'))


def used_files(package_dir_files):
    """-> {path relative to the package directory (normalised, may start with ../): 'the file that names it'} from the scripts of the package that run in the image. A Python file that tries several places for one file
    (s1b_gen.py looks for gen_inputs.py next to itself and in ../bench/gen) needs one of them: the alternatives are dropped when one with the same name is found at a place that other scripts also name"""
    used = {}
    for rel, text in sorted(package_dir_files.items()):
        if not is_runtime_script(rel):
            continue
        if rel.endswith('.sh'):
            for m in SH_REF.finditer(text):
                base = '../e8/' if m.group(1) == 'E8_DIR' else ''
                path = os.path.normpath(base + m.group(2)).replace(os.sep, '/')
                if os.path.basename(path).lower().endswith(EXTENSIONS):
                    used.setdefault(path, rel)
        elif rel.endswith('.py'):
            for m in PY_JOIN.finditer(text):
                parts = re.findall(r"'([^']+)'", m.group(1))
                path = os.path.normpath('/'.join(parts)).replace(os.sep, '/')
                if os.path.basename(path).lower().endswith(EXTENSIONS) and not path.startswith('/'):
                    used.setdefault(path, rel)
    # alternatives: the same file name at several places and a place with a `..` among them: the plain one is a fallback
    by_name = {}
    for path in used:
        by_name.setdefault(os.path.basename(path), []).append(path)
    for name, paths in by_name.items():
        if len(paths) > 1 and any(p.startswith('..') for p in paths):
            for p in paths:
                if not p.startswith('..'):
                    del used[p]
    return used


def check(root, package_dir, dockerfile_rel, ignore_rel, tracked=None):
    """-> (problems list, facts dict)"""
    tracked = tracked if tracked is not None else tracked_files(root)
    tset = set(tracked)
    problems, facts = [], {}

    def read(rel):
        with open(os.path.join(root, rel)) as fh:
            return fh.read()
    try:
        pats = load_patterns(read(ignore_rel))
        stages = parse_dockerfile(read(dockerfile_rel))
    except OSError as e:
        return [f'cannot read {e.filename}: the Dockerfile or its allow-list is missing'], facts
    surviving = [f for f in tracked if not excluded(f, pats)]
    facts['tracked_files'] = len(tracked)
    facts['context_files'] = len(surviving)

    # 1: the COPY sources
    copies = 0
    for st in stages:
        for sources, dest, frm in st['copies']:
            if frm:
                continue
            for src in sources:
                if src == '.':
                    continue
                copies += 1
                hits = matches(src, tracked)
                if not hits:
                    problems.append(f"COPY of '{src}' in stage {st['name']}: no such file in the repository (tracked by git)")
                    continue
                kept = [f for f in hits if not excluded(f, pats)]
                if not kept:
                    problems.append(f"COPY of '{src}' in stage {st['name']}: all {len(hits)} file(s) are removed by {os.path.basename(ignore_rel)}")
                elif len(hits) == 1 and len(kept) == 0:
                    problems.append(f"COPY of '{src}': removed by the allow-list")
    facts['copy_sources'] = copies

    # 2: the published projects
    for st in stages:
        for proj in st['publish']:
            proj = proj.strip('"')
            if proj not in tset:
                problems.append(f"the image publishes '{proj}' (stage {st['name']}) but no such project is tracked in the repository")
            elif excluded(proj, pats):
                problems.append(f"the image publishes '{proj}' (stage {st['name']}) but the allow-list removes it")
    facts['published_projects'] = sum(len(st['publish']) for st in stages)

    # 3: the files that the scripts use, in the image
    files = {}
    for name in os.listdir(os.path.join(root, package_dir)):
        full = os.path.join(root, package_dir, name)
        if os.path.isfile(full) and name.endswith(('.sh', '.py')):
            with open(full) as fh:
                files[name] = fh.read()
    used = used_files(files)
    final = [st for st in stages if st['entrypoint']]
    facts['used_files'] = len(used)
    for rel, who in sorted(used.items()):
        repo = os.path.normpath(os.path.join(package_dir, rel)).replace(os.sep, '/')
        if repo not in tset:
            problems.append(f"{who} uses '{rel}' ({repo}), which is not tracked in the repository")
            continue
        if excluded(repo, pats):
            problems.append(f"{who} uses '{rel}' ({repo}), which {os.path.basename(ignore_rel)} removes from the build context")
            continue
        for st in final:
            img = os.path.normpath(os.path.join(IMAGE_PACKAGE, rel)).replace(os.sep, '/')
            if img not in image_map(st, tracked, pats):
                problems.append(f"{who} uses '{rel}', which is not in the image of the target {st['name']} at {img} (no COPY or cp puts it there)")
    for name in files:
        if name == 's1b-docker.sh':
            continue                 # the host-side wrapper is not in the image
        repo = f'{package_dir}/{name}'
        if repo not in tset:
            continue
        for st in final:
            if f'{IMAGE_PACKAGE}/{name}' not in image_map(st, tracked, pats):
                problems.append(f"the package file '{name}' is not in the image of the target {st['name']} (the package directory is copied whole: the allow-list drops it?)")
    for st in final:
        ep = st['entrypoint']
        if ep and ep not in image_map(st, tracked, pats):
            problems.append(f"ENTRYPOINT {ep} of the target {st['name']} is not in the image")
        if not any('*.sh' in c or c.rstrip('/').endswith('s1b-handoff/*.sh') for c in st['chmod']):
            problems.append(f"the target {st['name']} does not make the shell scripts of the package executable (chmod +x .../*.sh)")
    facts['image_targets'] = len(final)

    # the wrapper (host side) names the Dockerfile
    wrapper = files.get('s1b-docker.sh', '')
    m = re.search(r'^DOCKERFILE=(\S+)', wrapper, re.M)
    if m and m.group(1) not in tset:
        problems.append(f"s1b-docker.sh builds with '{m.group(1)}', which is not tracked in the repository")
    return problems, facts


def main(argv):
    opt, flags, i = {}, [], 0
    while i < len(argv):
        if argv[i] == '--closure':
            flags.append('closure')
            i += 1
        elif argv[i].startswith('--') and i + 1 < len(argv):
            opt[argv[i][2:]] = argv[i + 1]
            i += 2
        else:
            print(__doc__)
            return 2
    root = opt.get('root')
    if not root:
        r = subprocess.run(['git', '-C', HERE, 'rev-parse', '--show-toplevel'], capture_output=True, text=True)
        if r.returncode != 0:
            print('s2_filelist: this needs the repository checkout (git); the image has none. Run it on the machine that builds the image.')
            return 2
        root = r.stdout.strip()
    package_dir = opt.get('package-dir', 'docs/refactoring/suffix-tree-upgrade/analysis/s1b-handoff')
    dockerfile = opt.get('dockerfile', package_dir + '/Dockerfile')
    ignore = opt.get('ignore', package_dir + '/Dockerfile.dockerignore')
    problems, facts = check(root, package_dir, dockerfile, ignore)
    print(f"image file list: {facts.get('tracked_files', '?')} tracked files, {facts.get('context_files', '?')} in the build context, {facts.get('copy_sources', '?')} COPY sources, {facts.get('published_projects', '?')} published project(s), "
          f"{facts.get('used_files', '?')} files used by the scripts, {facts.get('image_targets', '?')} image target(s)")
    rc = 0
    if 'closure' in flags:
        tool = os.path.join(root, 'docs/refactoring/suffix-tree-upgrade/analysis/e8/check_docker_context.py')
        pubs = []
        text = open(os.path.join(root, dockerfile)).read()
        for st in parse_dockerfile(text):
            pubs += st['publish']
        cmd = [sys.executable, '-I', tool, root, '--static-only', '--package-dir', package_dir, '--allow-tests', '--allow-tsv'] + [x for p in sorted(set(pubs)) for x in ('--publish', p.strip('"'))]
        r = subprocess.run(cmd, capture_output=True, text=True)
        print('static closure (analysis/e8/check_docker_context.py --static-only): ' + ('ok' if r.returncode == 0 else 'FAILED\n' + r.stdout[-2000:]))
        rc = r.returncode
    for p in problems:
        print('  MISSING ' + p)
    print('RESULT: ' + ('OK' if not problems and rc == 0 else 'REFUSED (%d problem(s))' % (len(problems) + (1 if rc else 0))))
    return 0 if not problems and rc == 0 else 3


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
