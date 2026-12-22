#!/usr/bin/env python3
"""Result checker of the hand-off package s1b-handoff (work package 1b.9f). Reads the form that the scripts filled in (form.json) and prints PASS / FAIL / WARN / N/A / NOT RUN per gate.
The gates are fixed HERE, not read from the form: a form that carries a different gate number is told so, and judged by the numbers below.
  R1  RssAnon of the build as the build samples it itself (every attempt, every phase peak is at most the whole peak)   <= 320 MB (decision of 2026-11-18, A1 relaxed: every n, default parameters, four threads)
  R2  RssAnon of the build as an independent sampler reads /proc/<pid>/status                                          <= 320 MB; a figure taken from `ps` (macOS, no /proc) is RSS, not RssAnon: not judged
  B1  the build finished (exit code 0, the last attempt too) and the container has the size the build reported
  I1  identity of the container: its SHA-256 equals the reference of reference_hashes.tsv for the same text / size / PSI, and equals the container of every other run of the same text in the form
  I2  the input text has the SHA-256 of the reference (when there is one)
  V1  e8-verify --container: exit code 0 and all eleven checks are `pass` (a skipped check is not a pass)
  S1  the Structure level of the reader: pass, or not applicable above the reader's limit (2^31 - 3 symbols), or not run (optional)
  Q1  the query set: every answer of the search over the suffix array and of the engine equals the oracle's
  D1  peak scratch within 13 bytes per symbol (a warning, not a failure)
  P1  the process runs on the architecture it was built for (no emulation)
  X1  the CRC-32C path: the check value, the table path equal to the hardware path (a CPU without the instruction is a warning)
  T1  the test sets: no failed test; a count that differs from the reference head's is a warning
usage: s1b_check.py <form.json> [--reference reference_hashes.tsv] [--require-tests] [--run LABEL]...      s1b_check.py --gates
  A form of the S2 package (`form` = s2-handoff, version 2; work package S2.16) is judged by the same gates and by these (the table of what is GATED and what is REPORTED is printed by --gates):
  C1  the sections of the container: all of them hashed, the CRC-32C of every one checked by the Sections level, POS_WIDTH 4, PSI exactly in a Full container
  S2  the Structure level of the reader at any n up to 2^36 symbols: pass, its scratch in --work on the data volume and at most 12 bytes a symbol (14 above 2^32 - 4); R3 its RssAnon is REPORTED (WARN above n / 8 + 0.3 n + 100 MB)
  E1  the production engine (OpenIndex) over the long surface: at least 1,500 queries and every operation checked against the oracle with 0 mismatches; Traverse refused by name above 2^31 symbols; the 64-bit traversal of the whole tree (S2.18: nodes,
      leaves, depth and the sum of the edges, equal to the header and to the full walk; a refusal only for a tree whose LRS depth is at least 2^24 - 1; a skip only when the run asked for it); the walk; the LRS; the same query set and oracle as the S1 step
  L1  the suffix array and the LCP of the container against libsais in every entry (only when the maintainer step ran)
  R4  a run with Resume on and more than one attempt (S2.17: a kill, then the same command again): every later attempt reports whether it found the state (state_found) and which stages it kept (skipped); a form that lacks either FAILs naming the field
  F1  a FASTA run: the record table (format 1.1) equal to the FASTA's, the twin's sections equal; I3 the container, the input and every section equal the entry of reference_hashes_s2.tsv (--reference-s2 FILE); I4 the two tables agree
  W1  the disk: what was measured at the peak is within what the pre-flight planned (W2: a plan more than 25 % above is REPORTED); PC1 the figure of perf-cell (--require-perf-cell makes its absence INCOMPLETE)
  --run   judge only the named runs of the form (the others still serve as references of the identity gate); the environment and the test sets are judged always
exit code: 0 PASS, 1 FAIL, 2 the file is not a readable form, 3 INCOMPLETE (nothing failed, a required gate has no data)"""
import json
import os
import sys

RSSANON_GATE_MB = 320
READER_LIMIT_N = 2_147_483_645            # the largest text the reader (Structure level, the engine) takes: SesaVerifier and EsaSuffixTree, ADR-004 1b.7f
QUERY_MIN_TOTAL = 500
SCRATCH_BYTES_PER_SYMBOL = 13.0
FORM_VERSION = 1
VERIFY_CHECKS = ['files', 'meta', 'text', 'input', 'sa_permutation', 'sa_order', 'lcp_values', 'lcp_width', 'stats', 'child', 'sha256']
# the reference head's totals (the orchestrator's runs of 2026-11-22 at head 522f8c5f, plus the 20 tests of 1b.9f in the two Esa builds); a different count is a warning, a failed test is a failure
EXPECTED_TESTS = {
    'esa-default': {'passed': 4846, 'skipped': 19},
    'esa-exhaustive': {'passed': 82, 'skipped': 0},
    'esa-fuzz': {'passed': 39, 'skipped': 0},
    'esa-checked': {'passed': 4847, 'skipped': 18},
    'emproto': {'passed': 535, 'skipped': 0},
    'persistent': {'passed': 672, 'skipped': 0},
}


class Report:
    def __init__(self):
        self.counts = {'PASS': 0, 'FAIL': 0, 'WARN': 0, 'N/A': 0, 'NOT RUN': 0}
        self.incomplete = False

    def line(self, tag, gate, text):
        self.counts[tag] += 1
        print(f'  {tag:<7} {gate} {text}')

    def need(self, gate, text):
        """a required gate that has no data: INCOMPLETE"""
        self.counts['NOT RUN'] += 1
        self.incomplete = True
        print(f'  NOT RUN {gate} {text}')


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def load_reference(path):
    table = {}
    if path and os.path.exists(path):
        with open(path) as fh:
            head = fh.readline().rstrip('\n').split('\t')
            for raw in fh:
                row = dict(zip(head, raw.rstrip('\n').split('\t')))
                if row.get('kind'):
                    table[f"{row['kind']}:{row['n']}:{row['psi']}"] = row
    return table


def check_environment(env, rep):
    print('environment')
    if not isinstance(env, dict):
        rep.line('FAIL', 'P1', "missing section 'environment'")
        return
    emulation = str(env.get('emulation', 'unknown'))
    arch, image, proc, osarch = env.get('arch'), env.get('image_arch'), env.get('process_arch'), env.get('os_arch')
    same = {'aarch64': 'arm64', 'arm64': 'arm64', 'x86_64': 'amd64', 'amd64': 'amd64'}
    if emulation != 'no':
        rep.line('FAIL', 'P1', f'emulation: {emulation}. Timings under emulation mean nothing and the arm64 path is not exercised; build and run the image for the Docker daemon\'s architecture')
    elif proc and osarch and proc != osarch:
        rep.line('FAIL', 'P1', f'the .NET process is {proc} on an {osarch} OS')
    elif image not in (None, 'unknown') and arch and same.get(str(arch).lower()) != same.get(str(image).lower()):
        rep.line('FAIL', 'P1', f'the image is for {image} but the kernel reports {arch}')
    else:
        rep.line('PASS', 'P1', f'native: kernel {arch}, image {image}, .NET process {proc}')
    if env.get('crc32c_check_value') != 'ok':
        rep.line('FAIL', 'X1', f"CRC-32C of 123456789 is not E3069283 on this machine ({env.get('crc32c_check_value')})")
    elif env.get('crc32c_table_equals_hardware') is not True:
        rep.line('FAIL', 'X1', 'the CRC-32C of the table path and of the chosen path differ')
    elif env.get('crc32c_hardware') is True:
        rep.line('PASS', 'X1', f"CRC-32C on the CPU instruction ({env.get('crc32c_instruction')}), equal to the table path")
    else:
        rep.line('WARN', 'X1', 'no CRC-32C instruction was taken: the managed table path runs (same values, slower); the arm64 instruction path is not exercised by this run')
    print(f"  info    {env.get('cores')} cores, {env.get('mem_total_bytes')} bytes of memory, cgroup {env.get('cgroup_version')}, {env.get('fs_type')}, .NET {env.get('dotnet')}, RssAnon source: {env.get('rssanon_source')}")


def check_run(label, run, rep, table, others, s2=None):
    n = run.get('n') if num(run.get('n')) else None
    print(f"run {label} ({run.get('kind')}, n = {n:,}, resume {'on' if run.get('resume') else 'off'})" if n else f'run {label}')
    for section in required_sections(run, s2):
        if not isinstance(run.get(section), dict) or not run.get(section):
            # an emptied section ({}) is as good as a missing one: the gates below skip a falsy section, so without this line "rss": {} passed
            rep.line('FAIL', section[:1].upper(), f"missing section '{section}' in run {label}" + (' (it is empty)' if isinstance(run.get(section), dict) else ''))
    if n is None:
        rep.line('FAIL', 'B1', f"missing 'n' in run {label}")
        return
    build, rss, cont, ver = run.get('build') or {}, run.get('rss') or {}, run.get('container') or {}, run.get('verify') or {}
    # B1
    if build:
        attempts = build.get('attempts') or []
        last = attempts[-1].get('exit_code') if attempts and isinstance(attempts[-1], dict) else None
        if build.get('exit_code') != 0 or (attempts and last != 0):
            rep.line('FAIL', 'B1', f"the build did not finish: exit code {build.get('exit_code')}, last attempt {last}")
        elif cont and cont.get('bytes') != build.get('container_bytes'):
            rep.line('FAIL', 'B1', f"the container has {cont.get('bytes')} bytes, the build reported {build.get('container_bytes')}")
        else:
            rep.line('PASS', 'B1', f"finished in {len(attempts) or 1} attempt(s), {build.get('total_s_sum')} s inside the build, container {build.get('container_bytes'):,} bytes ({build.get('container_bytes') / n:.2f} per symbol)")
    # R1 / R2
    if rss:
        if rss.get('gate_mb') not in (None, RSSANON_GATE_MB):
            rep.line('WARN', 'R0', f"the form carries the gate {rss.get('gate_mb')} MB; this checker judges by {RSSANON_GATE_MB} MB")
        inproc = [rss.get('in_process_peak_mb')] + [a.get('rssanon_in_process_mb') for a in (build.get('attempts') or []) if isinstance(a, dict)]
        if not num(rss.get('in_process_peak_mb')):
            rep.line('FAIL', 'R1', "missing field 'rss.in_process_peak_mb'")
        else:
            worst = max(v for v in inproc if num(v))
            if worst > RSSANON_GATE_MB:
                rep.line('FAIL', 'R1', f'RssAnon peak {worst:.1f} MB (the build\'s own sampler, 10 ms) is above the gate of {RSSANON_GATE_MB} MB')
            else:
                rep.line('PASS', 'R1', f'RssAnon peak {worst:.1f} MB (the build\'s own sampler, 10 ms) <= {RSSANON_GATE_MB} MB; margin {RSSANON_GATE_MB - worst:.1f} MB')
        if rss.get('external_source') != 'proc':
            rep.line('N/A', 'R2', f"not judged: the independent figure comes from '{rss.get('external_source')}' (RSS with the mapped file pages, not RssAnon); the gate is a Linux RssAnon gate, run it in the Linux container")
        elif not num(rss.get('external_peak_mb')):
            rep.line('FAIL', 'R2', "missing field 'rss.external_peak_mb'")
        else:
            ext = [rss.get('external_peak_mb')] + [a.get('rssanon_external_mb') for a in (build.get('attempts') or []) if isinstance(a, dict)]
            worst = max(v for v in ext if num(v))
            if worst > RSSANON_GATE_MB:
                rep.line('FAIL', 'R2', f'RssAnon peak {worst:.1f} MB (independent sampler of /proc/<pid>/status) is above the gate of {RSSANON_GATE_MB} MB')
            else:
                rep.line('PASS', 'R2', f'RssAnon peak {worst:.1f} MB (independent sampler of /proc/<pid>/status) <= {RSSANON_GATE_MB} MB')
    # I1 / I2
    if cont:
        sha = cont.get('sha256')
        key = f"{run.get('kind')}:{n}:{'psi' if run.get('psi', True) else 'nopsi'}"
        refs = []
        if key in table:
            refs.append(('the reference table', table[key]['container_sha256']))
        if cont.get('reference_sha256'):
            refs.append(('the reference in the form', cont['reference_sha256']))
        refs += [(f'the other run {other}', o['container']['sha256']) for other, o in others if isinstance(o.get('container'), dict) and o['container'].get('sha256')]
        bad = [(src, h) for src, h in refs if h != sha]
        if not sha:
            rep.line('FAIL', 'I1', "missing field 'container.sha256'")
        elif bad:
            rep.line('FAIL', 'I1', f"container SHA-256 {sha[:16]}... differs from {bad[0][0]} ({bad[0][1][:16]}...)")
        elif refs:
            rep.line('PASS', 'I1', f"container SHA-256 {sha[:16]}... equals {' and '.join(src for src, _ in refs)}")
        else:
            rep.line('N/A', 'I1', f"no reference for {key} (a new size): the hash {sha[:16]}... is recorded; a second run, or a resume after a kill, must give the same one")
    inp = run.get('input') or {}
    if inp and run.get('kind') and f"{run.get('kind')}:{n}:psi" in table:
        want = table[f"{run.get('kind')}:{n}:psi"].get('input_sha256')
        if want and inp.get('sha256') != want:
            rep.line('FAIL', 'I2', f"the input text has SHA-256 {str(inp.get('sha256'))[:16]}..., the reference text {want[:16]}...: another text was indexed (the generator differs)")
        elif want:
            rep.line('PASS', 'I2', 'the input text equals the reference text')
    # V1
    if ver:
        if ver.get('status') == 'not_run':
            rep.need('V1', 'e8-verify --container was not run')
        else:
            checks = ver.get('checks') or {}
            notpass = [c for c in VERIFY_CHECKS if checks.get(c) != 'pass']
            if ver.get('exit_code') != 0 or ver.get('all') != 'pass' or notpass:
                rep.line('FAIL', 'V1', f"e8-verify --container: exit code {ver.get('exit_code')}, all = {ver.get('all')}, not a pass: {', '.join(notpass) or '-'}")
            else:
                rep.line('PASS', 'V1', f"e8-verify --container: 11 of 11 checks pass in {ver.get('seconds')} s")
    if s2 is None:
        # S1
        st = run.get('structure')
        if isinstance(st, dict):
            status = st.get('status')
            if status == 'pass':
                if n > READER_LIMIT_N:
                    rep.line('WARN', 'S1', 'the Structure level passed above the reader\'s documented limit: the limit in this checker is out of date')
                else:
                    rep.line('PASS', 'S1', f"Structure level of the reader: pass in {st.get('seconds')} s, RssAnon peak {st.get('rssanon_peak_mb')} MB")
            elif status == 'fail':
                rep.line('FAIL', 'S1', f"Structure level of the reader: {st.get('message') or 'refused the container'}")
            elif status == 'not_applicable':
                if n > READER_LIMIT_N:
                    rep.line('N/A', 'S1', f'the reader takes at most {READER_LIMIT_N:,} symbols (a 32-bit surface, stage S2): not applicable at n = {n:,}; e8-verify --container is the check at this size')
                else:
                    rep.line('FAIL', 'S1', f'the reader refused the Structure level at n = {n:,}, which is within its limit of {READER_LIMIT_N:,}: {st.get("message")}')
            elif status == 'error':
                if n > READER_LIMIT_N:
                    rep.line('WARN', 'S1', f'above the reader\'s limit ({READER_LIMIT_N:,} symbols) the reader raised an exception that it does not document instead of refusing: {st.get("message")}')
                else:
                    rep.line('FAIL', 'S1', f'the reader raised an exception that it does not document: {st.get("message")}')
            elif status == 'not_run':
                rep.line('NOT RUN', 'S1', 'Structure level not run (an optional step)')
            else:
                rep.line('FAIL', 'S1', f"unknown status '{status}'")
        # Q1
        q = run.get('queries')
        if isinstance(q, dict):
            if q.get('status') == 'not_run':
                rep.need('Q1', 'the query set was not run')
            else:
                problems = []
                if not num(q.get('total')) or q['total'] < QUERY_MIN_TOTAL:
                    problems.append(f"only {q.get('total')} queries (at least {QUERY_MIN_TOTAL})")
                if q.get('sa_mismatches') != 0:
                    problems.append(f"{q.get('sa_mismatches')} answers of the suffix-array search differ from the oracle")
                engine = q.get('engine_status')
                if engine == 'ok' and q.get('engine_mismatches') != 0:
                    problems.append(f"{q.get('engine_mismatches')} answers of the engine differ from the oracle")
                if engine == 'not_applicable' and n <= READER_LIMIT_N:
                    problems.append(f'the engine refused the container at n = {n:,}, within its limit')
                if engine not in ('ok', 'not_applicable', 'skipped'):
                    problems.append(f"engine status '{engine}'")
                if q.get('oracle_present_without_hit') != 0:
                    problems.append(f"{q.get('oracle_present_without_hit')} queries cut from the text were not found by the oracle")
                if problems:
                    rep.line('FAIL', 'Q1', '; '.join(problems))
                elif engine == 'skipped':
                    rep.line('WARN', 'Q1', f"{q.get('total')} queries equal the oracle through the suffix-array search; the engine was switched off")
                else:
                    via = 'the suffix-array search and the engine' if engine == 'ok' else 'the suffix-array search (the engine cannot open a container above its 32-bit surface)'
                    rep.line('PASS', 'Q1', f"{q.get('total')} queries (count, exists, locate) answered by {via} equal the oracle")
    # D1
    disk = run.get('disk')
    if isinstance(disk, dict) and isinstance(build, dict) and num(build.get('scratch_peak_bytes')):
        per = build['scratch_peak_bytes'] / n
        if per > SCRATCH_BYTES_PER_SYMBOL:
            rep.line('WARN', 'D1', f'peak scratch {per:.2f} bytes per symbol is above the {SCRATCH_BYTES_PER_SYMBOL:.0f} that the pre-flight plans for')
        else:
            rep.line('PASS', 'D1', f"peak scratch {per:.2f} bytes per symbol (<= {SCRATCH_BYTES_PER_SYMBOL:.0f}); sampled peak of everything on the volume {disk.get('total_peak_bytes_sampled'):,} bytes")
    if s2 is not None:
        check_run_s2(label, run, n, rep, s2, others)


# ---- S2.16 begin: the gates of the S2 hand-off (form `s2-handoff`, version 2) -----------------------------------------------------------------------------------------------------------------------------------
# What is GATED and what is only REPORTED (ADR-005 section 0, O11: the RssAnon gate A1 is the BUILDER's, 320 MB at every n, default parameters, four threads; the bitmap of the Structure level, n / 8 bytes, is the READER's cost):
#   GATED     R1 R2 (RssAnon of the build, both samplers) B1 I1 I2 I3 V1 C1 S2 E1 L1 F1 W1 Q1 (a FAIL of any of them is RESULT: FAIL), P1 X1, T1
#   REPORTED  the RssAnon of the Structure level (WARN above its model, never FAIL), of the engine step and of e8-verify, the walk's seconds, the disk plan against what was measured above 25 % (WARN), D1, the figure of perf-cell (PC1)
STRUCTURE_LIMIT_N = 1 << 36                # IndexLimits.MaxStructureLevel: the longest text of the Structure level
CONTAINER4_LIMIT_N = (1 << 32) - 4         # IndexLimits.MaxContainer4: the longest text of a container with 4-byte positions (what the builder writes)
FACADE_LIMIT_N = 2_147_483_590             # IndexLimits.MaxFacadeText: the 32-bit surface; above it only OpenIndex
INT_MAX = 2_147_483_647
MAX_STRING = 1_073_741_791                 # IndexLimits.MaxString: the longest string of a text
FORM_VERSION_S2 = 2
ENGINE_MIN_TOTAL = 1500                    # queries of the S1 set (300 present + 200 absent for each of three lengths)
ENGINE_REQUIRED_OPS = ('count', 'exists', 'locate', 'paging', 'lrs', 'descent', 'suffixat', 'lcpat')
TRAVERSE64_MAX_OPEN_FRAMES = 1 << 24      # WideTraversal.MaxOpenFrames: the frames that the 64-bit traversal holds; the open frames have strictly rising string depths, so a tree whose LRS depth is below this less one cannot need more
SECTIONS_REQUIRED = ('TEXT', 'ALPHABET', 'COUNTS', 'SA', 'CHILD', 'LCP', 'BUILD_INFO')
STRUCTURE_SCRATCH_BPS = 12                 # bytes of scratch a symbol of the Structure level (14 above 2^32 - 4 symbols)
STRUCTURE_SCRATCH_BPS_WIDE = 14
STRUCTURE_SCRATCH_SLACK = 64_000_000
STRUCTURE_RSS_BASE = 100_000_000           # the model of the S2.8 note: n / 8 + 0.3 n + 100 MB
STRUCTURE_RSS_GARBAGE_BPS = 0.3
PLAN_SLACK = 1.25                          # the plan may be at most this much above what was measured (a WARN beyond, from 5x10^8 symbols: below it the 2 GB of margin of the plan dominates)
PLAN_SLACK_MIN_N = 500_000_000
PERF_CELL_MIN = 0.97
PERF_CELL_MIN_PROCS = 30
PERF_NULL_BAND = (0.97, 1.03)
GATED_S2 = ('R1', 'R2', 'B1', 'I1', 'I2', 'I3', 'V1', 'C1', 'S2', 'E1', 'L1', 'F1', 'W1', 'Q1', 'P1', 'X1', 'T1')
REPORTED_S2 = ('R3 RssAnon of the Structure level (WARN above n / 8 + 0.3 n + 100 MB)', 'E2 RssAnon and seconds of the engine step', 'D1 scratch above 13 bytes a symbol', 'W2 the plan above the measured peak by more than 25 %', 'PC1 the figure of perf-cell')


def is_s2(form):
    return isinstance(form, dict) and form.get('form') == 's2-handoff'


def required_sections(run, s2):
    """the sections of a run that must be in the form: the S1 list; an S2 run also the sections hash and, when the reader ran, the engine"""
    base = ('input', 'build', 'rss', 'container', 'verify', 'structure', 'queries')
    if s2 is None:
        return base
    return base + ('sections',) + (('engine',) if run.get('reader') == 'yes' else ())


def load_reference_s2(path):
    """reference_hashes_s2.tsv: `kind n profile item sha256 bytes note` after comment lines; -> {(kind, n, profile): {'container': (sha, bytes), 'input': sha, 'sections': {name: sha}, 'sa_libsais': sha}}"""
    table = {}
    if not path or not os.path.exists(path):
        return table
    with open(path) as fh:
        for raw in fh:
            raw = raw.rstrip('\n')
            if not raw or raw.startswith('#') or raw.startswith('kind\t'):
                continue
            f = raw.split('\t')
            if len(f) < 6:
                continue
            row = table.setdefault((f[0], f[1], f[2]), {'sections': {}})
            item = f[3]
            if item == 'container':
                row['container'] = (f[4], f[5])
            elif item == 'input':
                row['input'] = f[4]
            elif item == 'sa_libsais':
                row['sa_libsais'] = f[4]
            elif item.startswith('section:'):
                row['sections'][item[len('section:'):]] = (f[4], f[5])
    return table


def table_conflicts(s1_table, s2_table):
    """the keys that both tables hold with different container hashes: the S1 table is keyed kind:n:psi|nopsi, the S2 table (kind, n, full|core)"""
    bad = []
    for (kind, n, profile), row in s2_table.items():
        old = s1_table.get(f"{kind}:{n}:{'psi' if profile == 'full' else 'nopsi'}")
        if old and row.get('container') and old.get('container_sha256') != row['container'][0]:
            bad.append((kind, n, profile, old.get('container_sha256'), row['container'][0]))
    return bad


def structure_scratch_bound(n):
    return n * (STRUCTURE_SCRATCH_BPS_WIDE if n > CONTAINER4_LIMIT_N else STRUCTURE_SCRATCH_BPS) + STRUCTURE_SCRATCH_SLACK


def structure_rss_model_mb(n):
    return (n / 8 + n * STRUCTURE_RSS_GARBAGE_BPS + STRUCTURE_RSS_BASE) / 1e6


def check_sections_s2(run, rep):
    sec = run.get('sections')
    if not isinstance(sec, dict) or sec.get('status') in (None, 'not_run'):
        rep.need('C1', 'the sections of the container were not hashed (s2.sh sections)')
        return
    names = {i.get('name') for i in sec.get('items') or [] if isinstance(i, dict)}
    wanted = list(SECTIONS_REQUIRED) + (['PSI'] if run.get('profile') == 'full' else [])
    missing = [x for x in wanted if x not in names]
    problems = []
    if sec.get('status') != 'pass':
        problems.append(f"the Sections level of the reader says {sec.get('level_result')} (exit code {sec.get('level_exit_code')}), the hashing exit code {sec.get('exit_code')}")
    if missing:
        problems.append('missing sections ' + ', '.join(missing))
    if run.get('profile') == 'core' and 'PSI' in names:
        problems.append('a Core container has a PSI section')
    if sec.get('pos_width') != 4:
        problems.append(f"POS_WIDTH {sec.get('pos_width')}: the builder writes 4-byte positions")
    if problems:
        rep.line('FAIL', 'C1', '; '.join(problems))
    else:
        rep.line('PASS', 'C1', f"{len(sec.get('items') or [])} sections hashed, the CRC-32C of every one checked by the Sections level of the reader ({sec.get('level_result')}), POS_WIDTH 4, format minor {sec.get('minor')}")


def check_structure_s2(run, n, rep):
    if run.get('reader') == 'no':
        rep.line('N/A', 'S2', 'the reader was switched off (--reader no): the Structure level and the engine did not run')
        return
    st = run.get('structure')
    st = st if isinstance(st, dict) else {}
    status = st.get('status')
    if n > STRUCTURE_LIMIT_N:
        rep.line('N/A', 'S2', f'n = {n:,} is above the limit of the Structure level ({STRUCTURE_LIMIT_N:,} symbols, IndexLimits.MaxStructureLevel)')
    elif status == 'pass':
        problems = []
        if st.get('scratch_in_work') is not True:
            problems.append('the scratch of the Structure level was not in --work on the data volume')
        scratch = st.get('scratch_peak_bytes')
        if not num(scratch):
            problems.append("missing field 'structure.scratch_peak_bytes'")
        elif scratch > structure_scratch_bound(n):
            problems.append(f'scratch peak {scratch:,} bytes is above {structure_scratch_bound(n):,} (12 bytes a symbol, 14 above 2^32 - 4, and 64 MB)')
        if problems:
            rep.line('FAIL', 'S2', '; '.join(problems))
        else:
            rep.line('PASS', 'S2', f"Structure level of the reader: pass in {st.get('seconds')} s at n = {n:,}, scratch {scratch:,} bytes in --work")
        rss = (st.get('independent') or {}).get('rssanon_peak_mb')
        rss = rss if num(rss) else st.get('rssanon_peak_mb')
        model = structure_rss_model_mb(n)
        if num(rss) and rss > model:
            rep.line('WARN', 'R3', f'RssAnon of the Structure level {rss:.1f} MB is above its model {model:.1f} MB (n / 8 + 0.3 n + 100 MB): REPORTED, the gate of 320 MB is the builder\'s')
        elif num(rss):
            rep.line('PASS', 'R3', f'RssAnon of the Structure level {rss:.1f} MB (REPORTED, not the gate; its model {model:.1f} MB: bitmap {n / 8 / 1e6:.1f} MB)')
    elif status == 'not_run' or status is None:
        rep.need('S2', 'the Structure level was not run (--reader yes)')
    elif status == 'not_applicable':
        rep.line('FAIL', 'S2', f"the reader refused the Structure level at n = {n:,}, which is within its limit of {STRUCTURE_LIMIT_N:,}: {st.get('message')}")
    elif status == 'fail':
        rep.line('FAIL', 'S2', f"Structure level of the reader: {st.get('message') or 'refused the container'}")
    elif status == 'error':
        rep.line('FAIL', 'S2', f"the reader raised an exception that it does not document: {st.get('message')}")
    else:
        rep.line('FAIL', 'S2', f"unknown status '{status}'")


def check_queries_s2(run, n, rep):
    """the S1 oracle's side: the binary search over the suffix array of the container against the rolling-hash pass; the engine is the gate E1"""
    q = run.get('queries')
    if not isinstance(q, dict):
        return
    if not q.get('status'):
        # S2.17: a form without queries.status cannot say whether the query step ran (the form builder never omits it): that is a FAIL naming the field, not a step that is read as run
        rep.line('FAIL', 'Q1', 'the query step recorded no status (queries.status): whether it ran cannot be told')
        return
    if q.get('status') == 'not_run':
        if run.get('queries_requested') is False:
            rep.line('N/A', 'Q1', 'the query set was switched off (--queries no)')
        else:
            rep.need('Q1', 'the query set was not run')
        return
    problems = []
    if not num(q.get('total')) or q['total'] < QUERY_MIN_TOTAL:
        problems.append(f"only {q.get('total')} queries (at least {QUERY_MIN_TOTAL})")
    if q.get('sa_mismatches') != 0:
        problems.append(f"{q.get('sa_mismatches')} answers of the suffix-array search differ from the oracle")
    if q.get('oracle_present_without_hit') != 0:
        problems.append(f"{q.get('oracle_present_without_hit')} queries cut from the text were not found by the oracle")
    if problems:
        rep.line('FAIL', 'Q1', '; '.join(problems))
    else:
        rep.line('PASS', 'Q1', f"{q.get('total')} queries answered by the suffix-array search equal the oracle (the engine: E1)")


def check_engine_s2(run, n, rep):
    if run.get('reader') == 'no':
        return
    eng = run.get('engine')
    if not isinstance(eng, dict) or eng.get('status') in (None, 'not_run'):
        rep.need('E1', 'the engine step was not run (s2.sh engine)')
        return
    problems, notes = [], []
    if eng.get('status') != 'ok' or eng.get('result') != 'PASS' or eng.get('exit_code') != 0:
        problems.append(f"the engine step ended with status {eng.get('status')}, result {eng.get('result')}, exit code {eng.get('exit_code')}: {eng.get('first_mismatch')}")
    if eng.get('mismatches_total') != 0:
        problems.append(f"{eng.get('mismatches_total')} answers of the engine differ from the oracle")
    if not num(eng.get('total')) or eng['total'] < ENGINE_MIN_TOTAL:
        problems.append(f"only {eng.get('total')} queries (at least {ENGINE_MIN_TOTAL})")
    ops = eng.get('ops') if isinstance(eng.get('ops'), dict) else {}
    for op in ENGINE_REQUIRED_OPS:
        got = ops.get(op) or {}
        if not num(got.get('checks')) or got['checks'] < 1:
            problems.append(f'the operation {op} was never checked')
    bad_ops = sorted(op for op, got in ops.items() if isinstance(got, dict) and got.get('mismatches') != 0)
    if bad_ops:
        problems.append('mismatches in ' + ', '.join(bad_ops))
    tr = eng.get('traverse') if isinstance(eng.get('traverse'), dict) else {}
    tstatus = tr.get('status')
    if n + 1 > INT_MAX:
        if tstatus != 'refused':
            problems.append(f'Traverse above 2^31 symbols must be refused by name (a 32-bit visitor cannot be told n + 1 leaves), the step says {tstatus}')
    elif tstatus == 'ok':
        if tr.get('leaves') != n + 1:
            problems.append(f"Traverse saw {tr.get('leaves')} leaves, the text has {n + 1} suffixes with the empty one")
        if eng.get('header_node_count') is not None and tr.get('nodes') != eng.get('header_node_count'):
            problems.append(f"Traverse saw {tr.get('nodes')} nodes, the header says {eng.get('header_node_count')}")
    elif tstatus == 'skipped':
        notes.append('Traverse skipped (memory)')
    else:
        problems.append(f'Traverse status {tstatus} within the 32-bit surface')
    walk = eng.get('walk') if isinstance(eng.get('walk'), dict) else {}
    if walk.get('mode') == 'full':
        if eng.get('header_node_count') is not None and walk.get('nodes') != eng.get('header_node_count'):
            problems.append(f"the walk visited {walk.get('nodes')} nodes, the header says {eng.get('header_node_count')}")
        if walk.get('leaves') != n + 1:
            problems.append(f"the walk found {walk.get('leaves')} leaves, the text has {n + 1} suffixes with the empty one")
    elif walk.get('mode') == 'sample':
        notes.append('walk over sampled subtrees')
    elif walk.get('mode') == 'none':
        notes.append('walk switched off')
    else:
        problems.append(f"walk mode {walk.get('mode')}")
    lrs = eng.get('lrs') if isinstance(eng.get('lrs'), dict) else {}
    # S2.18: the whole tree in one call at 64 bits. Its counts are in the form (a form without them FAILs), equal the header, the 32-bit Traverse where that ran and the full walk where there is one
    t64 = eng.get('traverse64') if isinstance(eng.get('traverse64'), dict) else {}
    s64 = t64.get('status')
    if s64 == 'ok':
        missing = [k for k in ('nodes', 'leaves', 'depth', 'edge_sum') if not num(t64.get(k))]
        if missing:
            problems.append('the 64-bit traversal ended ok but the form lacks its counts: ' + ', '.join('traverse64.' + k for k in missing))
        else:
            if t64['leaves'] != n + 1:
                problems.append(f"the 64-bit traversal saw {t64['leaves']} leaves, the text has {n + 1} suffixes with the empty one")
            if not num(eng.get('header_node_count')):
                problems.append('the engine step recorded no node count of the header (header_node_count): the 64-bit traversal cannot be compared with it')
            elif t64['nodes'] != eng['header_node_count']:
                problems.append(f"the 64-bit traversal saw {t64['nodes']} nodes, the header says {eng['header_node_count']}")
            if not num(lrs.get('header_depth')):
                problems.append('the engine step recorded no LRS depth of the header (lrs.header_depth): the depth of the 64-bit traversal cannot be compared with it')
            elif t64['depth'] != lrs['header_depth']:
                problems.append(f"the deepest internal node of the 64-bit traversal has {t64['depth']} symbols, the header LRS depth is {lrs['header_depth']}")
            if tstatus == 'ok' and (tr.get('nodes'), tr.get('leaves'), tr.get('depth')) != (t64['nodes'], t64['leaves'], t64['depth']):
                problems.append(f"the 64-bit traversal ({t64['nodes']} nodes, {t64['leaves']} leaves, depth {t64['depth']}) and the 32-bit one ({tr.get('nodes')}, {tr.get('leaves')}, {tr.get('depth')}) disagree")
            if walk.get('mode') == 'full':
                if not num(walk.get('edge_sum')):
                    problems.append('the full walk recorded no sum of the edges (walk.edge_sum): the 64-bit traversal cannot be compared with it')
                elif (t64['nodes'], t64['leaves'], t64['depth'], t64['edge_sum']) != (walk.get('nodes'), walk.get('leaves'), walk.get('depth'), walk['edge_sum']):
                    problems.append(f"the 64-bit traversal ({t64['nodes']} nodes, {t64['leaves']} leaves, depth {t64['depth']}, edges {t64['edge_sum']}) and the full walk ({walk.get('nodes')}, {walk.get('leaves')}, {walk.get('depth')}, {walk.get('edge_sum')}) disagree")
    elif s64 == 'refused':
        if not (num(lrs.get('header_depth')) and lrs['header_depth'] >= TRAVERSE64_MAX_OPEN_FRAMES - 1):
            problems.append(f"the 64-bit traversal was refused, but the header LRS depth is {lrs.get('header_depth')}: below {TRAVERSE64_MAX_OPEN_FRAMES - 1} the tree cannot need more open levels than the traversal's stack holds")
        else:
            notes.append('the 64-bit traversal was refused by name (the tree is deeper than its stack)')
    elif s64 == 'skipped':
        if run.get('traverse64_requested') != 'no':
            problems.append('the 64-bit traversal was skipped, but the run did not ask for that (--traverse64 no)')
        else:
            notes.append('the 64-bit traversal was switched off (--traverse64 no)')
    else:
        problems.append(f"the 64-bit traversal has status {s64}: the step recorded no counts of the whole tree (traverse64)")
    # S2.16b: a comparison needs its field. A field that is missing is a FAIL, not a comparison that is not made (the four silent skips of S2.16: a form without lrs, header_node_count, queries.set_sha256, queries.oracle_hits_total)
    if (tstatus == 'ok' or walk.get('mode') == 'full') and not num(eng.get('header_node_count')):
        problems.append('the engine step recorded no node count of the header (header_node_count): Traverse and the walk cannot be compared with it')
    if lrs.get('length') is None or lrs.get('header_depth') is None:
        problems.append('the engine step recorded no longest repeated substring with the depth of the header (lrs.length and lrs.header_depth)')
    if str(lrs.get('length')) != str(lrs.get('header_depth')) and not (lrs.get('length') == 'refused' and num(lrs.get('header_depth')) and lrs['header_depth'] > MAX_STRING):
        problems.append(f"the longest repeated substring has {lrs.get('length')} symbols, the header says {lrs.get('header_depth')}")
    q = run.get('queries') if isinstance(run.get('queries'), dict) else {}
    if isinstance(run.get('queries'), dict) and not q.get('status'):
        problems.append('the S1 query step recorded no status (queries.status): whether it ran, and so whether the two oracles can be compared, cannot be told')
    if q.get('status') not in (None, 'not_run'):
        # the S1 query step ran: the set that it asked and the occurrences that its oracle counted are what the engine is compared with, so the step must have recorded both
        if not q.get('set_sha256'):
            problems.append('the S1 query step recorded no SHA-256 of its query set (queries.set_sha256): the two oracles cannot be compared')
        if not num(q.get('oracle_hits_total')):
            problems.append('the S1 query step recorded no occurrence total of its oracle (queries.oracle_hits_total): the two oracles cannot be compared')
    elif run.get('queries_requested') is False:
        notes.append('the engine is not compared with the S1 oracle: the query set was switched off (--queries no)')
    else:
        notes.append('the engine is not compared with the S1 oracle: the S1 query step did not run (Q1)')
    if q.get('set_sha256') and eng.get('set_sha256') != q.get('set_sha256'):
        problems.append('the engine step and the S1 oracle ran different query sets (SHA-256 of the set differs)')
    if num(q.get('oracle_hits_total')) and eng.get('oracle_hits_total') != q.get('oracle_hits_total'):
        problems.append(f"the two oracles disagree: {eng.get('oracle_hits_total')} occurrences in the engine step, {q.get('oracle_hits_total')} in the S1 step")
    if problems:
        rep.line('FAIL', 'E1', '; '.join(problems))
    else:
        checks = sum(got.get('checks') or 0 for got in ops.values() if isinstance(got, dict))
        rep.line('PASS', 'E1', f"the production engine (OpenIndex) answered {eng.get('total')} queries and {checks:,} checks over {len(ops)} operations equal to the oracle; Traverse {tstatus}, TraverseLong {s64}" + (f" ({t64.get('nodes'):,} nodes, depth {t64.get('depth'):,})" if s64 == 'ok' else '') + f", walk {walk.get('mode')} ({walk.get('nodes')} nodes), LRS {lrs.get('length')}" + (f" ({'; '.join(notes)})" if notes else ''))
    own = eng.get('independent') if isinstance(eng.get('independent'), dict) else {}
    if num(own.get('rssanon_peak_mb')):
        rep.line('PASS', 'E2', f"RssAnon of the engine step {own['rssanon_peak_mb']:.1f} MB, {eng.get('seconds')} s (REPORTED)")


def check_work_s2(run, n, rep):
    w = run.get('work')
    plan = (w.get('plan') if isinstance(w, dict) else None) or {}
    measured = w.get('measured_peak_bytes') if isinstance(w, dict) else None
    if not num(plan.get('peak_bytes')):
        rep.line('N/A', 'W1', 'no disk plan was recorded for this run (the pre-flight of stage s2 writes it)')
    elif not num(measured):
        rep.line('N/A', 'W1', 'no disk was sampled for this run')
    elif measured > plan['peak_bytes']:
        rep.line('FAIL', 'W1', f"the pre-flight under-counted the disk: {measured:,} bytes were on the volume at the peak, the plan said {plan['peak_bytes']:,}")
    else:
        rep.line('PASS', 'W1', f"disk peak {measured:,} bytes (text, container, scratch of the build or of the Structure level in --work) is within the plan of {plan['peak_bytes']:,}")
        if n >= PLAN_SLACK_MIN_N and plan['peak_bytes'] > measured * PLAN_SLACK:
            rep.line('WARN', 'W2', f"the plan is {plan['peak_bytes'] / measured:.2f} times the measured peak (more than {PLAN_SLACK}): REPORTED, the pre-flight may be correct the plan down")


def check_refs_s2(run, n, rep, table):
    key = (str(run.get('kind')), str(n), run.get('profile') or 'full')
    ref = table.get(key)
    if not ref:
        rep.line('N/A', 'I3', f'no entry for {key[0]} n = {n:,} {key[2]} in reference_hashes_s2.tsv: the hashes of this run are recorded (s2.sh refs)')
        return
    cont = run.get('container') if isinstance(run.get('container'), dict) else {}
    sec = run.get('sections') if isinstance(run.get('sections'), dict) else {}
    got = {i.get('name'): i.get('sha256') for i in sec.get('items') or [] if isinstance(i, dict)}
    bad = []
    if ref.get('container') and cont.get('sha256') != ref['container'][0]:
        bad.append(f"container {str(cont.get('sha256'))[:16]}... differs from {ref['container'][0][:16]}...")
    if ref.get('container') and str(cont.get('bytes')) != ref['container'][1]:
        bad.append(f"container has {cont.get('bytes')} bytes, the reference {ref['container'][1]}")
    if ref.get('input') and (run.get('input') or {}).get('sha256') != ref['input']:
        bad.append('the input text differs from the reference text')
    for name, (sha, _) in sorted(ref['sections'].items()):
        if got.get(name) != sha:
            bad.append(f"section {name} {str(got.get(name))[:16]}... differs from {sha[:16]}...")
    ls = run.get('libsais') if isinstance(run.get('libsais'), dict) else {}
    if ref.get('sa_libsais') and ls.get('libsais_sa_sha256') and ls['libsais_sa_sha256'] != ref['sa_libsais']:
        bad.append('the libsais suffix array of this run differs from the reference')
    if bad:
        rep.line('FAIL', 'I3', '; '.join(bad))
    else:
        rep.line('PASS', 'I3', f"container, input and {len(ref['sections'])} section hashes equal reference_hashes_s2.tsv")


def check_libsais_s2(run, n, rep):
    ls = run.get('libsais')
    if not isinstance(ls, dict):
        return
    problems = []
    if ls.get('exit_code') != 0:
        problems.append(f"g2_sa_check exit code {ls.get('exit_code')}")
    if ls.get('sa_entries') != n or ls.get('lcp_entries') != n:
        problems.append(f"the comparison covered {ls.get('sa_entries')} SA and {ls.get('lcp_entries')} LCP entries, the text has {n}")
    if ls.get('sa_differing') != 0 or ls.get('lcp_differing') != 0:
        problems.append(f"{ls.get('sa_differing')} SA and {ls.get('lcp_differing')} LCP entries differ from libsais")
    if not ls.get('sa_hashes_equal') or not ls.get('lcp_hashes_equal'):
        problems.append('the SHA-256 of the container\'s SA or LCP differs from the libsais one')
    if problems:
        rep.line('FAIL', 'L1', '; '.join(problems))
    else:
        rep.line('PASS', 'L1', f"the SA and the LCP of the container equal libsais int32 in all {n:,} entries, the SA SHA-256 {str(ls.get('libsais_sa_sha256'))[:16]}...")


def check_fasta_s2(run, n, rep):
    fa = run.get('fasta')
    if run.get('input_kind') != 'fasta' and not isinstance(fa, dict):
        return
    fa = fa if isinstance(fa, dict) else {}
    sec = run.get('sections') if isinstance(run.get('sections'), dict) else {}
    d = fa.get('docmap') if isinstance(fa.get('docmap'), dict) else None
    requested = fa.get('record_table_requested') is not False
    problems = []
    if d is None:
        problems.append('the record table was not compared with the FASTA')
    elif requested:
        if not d.get('present'):
            problems.append('the container has no DOCMAP section although the record table was requested')
        elif d.get('equal') is not True:
            problems.append(f"the record table differs from the FASTA's: {d.get('first_difference')}")
        if sec.get('minor') != 1:
            problems.append(f"the container is format 1.{sec.get('minor')}, a container with a record table is 1.1")
    else:
        if d.get('present'):
            problems.append('the container has a DOCMAP section although --no-record-table')
        if sec.get('minor') not in (0, None):
            problems.append(f"format 1.{sec.get('minor')} without a record table")
    twin = fa.get('twin') if isinstance(fa.get('twin'), dict) else None
    if twin:
        mine = {i.get('name'): i.get('sha256') for i in sec.get('items') or [] if isinstance(i, dict)}
        for name, sha in sorted((twin.get('sections') or {}).items()):
            if name == 'DOCMAP':
                continue
            if mine.get(name) != sha:
                problems.append(f'section {name} of the FASTA container differs from the container of the cleaned text')
        if not requested and (run.get('container') or {}).get('sha256') != twin.get('container_sha256'):
            problems.append('without a record table the FASTA container must equal the container of the cleaned text byte for byte')
    if problems:
        rep.line('FAIL', 'F1', '; '.join(problems))
    else:
        rep.line('PASS', 'F1', f"FASTA {fa.get('name')}: {d.get('records') if d else '-'} record(s), record table {'equal to the FASTA' if requested else 'not requested'}, format 1.{sec.get('minor')}" + (', every section equal to the twin' if twin else ', no twin'))


KEPT_STAGES = ('packed', 'ranks', 'sa', 'lcp', 'bwt', 'psi')   # the names of the stages of a resumable build in the order in which they complete (SesaStages.Order)


def check_resume_s2(run, rep):
    """S2.17: a run whose Resume was on and that took more than one attempt (a kill, then the same command again): every attempt after the first that finished (exit code 0) has to say whether it found the state of the one before (`state_found`, yes or no) and which stages
    it kept and did not run again (`skipped`, the names in the order of the build, empty when it kept none). A form that lacks either is a FAIL naming the field: a resume that does not report itself cannot be told from a build that started again.
    A run of one attempt, or with Resume off, has nothing to say and no line."""
    build = run.get('build') if isinstance(run.get('build'), dict) else {}
    attempts = [a if isinstance(a, dict) else {} for a in (build.get('attempts') or [])]
    if not run.get('resume') or len(attempts) < 2:
        return
    problems, notes = [], []
    for k, a in enumerate(attempts[1:], start=2):
        if a.get('exit_code') != 0:
            # an attempt that was killed, refused (exit code 5: the state is not of this FASTA) or stopped by a full disk ended before it could report: B1 judges how the run ended
            notes.append(f"attempt {k} ended with exit code {a.get('exit_code')} before it reported")
            continue
        found, kept = a.get('state_found'), a.get('skipped')
        if found not in ('yes', 'no'):
            problems.append(f"attempt {k} did not report whether it found a state (build.attempts[{k - 1}].state_found is {found!r}, it must be 'yes' or 'no')")
            continue
        if not isinstance(kept, str):
            problems.append(f"attempt {k} did not report the stages it kept (build.attempts[{k - 1}].skipped is {kept!r}, it must be the names of the stages, empty when none)")
            continue
        names = [x for x in kept.split(',') if x]
        unknown = [x for x in names if x not in KEPT_STAGES]
        if unknown:
            problems.append(f"attempt {k} kept a stage that the builder has no name for: {', '.join(unknown)}")
        elif [KEPT_STAGES.index(x) for x in names] != sorted({KEPT_STAGES.index(x) for x in names}):
            problems.append(f"attempt {k} lists its kept stages out of order or twice ({kept}): the builder keeps them in the order of the build")
        elif found == 'no' and names:
            problems.append(f"attempt {k} found no state and kept {kept}")
        elif found == 'no':
            notes.append(f"attempt {k} found no state (it was killed before the first stage was recorded) and ran every stage")
        elif names:
            notes.append(f"attempt {k} found the state and kept {kept} (not run again)")
        else:
            notes.append(f"attempt {k} found a state and kept nothing (no stage of it verified)")
    if problems:
        rep.line('FAIL', 'R4', '; '.join(problems))
    else:
        rep.line('PASS', 'R4', f"{len(attempts)} attempts with Resume on: " + '; '.join(notes))


def check_run_s2(label, run, n, rep, s2, others):
    if n > CONTAINER4_LIMIT_N:
        rep.line('FAIL', 'B1', f'n = {n:,} is above the 4-byte container ({CONTAINER4_LIMIT_N:,} symbols): no builder writes a wider one')
    check_resume_s2(run, rep)
    check_sections_s2(run, rep)
    check_structure_s2(run, n, rep)
    check_queries_s2(run, n, rep)
    check_engine_s2(run, n, rep)
    check_libsais_s2(run, n, rep)
    check_refs_s2(run, n, rep, s2['table'])
    check_fasta_s2(run, n, rep)
    check_work_s2(run, n, rep)


def record_table_key(run):
    """the containers of one FASTA built with and without a record table differ by the DOCMAP section: they are not each other's reference in the identity gate I1"""
    fa = run.get('fasta')
    return f":record_table={fa.get('record_table_requested')}" if isinstance(fa, dict) else ''


def check_perf_cell(form, rep, require):
    pc = form.get('perf_cell')
    if not isinstance(pc, dict) or not isinstance(pc.get('ab'), dict):
        if require:
            rep.need('PC1', 'perf-cell was not run')
        return
    ab, nu, host = pc['ab'], pc.get('null') if isinstance(pc.get('null'), dict) else None, pc.get('host') if isinstance(pc.get('host'), dict) else {}
    where = f"host {host.get('cpu_name')} model {host.get('cpu_model')} stepping {host.get('stepping')} L3 {host.get('l3')}"
    text = f"{pc.get('cell')} {pc.get('operation')}: {ab.get('median')} [q25 - q75 {ab.get('q25')} - {ab.get('q75')}, min - max {ab.get('min')} - {ab.get('max')}] over {ab.get('n')} process(es), null {nu.get('median') if nu else 'missing'}, {where}"
    if not nu:
        rep.line('WARN', 'PC1', 'REPORTED without a null: ' + text)
    elif not (PERF_NULL_BAND[0] <= nu['median'] <= PERF_NULL_BAND[1]):
        rep.line('WARN', 'PC1', f'REPORTED, the null is outside {PERF_NULL_BAND[0]} - {PERF_NULL_BAND[1]}: ' + text)
    elif ab.get('n', 0) >= PERF_CELL_MIN_PROCS and ab['median'] < PERF_CELL_MIN:
        rep.line('WARN', 'PC1', f'REPORTED, below {PERF_CELL_MIN} over {PERF_CELL_MIN_PROCS} or more processes: ' + text)
    else:
        rep.line('PASS', 'PC1', 'REPORTED: ' + text + ('' if ab.get('n', 0) >= PERF_CELL_MIN_PROCS else f' (fewer than {PERF_CELL_MIN_PROCS} processes: only evidence that the step runs)'))
# ---- S2.16 end ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


def check_tests(tests, rep, require):
    print('tests')
    for name, expected in EXPECTED_TESTS.items():
        t = (tests or {}).get(name)
        if not isinstance(t, dict) or t.get('status') in (None, 'not_run'):
            if require:
                rep.need('T1', f'{name}: not run')
            continue
        failed, passed, skipped = t.get('failed'), t.get('passed'), t.get('skipped')
        if t.get('status') == 'fail' or (num(failed) and failed > 0) or not num(passed):
            rep.line('FAIL', 'T1', f"{name}: {failed} failed, {passed} passed, {skipped} skipped")
        elif t.get('filter'):
            rep.line('WARN', 'T1', f"{name}: filtered by '{t['filter']}': {passed} passed, 0 failed: not the whole set")
        elif passed != expected['passed'] or skipped != expected['skipped']:
            rep.line('WARN', 'T1', f"{name}: 0 failed, {passed} passed, {skipped} skipped (the reference head has {expected['passed']} + {expected['skipped']} skipped: a platform may skip or add tests)")
        else:
            rep.line('PASS', 'T1', f"{name}: 0 failed, {passed} passed, {skipped} skipped in {t.get('seconds')} s")
    for name in (tests or {}):
        if name not in EXPECTED_TESTS:
            rep.line('WARN', 'T1', f"{name}: a set the checker does not know")


def main(argv):
    if '--gates' in argv:
        print(f'RSSANON_GATE_MB = {RSSANON_GATE_MB}\nREADER_LIMIT_N = {READER_LIMIT_N}\nQUERY_MIN_TOTAL = {QUERY_MIN_TOTAL}\nSCRATCH_BYTES_PER_SYMBOL = {SCRATCH_BYTES_PER_SYMBOL}')
        print(f'STRUCTURE_LIMIT_N = {STRUCTURE_LIMIT_N}\nCONTAINER4_LIMIT_N = {CONTAINER4_LIMIT_N}\nFACADE_LIMIT_N = {FACADE_LIMIT_N}\nENGINE_MIN_TOTAL = {ENGINE_MIN_TOTAL}\nPLAN_SLACK = {PLAN_SLACK}\nPERF_CELL_MIN = {PERF_CELL_MIN}')
        print('S2 GATED (a FAIL is RESULT: FAIL): ' + ' '.join(GATED_S2))
        print('S2 REPORTED (never a FAIL): ' + '; '.join(REPORTED_S2))
        return 0
    args = [a for a in argv if not a.startswith('--')]
    ref_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference_hashes.tsv')
    if '--reference' in argv:
        ref_path = argv[argv.index('--reference') + 1]
        args = [a for a in args if a != ref_path]
    only = [argv[i + 1] for i, a in enumerate(argv[:-1]) if a == '--run']
    args = [a for a in args if a not in only]
    ref2_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference_hashes_s2.tsv')
    if '--reference-s2' in argv:
        ref2_path = argv[argv.index('--reference-s2') + 1]
        args = [a for a in args if a != ref2_path]
    if len(args) != 1:
        print(__doc__)
        return 2
    try:
        with open(args[0]) as fh:
            form = json.load(fh)
    except (OSError, ValueError) as e:
        print(f'cannot read the form {args[0]}: {e}')
        return 2
    stage2 = is_s2(form)
    if not isinstance(form, dict) or form.get('form') not in ('s1b-handoff', 's2-handoff'):
        print('this is not a form of the s1b-handoff or s2-handoff package')
        return 2
    want_version = FORM_VERSION_S2 if stage2 else FORM_VERSION
    if form.get('form_version') != want_version:
        print(f"form version {form.get('form_version')}: this checker reads version {want_version} of the form {form.get('form')}")
        return 2
    table = load_reference(ref_path)
    s2ctx = None
    if stage2:
        s2ctx = {'table': load_reference_s2(ref2_path)}
    rep = Report()
    print(f"{'S2' if stage2 else 'S1B'} result check of {args[0]} (generated {form.get('generated_utc')}, package commit {form.get('package_commit')})")
    check_environment(form.get('environment'), rep)
    runs = form.get('runs') if isinstance(form.get('runs'), dict) else {}
    if not runs:
        rep.need('B1', 'the form has no run')
    keys = {}
    for label, run in runs.items():
        if isinstance(run, dict):
            keys[label] = f"{run.get('kind')}:{run.get('n')}:{'psi' if run.get('psi', True) else 'nopsi'}" + record_table_key(run)
    if only and [x for x in only if x not in runs]:
        print('the form has no run ' + ', '.join(x for x in only if x not in runs))
        return 2
    for label, run in runs.items():
        if only and label not in only:
            continue
        if not isinstance(run, dict):
            rep.line('FAIL', 'B1', f'run {label} is not an object')
            continue
        others = [(other, o) for other, o in runs.items() if other != label and isinstance(o, dict) and keys.get(other) == keys.get(label)]
        check_run(label, run, rep, table, others, s2ctx)
    if stage2:
        for kind, n, profile, old, new in table_conflicts(table, s2ctx['table']):
            rep.line('FAIL', 'I4', f'reference_hashes.tsv and reference_hashes_s2.tsv disagree for {kind} n = {n} {profile}: {str(old)[:16]}... against {new[:16]}...')
        check_perf_cell(form, rep, '--require-perf-cell' in argv)
    check_tests(form.get('tests'), rep, '--require-tests' in argv)
    c = rep.counts
    print(f"SUMMARY: {c['PASS']} PASS, {c['FAIL']} FAIL, {c['WARN']} WARN, {c['N/A']} N/A, {c['NOT RUN']} NOT RUN")
    if c['FAIL']:
        print('RESULT: FAIL')
        return 1
    if rep.incomplete:
        print('RESULT: INCOMPLETE (nothing failed; a required gate has no data)')
        return 3
    print('RESULT: PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
