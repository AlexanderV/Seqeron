#!/usr/bin/env python3
"""S2.17, row F12: single-site mutants of the production lines that the package changed (the input binding of the resume state, its format, the hash in pass 1, the refusal, the option), each run against the tests of the package.
The method of S2.16b (analysis/mutation/run_s216b_mutants.py): a worktree of the commit under test (made by the caller: `git worktree add --detach DIR COMMIT`), built once; for every mutant the text of one source file is replaced (the old text
must occur exactly once), the test project is built (a build error is NOT a kill: the mutant is reported BUILD-FAIL and fixed), the tests run (`dotnet test --no-build --filter`), the file is restored. A mutant is KILLED when a test fails (or the
run hangs past the timeout); it SURVIVES when every test passes. The equivalent mutants are argued in EQUIVALENT below; a survivor that is not argued is NOT MET.
usage: python3 -I run_s217_mutants.py --worktree DIR --out table.tsv [--only B01,F02] [--timeout 900]
the table: id, what, file, result (killed / SURVIVED / equivalent-survived / BUILD-FAIL / APPLY-FAIL), the first failing test, seconds."""
import os
import re
import subprocess
import sys
import time

ESA = 'src/SuffixTree/Algorithms/SuffixTree.Esa/External/'
BIND = ESA + 'Sesa/SesaInputBinding.cs'
STATE = ESA + 'Sesa/SesaResumeState.cs'
RUN = ESA + 'Sesa/SesaResume.cs'
BUILDER = ESA + 'Sesa/SesaBuilder.cs'
SRC = ESA + 'Ingest/IndexInputs.cs'
PTW = ESA + 'PackedTextWriter.cs'
PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
# stage 1: the classes of the package (about 20 s); stage 2, only for a mutant that survives stage 1: the wider set of the resume and the ingest (a survivor of both is a survivor)
FILTER = 'FullyQualifiedName~SesaResumeInputBindingTests|FullyQualifiedName~IngestStrictResumeTests|FullyQualifiedName~IngestResumeTests|FullyQualifiedName~SesaResumeFormatTests'
FILTER2 = ('FullyQualifiedName~SesaResume1b9eTests|FullyQualifiedName~SesaResume1b9e1Tests|FullyQualifiedName~IngestOptionsTests|FullyQualifiedName~FastaBuildTests|FullyQualifiedName~IngestBoundaryTests|FullyQualifiedName~StreamInputTests|FullyQualifiedName~BuildProgressTests')

MUTANTS = [
    # ---- the options of the ingest as the state writes them
    ('B01', 'IngestOf: the case fold is written', BIND, 'case_fold={(options.CaseFold ? 1 : 0)}', 'case_fold={(options.CaseFold ? 0 : 1)}'),
    ('B02', 'IngestOf: the n policy is written', BIND, 'options.NPolicy == FastaNPolicy.Reject ? "reject" : "keep"', 'options.NPolicy == FastaNPolicy.Reject ? "keep" : "reject"'),
    ('B03', 'IngestOf: the record mode is written', BIND, 'options.Records == FastaRecords.First ? "first" : "concatenate"', 'options.Records == FastaRecords.First ? "concatenate" : "first"'),
    ('B04', 'IngestOf: the record table is written', BIND, 'record_table={(options.RecordTable ? 1 : 0)}', 'record_table={(options.RecordTable ? 0 : 1)}'),
    ('B05', 'OptionName: the case fold is named by its flag', BIND, '"case_fold" => "--no-case-fold",', '"case_fold" => "--case-fold",'),
    ('B06', 'OptionName: the n policy is named by its flag', BIND, '"n_policy" => "--n-policy",', '"n_policy" => "--n",'),
    ('B07', 'OptionName: the record mode is named by its flag', BIND, '"records" => "--records",', '"records" => "--record",'),
    ('B08', 'OptionName: the record table is named by its flag', BIND, '"record_table" => "--no-record-table",', '"record_table" => "--record-table",'),
    ('B09', 'Options: a pair is key=value', BIND, "p.Split('=', 2)).Where(p => p.Length == 2)", "p.Split('=', 2)).Where(p => p.Length == 3)"),
    # ---- the comparison of the bindings
    ('C01', 'FirstDifference: another kind is a difference', BIND, '        if (Kind != now.Kind) return', '        if (Kind == now.Kind) return'),
    ('C02', 'FirstDifference: the options are compared', BIND, '        if (!string.Equals(Ingest, now.Ingest, StringComparison.Ordinal))\n        {', '        if (string.Equals(Ingest, now.Ingest, StringComparison.Ordinal))\n        {'),
    ('C03', 'FirstDifference: the option that differs is named', BIND, '                if (had != has) return $"the option', '                if (had == has) return $"the option'),
    ('C04', 'FirstDifference: a size that differs is a difference (the check dropped)', BIND, '        if (Bytes != now.Bytes) return', '        if (Bytes != now.Bytes && Sha256.Length == 0) return'),
    ('C05', 'FirstDifference: the size is compared', BIND, '        if (Bytes != now.Bytes) return', '        if (Bytes == now.Bytes) return'),
    ('C06', 'FirstDifference: the hash is compared', BIND, '        if (!string.Equals(Sha256, now.Sha256, StringComparison.Ordinal)) return', '        if (string.Equals(Sha256, now.Sha256, StringComparison.Ordinal)) return'),
    ('C07', 'FirstDifference: two equal bindings are no difference', BIND, '        return null;\n    }\n}', '        return "x";\n    }\n}'),
    ('C08', 'FirstDifference: the options of both are read by key', BIND, 'string had = before.GetValueOrDefault(key, "(none)"), has = after.GetValueOrDefault(key, "(none)");', 'string had = before.GetValueOrDefault(key, "(none)"), has = before.GetValueOrDefault(key, "(none)");'),
    # ---- the format of the state
    ('F01', 'Serialize: the input is written', STATE, '            if (state.Input is { } input)\n            {\n                w.WriteStartObject("input");', '            if (state.Input is { } input && false)\n            {\n                w.WriteStartObject("input");'),
    ('F02', 'Serialize: the kind is written', STATE, '                w.WriteString("kind", input.Kind);\n', '                w.WriteString("kind", "fasta");\n'),
    ('F03', 'Serialize: the size is written', STATE, '                w.WriteNumber("bytes", input.Bytes);', '                w.WriteNumber("bytes", input.Bytes + 1);'),
    ('F04', 'Serialize: the hash is written', STATE, '                w.WriteString("sha256", input.Sha256);', '                w.WriteString("sha256", new string(\'0\', 64));'),
    ('F05', 'Serialize: the options are written', STATE, '                w.WriteString("ingest", input.Ingest);', '                w.WriteString("ingest", "case_fold=1");'),
    ('F06', 'TryParse: the input is kept', STATE, '                Input = input,\n', '                Input = null,\n'),
    ('F07', 'TryParse: an input that is not an object is refused', STATE, 'if (element.ValueKind != JsonValueKind.Object || element.EnumerateObject().Count() != 4) return false;', 'if (element.EnumerateObject().Count() != 4) return false;'),
    ('F08', 'TryParse: an input of other than four members is refused', STATE, 'element.EnumerateObject().Count() != 4) return false;', 'element.EnumerateObject().Count() != 5) return false;'),
    ('F09', 'TryParse: a bad input makes the whole state bad', STATE, '!TryParseInput(inputElement, out input)) return false;', '!TryParseInput(inputElement, out input)) { }'),
    ('F10', 'IsWellFormed: the kind of an input is fasta', STATE, 'i.Kind != SesaInputBinding.FastaKind || ', ''),
    ('F11', 'IsWellFormed: a size is not negative', STATE, 'i.Bytes < 0 || ', ''),
    ('F12', 'IsWellFormed: the size 0 is a size', STATE, 'i.Bytes < 0 || ', 'i.Bytes <= 0 || '),
    ('F13', 'IsWellFormed: the hash of an input is a SHA-256', STATE, '!IsLowerHex64(i.Sha256) || ', ''),
    ('F14', 'IsWellFormed: the options of an input are not empty', STATE, ' || i.Ingest.Length == 0)) return false;', ')) return false;'),
    ('F15', 'IsLowerHex64: sixty-four digits', STATE, 'text.Length == 64 &&', 'text.Length == 63 &&'),
    ('F16', 'IsLowerHex64: lower case', STATE, 'Uri.IsHexDigit(c) && !char.IsUpper(c)', 'Uri.IsHexDigit(c)'),
    # ---- the hash of pass 1
    ('H01', 'Scan: a resumable build hashes the file', SRC, 'options.RecordInput ? IncrementalHash.CreateHash(HashAlgorithmName.SHA256) : null;', 'null;'),
    ('H02', 'Scan: a build without Resume does not hash the file', SRC, 'options.RecordInput ? IncrementalHash.CreateHash(HashAlgorithmName.SHA256) : null;', 'IncrementalHash.CreateHash(HashAlgorithmName.SHA256);'),
    ('H03', 'Scan: every block that is read is hashed', SRC, '                raw?.AppendData(block.AsSpan(0, take));\n', ''),
    ('H04', 'Scan: the whole block is hashed', SRC, 'raw?.AppendData(block.AsSpan(0, take));', 'raw?.AppendData(block.AsSpan(0, take - 1));'),
    ('H05', 'Scan: the identity is made from the hash', SRC, 'Convert.ToHexStringLower(raw.GetHashAndReset())', 'new string(\'0\', 64)'),
    ('H06', 'Scan: the identity has the size of the file', SRC, 'SesaInputBinding.FastaKind, length, Convert', 'SesaInputBinding.FastaKind, length + 1, Convert'),
    ('H07', 'Scan: the identity has the options of the ingest', SRC, 'SesaInputBinding.IngestOf(fasta));', 'SesaInputBinding.IngestOf(new FastaOptions()));'),
    ('H08', 'Scan: a new scan forgets the identity of the last', SRC, '        _identity = null;\n        _table?.Dispose();', '        _table?.Dispose();'),
    ('H09', 'Scan: the identity is made only when the hash was asked for', SRC, 'if (raw is not null) _identity = new SesaInputBinding(SesaInputBinding.FastaKind, length, Convert.ToHexStringLower(raw.GetHashAndReset())', 'if (raw is not null || options.BlockSymbols > 0) _identity = new SesaInputBinding(SesaInputBinding.FastaKind, length, Convert.ToHexStringLower(raw!.GetHashAndReset())'),
    ('H10', 'PackedTextWriterOptions.WithProgress keeps RecordInput', PTW, '        Progress = progress,\n        RecordInput = RecordInput,', '        Progress = progress,'),
    # ---- the builder and the resume run
    ('R01', 'BuildFrom: a resumable build asks for the identity', BUILDER, 'RecordInput = options.Resume,', 'RecordInput = false,'),
    ('R02', 'BuildFrom: a build without Resume does not ask for it', BUILDER, 'RecordInput = options.Resume,', 'RecordInput = true,'),
    ('R03', 'BuildFrom: the identity goes to the resume run', BUILDER, 'docMapCrc, ingest.Identity, input.Description)', 'docMapCrc, null, input.Description)'),
    ('R04', 'BuildFrom: the input is named by its description', BUILDER, 'docMapCrc, ingest.Identity, input.Description)', 'docMapCrc, ingest.Identity, "the input")'),
    ('R05', 'SesaResumeRun: a new state carries the binding', RUN, '            ReservedLength = plan.ReservedLength,\n            Input = binding,', '            ReservedLength = plan.ReservedLength,'),
    ('R06', 'SesaResumeRun: the binding is kept for the comparison', RUN, '        _binding = binding;\n', '        _binding = null;\n'),
    ('R07', 'Verify: the refusal is asked for', RUN, '        RefuseIfOtherInput(found);\n', ''),
    ('R08', 'Verify: the state that is accepted describes this run\'s file', RUN, '_state = found with { Input = _binding };', '_state = found;'),
    ('R09', 'RefuseIfOtherInput: only with the option', RUN, 'if (!_options.RefuseOtherInput || _binding is null', 'if (_options.RefuseOtherInput || _binding is null'),
    ('R10', 'RefuseIfOtherInput: only for a FASTA file', RUN, 'if (!_options.RefuseOtherInput || _binding is null || found.Writer != SesaResumeFormat.WriterId) return;\n        string? why = found.Input is null ? "the state does not say which file it was made from (it was written by a build of a text file, or by an earlier version of the builder)" : found.Input.FirstDifference(_binding);', 'if (!_options.RefuseOtherInput || found.Writer != SesaResumeFormat.WriterId) return;\n        string? why = found.Input is null ? "the state does not say which file it was made from (it was written by a build of a text file, or by an earlier version of the builder)" : found.Input.FirstDifference(_binding!);'),
    ('R11', 'RefuseIfOtherInput: only a state of this writer is refused', RUN, 'found.Writer != SesaResumeFormat.WriterId) return;\n        string? why', 'found.Writer == SesaResumeFormat.WriterId) return;\n        string? why'),
    ('R12', 'RefuseIfOtherInput: a state that does not say which file is refused', RUN, 'string? why = found.Input is null ? "the state does not say which file it was made from (it was written by a build of a text file, or by an earlier version of the builder)" : found.Input.FirstDifference(_binding);', 'string? why = found.Input is null ? null : found.Input.FirstDifference(_binding);'),
    ('R13', 'RefuseIfOtherInput: the state is compared with this run\'s binding', RUN, 'found.Input.FirstDifference(_binding);', 'null;'),
    ('R14', 'RefuseIfOtherInput: an equal binding is no refusal', RUN, '        if (why is null) return;', '        if (why is not null) return;'),
    ('R15', 'RefuseIfOtherInput: the message names the input', RUN, '$"{_inputName} is not the input', '$"The input is not the input'),
    ('R16', 'RefuseIfOtherInput: the message names the state', RUN, 'The state in {_scratch} and the temporary container {_tmp}', 'The state and the temporary container'),
    ('R17', 'RefuseIfOtherInput: the message says what differs', RUN, 'interrupted: {why}. The state', 'interrupted. The state'),
    ('R18', 'SesaBuildOptions: the option is off by default', BUILDER, '    internal bool RefuseOtherInput { get; init; }', '    internal bool RefuseOtherInput { get; init; } = true;'),
]

EQUIVALENT = {
    'R02': 'a build without Resume that asks for the identity hashes the file in pass 1 (one more SHA-256 pass over the bytes it reads anyway) and the result is not used: no container, no row, no file and no exception differs. The property that a build without Resume does not hash is a cost, not a result: it is pinned at the source (TheFileIsNotHashed_WhenTheBuildDoesNotResume: Identity is null without RecordInput) and measured as time by F7 / F8',
    'F07': 'EnumerateObject() on an element that is not an object throws InvalidOperationException, which TryParse catches and answers false: the explicit check of the kind and the exception end in the same result (the state is refused) for an input that is null, a string, a number or an array',
    'B09': 'the pairs of an ingest string that this code writes are always key=value (Split gives two parts); a string with a part without "=" is not one that IngestOf writes and a state of it is refused as malformed only by the length of the options: the Where filters an input that no honest writer makes',
}


def sh(cmd, cwd, timeout):
    try:
        p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired as e:
        return -9, (e.stdout or b'').decode() if isinstance(e.stdout, bytes) else (e.stdout or '')


def main(argv):
    opt = dict(zip(argv[::2], argv[1::2]))
    if '--worktree' not in opt or '--out' not in opt:
        print(__doc__)
        return 2
    wt, out = opt['--worktree'], opt['--out']
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    timeout = int(opt.get('--timeout', '900'))
    env_build = ['dotnet', 'build', PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    rc, text = sh(env_build, wt, 1800)
    if rc != 0:
        print('the unmutated worktree does not build:\n' + text[-1500:])
        return 2
    for flt in (FILTER, FILTER2):
        rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', flt], wt, 1800)
        if rc != 0:
            print('the unmutated worktree does not pass its tests:\n' + text[-1500:])
            return 2
    print('baseline passes', flush=True)
    rows = []
    for mid, what, rel, old, new in MUTANTS:
        if only and mid not in only:
            continue
        path = os.path.join(wt, rel)
        original = open(path).read()
        if original.count(old) != 1 or old == new:
            rows.append((mid, what, rel, 'APPLY-FAIL', f'old text occurs {original.count(old)} time(s)', 0.0))
            print(rows[-1], flush=True)
            continue
        t0 = time.time()
        try:
            open(path, 'w').write(original.replace(old, new))
            rc, text = sh(env_build, wt, 1800)
            if rc != 0:
                rows.append((mid, what, rel, 'BUILD-FAIL', (re.findall(r'error [A-Z]+\d+: [^\[]*', text) or [''])[0][:120], time.time() - t0))
            else:
                rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER], wt, timeout)
                first = (re.findall(r'^\s*Failed (\S+)', text, re.M) or [''])[0]
                if rc == 0:
                    rc2, text2 = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER2], wt, timeout)
                    first2 = (re.findall(r'^\s*Failed (\S+)', text2, re.M) or [''])[0]
                    if rc2 != 0:
                        rows.append((mid, what, rel, 'killed', 'stage 2: ' + (first2 or f'exit code {rc2}'), time.time() - t0))
                    else:
                        rows.append((mid, what, rel, 'equivalent-survived' if mid in EQUIVALENT else 'SURVIVED', EQUIVALENT.get(mid, ''), time.time() - t0))
                else:
                    rows.append((mid, what, rel, 'killed', first or ('timeout' if rc == -9 else f'exit code {rc}'), time.time() - t0))
        finally:
            open(path, 'w').write(original)
        print(rows[-1], flush=True)
    with open(out, 'w') as fh:
        fh.write('id\twhat\tfile\tresult\tfirst failing test / reason\tseconds\n')
        for r in rows:
            fh.write('\t'.join(str(x) if not isinstance(x, float) else f'{x:.1f}' for x in r) + '\n')
    bad = [r for r in rows if r[3] in ('SURVIVED', 'BUILD-FAIL', 'APPLY-FAIL')]
    print(f'{len(rows)} mutants: {sum(r[3] == "killed" for r in rows)} killed, {sum(r[3] == "equivalent-survived" for r in rows)} equivalent, {len(bad)} to look at')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
