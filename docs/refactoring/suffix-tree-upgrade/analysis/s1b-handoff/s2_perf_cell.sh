#!/bin/bash
# The step `perf-cell` of s2.sh (work package S2.16, item 9 of the brief; carried from the orchestrator's verification of S2.15b): the locate-only probe of the cell `prot_1m` in memory, 4 threads, with PROCS processes (60 by default,
# about 35 minutes on a 4-core box: 20 s a process, the reading and its null), this head (B) against the S1 head `56456a72` (A), written into the form with the null and the host line. Sourced by s2.sh.
# What it needs, and why it cannot run in the plain chain image: (1) the git history of the repository, to build the Esa library of the S1 head (S2_GIT_DIR: the .git directory of the checkout; the wrapper mounts it read-only at /repo-git);
# (2) the .NET SDK (the `full` target of the image); (3) this head's sources (S1B_SRC, /src in the image, or the checkout). Nothing is downloaded: both libraries and the probe are built with the substitute props of the chain build (no package),
# the benchmark text prot_1m and its queries come from gen_inputs.py (a few seconds), the pattern file is made from them (P: the 100,000 present 20-mers, L: the 1,000 4-mers, A: the 100,000 absent 20-mers).
# Where one of these is missing the step says so and exits 4: nothing is half-built (the row is "reported" with the reason).
S2_S1_HEAD=${S2_S1_HEAD:-56456a72}

cmd_perf_cell() {
  local W="$DATA/perfcell" git_dir src
  git_dir=${S2_GIT_DIR:-$(git -C "$HERE" rev-parse --git-dir 2> /dev/null)}
  src=${S1B_SRC:-}; [ -d "$src/src/SuffixTree" ] || src=$(git -C "$HERE" rev-parse --show-toplevel 2> /dev/null)
  step "perf-cell: prot_1m in memory, 4 threads, locate; this head against the S1 head $S2_S1_HEAD; $PROCS process(es) and a null"
  if [ "$DRY" = 1 ]; then echo "+ git --git-dir=<.git> archive $S2_S1_HEAD src/SuffixTree | tar -x; dotnet build the Esa library of the S1 head and of this head; dotnet build LocateProbe; python3 gen_inputs.py; $PROCS x LocateProbe locate 4 (ab) and $PROCS x (null)"; return 0; fi
  command -v dotnet > /dev/null && dotnet --list-sdks 2> /dev/null | grep -q . || { echo "perf-cell needs the .NET SDK (the full image, or a machine that has it): not here. REPORTED, nothing was built." >&2; return 4; }
  [ -n "$git_dir" ] && git --git-dir="$git_dir" cat-file -e "$S2_S1_HEAD^{commit}" 2> /dev/null || { echo "perf-cell needs the git history of the repository with the commit $S2_S1_HEAD (S2_GIT_DIR = the .git directory of the checkout; s1b-docker.sh perf-cell mounts it): not found. REPORTED, nothing was built." >&2; return 4; }
  [ -d "$src/src/SuffixTree/Algorithms/SuffixTree.Esa" ] && [ -f "$src/docs/refactoring/suffix-tree-upgrade/analysis/s2/gate_s215b/LocateProbe/LocateProbe.csproj" ] || { echo "perf-cell needs this head's sources (S1B_SRC or the checkout) with analysis/s2/gate_s215b/LocateProbe: not found." >&2; return 4; }
  local props="$src/docs/refactoring/suffix-tree-upgrade/analysis/e8/docker/Directory.Build.props"
  rm -rf "$W"; mkdir -p "$W/s1" "$W/head" "$W/probe_src" "$W/data"
  local flags="-c Release --nologo -v:q -p:NuGetAudit=false -p:TreatWarningsAsErrors=false -p:EnforceCodeStyleInBuild=false -p:GenerateDocumentationFile=false" t0; t0=$(now_s)
  # A: the S1 head, out of the history
  git --git-dir="$git_dir" archive "$S2_S1_HEAD" src/SuffixTree | tar -x -C "$W/s1" || { echo "git archive of $S2_S1_HEAD failed" >&2; return 4; }
  cp "$props" "$W/s1/Directory.Build.props"
  # B: this head
  ( cd "$src" && tar -c src/SuffixTree --exclude=bin --exclude=obj ) | tar -x -C "$W/head"; cp "$props" "$W/head/Directory.Build.props"
  mkdir -p "$W/probe_src/probe"; cp "$src/docs/refactoring/suffix-tree-upgrade/analysis/s2/gate_s215b/LocateProbe/"{LocateProbe.csproj,Program.cs} "$W/probe_src/probe/"; cp "$props" "$W/probe_src/Directory.Build.props"
  echo "  building the Esa library of the S1 head, of this head, and the probe (offline: no package)"
  dotnet build "$W/s1/src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj" $flags -o "$W/esa_s1" > "$W/build_s1.log" 2>&1 || { echo "the build of the S1 head failed (see $W/build_s1.log): REPORTED, not done" >&2; tail -5 "$W/build_s1.log" >&2; return 4; }
  dotnet build "$W/head/src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj" $flags -o "$W/esa_head" > "$W/build_head.log" 2>&1 || { echo "the build of this head failed (see $W/build_head.log)" >&2; tail -5 "$W/build_head.log" >&2; return 4; }
  dotnet build "$W/probe_src/probe/LocateProbe.csproj" $flags -o "$W/probe" > "$W/build_probe.log" 2>&1 || { echo "the build of the probe failed (see $W/build_probe.log)" >&2; tail -5 "$W/build_probe.log" >&2; return 4; }
  echo "  built in $(( $(now_s) - t0 )) s"
  # the text and the pattern file
  local gen="$HERE/../bench/gen/gen_inputs.py"; [ -f "$gen" ] || gen="$src/docs/refactoring/suffix-tree-upgrade/analysis/bench/gen/gen_inputs.py"
  python3 -I "$gen" "$W/data" > "$W/gen_inputs.log" 2>&1 || { echo "gen_inputs.py failed (see $W/gen_inputs.log)" >&2; return 4; }
  local text="$W/data/data/prot_1m.txt" q="$W/data/queries" pat="$W/pat_prot_1m.txt"
  { sed 's/^/P /' "$q/prot_1m.present20.txt"; sed 's/^/L /' "$q/prot_1m.locate4.txt"; sed 's/^/A /' "$q/prot_1m.absent20.txt"; } > "$pat"
  rm -rf "$W/data/data/dna_"* "$W/data/data/rep_"* "$W/data/queries/dna_"* "$W/data/queries/rep_"*
  local head; head=$(git --git-dir="$git_dir" rev-parse --short=8 HEAD 2> /dev/null || echo unknown)
  local ab="$W/rows_ab.txt" nu="$W/rows_null.txt"; : > "$ab"; : > "$nu"
  python3 -I "$HERE/s2_perfcell.py" host > "$W/host.json"
  echo "  host: $(python3 -I -c "import json;h=json.load(open('$W/host.json'));print(h['cpu_name'],'model',h['cpu_model'],'stepping',h['stepping'],'L3',h['l3'],'cores',h['cores'],'kernel',h['kernel'],'runtime',h['runtime'])")"
  local p mode order A B out
  for p in $(seq 1 "$PROCS"); do
    # the order of the reading and its null alternates from process to process, so that a drift of the machine does not favour one
    if [ $((p % 2)) -eq 0 ]; then order="null ab"; else order="ab null"; fi
    for mode in $order; do
      A="$W/esa_s1"; B="$W/esa_head"; out=$ab
      [ "$mode" = null ] && { B=$A; out=$nu; }
      echo "# proc $p" >> "$out"
      dotnet "$W/probe/LocateProbe.dll" "$pat" locate 4 "${SECS:-0.4}" "${PASSES:-9}" "$A|mem:$text" "$B|mem:$text" | grep -E '^(SIZEOF|EXACT|PROBE)' >> "$out"
    done
    [ $((p % 10)) -eq 0 ] && echo "  [$(( $(now_s) - t0 )) s] $p of $PROCS processes"
  done
  python3 -I "$HERE/s2_perfcell.py" summarize --ab "$ab" --null "$nu" --head "$head" --s1-head "$S2_S1_HEAD" --procs "$PROCS" --host-json "$W/host.json" --out "$DATA/perf_cell.json" || { echo "the probe gave no figure" >&2; return 4; }
  cp "$ab" "$DATA/perf_cell.ab.txt"; cp "$nu" "$DATA/perf_cell.null.txt"
  rm -rf "$W/s1" "$W/head" "$W/probe_src" "$W/data"
  # a data directory that holds nothing but this step has no environment facts yet (cores, memory, CRC path, emulation): the quick pre-flight writes them, otherwise the checker would FAIL P1 / X1 for a missing fact
  [ -f "$DATA/env/env.tsv" ] || "$HERE/preflight.sh" --stage s2 --n 1000000 --kind dna --profile full --reader no --quick > "$DATA/preflight.perfcell.txt" 2>&1 || true
  step "form and checker"
  cmd_form; cmd_check || true
  return 0
}
