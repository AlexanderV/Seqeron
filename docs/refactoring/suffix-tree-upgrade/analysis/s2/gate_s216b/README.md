# S2.16b measurement scripts

Work package S2.16b: the builder's RssAnon between 4 x 10^8 and 5.2 x 10^8 symbols on repeat-rich text (row H12 of S2.16). Everything here is a **measurement driver or script outside `src/` and `apps/`**: nothing is shipped, no member of the product is added for it, no file of the product reads the variables that `host_budget.sh` sets. Each file has a header that says what it does and how to rerun it. The rows and the results are in `PROGRESS-S2.md` (sections "S2.16b pre-registered rows" and "S2.16b agent hand-off") and in `../../bench/results_s216b_*` (the list and the units: `results_s216b_README.txt`).

| file | what it does |
|---|---|
| `GcProbe/` | a driver that loads the Bench of a **published** build by reflection and runs its entry point in its own process, sampling the collector's counters (allocated bytes, collections, pause, `GarbageBound.Shared.Forced` read by reflection) and RssAnon every 50 ms with almost no allocation of its own, stamping the Bench's phase markers with the wall clock; probes that force collections from outside the build (`--collect-at-markers`, `--collect-every-ms`) and the runtime's allocation ticks by phase and type (`--ticks`) |
| `smaps_sampler.py` | the outside sampler: every 100 ms the anonymous resident bytes of the process split into the managed heap (the run of mappings around an address of the GC reservation), `[heap]`, the thread arenas of the C library and the rest |
| `probe_run.sh` | one build of the builder alone under `GcProbe`, the package's independent sampler (`s1b_sampler.py`) and `smaps_sampler.py` |
| `analyze_cause.py` | the table of a run directory: for every interval between two markers the peak RssAnon of the three samplers, the split at the peak, the managed bytes, the allocation, the collections and the pause (row B1) |
| `grid.sh`, `run_grid.sh` | one build of the builder alone through the package's own steps (`s2.sh gen`, `build`, `hash`: both samplers of the package, the container's SHA-256) and the rows of a spec file; a row per build in the table (rows B3, B4, B5c) |
| `host_budget.sh` | the same build with the runtime's generation 0 budget set **in the environment of the measurement** (`DOTNET_GCgen0size`, `DOTNET_GCgen0MaxBudget`), for the head and for the change (row B7) |
| `arms_time.py` | the method of `run_s214_arms.py` for the builder alone: fresh processes, the arms rotated by one place a round, the head again as the null, the number of forced collections and the pause beside the time (rows B6, B6b) |

Build of the driver: `dotnet build GcProbe/GcProbe.csproj -c Release -o <dir>`; the builds under test are published with `dotnet build apps/SuffixTree.Esa.Bench -c Release -o <dir>` from a worktree of the head (A) and from the change (B). The environment of every script: `export PATH="$PATH:<dotnet dir>" DOTNET_ROOT=<dotnet dir> DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=<bench dir>`.
