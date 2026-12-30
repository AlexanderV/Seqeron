#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0 DOTNET_CLI_TELEMETRY_OPTOUT=1
cd $S38O/bench
TM="dotnet $S38O/tm/bin/Release/net10.0/tm.dll"
echo "== start $(date -u)"
for rep in 1 2 3; do echo "-- docof n=1e8 r=100000 proc=$rep"; $TM docof w_1e8_100000.sesa b_1e8_100000.sesa 9; done
for rep in 1 2 3; do echo "-- docof n=1e8 r=1000 proc=$rep"; $TM docof w_1e8_1000.sesa b_1e8_1000.sesa 9; done
for rep in 1 2 3; do echo "-- docof n=1e7 r=1000 proc=$rep"; $TM docof w_1e7_1000.sesa b_1e7_1000.sesa 9; done
echo "== alloc"
for c in 1e7_1000 1e8_100000; do echo "-- with sections $c"; $TM alloc w_$c.sesa p_$c.txt; echo "-- base $c"; $TM alloc b_$c.sesa p_$c.txt; done
echo "== count warm/cold"
for rep in 1 2 3; do
  sync; echo 3 > /proc/sys/vm/drop_caches 2>&1 && echo "(caches dropped)"
  echo "-- count cold n=1e8 r=100000 proc=$rep"; $TM count w_1e8_100000.sesa p_1e8_100000.txt
done
for rep in 1 2 3; do
  sync; echo 3 > /proc/sys/vm/drop_caches 2>&1 && echo "(caches dropped)"
  echo "-- count cold n=1e8 r=1000 proc=$rep"; $TM count w_1e8_1000.sesa p_1e8_1000.txt
done
echo "-- count base (no sections) n=1e8 r=1000 (pass cost, for reference)"; $TM count b_1e8_1000.sesa p_1e8_1000.txt
echo "== end $(date -u)"
