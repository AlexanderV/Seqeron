#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0 DOTNET_CLI_TELEMETRY_OPTOUT=1
cd $S38O/bench
TM="dotnet $S38O/tm/bin/Release/net10.0/tm.dll"
echo "== start $(date -u)"
for n in 1e7 1e8; do
  for r in 1000 100000; do
    for rep in 1 2 3; do
      echo "-- n=$n r=$r proc=$rep"
      $TM list w_${n}_${r}.sesa b_${n}_${r}.sesa p_${n}_${r}.txt 5
    done
  done
done
echo "== end $(date -u)"
