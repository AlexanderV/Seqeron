#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0 DOTNET_CLI_TELEMETRY_OPTOUT=1
cd $S38O/bench
TM="dotnet $S38O/tm/bin/Release/net10.0/tm.dll"
echo "== start $(date -u)"
$TM cal
for n in 1e7 1e8; do
  N=$(python3 -c "print(int(float('$n')))")
  for r in 24 1000 100000; do
    for kind in array count bits; do
      for rep in 1 2 3; do
        cp b_${n}_${r}.sesa tmp_r3.sesa; sync
        $TM add tmp_r3.sesa $kind $N | sed "s/^/n=$n r=$r rep=$rep /"
        rm -f tmp_r3.sesa
      done
    done
  done
done
$TM cal
echo "== end $(date -u)"
