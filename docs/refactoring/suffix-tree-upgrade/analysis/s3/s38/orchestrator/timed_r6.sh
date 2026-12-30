#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0 DOTNET_CLI_TELEMETRY_OPTOUT=1
cd $S38O/bench
TM="dotnet $S38O/tm/bin/Release/net10.0/tm.dll"
echo "== start $(date -u)"
for r in 1048575 4194304; do
  cp b_1e8_$r.sesa w_1e8_$r.sesa; sync
  for kind in array count bits; do $TM add w_1e8_$r.sesa $kind 100000000 | sed "s/^/r=$r /"; done
  ls -la w_1e8_$r.sesa | awk '{print "size",$5}'
  echo "-- reads r=$r"
  $TM list w_1e8_$r.sesa b_1e8_$r.sesa p_1e8_$r.txt 3
  $TM docof w_1e8_$r.sesa b_1e8_$r.sesa 5
  $TM alloc w_1e8_$r.sesa p_1e8_$r.txt
  $TM ab w_1e8_$r.sesa b_1e8_$r.sesa p_1e8_$r.txt
done
echo "== end $(date -u)"
