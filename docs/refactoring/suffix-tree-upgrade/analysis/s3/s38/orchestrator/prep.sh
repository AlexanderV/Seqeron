#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0
cd $S38O/bench
TM="dotnet $S38O/tm/bin/Release/net10.0/tm.dll"
for n in 10000000 100000000; do
  for r in 24 1000 100000; do
    t=$([ $n = 10000000 ] && echo 1e7 || echo 1e8)
    [ -f f_${t}_$r.fa ] || $TM gen f_${t}_$r.fa $n $r 424242
    [ -f b_${t}_$r.sesa ] || $TM build f_${t}_$r.fa b_${t}_$r.sesa
    date -u +"%T done $t $r"
  done
done
