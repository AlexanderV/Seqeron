#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet
cd $S38O
date -u +"start %F %T" > bigrun.log
total=0; bad=0
for s in 1 2 3 4 5 6 7 8; do
  d=big$s; rm -rf $d; python3 gen.py $((20261229+s)) $d 250 $((s*1000))
  dotnet drv/bin/Release/net10.0/drv.dll build $d >> bigrun.log 2>&1
  dotnet drv/bin/Release/net10.0/drv.dll query $d >> bigrun.log 2>&1
  python3 cmp.py $d >> bigrun.log 2>&1 || bad=$((bad+1))
  # keep disk small: remove containers of passed chunks
  tail -1 bigrun.log >> bigrun.sum
  rm -f $d/*.sesa $d/*.out
done
date -u +"end %F %T bad_chunks=$bad" >> bigrun.log
