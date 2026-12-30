#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet
cd $S38O
for s in 11 12 13 14; do
  d=bq$s; rm -rf $d; python3 gen.py $((20271229+s)) $d 250 $((s*1000))
  dotnet drv/bin/Release/net10.0/drv.dll build $d >> bigrun2.log 2>&1
  dotnet drv/bin/Release/net10.0/drv.dll query2 $d >> bigrun2.log 2>&1
  python3 ab2.py $d >> bigrun2.sum 2>&1
  rm -f $d/*.sesa
done
echo done >> bigrun2.sum
