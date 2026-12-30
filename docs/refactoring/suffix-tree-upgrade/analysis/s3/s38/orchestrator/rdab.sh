#!/bin/bash
: "${S38O:?the work area of the verification}" "${S38WT:?the directory of the worktrees}"
export PATH=$HOME/.dotnet:$PATH DOTNET_ROOT=$HOME/.dotnet DOTNET_gcServer=0 DOTNET_CLI_TELEMETRY_OPTOUT=1
cd $S38O/bench
echo "== start $(date -u)"
# ABAB across processes (A=S3.7 head, B=S3.8 head), plus a null (A again = third lane A2 using a copy of the S3.7 dir)
rm -rf ../rd/out67b; cp -r ../rd/out67 ../rd/out67b
for rep in 1 2 3 4 5; do
  for lane in 67 68 67b; do
    echo "-- proc=$rep lane=$lane"
    dotnet ../rd/out$lane/rd.dll b_1e7_1000.sesa p_1e7_1000.txt 9
  done
done
echo "== end $(date -u)"
