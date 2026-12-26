#!/usr/bin/env bash
# ST-S3 work package S3.8, row R5 (a): the sha256 of 1,000 generated builds at the S3.7 head (the code head 9ea6d478e), written in a second worktree, kept in results/s37_head_hashes.tsv and compared by
# DerivedSectionTests.ContainersWithoutTheOptions_AreByteForByteUnchanged (250 builds, default stage) and DerivedSectionsExhaustiveTests (all 1,000).
#   usage: compare_s37_head.sh <worktree dir> [<commit, default 9ea6d478e>]
# The cases are HeadHashCases.cs of the test project of this package (it uses nothing that the package added, so it compiles at that head); HeadHashWriter.cs.txt is the explicit test that writes the file.
set -eu
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
WT=${1:?worktree dir}
COMMIT=${2:-9ea6d478e}
git -C "$REPO" worktree add --detach "$WT" "$COMMIT"
T="$WT/tests/SuffixTree/SuffixTree.Esa.Tests/S3/DerivedSections"
mkdir -p "$T"
cp "$REPO/tests/SuffixTree/SuffixTree.Esa.Tests/S3/DerivedSections/HeadHashCases.cs" "$T/"
cp "$HERE/HeadHashWriter.cs.txt" "$T/HeadHashWriter.cs"
cd "$WT"
dotnet restore tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -p:NuGetAudit=false
dotnet build tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-restore -p:NuGetAudit=false
S38_HASH_OUT="$HERE/results/s37_head_hashes.tsv" dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --no-restore --filter "FullyQualifiedName~HeadHashWriter"
