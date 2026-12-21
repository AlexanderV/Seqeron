#!/usr/bin/env bash
# ST-S3 work package S3.2b, row B4: the scope of the follow-up's own non-merge commits (title 'ST-S3: S3.2b'), by path and by commit.
#   usage: scope_s32b.sh [start commit (default 0b9b613e2)]
cd "$(git rev-parse --show-toplevel)" || exit 2
S=${1:-0b9b613e2}
echo "# S3.2b row B4: the own non-merge commits (title 'ST-S3: S3.2b') over $S .. HEAD ($(git rev-parse --short HEAD))"
echo "commits:"; git log --reverse --no-merges --format='  %h %s' --grep='^ST-S3: S3.2b' $S..HEAD | cut -c1-120
files=$(git log --no-merges --format= --name-only --grep='^ST-S3: S3.2b' $S..HEAD | sort -u)
echo "files of the own commits by area (distinct paths):"
echo "$files" | sed -E 's#^(docs/refactoring/suffix-tree-upgrade)/.*#\1#; s#^(tests/SuffixTree/SuffixTree.Esa.Tests/S3/Strands)/.*#\1#; s#^(src/SuffixTree/Algorithms/SuffixTree.Esa)/(Strand[A-Za-z.]*\.cs)$#\1/Strand*.cs#' | sort | uniq -c | sed 's/^/  /'
echo "files of the own commits outside the product files Strand*.cs, the Strands tests and docs/refactoring/suffix-tree-upgrade: $(echo "$files" | grep -vc -e '^docs/refactoring/suffix-tree-upgrade/' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/S3/Strands/' -e '^src/SuffixTree/Algorithms/SuffixTree.Esa/Strand[A-Za-z.]*\.cs$')"
echo "csproj, props or workflow files of the own commits: $(echo "$files" | grep -ciE '\.csproj|\.props|^\.github/|^wiki/|rebase_enzymes')"
echo "net diff of src/SuffixTree and apps over $S .. HEAD (name-status):"; git diff --name-status $S HEAD -- src/SuffixTree apps | sed 's/^/  /'
echo "files under src/SuffixTree and apps changed by this follow-up that are not product files Strand*.cs of S3.2: $(git diff --name-only $S HEAD -- src/SuffixTree apps | grep -vc '/Strand[A-Za-z.]*\.cs$'); new files there: $(git diff --name-status $S HEAD -- src/SuffixTree apps | grep -c '^A'); deleted: $(git diff --name-status $S HEAD -- src/SuffixTree apps | grep -c '^D')"
echo "EsaSuffixTree*.cs changed lines: $(git diff --numstat $S HEAD -- 'src/SuffixTree/Algorithms/SuffixTree.Esa/EsaSuffixTree*.cs' | awk '{a+=$1+$2} END{print a+0}')"
echo "public API snapshot (Api/public_api_additions.txt and public_api_s1_head.txt): changed lines $(git diff --numstat $S HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$1+$2} END{print a+0}')"
echo "grep gate (git grep -nw 'Tick|beforeRemove|afterOpen|EsaBuildSeam|BuildWith' -- src apps): $(git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps | wc -l) lines"
echo "native / knob / unsafe keyword in the product files Strand*.cs: $(grep -cE 'unsafe |DllImport|LibraryImport|GCSettings|AppContext|Environment\.' src/SuffixTree/Algorithms/SuffixTree.Esa/Strand*.cs | awk -F: '{a+=$2} END{print a+0}') lines"
