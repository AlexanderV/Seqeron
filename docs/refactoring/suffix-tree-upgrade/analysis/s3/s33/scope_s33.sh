#!/usr/bin/env bash
# ST-S3 work package S3.3, rows R6 and R10: the scope of the package's own non-merge commits (title 'ST-S3: S3.3'), by path and by commit.
#   usage: scope_s33.sh [start commit (default 6d8ecb1e3)]
cd "$(git rev-parse --show-toplevel)" || exit 2
S=${1:-6d8ecb1e3}
P=src/SuffixTree/Algorithms/SuffixTree.Esa
echo "# S3.3 rows R6 and R10: the own non-merge commits (title 'ST-S3: S3.3') over $S .. HEAD ($(git rev-parse --short HEAD))"
echo "commits:"; git log --reverse --no-merges --format='  %h %s' --grep='^ST-S3: S3.3' $S..HEAD | cut -c1-120
files=$(git log --no-merges --format= --name-only --grep='^ST-S3: S3.3' $S..HEAD | sort -u)
echo "files of the own commits outside docs/refactoring/suffix-tree-upgrade, $P (new files), tests/SuffixTree/SuffixTree.Esa.Tests: $(echo "$files" | grep -vc -e '^docs/refactoring/suffix-tree-upgrade/' -e "^$P/" -e '^tests/SuffixTree/SuffixTree.Esa.Tests/')"
echo "files of the own commits under src: $(echo "$files" | grep -c '^src/')"
echo "csproj, props or workflow files, wiki, rebase_enzymes among the own files: $(echo "$files" | grep -ciE '\.csproj|\.props|^\.github/|^wiki/|rebase_enzymes')"
echo "files of src and apps touched by the own commits, against the start commit (every one must be new there: a file that the start commit does not have; a later own commit may change such a file again):"
touched=$(git log --no-merges --format= --name-only --grep='^ST-S3: S3.3' $S..HEAD -- src apps | sort -u)
existing=0
for f in $touched; do
  if git cat-file -e "$S:$f" 2>/dev/null; then echo "  EXISTS AT THE START: $f"; existing=$((existing + 1)); else echo "  new: $f"; fi
done
echo "files under src and apps among the own commits that the start commit already had (modified or deleted): $existing"
echo "changed lines of SuffixTree.Core, EsaNavigatorWide.cs, EsaSuffixTree*.cs, StrandSearch.cs and the other existing files of the project (own commits): $(for c in $(git log --no-merges --format=%h --grep='^ST-S3: S3.3' $S..HEAD); do git diff-tree -p --no-commit-id -r $c -- src/SuffixTree/Algorithms/SuffixTree.Core "$P/EsaNavigatorWide.cs" "$P/EsaSuffixTree.cs" "$P/EsaSuffixTree.Diagnostics.cs" "$P/EsaSuffixTree.Navigation.cs" "$P/StrandSearch.cs" "$P/StrandSearch.Matches.cs"; done | grep -c '^[-+][^-+]')"
echo "API snapshot additions file: removed lines $(git diff --numstat $S HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$2} END{print a+0}'), added lines $(git diff --numstat $S HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$1} END{print a+0}')"
echo "grep gate (git grep -nw 'Tick|beforeRemove|afterOpen|EsaBuildSeam|BuildWith' -- src apps): $(git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps | wc -l) lines"
echo "native / knob / unsafe keyword in the new product files: $(git log --no-merges --format= --name-only --grep='^ST-S3: S3.3' $S..HEAD -- src | sort -u | xargs grep -cE 'unsafe |DllImport|LibraryImport|GCSettings|AppContext|Environment\.' | awk -F: '{a+=$2} END{print a+0}')"
