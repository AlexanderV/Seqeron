#!/usr/bin/env bash
# ST-S3 work package S3.7, row R12: the scope of the package's own non-merge commits (title 'ST-S3: S3.7'), by path and by commit.
#   usage: scope_s37.sh [start commit (default 5c9f1594d)]
cd "$(git rev-parse --show-toplevel)" || exit 2
S=${1:-5c9f1594d}
P=src/SuffixTree/Algorithms/SuffixTree.Esa
own() { git log --no-merges --format= --name-only --grep='^ST-S3: S3.7' "$S..HEAD" -- "$@" | sort -u | grep .; }
echo "# S3.7 row R12: the own non-merge commits (title 'ST-S3: S3.7') over $S .. HEAD ($(git rev-parse --short HEAD))"
echo "commits:"; git log --reverse --no-merges --format='  %h %s' --grep='^ST-S3: S3.7' "$S..HEAD" | cut -c1-120
echo "files of the own commits outside docs/refactoring/suffix-tree-upgrade, $P, tests/SuffixTree/SuffixTree.Esa.Tests, tests/SuffixTree/SuffixTree.Esa.FrozenS2: $(own . | grep -vc -e '^docs/refactoring/suffix-tree-upgrade/' -e "^$P/" -e '^tests/SuffixTree/SuffixTree.Esa.Tests/' -e '^tests/SuffixTree/SuffixTree.Esa.FrozenS2/')"
echo "files of the own commits under tests/SuffixTree/SuffixTree.Esa.Tests outside S3/CollectionIndex, Api, Golden, skips.tsv, the project file: $(own tests/SuffixTree/SuffixTree.Esa.Tests | grep -v -e '^tests/SuffixTree/SuffixTree.Esa.Tests/S3/CollectionIndex/' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/Api/' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/Golden/' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/skips.tsv$' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj$' | tr '\n' ' ')"
echo "csproj, props or workflow files, wiki, rebase_enzymes, apps among the own files (the test project file and the frozen reader project file and the probe project file are the three expected): $(own . | grep -iE '\.csproj|\.props|^\.github/|^wiki/|rebase_enzymes|^apps/' | tr '\n' ' ')"
echo "files under src and apps among the own commits (new, or an existing file listed with its reason in the hand-off):"
new=0; existing=0
for f in $(own src apps); do
  if git cat-file -e "$S:$f" 2>/dev/null; then echo "  EDITED: $f ($(git diff --numstat "$S" HEAD -- "$f" | awk '{print "+" $1 " -" $2}'))"; existing=$((existing + 1)); else echo "  new: $f"; new=$((new + 1)); fi
done
echo "new files under src and apps: $new; existing files edited: $existing"
echo "existing files of src/SuffixTree and apps that are deleted at the head (diff-filter D; 0 expected): $(git diff --diff-filter=D --name-only "$S" HEAD -- src/SuffixTree apps | wc -l)"
echo "API snapshot additions file: removed lines $(git diff --numstat "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$2} END{print a+0}'), added lines $(git diff --numstat "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$1} END{print a+0}')"
echo "existing test files of tests/SuffixTree/SuffixTree.Esa.Tests that the own commits changed (the project file, skips.tsv and the API list expected): $(git diff --diff-filter=M --name-only "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests | tr '\n' ' ')"
echo "lines removed from existing test files (skips.tsv, the project file and the API list excepted): $(git diff --numstat --diff-filter=M "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests | grep -v -e 'skips.tsv' -e 'SuffixTree.Esa.Tests.csproj' -e 'public_api_additions' | awk '{a+=$2} END{print a+0}')"
echo "grep gate (git grep -nw 'Tick|beforeRemove|afterOpen|EsaBuildSeam|BuildWith' -- src apps): $(git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps | wc -l) lines"
echo "native call, runtime knob or unsafe keyword in the new product files: $(own src | xargs git ls-files --error-unmatch 2>/dev/null | while read f; do git cat-file -e "$S:$f" 2>/dev/null || echo "$f"; done | xargs grep -cE 'unsafe |DllImport|LibraryImport|GCSettings|AppContext|Environment\.' 2>/dev/null | awk -F: '{a+=$2} END{print a+0}')"
