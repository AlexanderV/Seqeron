#!/usr/bin/env bash
# ST-S3 work package S3.5, row R12: the scope of the package's own non-merge commits (title 'ST-S3: S3.5'), by path and by commit.
#   usage: scope_s35.sh [start commit (default 394eda2f1)]
cd "$(git rev-parse --show-toplevel)" || exit 2
S=${1:-394eda2f1}
P=src/SuffixTree/Algorithms/SuffixTree.Esa
own() { git log --no-merges --format= --name-only --grep='^ST-S3: S3.5' "$S..HEAD" -- "$@" | sort -u | grep .; }
echo "# S3.5 row R12: the own non-merge commits (title 'ST-S3: S3.5') over $S .. HEAD ($(git rev-parse --short HEAD))"
echo "commits:"; git log --reverse --no-merges --format='  %h %s' --grep='^ST-S3: S3.5' "$S..HEAD" | cut -c1-120
echo "files of the own commits outside docs/refactoring/suffix-tree-upgrade, $P, tests/SuffixTree/SuffixTree.Esa.Tests: $(own . | grep -vc -e '^docs/refactoring/suffix-tree-upgrade/' -e "^$P/" -e '^tests/SuffixTree/SuffixTree.Esa.Tests/')"
echo "files of the own commits under tests/SuffixTree/SuffixTree.Esa.Tests outside S3/Seeds: $(own tests | grep -v '^tests/SuffixTree/SuffixTree.Esa.Tests/S3/Seeds/' | tr '\n' ' ')"
echo "csproj, props or workflow files, wiki, rebase_enzymes among the own files: $(own . | grep -ciE '\.csproj|\.props|^\.github/|^wiki/|rebase_enzymes')"
echo "files under src and apps among the own commits (each must not exist at the start commit):"
existing=0
for f in $(own src apps); do
  if git cat-file -e "$S:$f" 2>/dev/null; then echo "  EXISTS AT THE START: $f"; existing=$((existing + 1)); else echo "  new: $f"; fi
done
echo "files under src and apps among the own commits that the start commit already had (modified or deleted): $existing"
echo "files of src/SuffixTree and apps that exist at the start commit and are modified or deleted at the head (diff-filter MD; 0 expected): $(git diff --diff-filter=MD --name-only "$S" HEAD -- src/SuffixTree apps | wc -l)"
echo "API snapshot additions file: removed lines $(git diff --numstat "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$2} END{print a+0}'), added lines $(git diff --numstat "$S" HEAD -- tests/SuffixTree/SuffixTree.Esa.Tests/Api | awk '{a+=$1} END{print a+0}')"
echo "grep gate (git grep -nw 'Tick|beforeRemove|afterOpen|EsaBuildSeam|BuildWith' -- src apps): $(git grep -nw 'Tick\|beforeRemove\|afterOpen\|EsaBuildSeam\|BuildWith' -- src apps | wc -l) lines"
echo "native call, runtime knob or unsafe keyword in the new product files: $(own src | xargs grep -cE 'unsafe |DllImport|LibraryImport|GCSettings|AppContext|Environment\.' | awk -F: '{a+=$2} END{print a+0}')"
