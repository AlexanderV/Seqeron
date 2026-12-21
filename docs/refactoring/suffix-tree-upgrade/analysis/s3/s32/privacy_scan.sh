#!/usr/bin/env bash
# ST-S3 work package S3.2, row R11: scans the ADDED lines of the package (the net diff of the files that the package's own commits touched) for private names. The patterns are derived at run time
# (the git user name and e-mail, the owner part of the remote, the account directory, the checkout path, the scratch directories, the model words, the path of the brief) and built from fragments, so that this file
# does not contain them. Prints the number of hits (0 expected).
#
# usage: privacy_scan.sh <start commit> [<last commit> | STAGED]   (the NET added lines of the files that the commits titled "ST-S3: S3.2" touched, merges excluded; STAGED: the index against the start commit, for the
# last commit before it is made, with the staged files added to the list)
set -euo pipefail
START=${1:?usage: privacy_scan.sh <start> [<end>]}
END=${2:-HEAD}
REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
pats=()
add() { [ -n "${1:-}" ] && pats+=("$1"); return 0; }
add "$(git config user.name || true)"
add "$(git config user.email || true)"
add "$(git remote get-url origin 2>/dev/null | sed -E 's#.*[:/]([^/]+)/[^/]+(\.git)?$#\1#' || true)"
add "/$(basename "$HOME")/"
h1=/ho; h2=me/; add "$h1$h2"
add "$REPO"
c1=cla; c2=ude; s1=scratch; s2=pad; t1=tm; t2=p; add "/$t1$t2/$c1$c2"; add "$s1$s2"
m1=son; m2=net; add "$m1$m2"; o1=op; o2=us; add "$o1$o2"; h1=hai; h2=ku; add "$h1$h2"; f1=fab; f2=le; add "$f1$f2"
add "$c1$c2-[0-9a-z]*-[0-9]"
b1=brief; b2=_s3; add "$b1$b2"; b3=stb; b4=ench/b; add "$b3$b4"
add "@[A-Za-z0-9-]+\.(com|org|net|io|dev)"
if [ "$END" = "STAGED" ]; then
  files=$( { git log --no-merges --format= --name-only --grep='^ST-S3: S3.2' "$START..HEAD"; git diff --cached --name-only; } | sort -u)
  diffcmd=(git diff --cached "$START")
else
  files=$(git log --no-merges --format= --name-only --grep='^ST-S3: S3.2' "$START..$END" | sort -u)
  diffcmd=(git diff "$START" "$END")
fi
hits=0
for p in "${pats[@]}"; do
  [ ${#p} -ge 3 ] || continue
  n=$("${diffcmd[@]}" -- $files | grep '^+[^+]' | grep -ciE -- "$p" || true)
  if [ "$n" != "0" ]; then echo "pattern class (length ${#p}): $n hit(s)"; hits=$((hits + n)); fi
done
echo "files of the package's commits: $(echo "$files" | wc -l); hits: $hits"
echo "files outside docs/refactoring/suffix-tree-upgrade and tests/SuffixTree/SuffixTree.Esa.Tests: $(echo "$files" | grep -vc -e '^docs/refactoring/suffix-tree-upgrade/' -e '^tests/SuffixTree/SuffixTree.Esa.Tests/' || true)"
