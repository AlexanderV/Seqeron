#!/usr/bin/env python3
"""scikit-bio reference for UniFrac on trees with missing branch lengths (B17, A1-35 / F80)."""
from io import StringIO

import skbio
from skbio import TreeNode
from skbio.diversity.beta import unweighted_unifrac, weighted_unifrac

TAXA = ["a", "b", "c"]
U = [1, 2, 0]
V = [0, 3, 4]
TREES = [
    "((a:1,b:2):1,c:3);",        # complete
    "((a:1,b:2):1,c:3):7;",      # root length given
    "((a:1,b):1,c:3);",          # tip without length
    "((a:1,b:2),c:3);",          # internal node without length
    "((a,b),c);",                # no lengths
    "((a:1,b:2):1,c:3,d);",      # extra tip without length, 3 children (unrooted)
    "((a:1,b:2):1,(c:3,d):1);",  # extra tip without length
    "((a:1,b:2):0,c:3);",        # explicit zero internal
    "((a:0,b:0):0,c:0);",        # every length an explicit zero
]

print("scikit-bio", skbio.__version__)
for nwk in TREES:
    tree = TreeNode.read(StringIO(nwk))
    for name, fn in (("unweighted", lambda t: unweighted_unifrac(U, V, taxa=TAXA, tree=t)),
                     ("weighted", lambda t: weighted_unifrac(U, V, taxa=TAXA, tree=t)),
                     ("normalized", lambda t: weighted_unifrac(U, V, taxa=TAXA, tree=t, normalized=True))):
        try:
            print(f"{nwk:30s} {name:10s} {float(fn(tree))!r}")
        except Exception as e:  # noqa: BLE001
            print(f"{nwk:30s} {name:10s} {type(e).__name__}: {e}")
