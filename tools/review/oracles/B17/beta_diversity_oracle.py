"""META-BETA-001 oracle: scikit-bio / SciPy reference values for CalculateBetaDiversity.

Run: python -I tools/review/oracles/B17/beta_diversity_oracle.py
(verified with scikit-bio 0.7.4, SciPy 1.18.1)

    python -I beta_diversity_oracle.py --random N   prints N random cases as JSON lines
"""
import json
import random
import sys
import warnings

import numpy as np
import scipy
import skbio
from scipy.spatial.distance import braycurtis, jaccard
from skbio import TreeNode
from skbio.diversity.beta import unweighted_unifrac, weighted_unifrac

warnings.filterwarnings("ignore")


def evaluate(u, v, taxa, newick):
    tree = TreeNode.read([newick])
    # scikit-bio's UniFrac accumulates node counts in an integer array, so fractions are truncated.
    # Presence and proportions are scale-invariant, so fractions with 3 decimals are passed x1000.
    iu, iv = ([int(round(x * 1000)) for x in w] for w in (u, v))
    return dict(
        braycurtis=float(braycurtis(u, v)),
        jaccard=float(jaccard(np.array(u) > 0, np.array(v) > 0)),
        unweighted=float(unweighted_unifrac(iu, iv, taxa, tree)),
        weighted=float(weighted_unifrac(iu, iv, taxa, tree)),
        normalized=float(weighted_unifrac(iu, iv, taxa, tree, normalized=True)),
    )


def random_newick(rng, names):
    nodes = list(names)
    length = lambda: rng.choice([0.0, 0.25, 1.0, round(rng.random() * 3, 6)])
    while len(nodes) > 2:
        k = rng.choice([2, 2, 3]) if len(nodes) > 3 else 2
        picked = [nodes.pop(rng.randrange(len(nodes))) for _ in range(k)]
        nodes.append("(" + ",".join(f"{p}:{length()}" for p in picked) + ")")
    root_length = rng.choice(["", "", ":0.5"])
    return "(" + ",".join(f"{p}:{length() or 0.125}" for p in nodes) + ")" + root_length + ";"


def random_case(rng):
    tips = [f"t{i}" for i in range(rng.randint(2, 12))]
    taxa = rng.sample(tips, rng.randint(1, len(tips)))
    vector = lambda: [rng.choice([0, 0, 1, 2, rng.randint(1, 1000), rng.randint(1, 999) / 1000]) for _ in taxa]
    u, v = vector(), vector()
    if rng.random() < 0.05:
        u = [0] * len(taxa)
    if rng.random() < 0.03:
        v = [0] * len(taxa)
        u = [0] * len(taxa)
    newick = random_newick(rng, tips)
    case = dict(taxa=taxa, u=u, v=v, tree=newick)
    case.update({k: (None if np.isnan(x) else x) for k, x in evaluate(u, v, taxa, newick).items()})
    return case


NAMED = {
    "aquarium_tree": ([6, 7, 4], [10, 0, 6], ["a", "b", "c"], "((a:1,b:2):1,c:3)root;"),
    "rooted_with_root_length_and_extra_tip": (
        [1, 0, 3, 0], [0, 2, 1, 4], ["a", "b", "c", "d"],
        "(((a:0.5,b:0.25):1,(c:2,x:7):0.5):0.75,d:3):0.5;"),
    "one_empty": ([0, 0], [1, 0], ["a", "b"], "((a:1,b:2):1,c:3)root;"),
    "both_empty": ([0, 0], [0, 0], ["a", "b"], "((a:1,b:2):1,c:3)root;"),
}

if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--random":
        rng = random.Random(20261222)
        for _ in range(int(sys.argv[2])):
            print(json.dumps(random_case(rng)))
    else:
        print("scikit-bio", skbio.__version__, "scipy", scipy.__version__)
        for name, args in NAMED.items():
            print(name, evaluate(*args))
