"""Oracle of the NMF start values (OncologyAnalyzer.NndsvdFactors): runs the unmodified NMF._initialise_wh (nmf_cpu.py) and
Nndsvd.initialize (nndsvd.py) of SigProfilerExtractor for the four values of nmf_init that are not "random".

usage: python3 -I sigprofiler_nndsvd_oracle.py <site> <out.jsonl.gz> <case or first:end> ...

<site>: unpacked wheel sigprofilerextractor 1.6.1. PyTorch is replaced by a stand-in, because these functions only convert arrays
with it. Matrices with "floor" are raised to 1e-4 like every replicate matrix of sigProfilerExtractor(); the others keep their zeros.
"""
import gzip
import importlib
import json
import os
import sys
import types

import numpy as np

site, target = sys.argv[1:3]


class Tensor(np.ndarray):
    def cpu(self):
        return self

    def numpy(self):
        return np.asarray(self)

    def type(self, _):
        return self


torch = types.ModuleType("torch")
torch.from_numpy = lambda array: array.view(Tensor)
torch.nn = types.ModuleType("torch.nn")
sys.modules.update({"torch": torch, "torch.nn": torch.nn})
package = types.ModuleType("SigProfilerExtractor")  # without __init__.py, which imports the whole program
package.__path__ = [os.path.join(part, "SigProfilerExtractor") for part in site.split(os.pathsep)]
sys.modules["SigProfilerExtractor"] = package
nmf = importlib.import_module("SigProfilerExtractor.nmf_cpu")


def make_case(case):
    rng = np.random.default_rng([33, case])
    channels, samples = 96 if case % 5 == 0 else int(rng.integers(1, 30)), int(rng.integers(1, 14))
    rank = int(rng.integers(1, (min(channels, samples) if rng.random() < 0.9 else channels) + 1))
    parts = int(rng.integers(1, 8))
    mean = rng.dirichlet(np.full(channels, 0.3), parts).T @ rng.gamma(0.7, float(rng.choice([5, 100, 5000])), (parts, samples))
    v = rng.poisson(mean).astype(float)
    floor = bool(rng.random() < 0.7)
    return np.maximum(v, 1e-4) if floor else v, rank, floor


def run(case):
    v, rank, floor = make_case(case)
    starts = {}
    for method in ("nndsvd", "nndsvda", "nndsvdar", "nndsvd_min"):
        if method == "nndsvd_min" and not v.any():
            continue  # np.min of an empty array
        generator = np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence(case)))
        self = types.SimpleNamespace(_V=v[None].view(Tensor), _rank=rank, _generator=generator, _tensor_type=None)
        w, h = nmf.NMF._initialise_wh(self, method)
        starts[method] = [np.asarray(w)[0].tolist(), np.asarray(h)[0].tolist()]
    return dict(case=case, floor=floor, v=v.tolist(), rank=rank, starts=starts)


if __name__ == "__main__":
    with gzip.GzipFile(target, "wb", mtime=0) as out:
        for argument in sys.argv[3:]:
            begin, _, end = argument.partition(":")
            for number in range(int(begin), int(end or int(begin) + 1)):
                out.write((json.dumps(run(number), separators=(",", ":")) + "\n").encode())
