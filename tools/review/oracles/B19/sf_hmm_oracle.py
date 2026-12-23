"""Independent check of suprachromosomal-family typing with the HumAS-HMMER SF monomer profiles (oracle only: the profile
file carries no licence, so it is never bundled).

Profiles: raw.githubusercontent.com/fedorrik/HumAS-HMMER_for_AnVIL/main/AS-SFs-hmmer3.0.290621.hmm

  python3 sf_hmm_oracle.py PROFILE.hmm MONOMERS.fasta     best profile of each monomer
"""
import sys

import pyhmmer

ABC = pyhmmer.easel.Alphabet.dna()


def best_profiles(hmm_path, monomers, top=3):
    hmms = list(pyhmmer.plan7.HMMFile(hmm_path))
    seqs = [pyhmmer.easel.TextSequence(name=str(i), sequence=s).digitize(ABC) for i, (_, s) in enumerate(monomers)]
    block = pyhmmer.easel.DigitalSequenceBlock(ABC, seqs)
    res = [[] for _ in monomers]
    for hits in pyhmmer.hmmsearch(hmms, block, E=1e9, domE=1e9, incE=1e9):
        q = hits.query.name
        q = q.decode() if isinstance(q, bytes) else q
        for h in hits:
            n = h.name.decode() if isinstance(h.name, bytes) else h.name
            res[int(n)].append((h.score, q))
    return [sorted(r, reverse=True)[:top] for r in res]


if __name__ == "__main__":
    from monomer_decomposition import read_fasta
    ms = read_fasta(sys.argv[2])
    for (n, _), r in zip(ms, best_profiles(sys.argv[1], ms)):
        print(n, " ".join("%s:%.1f" % (q, s) for s, q in r))
