"""Reference values of the B17 duplication-sweep tests (python3 -I).

fmix64: the finaliser of MurmurHash3 (Appleby, MurmurHash3.cpp), ported here independently.
Reverse complement: Biopython Seq.reverse_complement.
"""
from Bio.Seq import Seq

M = (1 << 64) - 1


def fmix64(k):
    k ^= k >> 33
    k = (k * 0xff51afd7ed558ccd) & M
    k ^= k >> 33
    k = (k * 0xc4ceb9fe1a85ec53) & M
    return k ^ (k >> 33)


for key in (0, 1, 0x0123456789ABCDEF, M):
    print(f"fmix64({key:#018x}) = {fmix64(key):#018x}")
print("reverse_complement(AC-GTN) =", Seq("AC-GTN").reverse_complement())
print("U+017F upper (Unicode, what an invariant-culture upper case does):", "\u017f".upper())
