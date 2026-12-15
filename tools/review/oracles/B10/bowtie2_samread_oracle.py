"""R8-WP2 (F742): Bowtie 2 v2.5.4 AlnSinkWrap::sameRead / Read::same (aln_sink.cpp l.534-576, read.h l.179-201) and AlnSinkWrap::nextRead (aln_sink.cpp l.585-621) read as TEXT.

Transcription:
  Read::same(seq1, qual1, seq2, qual2, qualitiesMatter): lengths differ -> false; any base differs -> false; if qualitiesMatter: lengths of the quality strings differ or any
    quality differs -> false; else true.
  AlnSinkWrap::sameRead(rd1, rd2, qualitiesMatter): compares mate 1 and mate 2 with Read::same against the previous read pair (rd1_/rd2_).
  AlnSinkWrap::nextRead(...) : stores rd1_/rd2_, clears the per-read state and `return 0` (the comment promises "the first stage to run" after an identical read, but sameRead is
    never called). Both callers (bt2_search.cpp multiseedSearchWorker l.3241 and the exact-end-to-end worker l.4336) ignore the return value.
So the stage returned for every read is 0 whatever same_read says: a read identical to its predecessor (also with --ignore-quals => qualitiesMatter == false) is searched again from the start.

usage: python bowtie2_samread_oracle.py [N]   -> prints a summary of N (default 130) read pairs: predicate value and the stage nextRead returns (always 0).
"""
import random
import sys


def read_same(seq1, qual1, seq2, qual2, qualities_matter):
    if len(seq1) != len(seq2): return False
    for a, b in zip(seq1, seq2):
        if a != b: return False
    if qualities_matter:
        if len(qual1) != len(qual2): return False
        for a, b in zip(qual1, qual2):
            if a != b: return False
    return True


def same_read(prev, new, qualities_matter):
    """prev/new = (mate1, mate2) with mate = (seq, qual) or None."""
    if prev is None or (prev[0] is None and prev[1] is None): return False
    if (prev[0] is None) != (new[0] is None) or (prev[1] is None) != (new[1] is None): return False
    m1 = new[0] is None and prev[0] is None
    if not m1: m1 = read_same(new[0][0], new[0][1], prev[0][0], prev[0][1], qualities_matter)
    if not m1: return False
    m2 = new[1] is None and prev[1] is None
    if not m2: m2 = read_same(new[1][0], new[1][1], prev[1][0], prev[1][1], qualities_matter)
    return m2


def next_read(prev, new, qualities_matter):
    return 0     # `return 0;` -- sameRead() is not consulted


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 130
    rng = random.Random(20261301)
    cnt = {"same": 0, "diff": 0}
    prev = None
    for i in range(n):
        L = rng.choice([20, 36, 50])
        seq = "".join(rng.choice("ACGT") for _ in range(L))
        q = "".join(chr(33 + rng.randrange(2, 41)) for _ in range(L))
        paired = rng.random() < 0.4
        new = ((seq, q), ((seq[::-1]), q) if paired else None)
        if prev is not None and rng.random() < 0.5:
            new = (prev[0], prev[1])
            if rng.random() < 0.5 and new[0] is not None:
                new = (((new[0][0]), "".join(chr(33 + rng.randrange(2, 41)) for _ in range(len(new[0][1])))), new[1])
        for qm in (True, False):
            same = same_read(prev, new, qm)
            cnt["same" if same else "diff"] += 1
            assert next_read(prev, new, qm) == 0
        prev = new
    print(n, "read pairs x 2 policies; sameRead true/false:", cnt, "; nextRead stage = 0 for all")
