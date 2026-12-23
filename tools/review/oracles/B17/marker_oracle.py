#!/usr/bin/env python3
"""META-BIN-001 marker QC: reference values of HMMER (pyhmmer) `hmmsearch --cut_ga` for the bundled Pfam markers.

`pip install pyhmmer`; `python3 -I tools/review/oracles/B17/marker_oracle.py` from the repo root. Prints, for the two
true-positive proteins and truncated / mutated variants, every bundled profile with a reported domain: sequence
score, domain score and aligned coordinates (CheckM then requires (ali_to - ali_from) / M >= 0.3).
"""
import glob, os, pyhmmer

PROTEINS = {
    "uS8": "MSMQDPIADMLTRIRNGQAANKAAVTMPSSKLKVAIANVLKEEGFIEDFKVEGDTKPELELTLKYFQGKAVVESIQRVSRPGLRIYKRKDELPKVMAGLGIAVVSTSKGVMTDRAARQAGLGGEIICYVA",
    "GrpE": "MSSKEQKTPEGQAPEEIIMDQHEEIEAVEPEASAEQVDPRDEKVANLEAQLAEAQTRERDGILRVKAEMENLRRRTELDIEKAHKFALEKFINELLPVIDSLDRALEVADKANPDMSAMVEGIELTLKSMLDVVRKFGVEVIAETNVPLDPNVHQAIAMVESDDVAPGNVLGIMQKGYTLNGRTIRAAMVTVAKAKA",
}
PROTEINS["uS8_fragment30"] = PROTEINS["uS8"][:30]
PROTEINS["uS8_fragment70"] = PROTEINS["uS8"][:70]


def main():
    alphabet = pyhmmer.easel.Alphabet.amino()
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../.."))
    resources = os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Resources")
    names = list(PROTEINS)
    targets = pyhmmer.easel.DigitalSequenceBlock(alphabet, [
        pyhmmer.easel.TextSequence(name=n.encode(), sequence=PROTEINS[n]).digitize(alphabet) for n in names])
    for path in sorted(glob.glob(resources + "/*.hmm")):
        with pyhmmer.plan7.HMMFile(path) as f:
            hmm = f.read()
        hits = pyhmmer.plan7.Pipeline(alphabet, bit_cutoffs="gathering").search_hmm(hmm, targets)
        for hit in hits:
            if not hit.reported:
                continue
            for d in hit.domains.reported:
                a = d.alignment
                name = hit.name if isinstance(hit.name, str) else hit.name.decode()
                print(os.path.basename(path)[:7], name, round(hit.score, 2), round(d.score, 2),
                      a.target_from, a.target_to, hmm.M)


if __name__ == "__main__":
    main()
