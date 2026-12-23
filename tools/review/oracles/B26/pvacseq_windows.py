"""ONCO-NEO-001 oracle: pVACseq missense peptide windows (what `OncologyAnalyzer.GenerateNeoantigenPeptides` reproduces).

Independent of the C# code. A minimal, faithful, line-by-line copy of the missense path of pVACtools'
`FastaGenerator.execute` plus the two reporting steps that decide which k-mers survive. Nothing else of
pVACtools is used (no proximal variants, no frameshift / in-frame indel / `downstream_sequence_length`: those
belong to NEO-FRAMESHIFT-001 / NEO-INFRAME-001).

Source read (raw.githubusercontent.com, griffithlab/pVACtools `master`, fetched 2026-12-23 with the neutral User-Agent
`Seqeron-review/1.0`); the three files are byte-identical to the PyPI wheel `pvactools-7.1.7-py3-none-any.whl`
(uploaded 2026-12-03, sha256 25c2c33cb48a0d769e402674e5dc967ddcac5774288aa8994e98dae072fd9593), so that wheel is the
citable version. (The GitHub API is not reachable from this sandbox, so no commit sha could be read.)

Mirrored lines (pvactools/lib/...):
  pipeline.py        l.277-288   one FASTA per epitope length k:  `flanking_sequence_length = epitope_length - 1`
  fasta_generator.py l.70-96     get_wildtype_subsequence  (window of 2*flank+1 residues, clamped at the protein ends)
                     l.184-209   missense: position = protein_position - 1, wildtype_amino_acid_length = 1,
                                 a '*' / 'X' in the mutant amino acid sets stop_codon_added and is cut off
                     l.254-270   mutant_subsequence = wt[:pos] + mutant + wt[pos+1:]   (stop: wt[:pos] + mutant.split('*')[0])
                     l.272-286   supported_amino_acids(): drop ONE unsupported residue at the start and ONE at the end of the
                                 wild-type and the mutant sub-sequence (separately); any unsupported residue left -> skip entry
                     l.288-292   neoepitopes = determine_neoepitopes(mutant_subsequence, k).values();
                                 all(neoepitope in wildtype_subsequence) -> variant skipped for this k
                     l.297-298   len(wildtype_subsequence) < k or len(mutant_subsequence) < k -> skipped
  run_utils.py       l.172-173   supported_amino_acids() = the 20 upper-case standard residues
                     l.175-179   determine_neoepitopes(sequence, length): every k-mer, 1-based keys
  output_parser.py   l.564-583   match_wildtype_and_mutant_entry_for_missense: the WT epitope at the SAME position
                                 (index in the trimmed sub-sequence) is the match
                     l.1031      a row is reported only if mt_epitope_seq != wt_epitope_seq

usage:
  python3 pvacseq_windows.py                  # the named cases whose expected sets the C# unit tests lock
  python3 pvacseq_windows.py --testcases      # the same cases as NUnit [TestCase] lines (pasted into the C# unit tests)
  python3 pvacseq_windows.py --dump N SEED    # N random cases (TSV) incl. repeats / non-standard residues, for the
                                              # [Explicit] C# test (env SEQERON_PVACSEQ_CASES=<file>)
Python 3 standard library only; deterministic.
"""
import random
import sys

# ---- run_utils.py l.172-179 -------------------------------------------------------------------------------------
def supported_amino_acids():
    return ["A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"]


def determine_neoepitopes(sequence, length):
    epitopes = {}
    for i in range(0, len(sequence) - length + 1):
        epitopes[i + 1] = sequence[i:i + length]
    return epitopes


# ---- fasta_generator.py l.59-96 -----------------------------------------------------------------------------------
class Gen:
    def __init__(self, flanking_sequence_length, epitope_length):
        self.flanking_sequence_length = flanking_sequence_length
        self.epitope_length = epitope_length

    def distance_from_start(self, position, string):
        return position

    def distance_from_end(self, position, string):
        return len(string) - 1 - position

    def get_wildtype_subsequence(self, position, full_wildtype_sequence, wildtype_amino_acid_length):
        peptide_sequence_length = min(2 * self.flanking_sequence_length + wildtype_amino_acid_length,
                                      len(full_wildtype_sequence))
        if self.distance_from_start(position, full_wildtype_sequence) < self.flanking_sequence_length:
            wildtype_subsequence = full_wildtype_sequence[:peptide_sequence_length]
            mutation_position = position
            window_start = 0
        elif self.distance_from_end(position, full_wildtype_sequence) < self.flanking_sequence_length:
            start_position = len(full_wildtype_sequence) - peptide_sequence_length
            wildtype_subsequence = full_wildtype_sequence[start_position:]
            mutation_position = peptide_sequence_length - self.distance_from_end(position, full_wildtype_sequence) - 1
            window_start = start_position
        else:
            start_position = position - self.flanking_sequence_length
            end_position = start_position + peptide_sequence_length
            wildtype_subsequence = full_wildtype_sequence[start_position:end_position]
            mutation_position = self.flanking_sequence_length
            window_start = start_position
        return mutation_position, wildtype_subsequence, window_start


def pvacseq_missense(wt_protein, position1, mutant_aa, k):
    """FastaGenerator.execute (missense) for one epitope length k + the report rows of output_parser.

    Returns (status, rows). status is 'ok' (the entry is written to the FASTA), or the reason it is skipped:
    'unsupported_wt', 'unsupported_mt', 'no_novel_epitope', 'too_short', 'crash:<exception>'.
    rows = list of (mt_start_protein_pos_1based, mt_epitope, wt_epitope_pvacseq, wt_epitope_same_coordinates):
    one per reported MT epitope; wt_epitope_pvacseq is what output_parser pairs (the WT epitope at the same index of
    the trimmed WT sub-sequence), wt_epitope_same_coordinates is the WT k-mer at the same protein coordinates.
    """
    g = Gen(k - 1, k)                                           # pipeline.py l.285
    wildtype_amino_acid, mutant_amino_acid = wt_protein[position1 - 1], mutant_aa
    if '*' in mutant_amino_acid:                                # fasta_generator.py l.192-199
        mutant_amino_acid = mutant_amino_acid.split('*')[0]
        stop_codon_added = True
    elif 'X' in mutant_amino_acid:
        mutant_amino_acid = mutant_amino_acid.split('X')[0]
        stop_codon_added = True
    else:
        stop_codon_added = False
    position = position1 - 1                                    # l.208
    wildtype_amino_acid_length = 1
    mutation_start_position, wildtype_subsequence, window_start = g.get_wildtype_subsequence(
        position, wt_protein, wildtype_amino_acid_length)       # l.257
    mutation_end_position = mutation_start_position + wildtype_amino_acid_length
    assert wildtype_amino_acid == wildtype_subsequence[mutation_start_position:mutation_end_position]
    if stop_codon_added:                                        # l.267-270
        mutant_subsequence = wildtype_subsequence[:mutation_start_position] + mutant_amino_acid
    else:
        mutant_subsequence = (wildtype_subsequence[:mutation_start_position] + mutant_amino_acid
                              + wildtype_subsequence[mutation_end_position:])

    # l.272-286: trim one unsupported residue at each end, then every residue must be supported.
    # `lead_*` is the number of residues cut off at the front (to map back to protein coordinates).
    supported_aas = supported_amino_acids()
    lead_wt = lead_mt = 0
    try:
        if wildtype_subsequence[0] not in supported_aas:
            wildtype_subsequence = wildtype_subsequence[1:]
            lead_wt = 1
        if wildtype_subsequence[-1] not in supported_aas:
            wildtype_subsequence = wildtype_subsequence[0:-1]
        if not all([c in supported_aas for c in wildtype_subsequence]):
            return 'unsupported_wt', []
        if mutant_subsequence[0] not in supported_aas:
            mutant_subsequence = mutant_subsequence[1:]
            lead_mt = 1
        if mutant_subsequence[-1] not in supported_aas:
            mutant_subsequence = mutant_subsequence[0:-1]
        if not all([c in supported_aas for c in mutant_subsequence]):
            return 'unsupported_mt', []
    except IndexError as e:                                     # empty sub-sequence: pVACseq raises (not reachable for k >= 8)
        return 'crash:' + type(e).__name__, []

    if g.epitope_length > 0:                                    # l.288-292
        neoepitopes = determine_neoepitopes(mutant_subsequence, g.epitope_length).values()
        if all([neoepitope in wildtype_subsequence for neoepitope in neoepitopes]):
            return 'no_novel_epitope', []
    if len(wildtype_subsequence) < g.epitope_length or len(mutant_subsequence) < g.epitope_length:   # l.297-298
        return 'too_short', []

    mt_epitopes = determine_neoepitopes(mutant_subsequence, k)
    wt_epitopes = determine_neoepitopes(wildtype_subsequence, k)
    rows = []
    for i, mt in mt_epitopes.items():                           # output_parser.py l.564-583 + l.1031
        # output_parser.py l.568-571 does `wt_results[match_position]` inside try/except -> pdb.set_trace(): pVACseq itself
        # breaks when the WT sub-sequence is shorter than the MT one (only one of the two was trimmed); 'MISSING' marks it.
        wt = wt_epitopes.get(i, 'MISSING')
        if mt == wt:
            continue
        protein_start = window_start + lead_mt + (i - 1) + 1    # 1-based protein coordinate of the MT k-mer
        same = wt_protein[protein_start - 1:protein_start - 1 + k]
        rows.append((protein_start, mt, wt, same))
    return 'ok', rows


def expected_csharp(wt_protein, position1, mutant_aa, min_len, max_len):
    """The set `GenerateNeoantigenPeptides` must return: pVACseq's reported rows whose WT epitope is the wild-type
    k-mer at the same protein coordinates (they differ only if the wild-type residue AT the mutation site is itself
    unsupported and sits at the window end, so only one of the two windows is trimmed there; see the Evidence)."""
    out = []
    for k in range(min_len, max_len + 1):
        if k > len(wt_protein):
            continue
        status, rows = pvacseq_missense(wt_protein, position1, mutant_aa, k)
        if status != 'ok':
            continue
        for (start, mt, wt, same) in rows:
            if wt != same:
                continue
            out.append((k, start, mt, wt, position1 - start))
    return out


def fmt(rows):
    return ' '.join('%d:%d:%s/%s@%d' % r for r in rows) if rows else '-'


NAMED = [
    # (label, wild-type protein, 1-based position, mutant, k range)
    ('base Y5C 8-11 (R2: 20 peptides)', 'MKTAYIAKQRSTVWLNDEFGH', 5, 'C', (8, 11)),
    ('E18K k=9 (R1)', 'MKTAYIAKQRSTVWLNDEFGH', 18, 'K', (9, 9)),
    ('repeat: k=8 dropped, k=9..13 kept', 'AGGGGGGGGAGGG', 10, 'G', (8, 13)),
    ('period-2 repeat reversion: k=8..15 dropped, k=16 kept', 'AGACACACACACACACAC', 2, 'C', (8, 16)),
    ('all A, single G reverted: nothing dropped', 'AAAAAAAAGAAAAAAAA', 9, 'A', (5, 9)),
    ('X inside the window: k dropped', 'MKTAYXAKQRSTVWLNDEFGH', 5, 'C', (8, 10)),
    ('U inside the window: k dropped', 'MKTAYIAKQRSTUWLNDEFGH', 12, 'C', (8, 9)),
    ('U at protein start, edge: trimmed', 'UKTAYIAKQRSTVWLNDEFGH', 5, 'C', (8, 8)),
    ('X at protein end, edge: trimmed', 'MKTAYIAKQRSTVWLNDEFGX', 17, 'C', (8, 8)),
    ('trailing * trimmed (k=8)', 'MKTAYIAKQRSTVWLNDEFGH*', 20, 'C', (8, 8)),
    ('two unsupported at one end: dropped', 'UUKTAYIAKQRSTVWLNDEFGH', 6, 'C', (8, 8)),
    ('lower-case residue: unsupported', 'MKTAYIAKQRSTVwLNDEFGH', 5, 'C', (8, 8)),
    ('lower-case at start (edge): trimmed', 'mKTAYIAKQRSTVWLNDEFGH', 5, 'C', (8, 8)),
    ('X at mutated residue, mutation at protein start', 'XKTAYIAKQRSTVWLNDEFGH', 1, 'C', (8, 8)),
    ('stop-gain Y5*', 'MKTAYIAKQRSTVWLNDEFGH', 5, '*', (8, 11)),
    ('stop-gain at residue 1 (pVACseq: IndexError)', 'MKTAYIAKQRSTVWLNDEFGH', 1, '*', (8, 8)),
    ("mutant 'X' (pVACseq treats as stop)", 'MKTAYIAKQRSTVWLNDEFGH', 5, 'X', (8, 8)),
]


# cases locked by the C# unit tests (TestCaseSource-style [TestCase] lines): label, protein, position, mutant, k range
TESTCASES = [
    ('RepeatDropsOnlyKEight', 'AGGGGGGGGAGGG', 10, 'G', 8, 13),
    ('Period2RepeatDropsKEightToFifteen', 'AGACACACACACACACAC', 2, 'C', 8, 16),
    ('SingleReversionInARunIsNotDropped', 'AAAAAAAAGAAAAAAAA', 9, 'A', 6, 7),
    ('XInsideWindowDropsLength', 'MKTAYXAKQRSTVWLNDEFGH', 5, 'C', 8, 10),
    ('XInsideOnlyTheLongerWindows', 'MKTAYIAKQRSTVWLNDEFGHXKA', 5, 'C', 8, 14),
    ('UInsideWindowDropsLength', 'MKTAYIAKQRSTUWLNDEFGH', 12, 'C', 8, 9),
    ('UAtProteinStartIsTrimmed', 'UKTAYIAKQRSTVWLNDEFGH', 5, 'C', 8, 8),
    ('XAtProteinEndIsTrimmed', 'MKTAYIAKQRSTVWLNDEFGX', 17, 'C', 8, 9),
    ('TrailingStopIsTrimmed', 'MKTAYIAKQRSTVWLNDEFGH*', 20, 'C', 8, 8),
    ('TrailingStopMutationAtLastResidue', 'MKTAYIAKQRSTVWLNDEFGH*', 21, 'W', 8, 8),
    ('TwoUnsupportedAtOneEndDropsLength', 'UUKTAYIAKQRSTVWLNDEFGH', 6, 'C', 8, 8),
    ('LowerCaseInsideDropsLength', 'MKTAYIAKQRSTVwLNDEFGH', 5, 'C', 8, 8),
    ('LowerCaseAtStartIsTrimmed', 'mKTAYIAKQRSTVWLNDEFGH', 5, 'C', 8, 8),
    ('UnsupportedAtBothEndsOfShortProtein', 'UMKTAYIAKU', 6, 'C', 8, 8),
    ('TrimmedWindowShorterThanK', 'UKTAYIAK', 5, 'C', 8, 8),
    ('SupportedMutantAtEdgeNextToUnsupported', 'MKTAYIAKU', 5, 'C', 8, 8),
    ('WildTypeXAtMutatedFirstResidue', 'XKTAYIAKQRSTVWLNDEFGH', 1, 'C', 8, 8),
    ('WildTypeXAtMutatedLastResidue', 'MKTAYIAKQRSTVWLNDEFGX', 21, 'C', 8, 8),
]


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == '--testcases':
        for label, wt, pos, mut, lo, hi in TESTCASES:
            print('        [TestCase("%s", %d, \'%s\', %d, %d, "%s", TestName = "%s")]' % (
                wt, pos, mut, lo, hi, fmt(expected_csharp(wt, pos, mut, lo, hi)), label))
        return
    if len(sys.argv) >= 2 and sys.argv[1] == '--dump':
        n, seed = int(sys.argv[2]), int(sys.argv[3])
        dump(n, seed)
        return
    for label, wt, pos, mut, (lo, hi) in NAMED:
        print('== %s: %s pos=%d -> %s, k=%d..%d' % (label, wt, pos, mut, lo, hi))
        for k in range(lo, hi + 1):
            st, rows = pvacseq_missense(wt, pos, mut, k)
            print('   k=%-2d %-18s %s' % (k, st, ' '.join('%d:%s/%s(same %s)' % (r[0], r[1], r[2], r[3]) for r in rows)))
        print('   C# expected:', fmt(expected_csharp(wt, pos, mut, lo, hi)))


def random_case(rng):
    mode = rng.randrange(4)
    if mode == 0:        # random 20-letter proteins (the 3000-case equivalence of the first review)
        alphabet, length = 'ACDEFGHIKLMNPQRSTVWY', rng.randint(8, 40)
    elif mode == 1:      # low-complexity repeats: the per-k variant drop is reachable
        alphabet, length = rng.choice(['AG', 'AC', 'ACG', 'AAAC']), rng.randint(8, 30)
    elif mode == 2:      # random with sprinkled unsupported residues
        alphabet, length = 'ACDEFGHIKLMNPQRSTVWYXUXU*', rng.randint(8, 30)
    else:                # repeats AND unsupported residues at the ends
        alphabet, length = rng.choice(['AG', 'ACG']) + 'X', rng.randint(8, 24)
    wt = ''.join(rng.choice(alphabet) for _ in range(length))
    if mode in (1, 3) and rng.random() < 0.5:
        unit = ''.join(rng.choice('ACG') for _ in range(rng.randint(1, 3)))
        wt = (unit * length)[:length]
    pos = rng.randint(1, length)
    std = 'ACDEFGHIKLMNPQRSTVWY' if mode in (0, 2) else 'AGC'
    choices = [c for c in std if c != wt[pos - 1]]
    if rng.random() < 0.05:
        choices = ['*']
    mut = rng.choice(choices)
    lo = rng.randint(1, 10) if rng.random() < 0.3 else rng.randint(5, 12)
    hi = lo + rng.randint(0, 7)
    return wt, pos, mut, lo, hi


def dump(n, seed):
    rng = random.Random(seed)
    print('#protein\tposition\tmutant\tminLength\tmaxLength\texpected(k:start:mutant/wildtype@offset ...)')
    for _ in range(n):
        wt, pos, mut, lo, hi = random_case(rng)
        if wt[pos - 1] == mut:
            continue
        if mut not in 'ACDEFGHIKLMNPQRSTVWY*':
            continue
        print('%s\t%d\t%s\t%d\t%d\t%s' % (wt, pos, mut, lo, hi, fmt(expected_csharp(wt, pos, mut, lo, hi))))


if __name__ == '__main__':
    main()
