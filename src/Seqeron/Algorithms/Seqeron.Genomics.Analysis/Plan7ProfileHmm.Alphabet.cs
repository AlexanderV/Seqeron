namespace Seqeron.Genomics.Analysis;

// The digital alphabet of a profile (easel esl_alphabet.c create_amino / create_dna) and the null background of p7_bg_Create: the amino-acid frequencies
// of p7_AminoFrequencies, uniform 1/4 for nucleotides.
public sealed partial class Plan7ProfileHmm
{
    /// <summary>The residue alphabet of the profile (<c>ALPH</c> line): <c>amino</c>, <c>DNA</c> or <c>RNA</c>.</summary>
    public string Alphabet => _abc.Name;

    private sealed class HmmerAlphabet
    {
        private readonly int[] _index; // letter A..Z -> generic code, -1 = not in the alphabet

        private HmmerAlphabet(string name, string canonical, string degenerate, string[] members, string oneMember, string[] oneMembers, double[] background)
        {
            Name = name;
            Canonical = canonical;
            K = canonical.Length;
            Background = background;
            BackgroundLn = Array.ConvertAll(background, Math.Log);
            DegenMembers = Array.ConvertAll(members, Codes);
            SseDegenMembers = [.. DegenMembers, .. Array.ConvertAll(oneMembers, Codes)];
            Symbols = canonical + degenerate + oneMember;
            _index = new int[26];
            Array.Fill(_index, -1);
            for (int i = 0; i < Symbols.Length; i++) _index[Symbols[i] - 'A'] = i;

            int[] Codes(string s) => s.Select(c => canonical.IndexOf(c)).ToArray();
        }

        public string Name { get; }
        public string Canonical { get; }

        /// <summary>Letters of the digital codes of <see cref="SseCode"/>: canonical, degenerate, one-member degeneracies.</summary>
        public string Symbols { get; }
        public int K { get; }
        public double[] Background { get; }
        public double[] BackgroundLn { get; }

        /// <summary>Members of the degenerate codes K, K+1, … of <see cref="ResidueOf"/>.</summary>
        public int[][] DegenMembers { get; }

        /// <summary>The same for <see cref="SseCode"/>, which keeps the one-member degeneracies of the amino alphabet (O = K, U = C) apart.</summary>
        public int[][] SseDegenMembers { get; }

        public bool IsAmino => K == 20;

        /// <summary>Letter shown for a character outside the alphabet.</summary>
        public char Unknown => IsAmino ? 'X' : 'N';

        /// <summary>The alphabet of an <c>ALPH</c> value, or <c>null</c> when it is not supported.</summary>
        public static HmmerAlphabet? Parse(string name, bool allowNucleotide)
        {
            if (name.Equals("amino", StringComparison.OrdinalIgnoreCase)) return Amino;
            if (!allowNucleotide) return null;
            if (name.Equals("DNA", StringComparison.OrdinalIgnoreCase)) return Dna;
            return name.Equals("RNA", StringComparison.OrdinalIgnoreCase) ? Rna : null;
        }

        /// <summary>
        /// Code of a residue letter: 0..K−1, then the degenerate codes; <see cref="NonResidue"/> for <c>*</c>, −1 for any other character. In the generic path
        /// selenocysteine U is scored as C and pyrrolysine O as K (the expected score and the averaged null2 odds of a one-member degeneracy are those of the
        /// member). DNA reads U as T, X as N and I as A (<c>create_dna</c>).
        /// </summary>
        public int ResidueOf(char c)
        {
            if (c == '*') return NonResidue;
            char u = SequenceCase.ToUpperAscii(c);
            if (u is < 'A' or > 'Z') return -1;
            if (IsAmino)
            {
                if (u == 'U') u = 'C';
                else if (u == 'O') u = 'K';
            }
            else if (u == 'U') u = 'T';
            else if (u == 'X') u = 'N';
            else if (u == 'I') u = 'A';
            return _index[u - 'A'];
        }

        /// <summary><see cref="ResidueOf"/> with O and U kept apart (codes 24 and 25 of the amino alphabet).</summary>
        public int SseCode(char c)
            => IsAmino && c is 'O' or 'o' or 'U' or 'u' ? _index[SequenceCase.ToUpperAscii(c) - 'A'] : ResidueOf(c);

        // Easel esl_alphabet.c create_amino "ACDEFGHIKLMNPQRSTVWY-BJZOUX*~": B = D|N, J = I|L, Z = Q|E, X = any, O = K, U = C.
        public static HmmerAlphabet Amino { get; } = new(
            "amino", AminoAlphabet, "BJZX", ["DN", "IL", "EQ", AminoAlphabet], "OU", ["K", "C"], HmmerAminoBackground);

        // create_dna "ACGT-RYMKSWHBVDN*~"
        public static HmmerAlphabet Dna { get; } = Nucleotide("DNA");
        public static HmmerAlphabet Rna { get; } = Nucleotide("RNA");

        private static HmmerAlphabet Nucleotide(string name) => new(
            name, "ACGT", "RYMKSWHBVDN", ["AG", "CT", "AC", "GT", "CG", "AT", "ACT", "CGT", "ACG", "AGT", "ACGT"], "", [], [0.25, 0.25, 0.25, 0.25]);
    }
}
