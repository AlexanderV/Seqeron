using System.Text;

namespace Seqeron.Genomics.Tests;

/// <summary>Deterministic generators shared by the B11 (Annotation / Splicing) heavy-tier classes (Fuzzing / Properties / Metamorphic).</summary>
internal static class B11HeavyData
{
    public static string Dna(Random r, int min, int max, string alphabet = "ACGT")
    {
        int n = r.Next(min, max + 1);
        var c = new char[n];
        for (int i = 0; i < n; i++) c[i] = alphabet[r.Next(alphabet.Length)];
        return new string(c);
    }

    public static string Rc(string s) => DnaSequence.GetReverseComplementString(s);

    public static string ToRna(string dna) => dna.Replace('T', 'U').Replace('t', 'u');

    public static string MixCase(Random r, string s) =>
        new(s.Select(ch => r.Next(2) == 0 ? char.ToLowerInvariant(ch) : ch).ToArray());

    /// <summary>Random coding-like transcript: UTR + ATG + sense codons (no stop) + stop + UTR; GC-rich codons.</summary>
    public static (string Transcript, string Cds) CodingTranscript(Random r, int minCodons = 40, int maxCodons = 120)
    {
        string[] stops = { "TAA", "TAG", "TGA" };
        var cds = new StringBuilder("ATG");
        int n = r.Next(minCodons, maxCodons + 1);
        for (int i = 0; i < n; i++)
        {
            string codon;
            do codon = Dna(r, 3, 3, "GGCCACGT"); while (stops.Contains(codon));
            cds.Append(codon);
        }
        cds.Append(stops[r.Next(3)]);
        string c = cds.ToString();
        return (Dna(r, 10, 40) + c + Dna(r, 10, 40), c);
    }

    public static string NoncodingTranscript(Random r, int min = 150, int max = 450) => Dna(r, min, max, "AATTTCGA");

    /// <summary>Sequence rich in splice signals: exons, GT..AG introns with polypyrimidine tract and branch point.</summary>
    public static string SplicedGene(Random r, int introns)
    {
        var sb = new StringBuilder(Dna(r, 40, 90));
        for (int i = 0; i < introns; i++)
        {
            sb.Append("CAG").Append("GTAAGT").Append(Dna(r, 20, 60)).Append("CTAAC").Append(Dna(r, 6, 15, "CTTT"))
              .Append(Dna(r, 6, 12, "CTCT")).Append("TTTCAG").Append("G").Append(Dna(r, 40, 120));
        }
        return sb.ToString();
    }
}
