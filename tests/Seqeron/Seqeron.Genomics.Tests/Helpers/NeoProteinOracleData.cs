using System.Collections.Concurrent;
using System.Globalization;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Helpers;

/// <summary>
/// NEO-PROTEIN-001 corpus reader and fixtures (research-grade, alpha, not for clinical or diagnostic use).
/// Typed access to the oracle corpora under TestData/NeoProteinOracle/ (varcode 15.14.1 + pyensembl 2.47.0 on the
/// Ensembl 116 model of BRAF, KRAS, TP53, HBA2 plus the synthetic SYN1/SYN2/SYN3 transcripts; produced by
/// tools/review/oracles/B30/neo_protein_oracle.py, independent of the C# code), loaded through <see cref="OracleData"/>.
/// Also builds the fetch delegate over the stored genome slices, GFF3 conversions of the corpus GTF lines, synthetic
/// GTF lines and the strand mirror of a transcript. Nothing here computes an expected value from the code under test.
/// </summary>
internal static class NeoProteinOracleData
{
    internal const string ModelFile = "neo_protein_model.jsonl";
    internal const string GenomeFile = "neo_protein_genome.jsonl";
    internal const string VariantsFile = "neo_protein_variants.jsonl";
    internal const string SweepFile = "neo_protein_sweep.jsonl";

    /// <summary>One transcript row of the model corpus (GTF lines, Ensembl cDNA and peptide).</summary>
    internal sealed record TranscriptRow(
        string Transcript,
        string Gene,
        string Contig,
        char Strand,
        bool Synthetic,
        string Cdna,
        string Protein,
        int ProteinLength,
        int CdsWithStopLength,
        int ThreePrimeUtrLength,
        IReadOnlyList<string> GtfLines);

    /// <summary>Forward-strand genome slice, 1-based inclusive.</summary>
    internal sealed record GenomeSlice(string Contig, int Start, int End, string Seq);

    /// <summary>One k-mer window of the corpus (mutant, wild type, 1-based start).</summary>
    internal sealed record SpanWindow(string Mut, string Wt, int Start1);

    /// <summary>One pVACtools window of the corpus.</summary>
    internal sealed record PvacWindow(int K, string MutWindow, string WtWindow, int Offset, int WtWindowStart1);

    /// <summary>One variant row of the variants or sweep corpus (VCF alleles on the plus strand).</summary>
    internal sealed record VariantRow(
        string Id,
        string Group,
        string Gene,
        string Contig,
        int Pos,
        string Ref,
        string Alt,
        string Status,
        string HgvsP,
        string HgvsP1,
        int? ProteinPosition,
        int? ExtensionLength,
        string? MutantProtein,
        int? MutantLength,
        string? MutantSha256,
        string? StopLossTail,
        int? FirstChanged,
        int? LastChanged,
        IReadOnlyList<string> VarcodeVsSpec,
        string? VarcodeDescription,
        IReadOnlyDictionary<int, IReadOnlyList<SpanWindow>> SpanningWindows,
        IReadOnlyList<PvacWindow> PvacWindows)
    {
        internal MutantProteinStatus ExpectedStatus => Enum.Parse<MutantProteinStatus>(Status);

        internal bool IsSnv => Ref.Length == 1 && Alt.Length == 1;
    }

    private static readonly Lazy<IReadOnlyDictionary<string, TranscriptRow>> TranscriptRows = new(ReadTranscriptRows);
    private static readonly Lazy<IReadOnlyDictionary<string, List<GenomeSlice>>> GenomeSlices = new(ReadGenome);
    private static readonly Lazy<IReadOnlyList<VariantRow>> VariantRows = new(() => ReadVariantRows(VariantsFile));
    private static readonly Lazy<IReadOnlyList<VariantRow>> SweepRows = new(() => ReadVariantRows(SweepFile));
    private static readonly ConcurrentDictionary<string, TranscriptModel> Models = new();
    private static readonly ConcurrentDictionary<string, WildTypeTranscript> WildTypes = new();

    /// <summary>The seven corpus transcripts keyed by gene (BRAF, KRAS, TP53, HBA2, SYN1, SYN2, SYN3).</summary>
    internal static IReadOnlyDictionary<string, TranscriptRow> Transcripts => TranscriptRows.Value;

    /// <summary>All rows of neo_protein_variants (curated + syn_mito).</summary>
    internal static IReadOnlyList<VariantRow> Variants => VariantRows.Value;

    /// <summary>All rows of neo_protein_sweep.</summary>
    internal static IReadOnlyList<VariantRow> Sweep => SweepRows.Value;

    /// <summary>The curated rows (D2-01..D2-26, X-27.., S-*).</summary>
    internal static IEnumerable<VariantRow> Curated => Variants.Where(r => r.Group == "curated");

    /// <summary>The mitochondrial table-2 rows (every SNV of the SYN3 CDS).</summary>
    internal static IEnumerable<VariantRow> SynMito => Variants.Where(r => r.Group == "syn_mito");

    /// <summary>Returns the curated row with the given id (for example D2-01).</summary>
    internal static VariantRow Row(string id) => Variants.Single(r => r.Id == id);

    // ------------------------------------------------------------------------------------------ genome / fetch

    /// <summary>
    /// Fetch delegate over the stored genome slices (1-based inclusive, forward strand). It throws when the interval is
    /// not inside one stored slice, exactly as the contract of the builder's fetch delegate requires.
    /// </summary>
    internal static string Fetch(string contig, int start, int end)
    {
        if (start <= end && GenomeSlices.Value.TryGetValue(contig, out var slices))
        {
            foreach (var s in slices)
            {
                if (start >= s.Start && end <= s.End)
                    return s.Seq.Substring(start - s.Start, end - start + 1);
            }
        }

        throw new ArgumentOutOfRangeException(nameof(start), $"Interval {contig}:{start}-{end} is not available in the stored genome slices.");
    }

    /// <summary>Same as <see cref="Fetch"/> but returns lower-case bases (input robustness, A10 / C5).</summary>
    internal static string FetchLowerCase(string contig, int start, int end) =>
        Fetch(contig, start, end).ToLowerInvariant();

    /// <summary>Builds a fetch delegate over one in-memory forward-strand contig sequence (1-based inclusive).</summary>
    internal static Func<string, int, int, string> FetchFrom(string contig, string sequence) =>
        (c, start, end) =>
        {
            if (c == contig && start >= 1 && start <= end && end <= sequence.Length)
                return sequence.Substring(start - 1, end - start + 1);
            throw new ArgumentOutOfRangeException(nameof(start), $"Interval {c}:{start}-{end} is not available.");
        };

    /// <summary>The full stored sequence of a whole-contig slice (the synthetic contigs SYN1, SYN2, MT).</summary>
    internal static string WholeContig(string contig) => GenomeSlices.Value[contig].Single().Seq;

    /// <summary>Forward-strand reference string and its start for a contig, N where no slice is stored (for PredictFunctionalImpact).</summary>
    internal static (string Reference, int Start) ReferenceWindow(string contig)
    {
        var slices = GenomeSlices.Value[contig];
        int lo = slices.Min(s => s.Start);
        int hi = slices.Max(s => s.End);
        var chars = new char[hi - lo + 1];
        Array.Fill(chars, 'N');
        foreach (var s in slices)
            s.Seq.CopyTo(0, chars, s.Start - lo, s.Seq.Length);
        return (new string(chars), lo);
    }

    // ------------------------------------------------------------------------------------------ models

    /// <summary>The corpus GTF lines of a gene as one GTF document.</summary>
    internal static string Gtf(string gene) => string.Join('\n', Transcripts[gene].GtfLines) + "\n";

    /// <summary>Loads the corpus GTF of a gene through the builder (cached).</summary>
    internal static TranscriptModel Model(string gene) =>
        Models.GetOrAdd(gene, g =>
        {
            var row = Transcripts[g];
            var records = GffParser.Parse(Gtf(g), GffParser.GffFormat.GTF);
            return MutantProteinBuilder.LoadTranscripts(records).Single(m => m.Transcript.TranscriptId == row.Transcript);
        });

    /// <summary>Wild type of a corpus gene built from the stored genome slices (cached; default genetic code).</summary>
    internal static WildTypeTranscript WildType(string gene) =>
        WildTypes.GetOrAdd(gene, g => MutantProteinBuilder.BuildWildType(Model(g), Fetch));

    /// <summary>Converts a corpus row into the variant type of the annotator (SNV or MNV).</summary>
    internal static VariantAnnotator.Variant ToVariant(VariantRow r) => ToVariant(r.Contig, r.Pos, r.Ref, r.Alt);

    /// <summary>Builds a variant (SNV when both alleles have length 1, MNV otherwise).</summary>
    internal static VariantAnnotator.Variant ToVariant(string contig, int pos, string reference, string alternate) =>
        new(contig, pos, reference, alternate,
            reference.Length == 1 && alternate.Length == 1 ? VariantAnnotator.VariantType.SNV : VariantAnnotator.VariantType.MNV);

    /// <summary>Applies a corpus row on the cached corpus model + wild type.</summary>
    internal static MutantProteinResult Apply(VariantRow r, GeneticCode? code = null) =>
        MutantProteinBuilder.ApplyVariant(ToVariant(r), Model(r.Gene), WildType(r.Gene), code);

    /// <summary>SHA-256 (lower-case hex) of the UTF-8 bytes of a protein string, as stored in the sweep corpus.</summary>
    internal static string Sha256Hex(string s) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(s))).ToLowerInvariant();

    /// <summary>
    /// Compares a result against a corpus row on every stored field (status, protein position, both HGVS strings, extension
    /// length, mutant protein or its length + SHA-256, stop-loss tail, wild-type protein). Returns one message per mismatch.
    /// </summary>
    internal static List<string> Mismatches(VariantRow row, MutantProteinResult result)
    {
        var diffs = new List<string>();
        void Check(string field, object? expected, object? actual)
        {
            if (!Equals(expected, actual))
                diffs.Add($"{row.Id} {field}: expected '{expected}', got '{actual}'");
        }

        Check("Status", row.ExpectedStatus, result.Status);
        Check("ProteinPosition", row.ProteinPosition, result.ProteinPosition);
        Check("HgvsProtein", row.HgvsP, result.HgvsProtein);
        Check("HgvsProteinOneLetter", row.HgvsP1, result.HgvsProteinOneLetter);
        Check("ExtensionLength", row.ExtensionLength, result.ExtensionLength);
        Check("WildTypeProtein", Transcripts[row.Gene].Protein, result.WildTypeProtein);

        if (row.MutantLength is null)
        {
            Check("MutantProtein(null)", null, result.MutantProtein);
        }
        else if (result.MutantProtein is null)
        {
            diffs.Add($"{row.Id} MutantProtein: expected length {row.MutantLength}, got null");
        }
        else
        {
            if (row.MutantProtein is not null)
                Check("MutantProtein", row.MutantProtein, result.MutantProtein);
            Check("MutantProtein.Length", row.MutantLength, result.MutantProtein.Length);
            if (row.MutantSha256 is not null)
                Check("MutantProtein.Sha256", row.MutantSha256, Sha256Hex(result.MutantProtein));
            if (row.StopLossTail is not null)
                Check("StopLossTail", row.StopLossTail, result.MutantProtein.Substring(Transcripts[row.Gene].ProteinLength));
        }

        return diffs;
    }

    // ------------------------------------------------------------------------------------------ sequence utilities

    /// <summary>Reverse complement of an upper-case DNA string (A, C, G, T, N).</summary>
    internal static string ReverseComplement(string dna)
    {
        var chars = new char[dna.Length];
        for (int i = 0; i < dna.Length; i++)
        {
            chars[dna.Length - 1 - i] = dna[i] switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => 'N',
            };
        }

        return new string(chars);
    }

    // ------------------------------------------------------------------------------------------ GTF / GFF3 text

    private static readonly Regex AttributePattern = new("(\\w+) \"([^\"]*)\"", RegexOptions.Compiled, TimeSpan.FromSeconds(5));

    private static Dictionary<string, string> GtfAttributes(string column9)
    {
        var d = new Dictionary<string, string>();
        foreach (Match m in AttributePattern.Matches(column9))
            d.TryAdd(m.Groups[1].Value, m.Groups[2].Value);
        return d;
    }

    /// <summary>
    /// Converts the GTF lines of a transcript into GFF3 text as the specification describes it: gene -> transcript -> exon/CDS
    /// linked by <c>Parent=</c>, the stop codon INSIDE the last CDS feature (GFF3 v1.26 canonical gene, note 5), no
    /// start_codon / stop_codon / UTR features (implied by exon + CDS).
    /// </summary>
    internal static string ToGff3(IEnumerable<string> gtfLines)
    {
        var parsed = gtfLines.Select(l => l.Split('\t')).ToList();
        var stops = parsed.Where(f => f[2] == "stop_codon").Select(f => (Start: int.Parse(f[3], CultureInfo.InvariantCulture), End: int.Parse(f[4], CultureInfo.InvariantCulture))).ToList();
        var sb = new StringBuilder("##gff-version 3\n");
        foreach (var f in parsed)
        {
            var a = GtfAttributes(f[8]);
            int start = int.Parse(f[3], CultureInfo.InvariantCulture), end = int.Parse(f[4], CultureInfo.InvariantCulture);
            string attrs;
            switch (f[2])
            {
                case "gene":
                    attrs = $"ID={a["gene_id"]};Name={a.GetValueOrDefault("gene_name", a["gene_id"])}";
                    break;
                case "transcript":
                    attrs = $"ID={a["transcript_id"]};Parent={a["gene_id"]};Name={a.GetValueOrDefault("transcript_name", a["transcript_id"])}";
                    break;
                case "exon":
                    attrs = $"Parent={a["transcript_id"]}";
                    break;
                case "CDS":
                    foreach (var s in stops)
                    {
                        if (f[6] == "+" && end == s.Start - 1) end = s.End;
                        else if (f[6] == "-" && start == s.End + 1) start = s.Start;
                    }

                    attrs = $"Parent={a["transcript_id"]}";
                    break;
                default:
                    continue;
            }

            sb.Append(f[0]).Append('\t').Append(f[1]).Append('\t').Append(f[2]).Append('\t')
              .Append(start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(end.ToString(CultureInfo.InvariantCulture)).Append('\t')
              .Append(f[5]).Append('\t').Append(f[6]).Append('\t').Append(f[7]).Append('\t').Append(attrs).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>One GTF line (Ensembl-style attributes) for a synthetic transcript.</summary>
    internal static string GtfLine(string contig, string type, int start, int end, char strand, string tid,
        string? phase = null, string? tsl = null, params string[] tags)
    {
        var attrs = new StringBuilder($"gene_id \"G_{tid}\"; ");
        if (type != "gene")
            attrs.Append($"transcript_id \"{tid}\"; ");
        attrs.Append($"gene_name \"GN_{tid}\"; gene_biotype \"protein_coding\";");
        if (type != "gene")
        {
            attrs.Append(" transcript_biotype \"protein_coding\";");
            if (tsl is not null)
                attrs.Append($" transcript_support_level \"{tsl}\";");
            foreach (var t in tags)
                attrs.Append($" tag \"{t}\";");
        }

        return string.Join('\t', contig, "synthetic", type,
            start.ToString(CultureInfo.InvariantCulture), end.ToString(CultureInfo.InvariantCulture),
            ".", strand.ToString(), phase ?? ".", attrs.ToString());
    }

    /// <summary>
    /// GTF document of one synthetic transcript: transcript + exon (+ CDS parts with phase, start_codon, stop_codon).
    /// <paramref name="cds"/> entries are (start, end, phase) in genomic coordinates.
    /// </summary>
    internal static string SyntheticGtf(string contig, string tid, char strand, (int Start, int End) transcript,
        IEnumerable<(int Start, int End)> exons, IEnumerable<(int Start, int End, int Phase)> cds,
        (int Start, int End)? startCodon, (int Start, int End)? stopCodon, string? tsl = null, params string[] tags)
    {
        var lines = new List<string>
        {
            GtfLine(contig, "gene", transcript.Start, transcript.End, strand, tid),
            GtfLine(contig, "transcript", transcript.Start, transcript.End, strand, tid, null, tsl, tags),
        };
        lines.AddRange(exons.Select(e => GtfLine(contig, "exon", e.Start, e.End, strand, tid, null, tsl, tags)));
        lines.AddRange(cds.Select(c => GtfLine(contig, "CDS", c.Start, c.End, strand, tid, c.Phase.ToString(CultureInfo.InvariantCulture), tsl, tags)));
        if (startCodon is { } sc)
            lines.Add(GtfLine(contig, "start_codon", sc.Start, sc.End, strand, tid, "0", tsl, tags));
        if (stopCodon is { } st)
            lines.Add(GtfLine(contig, "stop_codon", st.Start, st.End, strand, tid, "0", tsl, tags));
        return string.Join('\n', lines) + "\n";
    }

    /// <summary>Loads the only transcript of a GTF document through the builder.</summary>
    internal static TranscriptModel LoadSingle(string gtf) =>
        MutantProteinBuilder.LoadTranscripts(GffParser.Parse(gtf, GffParser.GffFormat.GTF)).Single();

    /// <summary>
    /// Mirror image of a whole-contig corpus transcript: the contig is reverse-complemented, every feature is reflected
    /// (<c>start' = L + 1 - end</c>, <c>end' = L + 1 - start</c>), the strand flips and the phase (relative to the 5' end of the
    /// feature in transcript sense) is unchanged. Returns the GTF text and the fetch delegate of the mirrored contig.
    /// </summary>
    internal static (string Gtf, Func<string, int, int, string> Fetch, int Length) Mirror(string gene, string mirrorContig)
    {
        var row = Transcripts[gene];
        string contigSeq = WholeContig(row.Contig);
        int length = contigSeq.Length;
        var lines = new List<string>();
        foreach (var l in row.GtfLines)
        {
            var f = l.Split('\t');
            int s = int.Parse(f[3], CultureInfo.InvariantCulture), e = int.Parse(f[4], CultureInfo.InvariantCulture);
            f[0] = mirrorContig;
            f[3] = (length + 1 - e).ToString(CultureInfo.InvariantCulture);
            f[4] = (length + 1 - s).ToString(CultureInfo.InvariantCulture);
            f[6] = f[6] == "+" ? "-" : "+";
            lines.Add(string.Join('\t', f));
        }

        return (string.Join('\n', lines) + "\n", FetchFrom(mirrorContig, ReverseComplement(contigSeq)), length);
    }

    // ------------------------------------------------------------------------------------------ readers

    private static IReadOnlyDictionary<string, TranscriptRow> ReadTranscriptRows()
    {
        var result = new Dictionary<string, TranscriptRow>();
        foreach (var e in OracleData.ReadRows(ModelFile))
        {
            if (e.TryGetProperty("row", out var kind) && kind.GetString() == "provenance")
                continue;
            string gene = e.GetProperty("gene").GetString()!;
            result[gene] = new TranscriptRow(
                e.GetProperty("transcript").GetString()!,
                gene,
                e.GetProperty("contig").GetString()!,
                e.GetProperty("strand").GetString()![0],
                e.GetProperty("synthetic").GetBoolean(),
                e.GetProperty("cdna").GetString()!,
                e.GetProperty("protein").GetString()!,
                e.GetProperty("protein_length").GetInt32(),
                e.GetProperty("cds_with_stop_length").GetInt32(),
                e.GetProperty("three_prime_utr_length").GetInt32(),
                e.GetProperty("gtf_lines").EnumerateArray().Select(x => x.GetString()!).ToList());
        }

        return result;
    }

    private static IReadOnlyDictionary<string, List<GenomeSlice>> ReadGenome()
    {
        var result = new Dictionary<string, List<GenomeSlice>>();
        foreach (var e in OracleData.ReadRows(GenomeFile))
        {
            var slice = new GenomeSlice(
                e.GetProperty("contig").GetString()!,
                e.GetProperty("start").GetInt32(),
                e.GetProperty("end").GetInt32(),
                e.GetProperty("seq").GetString()!);
            if (!result.TryGetValue(slice.Contig, out var list))
                result[slice.Contig] = list = new List<GenomeSlice>();
            list.Add(slice);
        }

        return result;
    }

    private static string? Str(JsonElement e, string name) =>
        e.TryGetProperty(name, out var p) && p.ValueKind == JsonValueKind.String ? p.GetString() : null;

    private static int? Int(JsonElement e, string name) =>
        e.TryGetProperty(name, out var p) && p.ValueKind == JsonValueKind.Number ? p.GetInt32() : null;

    private static IReadOnlyList<VariantRow> ReadVariantRows(string file)
    {
        var rows = new List<VariantRow>();
        foreach (var e in OracleData.ReadRows(file))
        {
            var spans = new Dictionary<int, IReadOnlyList<SpanWindow>>();
            if (e.TryGetProperty("spanning_windows", out var sw) && sw.ValueKind == JsonValueKind.Object)
            {
                foreach (var kv in sw.EnumerateObject())
                {
                    spans[int.Parse(kv.Name, CultureInfo.InvariantCulture)] = kv.Value.EnumerateArray()
                        .Select(w => new SpanWindow(w.GetProperty("mut").GetString()!, w.GetProperty("wt").GetString()!, w.GetProperty("start1").GetInt32()))
                        .ToList();
                }
            }

            var pvac = new List<PvacWindow>();
            if (e.TryGetProperty("pvac_windows", out var pw) && pw.ValueKind == JsonValueKind.Array)
            {
                pvac.AddRange(pw.EnumerateArray().Select(w => new PvacWindow(
                    w.GetProperty("k").GetInt32(),
                    w.GetProperty("mut_window").GetString()!,
                    w.GetProperty("wt_window").GetString()!,
                    w.GetProperty("offset").GetInt32(),
                    w.GetProperty("wt_window_start1").GetInt32())));
            }

            var vs = new List<string>();
            if (e.TryGetProperty("varcode_vs_spec", out var v) && v.ValueKind == JsonValueKind.Array)
                vs.AddRange(v.EnumerateArray().Select(x => x.GetString()!));

            string? mutant = Str(e, "mutant_protein");
            rows.Add(new VariantRow(
                e.GetProperty("id").GetString()!,
                e.GetProperty("group").GetString()!,
                e.GetProperty("gene").GetString()!,
                e.GetProperty("contig").GetString()!,
                e.GetProperty("pos").GetInt32(),
                e.GetProperty("ref").GetString()!,
                e.GetProperty("alt").GetString()!,
                e.GetProperty("status").GetString()!,
                e.GetProperty("hgvs_p").GetString()!,
                e.GetProperty("hgvs_p1").GetString()!,
                Int(e, "protein_position"),
                Int(e, "extension_length"),
                mutant,
                Int(e, "mutant_length") ?? mutant?.Length,
                Str(e, "mutant_sha256"),
                Str(e, "stop_loss_tail"),
                Int(e, "first_changed"),
                Int(e, "last_changed"),
                vs,
                Str(e, "varcode_description"),
                spans,
                pvac));
        }

        return rows;
    }
}
