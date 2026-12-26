using System.ComponentModel;
using System.Globalization;
using System.Text.Json.Nodes;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Mcp.Alignment.Tools;

// B09 WP106 (F398, R15-7): the text-format readers of Bio.Align (fasta, a2m, clustal, phylip, nexus, stockholm) with the full Bio.Nexus reader and the Stockholm alignment.operations, as an MCP tool.
public partial class AlignmentTools
{
    private static JsonObject BioAlignmentToJson(BioAlignment a) => new()
    {
        ["records"] = new JsonArray([.. a.Records.Select(r => (JsonNode)new JsonObject
        {
            ["id"] = r.Id, ["description"] = r.Description, ["row"] = r.Row, ["seq"] = r.Row, ["annotations"] = r.Annotations.DeepClone(), ["letter_annotations"] = r.LetterAnnotations.DeepClone(),
            ["dbxrefs"] = new JsonArray([.. r.DbXrefs.Select(x => (JsonNode)JsonValue.Create(x)!)]), ["features"] = new JsonArray(),
        })]),
        ["annotations"] = a.Annotations.DeepClone(), ["column_annotations"] = a.ColumnAnnotations.DeepClone(), ["operations"] = a.Operations,
    };

    private static JsonObject NexusToJson(BioNexus n)
    {
        static JsonArray Strings(IEnumerable<string> items) => new([.. items.Select(x => (JsonNode)JsonValue.Create(x)!)]);
        var charLabels = new JsonObject();
        foreach (var kv in n.GetCharLabels() ?? [])
            charLabels[kv.Key.ToString(CultureInfo.InvariantCulture)] = kv.Value;
        var matrix = new JsonObject();
        foreach (var kv in n.GetMatrix() ?? [])
            matrix[kv.Key] = kv.Value;
        var charSets = new JsonObject();
        foreach (var kv in n.CharSets)
            charSets[kv.Key] = new JsonArray([.. kv.Value.Select(x => (JsonNode)JsonValue.Create(x)!)]);
        var taxSets = new JsonObject();
        foreach (var kv in n.TaxSets)
            taxSets[kv.Key] = Strings(kv.Value);
        return new JsonObject
        {
            ["ntax"] = n.Ntax.ToString(CultureInfo.InvariantCulture), ["nchar"] = n.Nchar.ToString(CultureInfo.InvariantCulture), ["datatype"] = n.DataType, ["taxlabels"] = Strings(n.TaxLabels),
            ["charlabels"] = charLabels, ["matrix"] = matrix, ["charsets"] = charSets, ["taxsets"] = taxSets,
            ["trees"] = new JsonArray([.. n.Trees.Select(t => (JsonNode)new JsonObject { ["name"] = t.Name, ["plain"] = t.ToString(), ["newick"] = t.ToNexusString(plainNewick: true, plain: false) })]),
            ["unknown_blocks"] = Strings(n.UnknownBlocks.Select(b => b.Title)),
        };
    }

    [McpServerTool(Name = "parse_alignment_text", Title = "Alignment - Read fasta / a2m / clustal / phylip / nexus / stockholm alignments (Bio.Align, Bio.Nexus)", ReadOnly = true)]
    [Description("Reads the alignments of a text file as Biopython 1.88 Bio.Align.parse does: fasta, a2m (state column annotation), clustal (clustal_consensus), phylip, nexus and stockholm. Per alignment the records (id, description, printed row with '-' gaps - also under the key seq, features (empty: the Bio.Align text formats carry none), annotations, letter annotations, dbxrefs; the records array of an alignment is the recordsJson of multiple_seq_alignment as it stands, so a file read here can be written there with format gb / genbank / embl / imgt / fasta / clustal ... after the annotations that the INSDC writers need (molecule_type, topology, date, references, ...) were added), the alignment annotations (Stockholm #=GF: identifier, accession, references ...), the column annotations (Stockholm #=GC) and, for Stockholm, the operations string of alignment.operations (one letter per column: M residues, D a '-' deletion, I a '.' insertion; the Stockholm writer prints a '-' of an I column as '.'). "
        + "NEXUS files are read by the full Bio.Nexus reader (not only the data block): characters / data / taxa blocks, matchchar, parenthesised ambiguity codes, standard data, charlabels / charstatelabels, charset / taxset / charpartition / taxpartition, translate tables and trees; the result field nexusJson gives ntax, nchar, datatype, taxlabels, charlabels, matrix, charsets, taxsets, the trees (plain: str(tree), newick: with branch lengths and support) and the titles of unknown blocks. The refusals are Biopython's (File does not start with NEXUS header; Not enough taxa in matrix; Unknown command; Aligned sequence X consists of N letters, expected M letters; Inconsistent number of sequences in alignment ...). "
        + "VERIFICATION: 489 NEXUS texts (330 parsed, 159 refused) and 430 Stockholm files (330 parsed with 1 000 writer calls on generated operations, 100 refused) equal to Biopython 1.88 (scripts/alignment/generate_nexus_reader_oracle.py, scripts/alignment/generate_stockholm_operations_oracle.py).")]
    public static TextAlignmentResult ParseAlignmentText(
        [Description("The text of the file.")] string text,
        [Description("Format: fasta, a2m, clustal, phylip, nexus or stockholm.")] string format = "stockholm")
    {
        ArgumentNullException.ThrowIfNull(text);
        if (!AlignmentFormats.TryParseFormat(format, out var fmt))
            throw new ArgumentException($"Unknown alignment format '{format}'. Supported readers: fasta, a2m, clustal, phylip, nexus, stockholm.", nameof(format));
        var alignments = AlignmentFormats.Parse(text, fmt);
        string? nexus = null;
        if (fmt == AlignmentFileFormat.Nexus)
        {
            nexus = NexusToJson(AlignmentFormats.ParseNexusObject(text)).ToJsonString();
        }

        return new TextAlignmentResult(AlignmentFormats.FormatName(fmt), alignments.Count, new JsonArray([.. alignments.Select(a => (JsonNode)BioAlignmentToJson(a))]).ToJsonString(), nexus);
    }
}
