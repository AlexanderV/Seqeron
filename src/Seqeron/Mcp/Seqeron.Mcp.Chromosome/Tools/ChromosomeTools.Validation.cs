using System.Collections;
using System.Runtime.CompilerServices;
using Seqeron.Mcp.Chromosome.Models;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;
using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tools;

public partial class ChromosomeTools
{
    /// <summary>
    /// The one check of array arguments: no item and no required field of an item (nested lists included) is null.
    /// A JSON <c>null</c> would otherwise surface as a <see cref="NullReferenceException"/> or a dictionary-key error deep in the library.
    /// A null list is left to the caller (required-argument check, or an omitted optional argument).
    /// </summary>
    private static void RequireItems(IEnumerable? items, [CallerArgumentExpression(nameof(items))] string parameter = "")
        => RequireItemsAt(items, parameter, parameter);

    private static void RequireItemsAt(IEnumerable? items, string path, string parameter)
    {
        if (items is null) return;
        int index = 0;
        foreach (object? item in items)
        {
            string itemPath = $"{path}[{index++}]";
            if (item is null)
                throw new ArgumentException($"{itemPath} is null.", parameter);
            foreach (var (field, value) in RequiredFields(item))
            {
                if (value is null)
                    throw new ArgumentException($"{itemPath}.{field} is null.", parameter);
                if (value is IEnumerable nested and not string and not IEnumerable<int>)
                    RequireItemsAt(nested, $"{itemPath}.{field}", parameter);
            }
        }
    }

    /// <summary>The reference-typed fields an array item must carry.</summary>
    private static (string Field, object? Value)[] RequiredFields(object item) => item switch
    {
        NamedSequence x => [("id", x.Id), ("sequence", x.Sequence)],
        MetaReference x => [("name", x.Name), ("sequences", x.Sequences)],
        ChromosomeInput x => [("name", x.Name)],
        OrthologPair x => [("chr1", x.Chr1), ("gene1", x.Gene1), ("chr2", x.Chr2), ("gene2", x.Gene2)],
        DepthSample x => [("chromosome", x.Chromosome)],
        KmerCount x => [("kmer", x.Kmer)],
        GeneLocation x => [("chromosome", x.Chromosome), ("gene", x.Gene)],
        GenePair x => [("gene1", x.Gene1), ("gene2", x.Gene2)],
        CollinearBlockItem x => [("block.species1Chromosome", x.Block.Species1Chromosome), ("block.species2Chromosome", x.Block.Species2Chromosome), ("genePairs", x.GenePairs)],
        ProfileDomainRowsInput x => [("id", x.Id), ("rows", x.Rows)],
        HmmerDomainRowInput x => [("targetName", x.TargetName)],
        SpliceSiteScore x => [("contig", x.Contig)],
        AlphaSatelliteReferenceInput x => [("name", x.Name), ("sequence", x.Sequence), ("boxType", x.BoxType)],
        SourceCa.CopyNumberState x => [("chromosome", x.Chromosome)],
        SourceCa.SyntenyBlock x => [("species1Chromosome", x.Species1Chromosome), ("species2Chromosome", x.Species2Chromosome)],
        SourceGa.GapInfo x => [("sequenceId", x.SequenceId)],
        SourceGa.RepeatAnnotation x => [("sequenceId", x.SequenceId), ("repeatClass", x.RepeatClass), ("repeatFamily", x.RepeatFamily)],
        SourceGa.NucmerAlignment x => [("reference", x.Reference), ("query", x.Query), ("delta", x.Delta)],
        SourceGa.ReferenceAlignment x => [("reference", x.Reference), ("contig", x.Contig)],
        _ => [],
    };
}
