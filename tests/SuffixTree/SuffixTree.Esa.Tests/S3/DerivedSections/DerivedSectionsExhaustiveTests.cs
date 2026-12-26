using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>Work package S3.8 at the counts of the rows: 10^5 collections for the equality of the three sections with the oracles (the separator rotating through the palette of S3.7 and, in a second stream, through the letters of the complement table only), the 1,000 builds compared with the S3.7 head, 25 containers for every operator of the corruption test.</summary>
[TestFixture]
[Category("Exhaustive")]
[Explicit("Heavy: 10^5 collections for the equality of the derived sections with the oracles, 10^3 builds against the hashes of the S3.7 head, the corruption operators over 25 containers (work package S3.8); run with --filter Category=Exhaustive")]
public class DerivedSectionsExhaustiveTests
{
    private const int Cases = 100_000;

    private static void Equal(int cases, ulong seed, string stage, int containerEvery, string? palette)
    {
        var tally = new Tally();
        var gate = new object();
        int collections = 0, containers = 0;
        using var dir = new TempDir();
        const int Chunk = 1_000;
        var all = DerivedCases.Stream(seed, cases, palette).GetEnumerator();
        var batch = new List<(string[] Docs, char Separator, int Kind, string[] Patterns, long Index)>(Chunk);
        bool more = true;
        while (more)
        {
            batch.Clear();
            while (batch.Count < Chunk)
            {
                more = all.MoveNext();
                if (!more) break;
                batch.Add(all.Current);
            }

            Parallel.For(0, batch.Count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, i =>
            {
                (string[] docs, char sep, int kind, string[] patterns, long index) = batch[i];
                var local = new Tally();
                DerivedSectionTests.CheckInMemory(local, docs, sep, kind, patterns, $"case {index}");
                bool container = containerEvery > 0 && index % containerEvery == 0 && docs.Any(d => d.Length > 0);
                if (container)
                {
                    CollectionSections kinds = DerivedKinds.Subsets[(int)(index / containerEvery % 7)];
                    var with = DerivedBuild.Of(dir, docs, sep, kinds, v: (int)index, tag: $"w{index}");
                    var without = DerivedBuild.Of(dir, docs, sep, CollectionSections.None, v: (int)index, tag: $"o{index}");
                    CollectionLayout layout = CollectionSupport.Layout(docs, sep);
                    _ = DerivedBuild.CompareSections(with.Container, layout, DerivedOracle.SuffixArray(layout.Text), kinds, $"container {index}");
                    using (EsaSuffixTree a = CollectionSupport.Open(with.Target))
                    using (EsaSuffixTree b = CollectionSupport.Open(without.Target))
                    {
                        CollectionIndex ia = CollectionIndex.Open(a), ib = CollectionIndex.Open(b);
                        if (ia.Sections != kinds || ib.Sections != CollectionSections.None) local.Differ($"container {index}: the sections {ia.Sections} / {ib.Sections} are not {kinds} / None");
                        DerivedCompare.SameAnswers(local, ia, ib, patterns, kind, $"container {index}");
                        DerivedCompare.SameMaps(local, ia.Documents, ib.Documents, $"container {index}");
                    }

                    File.Delete(with.Target);
                    File.Delete(without.Target);
                }

                lock (gate)
                {
                    tally.Count(local.Texts, local.Queries, local.Positions);
                    for (long k = 0; k < local.Differences; k++) tally.Differ(local.First ?? "a difference");
                    collections++;
                    if (container) containers++;
                }
            });
        }

        TestContext.Out.WriteLine($"S38-REPORT definition=SectionsEqualTheOracle stage={stage} collections={collections} containers={containers} values={tally.Positions} differences={tally.Differences}");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    [Test]
    public void DocArray_DocCount_DocBits_EqualTheOracle_At100000Cases() => Equal(Cases, S3Seeds.Exhaustive, "exhaustive", 25, null);

    [Test]
    public void DocArray_DocCount_DocBits_EqualTheOracle_WithASeparatorThatIsALetterOfTheComplementTable_At100000Cases() => Equal(Cases, S3Seeds.Exhaustive + 3, "exhaustive-letters", 25, CollectionStreams.TableLetters);

    [Test]
    public void ContainersWithoutTheOptions_AreByteForByteUnchanged_At1000Builds()
    {
        string[] lines = File.ReadAllLines(Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s38", "results", "s37_head_hashes.tsv"));
        Assert.That(lines, Has.Length.EqualTo(HeadHashCases.Count));
        DerivedSectionTests.CompareHashes(lines, HeadHashCases.Count);
    }

    [Test]
    public void EveryOperator_IsRefusedByName_AtTheLevelThatReadsIt_Over25Containers()
    {
        (int applied, int refused, int notApplicable) = DerivedSectionCorruptionTests.Run(25, 11);
        TestContext.Out.WriteLine($"S38-CORRUPTION stage=exhaustive containers=25 sections=3 applied={applied} refused={refused} not-applicable={notApplicable}");
        Assert.That(refused, Is.EqualTo(applied));
        Assert.That(applied, Is.GreaterThan(1_000));
        (applied, refused, notApplicable) = DerivedSectionCorruptionTests.Run(25, 5, large: true);
        TestContext.Out.WriteLine($"S38-CORRUPTION stage=exhaustive-large containers=25 sections=3 applied={applied} refused={refused} not-applicable={notApplicable}");
        Assert.That(refused, Is.EqualTo(applied));
    }
}
