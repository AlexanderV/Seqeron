namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>Shared miRNA test literals (single source for the Mcp.Annotation miRNA tool tests).</summary>
internal static class MiRnaTestSequences
{
    /// <summary>hsa-mir-21 precursor (miRBase MI0000077), RNA alphabet, 72 nt.</summary>
    public const string Mir21 = "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA";

    /// <summary>hsa-let-7a-5p mature (miRBase MIMAT0000062), 22 nt; seed GAGGUAG.</summary>
    public const string Let7a = "UGAGGUAGUAGGUUGUAUAGUU";
}
