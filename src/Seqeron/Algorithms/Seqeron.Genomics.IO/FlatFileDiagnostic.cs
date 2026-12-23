namespace Seqeron.Genomics.IO;

/// <summary>Kind of a non-fatal inconsistency found in a GenBank or EMBL flat-file record.</summary>
public enum FlatFileDiagnosticKind
{
    /// <summary>The length declared on the LOCUS / ID / SQ line differs from the number of residues read.</summary>
    SequenceLengthMismatch,

    /// <summary>The base composition stated on the EMBL SQ line differs from the sequence.</summary>
    BaseCompositionMismatch,

    /// <summary>A line type occurs more or less often than the format allows (EMBL User Manual 3.3).</summary>
    LineOccurrence
}

/// <summary>
/// A non-fatal inconsistency of a record. The record is still returned (Biopython likewise only warns
/// on a length mismatch); callers that require a consistent record test for an empty list.
/// </summary>
public readonly record struct FlatFileDiagnostic(FlatFileDiagnosticKind Kind, string Message);
