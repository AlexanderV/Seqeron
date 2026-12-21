namespace SuffixTree.Esa;

/// <summary>
/// A hit of a pattern on a strand (work package S3.2, ADR-006 section 2.3). The <b>text interval</b> is <c>[TextStart, TextStart + Length)</c> on the forward strand of the text for both strands, so a hit is always comparable
/// with the text; for a reverse hit it is where the reverse complement of the pattern occurs. <see cref="StrandStart"/> is the start of the pattern on the strand that was searched, read 5' to 3': the forward position for a
/// forward hit, <c>n - (TextStart + Length)</c> for a reverse hit (<c>n</c> the length of the text), so that the pattern is <c>rc(text)[StrandStart .. StrandStart + Length)</c>. The empty pattern has <c>n</c> hits per strand
/// (<see cref="Length"/> 0, <see cref="StrandStart"/> <c>n - TextStart</c> on the reverse strand). Positions are 64-bit from the start.
/// </summary>
/// <param name="Strand">The strand on which the pattern was found.</param>
/// <param name="TextStart">The start of the text interval on the forward strand of the text.</param>
/// <param name="Length">The length of the pattern.</param>
/// <param name="StrandStart">The start of the pattern on the strand that was searched.</param>
public readonly record struct StrandHit(Strand Strand, long TextStart, int Length, long StrandStart);
