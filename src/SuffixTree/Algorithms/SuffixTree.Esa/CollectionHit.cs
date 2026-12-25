using System.Runtime.InteropServices;

namespace SuffixTree.Esa;

/// <summary>
/// A hit of a pattern in a document of a collection (work package S3.7, ADR-006 sections 2.3 and 6): the document, the offset in it of the <b>text interval on the forward strand</b> (the same interval for both strands, so a hit is always comparable with the
/// document), the strand on which the pattern was found, the start of the pattern on the strand that was searched read 5' to 3' (<see cref="StrandOffset"/>: the offset itself on the forward strand, <c>documentLength - (Offset + Length)</c> on the reverse
/// strand) and the length of the pattern. A hit lies inside one document: in a collection with a separator no occurrence can cross a border, and in a legacy collection one that does is no hit.
/// </summary>
/// <remarks>The memory layout is automatic and is not part of the contract; the only code that depends on it is the widening in place of a page of positions into hits, which needs a size that is a multiple of 8 bytes and at least 8.</remarks>
/// <param name="Document">The index of the document, 0 to <see cref="DocumentMap.Count"/> - 1.</param>
/// <param name="Offset">The offset of the first letter of the text interval in the document.</param>
/// <param name="Strand">The strand on which the pattern was found.</param>
/// <param name="StrandOffset">The offset of the pattern on the strand that was searched.</param>
/// <param name="Length">The length of the pattern, in letters.</param>
[StructLayout(LayoutKind.Auto)]
public readonly record struct CollectionHit(long Document, long Offset, Strand Strand, long StrandOffset, long Length);
