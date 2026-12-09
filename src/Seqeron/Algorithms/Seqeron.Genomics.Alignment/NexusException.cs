namespace Seqeron.Genomics.Alignment;

/// <summary><c>Bio.Nexus.Nexus.NexusError</c> (and the identical <c>Bio.Nexus.StandardData.NexusError</c>): a NEXUS text or call that Biopython 1.88 refuses. Derives from <see cref="ArgumentException"/> like the other format errors of this layer.</summary>
public sealed class NexusException(string message) : ArgumentException(message);

/// <summary><c>Bio.Nexus.Trees.TreeError</c>: a tree description or tree call that Biopython 1.88 refuses.</summary>
public sealed class NexusTreeException(string message) : ArgumentException(message);
