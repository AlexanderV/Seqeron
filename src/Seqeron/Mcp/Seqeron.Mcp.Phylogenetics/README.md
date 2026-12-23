# Seqeron.Mcp.Phylogenetics

MCP server — **Distance matrices, tree building, Newick I/O, tree statistics, rooted and unrooted comparison, bootstrap support, consensus trees, node depths.**

Exposes **18 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/phylogenetics/`](../../../../docs/mcp/tools/phylogenetics). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Phylogenetics
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Phylogenetics"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (18)

| Tool | Description |
|------|-------------|
| `bootstrap_support` | Non-parametric bootstrap support for the branches of a reference tree. |
| `build_phylogenetic_tree` | Build a phylogenetic tree from a set of named, pre-aligned sequences. |
| `build_tree_from_matrix` | Build a phylogenetic tree directly from a precomputed symmetric distance matrix (UPGMA or NeighborJoining). |
| `consensus_tree` | Consensus tree of trees on the same taxa: strict, majority-rule (p) or extended majority-rule (ape `consensus`, PHYLIP CONSENSE). |
| `distance_matrix` | Compute the symmetric pairwise distance matrix for a list of aligned sequences using the chosen substitution model (PDistance \| JukesCantor \| Kimura2Parameter \| Hamming). |
| `mrca` | Most Recent Common Ancestor (MRCA) of two taxa in a rooted tree. |
| `node_depths` | Depth of every node of a tree, as Biopython `Tree.depths()`. |
| `pairwise_distance` | Calculate the evolutionary distance between two aligned sequences under a chosen substitution model: p-distance, Hamming, Jukes-Cantor (JC69), or Kimura 2-parameter (K80). |
| `parse_newick` | Parse a Newick-format tree string and report a summary: canonical re-serialization (round-trip), taxa list, leaf count, depth, and total branch length (null if it exceeds the double range). |
| `patristic_distance` | Sum of branch lengths along the unique path between two taxa in a rooted tree (via MRCA). |
| `robinson_foulds_distance` | Robinson-Foulds (symmetric clade-difference) distance between two rooted trees over the same taxon set. |
| `to_newick` | Serialize a phylogenetic tree to Newick format. |
| `transfer_bootstrap_statistics` | Average transfer distance per branch and transfer index per taxon (booster `-S`). |
| `transfer_bootstrap_support` | Transfer bootstrap expectation (TBE; |
| `tree_depth` | Maximum number of internal-node edges from root to any leaf. |
| `tree_leaves` | Enumerate the leaf (taxon) nodes of a tree, returning each leaf's name and branch length. |
| `tree_length` | Sum of all branch lengths in a tree. |
| `unrooted_robinson_foulds_distance` | Unrooted Robinson-Foulds distance (bipartitions; |
