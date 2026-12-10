# Seqeron.Mcp.EmbossRepeats

MCP server — **EMBOSS word-match, tandem-repeat, inverted-repeat and dot-plot programs (wordmatch, seqmatchall, etandem, equicktandem, palindrome, einverted, dottup, dotpath, polydot) - separately licensed (GPL-2.0-or-later).**

**Licence: see [LICENSE](LICENSE) (copyleft; NOT the MIT licence of the other Seqeron MCP servers).** The tool names and behaviour are the ones the tools had on the MIT `Seqeron.Mcp.Alignment` / `Seqeron.Mcp.Analysis` servers before the ports of GPL / LGPL programs were separated into their own assemblies
(inventory: [docs/Validation/review-2026-09/LICENSES.md](../../../../docs/Validation/review-2026-09/LICENSES.md)).

Exposes **8 tools** — the same validated algorithms as the C# API of the assemblies this server references, callable over MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/embossrepeats/`](../../../../docs/mcp/tools/embossrepeats).

## Run

```bash
dotnet run --project Seqeron.Mcp.EmbossRepeats
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.EmbossRepeats"]`).

## Tools (8)

| Tool | Description |
|------|-------------|
| `dotpath` | EMBOSS 6.6.0 dotpath: the non-overlapping word-match dot plot of two sequences, as the data file of -graph data. |
| `dottup` | EMBOSS 6.6.0 dottup: the word-match dot plot of two sequences, as the data file of -graph data. |
| `einverted` | EMBOSS 6.6.0 einverted: inverted repeats found by a dynamic-programming score along the diagonal of the sequence and its reverse complement. |
| `find_tandem_repeats_emboss` | EMBOSS etandem / equicktandem tandem-repeat programs (diagonal-score models), ported exactly. |
| `palindrome` | EMBOSS 6.6.0 palindrome: inverted repeats (stems with a gap, mismatches allowed) of nucleotide sequences, listed with the arms and the pairing bars. |
| `polydot` | EMBOSS 6.6.0 polydot: the all-against-all dot plots of a sequence set in one picture, as the data file of -graph data. |
| `seqmatchall` | EMBOSS seqmatchall: all-against-all comparison of a set of sequences by exact word matches. |
| `wordmatch` | EMBOSS 6.6.0 wordmatch: every exact match of at least wordSize symbols between a set of pattern sequences (a FASTA text) and large sequen... |
