# mhcflurry_predict_ic50

MHCflurry pan-allele binding-affinity prediction from a weight pack in the caller's workspace.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `mhcflurry_predict_ic50` |
| **Tool Title** | Oncology — MHCflurry Predict IC50 |
| **Method ID** | `MhcflurryAffinityPredictor.PredictIc50` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.MhcflurryPredictIc50` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Runs the ported MHCflurry pan-allele binding-affinity ensemble: the peptide is encoded, each network of the weight pack scores it against the allele's 37-residue pseudosequence, each network output `x` is turned into an affinity by `IC50 = 50000^(1 - x)`, and the ensemble value is the **geometric mean** of the per-network affinities. The result also carries the IEDB tier of that IC50 (`Strong` / `Weak` / `NonBinder`, as [`classify_binding_affinity`](classify_binding_affinity.md)), the identity of the weight pack that produced it and the number of networks in the ensemble.

**Allele XOR pseudosequence.** Exactly one of `allele` and `pseudosequence` must be given; supplying both, or neither, is rejected ("Exactly one of the allele and the pseudosequence is required"). An `allele` is resolved through the bundled table, as [`mhcflurry_pseudosequence`](mhcflurry_pseudosequence.md) does.

The peptide must consist of standard amino acids and be of a class I length (8-14); both are validated before the weight pack is opened.

**Scope notice (ASM-5).** This is the **affinity** model only. MHCflurry's presentation and antigen-processing models are not implemented, so the number is a predicted binding affinity and **not** a presentation score. The call itself is not guarded by `LimitationPolicy` - the MHCflurry network is in fact named as the *workaround* of ONCO-MHC-001 - but the scope limit travels with the value.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [MhcflurryAffinityPredictor.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs) (`MhcflurryAffinityPredictor.PredictIc50`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.MhcflurryPredictIc50`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `weightPackHandle` | string | Yes | — | Workspace handle of the MHCflurry weight pack, relative to the workspace root; required, because the pack is a multi-megabyte binary with no inline form. |
| `peptide` | string | Yes | — | The peptide to score: standard amino acids, of a class I length (8-14). |
| `allele` | string | No | — | MHCflurry allele name, e.g. HLA-A*02:01; give this or the pseudosequence, not both. |
| `pseudosequence` | string | No | — | A 37-residue MHC pseudosequence; give this or the allele, not both. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ic50Nm` | number | Predicted ensemble IC50 in nM (affinity only, not presentation). |
| `strength` | string | Binding-strength name of that IC50: `Strong`, `Weak` or `NonBinder`. |
| `weightPack` | object | The weight pack the prediction used: `path` (the workspace handle), `size` in bytes and `sha256` of its content. |
| `networkCount` | integer | Number of networks in the ensemble. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `weightPackHandle` is null, empty or whitespace ("A non-empty symbol is required."). |
| 1001 | Both `allele` and `pseudosequence` given, or neither ("Exactly one of the allele and the pseudosequence is required (Evidence row 13)."). |
| 1001 | `peptide` is null, carries a non-standard residue, or is outside the class I length window 8-14. |
| 1001 | The allele name is not in the bundled table (surfaced as a format error). |
| 1001 | `WorkspaceException` - the workspace is not configured, or the handle is invalid, escapes the root, names no file or names a non-regular file. See the handle section below. |
| 1001 | The weight pack cannot be parsed by `LoadWeightPack`. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Workspace Handle (MCP-WORKSPACE-001)

`weightPackHandle` is a **workspace file handle**, not a file-system path: a root-relative, `/`-separated
path that is resolved against `WorkspaceRoot.FromEnvironment()`, i.e. the directory named by the
`SEQERON_WORKSPACE_ROOT` environment variable. The root is **server configuration, never a model
parameter**, and its absolute path is never revealed to the client
(`src/Seqeron/Mcp/Seqeron.Mcp.Workspace/README.md`). The tool calls `WorkspaceRoot.Describe(handle)` for the
identity it reports back (`weightPack`: `path`, `size`, `sha256`) and `WorkspaceRoot.OpenRead(handle)` for
the stream it feeds to `MhcflurryAffinityPredictor.LoadWeightPack`, so a result always names the exact bytes
it was produced from. Use [`workspace_list`](../workspace/workspace_list.md) to find the pack and
[`workspace_describe`](../workspace/workspace_describe.md) to check its digest first.

Every failure of that resolution is a `WorkspaceException`, which derives from `ArgumentException` and
therefore reaches the model as a tool execution error carrying the library's own message (Evidence D-6,
INV-4):

| Condition | Message |
|-----------|---------|
| `SEQERON_WORKSPACE_ROOT` unset or not an existing directory | the workspace is `NotConfigured`; no handle can be resolved |
| `..` segment, absolute / drive / UNC / device path, backslash, empty or `.` segment, illegal character, trailing dot or space, reserved device name, the reserved `.seqeron` directory | `Invalid workspace handle: <reason> (<violation>)` |
| the canonical, link-free form leaves the canonical root | `Invalid workspace handle: … (EscapesRoot)` |
| no such file, or a directory | `No file at '<handle>'.` |
| not a regular file (pipe, socket, device node) | `'<handle>' is not a regular file …` |
| unreadable | `The file '<handle>' cannot be read.` |

Containment is a boundary **inside one trusted process, not a sandbox** (hard links cannot be told apart by
path inspection, the check-then-use race CWE-367 is narrowed but not closed; validated on Linux only) - see
[`docs/algorithms/Mcp/Workspace_Helper.md`](../../../algorithms/Mcp/Workspace_Helper.md).

## Examples

### Example 1: GILGFVFTL against HLA-A*02:01

**User Prompt:**
> Predict the binding affinity of GILGFVFTL for HLA-A*02:01 with the weight pack in my workspace.

**Expected Tool Call:**

```json
{
  "tool": "mhcflurry_predict_ic50",
  "arguments": {
    "weightPackHandle": "mhcflurry/affinity-weights.bin",
    "peptide": "GILGFVFTL",
    "allele": "HLA-A*02:01"
  }
}
```

**Response:**

```json
{
  "ic50Nm": 19.12315,
  "strength": "Strong",
  "weightPack": {
    "path": "mhcflurry/affinity-weights.bin",
    "size": 4194304,
    "sha256": "<64 lower-case hex digits of the pack's bytes>"
  },
  "networkCount": 1
}
```

**Illustrative.** `19.123150 nM` is the ONCO-MHC-001 single-network oracle for `GILGFVFTL` / `HLA-A*02:01` (O'Donnell et al. 2020), and 19.12 nM is below 50 nM, so the tier is `Strong`. The `weightPack` fields depend on the actual file: `size` and `sha256` are whatever `WorkspaceRoot.Describe` reports for it, and `networkCount` is whatever the pack holds - an ensemble of several networks returns their geometric mean, not this single-network value. MCP-ONCO-001 TestSpec marks this tool **contract-only** (row C-4): until a weight pack is present under the configured workspace root no call can reach a number, and the fixture pins the handle contract and the `ArgumentException` surface instead.

## Performance

- **Time Complexity:** O(networks x network size) per call; the weight pack is read from the workspace on every call
- **Space Complexity:** O(network size)

## References

- O'Donnell, T. J. et al. (2020). MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* 11(1):42-48.
- Sette, A. et al. (1994). The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586-5592; IEDB high / intermediate affinity tiers.
- MCP-WORKSPACE-001: `src/Seqeron/Mcp/Seqeron.Mcp.Workspace/README.md`, `docs/algorithms/Mcp/Workspace_Helper.md`, `docs/Evidence/MCP-WORKSPACE-001-Evidence.md`.

## See Also

[mhcflurry_pseudosequence](mhcflurry_pseudosequence.md), [classify_binding_affinity](classify_binding_affinity.md), [generate_neoantigen_peptides](generate_neoantigen_peptides.md)
