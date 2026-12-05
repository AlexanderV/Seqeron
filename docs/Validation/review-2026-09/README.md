# Full Algorithm Code Review — Campaign 2026-09

**Branch:** `claude/stoic-maxwell-0olr2z` (all sessions push here; never to another branch).
**Scope:** every implemented algorithm (all ☑ units in `ALGORITHMS_CHECKLIST_V2.md`, the
extra units listed in `docs/Validation/VALIDATION_LEDGER.md` → *New units*, and any public
algorithmic method in a batch's owned files that no unit covers).
**Method:** `docs/Validation/VALIDATION_PROTOCOL.md` (Stage A description → Stage B
implementation), plus the three campaign rules below.

**Baseline (2026-09-28, orchestrator):** `dotnet build Seqeron.sln` 0 errors; `Seqeron.Genomics.Tests` 20267 passed / 0 failed.

## Campaign rules (non-negotiable)

1. **Sourced, confirmed fixes only.** Every change must be justified by an authoritative
   source (primary paper, standard/spec, reference textbook) **and** confirmed numerically
   against a reference implementation or dataset (Biopython, ViennaRNA, primer3-py,
   scikit-bio, scipy, the tool's original published code / worked example, a published table).
   Tests lock the *sourced* values; tests are never bent to match code.
2. **No simplifications unless a full implementation is impossible or critically complex.**
   If a method is a heuristic/approximation of a published algorithm and there is *any*
   realistic way to implement the real algorithm (published model parameters, tables, or a
   reference implementation are obtainable), implement the real algorithm. Only when it is
   genuinely impossible (proprietary/trained model not obtainable, needs a multi-GB database,
   etc.) keep it — and then it must be declared honestly (XML doc + `docs/Validation/LIMITATIONS.md`
   entry proposal in the batch report) with the exact reason.
3. **No duplication.** If an algorithm depends on another algorithm, it must *call* the
   canonical implementation, not re-implement it (e.g. GC content, reverse complement,
   Hamming/edit distance, Tm, translation, Shannon entropy, k-mer counting, alignment, stats
   helpers like mean/variance/p-values in `Seqeron.Genomics.Infrastructure/StatisticsHelper.cs`).
   Also check the MCP tool wrappers (`src/Seqeron/Mcp/**`) that expose your classes: a wrapper
   must delegate, not re-implement.

**Privacy when fetching references (added 2026-10-15 after a real slip).** A B08 subagent sent the
repository owner's e-mail address in a `User-Agent` header on one `en.wikipedia.org` request. Nothing
was committed and later requests used a generic header, but the guard it wrote lived only in that
session's scratchpad, so it is restated here where every session reads it: **never put the owner's
e-mail, name or account id into an HTTP header, User-Agent string, URL, query or payload** when
fetching a source. Use a neutral User-Agent (e.g. `Seqeron-review/1.0`). This binds the lead and
EVERY subagent — copy it into subagent prompts alongside the WIP block. The owner's e-mail is for
authorship and attribution inside this repository only.

**USER RULE (2026-11-18, ALL BATCHES WITHOUT EXCEPTION): NEW FEATURES ADDED BY A BATCH TO ITS OWN CLASSES (REFERENCE-TOOL FEATURES, EXTRA VARIANTS, OPTIONS, OVERLOADS, MCP TOOLS) ARE IN SCOPE OF THE DUPLICATION SWEEP — THE SWEEP MUST CHECK THEM AGAINST EACH OTHER AND AGAINST THE CANONICAL IMPLEMENTATIONS. FEATURES THAT CONCERN THE BATCH'S OWN CLASSES ARE IN SCOPE OF THE AUDIT LOOP TOO (NOT "EXTRAS", NOT "OUT OF SCOPE"): THE AUDITOR MUST CLASSIFY THEM DOABLE AND THEY MUST BE IMPLEMENTED.**

## Environment for a fresh container

```bash
apt-get update -qq; DEBIAN_FRONTEND=noninteractive apt-get install -y -qq dotnet-sdk-10.0
pip install -q biopython primer3-py ViennaRNA scikit-bio scipy numpy   # reference implementations
export DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
dotnet build Seqeron.sln -c Debug            # must stay 0 errors
dotnet test tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj -c Debug --no-build --filter FullyQualifiedName~<Class>
```

Network: `en.wikipedia.org`, `ncbi.nlm.nih.gov`, `europepmc`, `rosalind.info` are blocked for
curl/WebFetch. Use `WebSearch` (snippets), PyPI packages, `raw.githubusercontent.com`
(reference source code of original tools), and publisher sites that are reachable.
Record for each source what was actually opened.

## Ownership & concurrency

Batches run concurrently in separate sessions and push to the same branch.

- Edit **only the files your batch owns** (table below) + their tests/TestSpecs/Evidence/algorithm docs.
- Shared files (`Seqeron.Genomics.Infrastructure/*`, `Seqeron.Genomics.Core/LimitationPolicy.cs`,
  `OncologyAnalyzer.cs`, MCP servers): **additive changes only** (new members), no signature
  changes of existing public members. If a cross-batch change is needed (e.g. a duplicate whose
  canonical lives in another batch's file and must change), do **not** do it — record it in your
  report under *Cross-batch dedup requests*; the dedup phase handles it.
- Removing a duplicate by making **your own** file call an existing canonical method elsewhere is allowed.
- **Requests to a FINISHED batch (user decision 2026-10-09).** Finished batches are listed in QUEUE.md
  "Finished batches". No session owns their files any more, so the concurrency reason for "do not do it" above
  does not apply to them, and a request that only sits in your own report would never be acted on.
  1. **Verify first (every cross-batch request, to any batch).** Check the request against the current code and
     the target batch's report: a real duplicate or defect (same semantics; file:line; minimal repro or an
     equivalence argument), not a similar-looking loop, and not already resolved there. Unverified → do not record.
  2. **Small → do it yourself** in the finished batch's file: a caller switch to an existing canonical with no
     behaviour change, a doc / XML-doc / MCP-description fix, a test-robustness fix with a sourced reason, or a
     one-method bug fix locked to a reference value. Run the targeted tier for the touched classes (+ their MCP test
     project), commit with `(<YOUR BATCH> for <TARGET>)` in the message, mark the request **done** in your report and
     append one line (what, why, commit) to the target's report under `## Post-completion changes`.
  3. **Large → register it**: a behaviour change of a public method, a new option/algorithm, many callers, or
     anything needing the heavy tier. Do not do it; add it to QUEUE.md "Requests to finished batches" (target,
     file:line, evidence, requesting batch). The orchestrator reads that register on every check-in and launches a
     short finisher for the target batch (audit of just those items → fix → targeted/fast tier → heavy tier for the
     touched classes → report) as soon as one item is a correctness defect or several items have piled up.
  - A failing or seed-dependent test in a finished batch is a request too ("flake" is not a root cause: an FsCheck
    counterexample is real) — small → root-cause and fix it yourself, otherwise register it.
  - A request to a finished batch never ends only in your own report: it is either **done** or in the register.
- **Do not edit** `VALIDATION_LEDGER.md` / `FINDINGS_REGISTER.md` / `ALGORITHMS_CHECKLIST_V2.md`
  (the orchestrator consolidates). Write your results only to `docs/Validation/review-2026-09/<BATCH>.md`.
- Commit per unit (or per fix), then `git fetch origin claude/stoic-maxwell-0olr2z && git rebase origin/claude/stoic-maxwell-0olr2z && git push -u origin claude/stoic-maxwell-0olr2z`; on rejection repeat the fetch/rebase/push (network errors: retry with backoff 2/4/8/16 s).
- **Two test tiers** (measured 2026-09-28: `Fuzzing` 50 %, `Properties` 29 %, `Metamorphic` 8 % of test CPU time):
  - **Fast tier — before every per-unit push:** `dotnet build Seqeron.sln` 0 errors, then
    `dotnet test tests/Seqeron/Seqeron.Genomics.Tests/Seqeron.Genomics.Tests.csproj -c Debug --no-build --filter "FullyQualifiedName!~.Fuzzing.&FullyQualifiedName!~.Properties.&FullyQualifiedName!~.Metamorphic."`
    must be green (all Unit/Combinatorial/Algebraic/Snapshot/Mutation/Differential/Architecture tests, not only your class).
    Never disable, skip or `[Ignore]` a test — the slow tiers are deferred by the filter only.
  - **Targeted tier — per work package inside the completeness-audit loop (user decision 2026-10-02):**
    instead of the whole fast tier after every WP, run only the tests of the classes the WP touched
    (fast-tier filter AND the touched classes), plus the touched MCP test project:
    `--filter "(FullyQualifiedName~PrimerDesigner|FullyQualifiedName~ProbeDesigner)&FullyQualifiedName!~.Fuzzing.&FullyQualifiedName!~.Properties.&FullyQualifiedName!~.Metamorphic."`
    (list every touched class: the edited classes, their direct callers in other files, and any
    `*Tests` class whose expectations the WP changed). Build must still be 0 errors for the whole solution.
    The **full fast tier runs once per audit round** (after the round's last WP, before the next
    auditor pass), once after the duplication sweep, and before the heavy tier. If a full fast-tier
    run fails, fix it before anything else (the failing WP is found from the round's commits).
    Unit reviews (Stage A/B per unit, before the audit loop) still use the full fast tier per unit.
  - **Heavy tier — once, when the whole batch is done (mandatory, before the final push):**
    1. Find every test in `Fuzzing/`, `Properties/`, `Metamorphic/` that exercises your owned classes/methods.
    2. **Update** those whose expectations the batch's fixes legitimately changed (with the sourced justification in the report) — never weaken an invariant to make it pass.
    3. **Add** new fuzz/property/metamorphic tests for new behaviour/invariants introduced by the batch (e.g. new algorithm paths, new edge-case contracts).
    4. Run the **full** `Seqeron.Genomics.Tests` (no filter) + the MCP test project of your server; all green.
    5. Record in the report a *Heavy-tier* section: tests updated / added / run counts.

## Session management inside a batch

Batch sessions must not hold every unit in one context. The batch lead:
1. Reads this README and the batch row, lists the units + owned files.
2. For **each unit**, spawns **one fresh subagent** (Agent tool) that does Stage A + Stage B,
   implements the fixes + tests, builds, runs the unit tests, and returns a short structured
   summary (verdicts, findings, fixes, files changed, sources opened, cross-batch requests).
   Run unit subagents **sequentially** (one build directory).
3. The lead commits + pushes after each unit, appends the summary to the batch report, and keeps
   only the summaries in its own context.
4. After all units **and after the completeness-audit loop below**: one extra fresh subagent sweeps the owned files for **duplication**
   (internal and vs. other canonical implementations) and for public algorithmic methods not
   covered by any unit; fixes what is in-ownership; records the rest.
5. Final full test run, final push, report finished.

**No lost work on interruption (session/usage limits can stop a session at any moment, e.g. at night):**
- Keep every work package (WP) small: at most ~45 min of work or ~2 audit items. Split larger
  items into several WPs. Each WP ends with the targeted tier green (see "Targeted tier") → commit → push before the next one starts.
- Never accumulate several finished WPs locally; push each one immediately.
- Write the auditor's item list (DOABLE/BLOCKED with ids) into `<BATCH>.md` and push it **before**
  implementing, and tick items off in the report as they land. A resumed session then continues
  from the list instead of re-auditing.
- Large uncommitted state that is not yet fast-tier green must not exist for longer than one WP.

**WIP checkpoint branch (mandatory, user decision 2026-10-02).** Each batch has its own checkpoint
branch `claude/stoic-maxwell-0olr2z-wip-<BATCH>` (e.g. `…-wip-B07`). It holds unfinished,
not-yet-green work so an interrupted session loses at most ~20 min. Main branch rules are unchanged
(only fast-tier-green commits go to `claude/stoic-maxwell-0olr2z`).
- **Who:** whoever is editing files — the batch lead AND every subagent. The lead copies this
  block into every subagent prompt.
- **When:** every ~20 min of editing, and always right before starting any build/test run longer
  than a few minutes, and before spawning/waiting on anything long.
- **How** (keeps the working tree; the local branch is not changed):
  ```bash
  B=claude/stoic-maxwell-0olr2z-wip-B07   # your batch
  git add -A && git commit -q --no-verify -m "WIP(B07): <WP id> <what> $(date -u +%H:%M)" \
    && git push -q -f origin HEAD:refs/heads/$B && git reset -q --soft HEAD~1
  ```
  (`git reset --soft` drops the local WIP commit but keeps all changes staged. Retry the push like any push.)
- **On (re)start of a batch session:** `git fetch origin`; if `origin/claude/stoic-maxwell-0olr2z-wip-<BATCH>`
  exists and its tip commit is a `WIP(...)` commit whose changes are not yet on the main branch,
  apply it on top of the latest main: `git cherry-pick -n origin/claude/stoic-maxwell-0olr2z-wip-<BATCH>`,
  resolve conflicts, read its message to know which WP it was, and continue that WP.
- When a WP lands on the main branch the WIP branch is simply overwritten by the next checkpoint.
  At batch end (after the final report is pushed) mark it clean by force-pushing the main tip onto it:
  `git push -f origin HEAD:refs/heads/claude/stoic-maxwell-0olr2z-wip-<BATCH>` (branch deletion is not permitted
  through the session git proxy; a WIP branch whose tip is not a `WIP(...)` commit means "nothing pending").

## Definition of Done — no doable leftovers (mandatory)

A batch is **not finished** while anything doable remains. "Deferred", "follow-up", "optional",
"out of scope for this pass", "left for later", "could be implemented", "TODO" are **not** valid
end states. The only accepted leftover is one that is *impossible or critically complex*, and it
must carry concrete proof (what exactly is missing: a proprietary model/dataset, an unavailable
upstream binary, a redesign spanning files owned by another batch — with the exact blocker).
"Takes time", "large", "many tests to update", "beyond this unit's scope" are **not** proof.

**Every DOABLE item is implemented BEFORE the duplication sweep — without exception (user 2026-10-21 23:45).**
There is no third classification and no "carry on past it". If the environment itself refuses to let the work happen
(a safety classifier halts the subagent or the lead, a needed capability is unavailable), the item stays **DOABLE** and
the session must NOT reclassify it, NOT skip it and NOT proceed to the sweep. Instead it **prepares a hand-off package**
and stops for the user: a self-contained document in `docs/Validation/review-2026-09/` carrying the published source
for the algorithm, the exact files and line ranges to change, the planned API shape, the oracle numbers or the command
that produces them, the tests that must pass, and how to verify the result. The user runs it in another environment and
returns the result, which the next session integrates under the normal rules (sourced, oracle-checked, tests, fast
tier). Until that result lands the batch is **not finished** and the sweep does not run — and if a sweep has already run
before such an item was completed, it is re-run over the code the item adds.

Before writing the final report the lead runs a **completeness-audit loop**:
1. Spawn a fresh **auditor** subagent. It reads the batch report, `git diff <batch-start>..HEAD`
   of the owned files, and greps the owned code + report for: `TODO`, `FIXME`, `deferred`,
   `follow-up`, `optional`, `not implemented`, `NotImplemented`, `simplif`, `approximat`,
   `out of scope`, `LIMITED`, `left for`, `future`, `could `, `should `, `not yet`; it also greps
   every other `B*.md` report for cross-batch requests addressed to this batch, and checks every
   unit's Stage A/B findings have a matching fix. It returns a list of leftovers, each classified
   **DOABLE** or **BLOCKED (with proof)**. The auditor is adversarial: when in doubt → DOABLE.
2. The lead implements every DOABLE item (fresh subagent per item/unit, same rules: sourced,
   reference-checked, tests, fast tier, commit + push).
3. Repeat 1–2 until the auditor returns **zero DOABLE items**. Then run the heavy tier.
   **Order is mandatory: units → audit/finish loop → duplication sweep → final audit → heavy tier (once).**
   Leftovers are finished *before* the duplication sweep, so the sweep also covers the code the
   finish loop added (no second sweep). The sweep's own leftovers ("duplication kept because…")
   go through one final audit round (fix every DOABLE item, fast tier) before the heavy tier.
   The heavy tier (Fuzzing/Properties/Metamorphic: update + add + full run) runs **exactly once, at
   the very end**, after the last DOABLE item is done — never between audit rounds, never per
   leftover item. During the loop (and in finisher sessions) use only the fast tier per change.
   If the heavy tier itself exposes a defect, fix it (fast tier while fixing) and re-run only the
   affected heavy-tier classes, then one final full heavy run.
4. The final report and the final message end with a `## Leftovers` section: either
   `none`, or each BLOCKED item with its proof. Cross-batch requests *to other batches* are
   listed there as well (they are not leftovers of this batch only if the target file is owned
   by another batch).

**"LIMITATIONS proposals" / "Simplifications kept" / "Limitations proposed (not bugs)" are leftovers too.**
A documented limitation is not a finish line: if the fuller behaviour exists in a source or a
reference tool, implement it (as the default when the reference does so, otherwise as an extra
option/overload/parameter, keeping backward compatibility). Examples that are DOABLE, not
limitations: emitting the trailing partial window like Biopython; returning *all* extrema like
Rosalind BA1F; a thermodynamic (Turner) score instead of a pair count ("slow" → optimise or make
it opt-in); a mismatch/gap-tolerant variant like EMBOSS einverted ("a different algorithm" → add it
as a variant); a missing genetic-code parameter on an MCP tool ("signature change" → add an optional
parameter); an unsourced convenience metric → find the source or replace/rename it per a sourced
definition. Only items with a real BLOCKED proof may remain in the Limitations section, and each
must say why it is impossible or critically complex.

If a source (paper, table, dataset) is unreachable, try alternatives briefly (WebSearch, PyPI/CRAN/Bioconductor
packages, GitHub mirrors via raw.githubusercontent.com), then record the item as BLOCKED with the list of sources
tried and **continue with the rest of the batch** — never stop to ask a human for the file.

Never end the session with a question to the user or a list of "possible next steps": no human
is watching. If something is doable, do it.

## Batch report format (`docs/Validation/review-2026-09/<BATCH>.md`)

```markdown
# <BATCH> — <areas>
| Unit | Stage A | Stage B | State | Fix summary |
|---|---|---|---|---|
## Confirmed fixes
### F<n> — <unit>: <title>
- Defect (with minimal repro), source (what was opened), reference cross-check (numbers), fix, tests added, commit.
## Duplication removed
## Simplifications kept (with reason) / LIMITATIONS proposals
## Cross-batch dedup requests
## Test results (counts before/after)
```

## Batches

| Batch | Units | Owned files |
|---|---|---|
| B01 | SEQ-GC-001 SEQ-COMP-001 SEQ-REVCOMP-001 SEQ-VALID-001 SEQ-COMPLEX-001 SEQ-ENTROPY-001 SEQ-GCSKEW-001 SEQ-ATSKEW-001 SEQ-GC-ANALYSIS-001 SEQ-REPLICATION-001 SEQ-RNACOMP-001 | Core/SequenceExtensions.cs, Core/DnaSequence.cs, Core/RnaSequence.cs, Core/ISequence.cs, Core/IupacHelper.cs, Analysis/GcSkewCalculator.cs |
| B02 | TRANS-CODON-001 TRANS-PROT-001 TRANS-SIXFRAME-001 CODON-CAI-001 CODON-ENC-001 CODON-OPT-001 CODON-RARE-001 CODON-RSCU-001 CODON-STATS-001 CODON-USAGE-001 | Core/Translator.cs, Core/GeneticCode.cs, Core/ProteinSequence.cs, MolTools/CodonOptimizer.cs, MolTools/CodonUsageAnalyzer.cs |
| B03 | SEQ-STATS-001 SEQ-COMPOSITION-001 SEQ-MW-001 SEQ-PI-001 SEQ-HYDRO-001 SEQ-THERMO-001 SEQ-TM-001 SEQ-DINUC-001 SEQ-SECSTRUCT-001 SEQ-CODON-FREQ-001 SEQ-ENTROPY-PROFILE-001 SEQ-GC-PROFILE-001 SEQ-SUMMARY-001 | Analysis/SequenceStatistics.cs |
| B04 | SEQ-COMPLEX-COMPRESS-001 SEQ-COMPLEX-DUST-001 SEQ-COMPLEX-KMER-001 SEQ-COMPLEX-WINDOW-001 REP-STR-001 REP-TANDEM-001 REP-INV-001 REP-DIRECT-001 REP-PALIN-001 REP-APPROX-001 | Analysis/SequenceComplexity.cs, Analysis/RepeatFinder.cs |
| B05 | PAT-EXACT-001 PAT-APPROX-001 PAT-APPROX-002 PAT-APPROX-003 PAT-IUPAC-001 PAT-PWM-001 MOTIF-CONS-001 MOTIF-DISCOVER-001 MOTIF-SHARED-001 MOTIF-REGULATORY-001 MOTIF-GENERATE-001 | Analysis/MotifFinder.cs, Alignment/ApproximateMatcher.cs, src/SuffixTree/** |
| B06 | KMER-COUNT-001 KMER-FREQ-001 KMER-FIND-001 KMER-ASYNC-001 KMER-BOTH-001 KMER-DIST-001 KMER-GENERATE-001 KMER-POSITIONS-001 KMER-STATS-001 KMER-UNIQUE-001 | Analysis/KmerAnalyzer.cs |
| B07 | PRIMER-TM-001 PRIMER-DESIGN-001 PRIMER-STRUCT-001 PRIMER-NNTM-001 PRIMER-HAIRPIN-001 PRIMER-DIMER-001 PROBE-DESIGN-001 PROBE-VALID-001 PROBE-LNATM-001 PROBE-EVALUE-001 | MolTools/PrimerDesigner.cs, MolTools/ProbeDesigner.cs, MolTools/NtthalDimer.cs, MolTools/NtthalHairpin.cs, Infrastructure/ThermoConstants.cs |
| B08 | CRISPR-PAM-001 CRISPR-GUIDE-001 CRISPR-OFF-001 RESTR-FIND-001 RESTR-DIGEST-001 RESTR-FILTER-001 | MolTools/CrisprDesigner.cs, MolTools/AzimuthRuleSet2.cs, MolTools/RestrictionAnalyzer.cs |
| B09 | ALIGN-GLOBAL-001 ALIGN-LOCAL-001 ALIGN-SEMI-001 ALIGN-MULTI-001 ALIGN-STATS-001 GENOMIC-COMMON-001 GENOMIC-MOTIFS-001 GENOMIC-ORF-001 GENOMIC-REPEAT-001 GENOMIC-SIMILARITY-001 GENOMIC-TANDEM-001 | Alignment/SequenceAligner.cs, Alignment/AnchorBasedAligner.cs, Infrastructure/AlignmentTypes.cs, Analysis/GenomicAnalyzer.cs |
| B10 | ASSEMBLY-OLC-001 ASSEMBLY-DBG-001 ASSEMBLY-STATS-001 ASSEMBLY-MERGE-001 ASSEMBLY-SCAFFOLD-001 ASSEMBLY-COVER-001 ASSEMBLY-CONSENSUS-001 ASSEMBLY-TRIM-001 ASSEMBLY-CORRECT-001 | Alignment/SequenceAssembler.cs, Chromosome/GenomeAssemblyAnalyzer.cs |
| B11 | ANNOT-ORF-001 ANNOT-GENE-001 ANNOT-PROM-001 ANNOT-GFF-001 ANNOT-CODING-001 ANNOT-REPEAT-001 ANNOT-CODONUSAGE-001 SPLICE-DONOR-001 SPLICE-ACCEPTOR-001 SPLICE-PREDICT-001 SPLICE-MAXENT3-001 SPLICE-MAXENT5-001 | Annotation/GenomeAnnotator.cs, Annotation/SpliceSitePredictor.cs |
| B12 | RNA-STRUCT-001 RNA-STEMLOOP-001 RNA-ENERGY-001 RNA-PAIR-001 RNA-HAIRPIN-001 RNA-MFE-001 RNA-PSEUDOKNOT-001 RNA-DOTBRACKET-001 RNA-INVERT-001 RNA-PARTITION-001 RNA-ACCESS-001 RNA-PKPREDICT-001 RNA-PKRECURSIVE-001 | Analysis/RnaSecondaryStructure.cs, Core/Turner2004Parameters.cs |
| B13 | MIRNA-SEED-001 MIRNA-TARGET-001 MIRNA-PRECURSOR-001 MIRNA-PAIR-001 MIRNA-CONTEXT-001 MIRNA-PCT-001 MIRNA-CLASSIFY-001 MIRNA-CLEAVAGE-001 | Annotation/MiRnaAnalyzer.cs |
| B14 | PROTMOTIF-FIND-001 PROTMOTIF-PROSITE-001 PROTMOTIF-DOMAIN-001 PROTMOTIF-PATTERN-001 PROTMOTIF-SP-001 PROTMOTIF-TM-001 PROTMOTIF-CC-001 PROTMOTIF-LC-001 PROTMOTIF-COMMON-001 PROTMOTIF-HMM-001 | Analysis/ProteinMotifFinder.cs, Analysis/Plan7ProfileHmm.cs |
| B15 | DISORDER-PRED-001 DISORDER-REGION-001 DISORDER-MORF-001 DISORDER-PROPENSITY-001 DISORDER-LC-001 EPIGEN-CPG-001 EPIGEN-METHYL-001 EPIGEN-DMR-001 EPIGEN-BISULF-001 EPIGEN-CHROM-001 EPIGEN-AGE-001 | Analysis/DisorderPredictor.cs, Annotation/EpigeneticsAnalyzer*.cs |
| B16 | PHYLO-DIST-001 PHYLO-TREE-001 PHYLO-NEWICK-001 PHYLO-COMP-001 PHYLO-BOOT-001 PHYLO-STATS-001 POP-FREQ-001 POP-DIV-001 POP-HW-001 POP-FST-001 POP-LD-001 POP-SELECT-001 POP-ANCESTRY-001 POP-ROH-001 | Phylogenetics/PhylogeneticAnalyzer.cs, Population/PopulationGeneticsAnalyzer.cs |
| B17 | META-CLASS-001 META-PROF-001 META-ALPHA-001 META-BETA-001 META-BIN-001 META-FUNC-001 META-RESIST-001 META-PATHWAY-001 META-TAXA-001 META-CHECKM-001 META-TETRA-001 | Metagenomics/MetagenomicsAnalyzer.cs, Metagenomics/TaxonomyTree.cs |
| B18 | PANGEN-CORE-001 PANGEN-CLUSTER-001 PANGEN-HEAP-001 PANGEN-MARKER-001 COMPGEN-SYNTENY-001 COMPGEN-ORTHO-001 COMPGEN-REARR-001 COMPGEN-RBH-001 COMPGEN-COMPARE-001 COMPGEN-REVERSAL-001 COMPGEN-CLUSTER-001 COMPGEN-ANI-001 COMPGEN-DOTPLOT-001 | Metagenomics/PanGenomeAnalyzer.cs, Analysis/ComparativeGenomics.cs |
| B19 | CHROM-TELO-001 CHROM-CENT-001 CHROM-KARYO-001 CHROM-ANEU-001 CHROM-SYNT-001 CHROM-ALPHASAT-001 CHROM-HOR-001 TRANS-EXPR-001 TRANS-DIFF-001 TRANS-SPLICE-001 | Chromosome/ChromosomeAnalyzer.cs, Annotation/TranscriptomeAnalyzer.cs |
| B20 | PARSE-FASTA-001 PARSE-FASTQ-001 PARSE-BED-001 PARSE-VCF-001 PARSE-GFF-001 PARSE-GENBANK-001 PARSE-EMBL-001 QUALITY-PHRED-001 QUALITY-STATS-001 | Seqeron.Genomics.IO/** |
| B21 | VARIANT-CALL-001 VARIANT-SNP-001 VARIANT-INDEL-001 VARIANT-ANNOT-001 SV-DETECT-001 SV-BREAKPOINT-001 SV-CNV-001 | Annotation/VariantCaller.cs, Annotation/VariantAnnotator.cs, Annotation/StructuralVariantAnalyzer.cs |
| B22 | ONCO-SOMATIC-001 ONCO-VAF-001 ONCO-DRIVER-001 ONCO-ARTIFACT-001 ONCO-ANNOT-001 ONCO-TMB-001 ONCO-MSI-001 ONCO-HRD-001 ONCO-LOH-001 | Oncology/OncologyAnalyzer.SomaticCalling.cs, .DriversArtifactsAnnotation.cs, .TmbMsi.cs, .HrdLoh.cs |
| B23 | ONCO-SIG-001 ONCO-SIG-002 ONCO-SIG-003 ONCO-SIG-004 ONCO-FUSION-001 ONCO-FUSION-002 ONCO-FUSION-003 | Oncology/OncologyAnalyzer.Signatures.cs, .Fusions.cs |
| B24 | ONCO-CNA-001 ONCO-CNA-002 ONCO-CNA-003 ONCO-PURITY-001 ONCO-PLOIDY-001 ONCO-ASCAT-001 ONCO-CLONAL-001 ONCO-CCF-001 ONCO-PHYLO-001 ONCO-HETERO-001 | Oncology/OncologyAnalyzer.CopyNumberPloidy.cs, .Clonality.cs, .PhylogenyHeterogeneity.cs |
| B25 | ONCO-CTDNA-001 ONCO-MRD-001 ONCO-CHIP-001 ONCO-HLA-001 ONCO-ACTION-001 ONCO-SV-001 ONCO-EXPR-001 | Oncology/OncologyAnalyzer.CtdnaMrdChip.cs, .ClinicalMisc.cs |
| B26 | ONCO-NEO-001 ONCO-MHC-001 ONCO-IMMUNE-001 MHC-NN-001 MHC-MATRIX-001 IMMUNE-NUSVR-001 | Oncology/OncologyAnalyzer.Neoantigen.cs, Oncology/MhcflurryAffinityPredictor.cs, Oncology/ImmuneAnalyzer.cs |

Paths are relative to `src/Seqeron/Algorithms/Seqeron.Genomics.<Project>/`.

### Batches B27–B33 — neoantigen mRNA vaccine pipeline (proposed 2026-11-10, NOT started)

The owner decided on 2026-11-10 that the implementation of every missing item of
[docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md](../../../docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md) joins the plan before the review continues, so that B01–B26 and the follow-up review cover
them. The units and their tiers are in `ALGORITHMS_ROADMAP.md` (section "Neoantigen mRNA vaccine pipeline") and the checklist
registry (63 units with the MCP ones, NEO-EXTERNAL-001 and the benchmarks: 55 new rows, 8 existing rows promoted). The seven batches below own the **new** files;
they are titled: B27 Read preparation, indexing and mapping; B28 Variant calling from reads, phasing, sample identity; B29 HLA typing, resources and data; B30 Neoantigen sources (mutant proteins); B31 Presentation, immunogenicity and selection; B32 mRNA construct design; B33 Post-vaccine monitoring, reporting, benchmark, streaming infrastructure.

| Batch | Units | Owned files (new, relative as above) |
|---|---|---|
| B27 | IO-BAM-001 IO-FAIDX-001 QC-ADAPTER-001 READ-DEDUP-001 READ-BQSR-001 IDX-FM-001 MAP-SEEDEXTEND-001 MAP-RNA-001 MAP-QUANT-001 | new files: IO/Bam*.cs, IO/IndexedFasta.cs, IO/FastqParser adapter extension (request to B20), Alignment/Read*.cs, Alignment/ReadMapper*.cs, Alignment/SplicedReadMapper.cs, Annotation/ReadQuantifier.cs, Indexing/FmIndex.cs (touches B05's src/SuffixTree/**: request) |
| B28 | VARIANT-SOMATIC-BAM-001 VARIANT-HAPLO-001 VARIANT-GLK-001 VARIANT-GERMLINE-001 VARIANT-NORM-001 PHASE-READ-001 ONCO-ARTIFACT-BAM-001 FUSION-READS-001 QC-IDENTITY-001 | new files: Annotation/SomaticCallerFromReads.cs, Annotation/HaplotypeAssembly.cs, Annotation/GermlineCaller.cs, Annotation/HaplotypePhaser.cs, Oncology/ArtifactFilterFromReads.cs, Oncology/FusionFromReads.cs, IO/SampleIdentity.cs |
| B29 | HLA-DB-001 HLA-TYPE-I-001 HLA-TYPE-II-001 ONCO-LOHHLA-001 MHC-WEIGHTS-001 DATA-RESOURCES-001 | new files: Oncology/HlaAlleleDatabase.cs, Oncology/HlaTyper.cs, Oncology/OncologyAnalyzer.HlaLoh.cs, Oncology/MhcflurryWeightPack.cs, Infrastructure/ResourceProviders.cs |
| B30 | NEO-PROTEIN-001 NEO-FRAMESHIFT-001 NEO-INFRAME-001 NEO-PHASED-001 NEO-FUSION-001 NEO-SPLICE-001 NEO-NONCANON-001 | new files: Oncology/MutantProteinBuilder.cs, Oncology/NeoantigenSources*.cs |
| B31 | ONCO-MHCII-001 NEO-PROCESS-001 NEO-STABILITY-001 ONCO-IMMUNOGEN-001 ONCO-NEOFITNESS-001 NEO-TCR-001 NEO-SELF-001 NEO-EXPR-001 NEO-RANK-001 NEO-EXTERNAL-001 | new files: Oncology/OncologyAnalyzer.MhcClassII.cs, Oncology/AntigenProcessing.cs, Oncology/NeoantigenImmunogenicity.cs, Oncology/SelfProteomeFilter.cs, Oncology/NeoantigenSelection.cs, Oncology/ExternalMhcPredictors.cs |
| B32 | MRNA-EPITOPE-ORDER-001 MRNA-LINKER-001 MRNA-SIGNAL-001 MRNA-CODON-STRUCT-001 MRNA-UTR-001 MRNA-TAIL-CAP-001 MRNA-MODNUC-001 MRNA-IVT-001 MRNA-IMMUNOSTIM-001 MRNA-STABILITY-001 MRNA-ASSEMBLE-001 | new files: MolTools/Mrna*.cs (reuses CodonOptimizer, RnaSecondaryStructure, RestrictionAnalyzer, MiRnaAnalyzer, ProteinMotifFinder without editing them) |
| B33 | TCR-ASSEMBLE-001 REPORT-VACCINE-001 BENCH-NEO-001 BENCH-MAP-001 BENCH-SOMATIC-001 BENCH-HLA-001 INFRA-STREAM-001 | new files: Oncology/TcrRepertoire.cs, Reports/VaccineReport.cs, tests/Benchmarks for the neoantigen set, Infrastructure/StreamingPipeline.cs |

Rules specific to these batches:
1. **Implementation first, review second.** Each unit is implemented under the Stage A/B protocol (`VALIDATION_PROTOCOL.md`) with Evidence and TestSpec; the batch then runs the usual loop (units → audit rounds → duplication sweep → heavy tier once → report) until `## Leftovers` has zero DOABLE items.
2. **Existing batches stay as defined.** Where a new unit has to change a file owned by B01–B26, it files a request under README → Ownership instead of editing the file; the known touch points:

| Owner batch | File(s) | Why it is touched |
|---|---|---|
| B05 | `src/SuffixTree/**` | IDX-FM-001 (derive BWT/occ from the ESA or build beside it); NEO-SELF-001 needs the protein/multi-string index |
| B09 | `Alignment/SequenceAligner.cs` | MAP-SEEDEXTEND-001 and MAP-RNA-001 reuse the local aligner as the extension step |
| B20 | `Seqeron.Genomics.IO/**` | IO-BAM-001, IO-FAIDX-001, QC-ADAPTER-001 extend the IO project; QC-ADAPTER-001 changes FastqParser |
| B21 | `Annotation/VariantCaller.cs, VariantAnnotator.cs` | NEO-PROTEIN-001 consumes VariantAnnotator transcripts; VARIANT-* units share the Variant types |
| B25 | `Oncology/OncologyAnalyzer.ClinicalMisc.cs` | HLA-DB-001 and ONCO-LOHHLA-001 extend the HLA nomenclature code |
| B26 | `Oncology/OncologyAnalyzer.Neoantigen.cs, MhcflurryAffinityPredictor.cs` | ONCO-MHCII-001, ONCO-IMMUNOGEN-001, MHC-WEIGHTS-001 share MhcClass, BindingStrength and the weight-pack format |
| B02/B12 | `MolTools/CodonOptimizer.cs, Analysis/RnaSecondaryStructure.cs, Core/Turner2004Parameters.cs` | MRNA-CODON-STRUCT-001 and MRNA-MODNUC-001 reuse these; modified-nucleoside parameters go in a new file, not into Turner2004Parameters.cs |

3. **Queue position.** After B26 and before the finishers and Phase 2: the cross-batch deduplication and the final ledger must see all code, so they wait for B27–B33. Launching a batch needs the owner's yes (the "Decide before spending" rule); nothing is started by this entry.
4. **No clinical claim.** Every report and README of these units states: research-grade, alpha, not for clinical or diagnostic use.
5. **Data and licences.** MHCflurry weights (MHC-WEIGHTS-001), IMGT/HLA, reference genomes, proteomes and variant databases are inputs the caller supplies or a resource provider fetches; nothing large or non-redistributable is committed (the same rule as ONCO-MHC-001 and ONCO-IMMUNE-001 in `LIMITATIONS.md`).

6. **MCP is part of Done.** Every unit of B27–B33 ships its MCP tools (gold-standard binding, Schema+Binding test, `{tool}.md` + `{tool}.mcp.json`, as in `docs/mcp/MCP_STATUS.md`); the review of the unit includes them. Large inputs are passed as workspace handles (MCP-WORKSPACE-001), not inline.

7. **No Done without a reference comparison.** A unit that ports or reimplements a published tool is not Done until it is compared with that tool on a data set with known truth, against a numeric threshold proposed before the measurement, approved by the owner and checked on data not used while writing the code (units BENCH-NEO-001, BENCH-MAP-001, BENCH-SOMATIC-001, BENCH-HLA-001, plus the oracle comparisons of the Stage A/B protocol). Speed at genome scale is measured separately on a larger machine as a hand-off package. External-tool inputs (BAM, VCF from BWA, GATK and others) are a first-class path. A shortfall is written into `LIMITATIONS.md` as a measured number.
### Batch B34 — MCP exposure and workflow for the pipeline (proposed 2026-11-10, NOT started)

| Batch | Units | Owned files (new) |
|---|---|---|
| B34 | MCP-ONCO-001 MCP-GAP-001 MCP-WORKSPACE-001 MCP-VACCINE-FLOW-001 | `src/Seqeron/Mcp/Seqeron.Mcp.Oncology/**`, the shared workspace/provenance helper of the MCP servers, `.claude/skills/seqeron-vaccine/**` (+ edits to the skills `seqeron-oncology` and `seqeron-discovery`, which currently say there is no oncology MCP server) |

MCP-ONCO-001 wraps code that already exists, so it does not wait for B27–B33 and may run first; MCP-WORKSPACE-001 precedes the MCP work of B27–B33; MCP-VACCINE-FLOW-001 comes last. The same launch rule applies: nothing starts without the owner's yes.

## Phase 2 (after all batches) — cross-batch deduplication

A dedicated session collects every *Cross-batch dedup request* from the batch reports, runs a
whole-repo duplication sweep, and removes each confirmed duplicate by routing callers to the
canonical implementation (behaviour-preserving, tests green). Then the orchestrator consolidates
the ledger, findings register and wiki.
