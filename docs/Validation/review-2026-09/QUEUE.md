# Review campaign queue (orchestrator state)

The orchestrator (cloud session until 2026-10-02, then a local session — see LOCAL_RUN.md) keeps this file current
and commits it after every change. Batch definitions (units, owned files) are in README.md → "Batches".

## Standing user rules
- **Max 2 batches concurrently.** Launch the next pending batch only when a slot is free.
- **Pause on request.** "Пауза / стоп / только Bxx" from the user overrides the queue until the user says otherwise.
- **Rate limits:** ignore `allowed_warning`; when a session ends with a usage/session limit, relaunch it as a resume
  right after the reset time (never in a loop before the reset).
- **Finish everything doable:** a batch is done only when its `## Leftovers` has zero DOABLE items
  (LIMITATIONS proposals count as leftovers). Otherwise run a FINISHER for that batch before moving on.
- **Order inside a batch:** units → completeness-audit loop → duplication sweep → final audit → heavy tier once → report.
- **Test tiers:** full fast tier per unit; targeted tier per audit WP; full fast tier once per audit round; heavy tier once.
- **No lost work:** small WPs pushed immediately; auditor worklist persisted in Bxx.md; WIP branch
  `claude/stoic-maxwell-0olr2z-wip-<BATCH>` every ~20 min.
- **Queue order:** new batches first (B08 … B23, B25, B26), THEN finishers FIN-B01/B02/B03/B24
  (re-audit their reports first — later batches may have resolved items), THEN Phase 2 (cross-batch dedup),
  THEN final consolidation (VALIDATION_LEDGER, FINDINGS_REGISTER, wiki ingest, final summary).
- **Neoantigen mRNA vaccine pipeline (owner 2026-11-10):** the owner put the implementation of every missing/partial item of `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` into the plan so that the review covers it: 63 units (55 new checklist rows, 8 promoted), new batches **B27–B33** plus **B34** for the MCP exposure of the pipeline (README → "Batches B27–B33"), `ALGORITHMS_ROADMAP.md` section "Neoantigen mRNA vaccine pipeline". MAP-SEEDEXTEND-001 and VARIANT-HAPLO-001 are reinstated (were Dropped). Queue position: after B26, before the finishers and Phase 2. Every unit ships its MCP tools; a new `Seqeron.Mcp.Oncology` server is unit MCP-ONCO-001 (B34, independent of B27–B33). **Proposed, not started; each batch launch needs the owner's yes.**
- **Suffix-tree upgrade plan (ST-UPGRADE, stages 0–8):** proposed, NOT approved — do not start without the user's yes. **Update 2026-11-19:** the owner approved S0 and S1 earlier (S1b: 2026-11-09) and asked to continue through the end of S1b without stopping; before S2 the approval is manual again, S2-S8 are NOT approved; see `docs/refactoring/suffix-tree-upgrade/PROGRESS-S1.md` "Owner decisions 2026-11-19". Plan, competitor matrices (13 tools × 24 properties × 81 functions) and benchmark: `docs/refactoring/suffix-tree-upgrade/` (2026-11-03).
- **All DOABLE before the sweep; a halted item becomes a hand-off package (user 2026-10-21 23:45):** "Все дуєбл
  повинно бути зроблене до дедублікації. Без виключення. Якщо щось зупиняється - робиш пакет і просиш мене виконати на
  іншому середовищі і віддати тобі результат." So the "environment obstruction" wording I had invented for D19 is
  **withdrawn** — it was never a campaign category and it contradicted the Definition of Done. Full rule now in README
  "Definition of Done". Consequence for B08: **D19 stays DOABLE**, the batch is not finished, and the duplication sweep
  must not precede it; the D19 hand-off package is `docs/Validation/review-2026-09/D19-handoff.md`. **Closed 2026-10-25:** the owner implemented it externally and the result was integrated as **F90** (`798136f1`) after independent oracle verification and a full fast-tier re-run here (18775/0). The rule stands as the way any future halted item is handled — it worked end to end.
- **Never send the owner's identity to a source host (2026-10-15, after a real slip):** a B08 WP10 subagent put the
  owner's e-mail in a `User-Agent` header on an `en.wikipedia.org` request. Nothing was committed, later requests used
  a generic header, and the e-mail appears nowhere in the tree (checked). The session's own guard lived only in its
  scratchpad, so the rule now sits in README "Campaign rules" where every session reads it: no e-mail, name or account
  id in any header, UA string, URL, query or payload when fetching a reference; neutral UA; binds every subagent too.
- **Decide before spending (user 2026-10-14, after the B08 restarts):** before any interrupt, relaunch or new session
  that costs real money, say the cost and the expected gain first, and do not retry while the cause of the failure is
  still true (e.g. the model fallback is account-wide at that minute — then report and wait, do not relaunch). A batch
  already flagged unfinishable gets no further spend without the user's decision. Never create a session for work the
  user may be restarting themselves — ask who does it. Waste this rule exists to prevent: the 10:53 B08 relaunch
  ($10, the fallback was account-wide and the new session fell back too), ~$199 spent on resume-2 without first asking
  whether an off-model B08 was worth full price, and the duplicate FIN-B03 at 14:03 ($0.22).
- **Scope of a model re-verification pass (user 2026-10-14) — this is the SPEC of the pass that is now DEFERRED, not cancelled (see the 5-5-debt rule below): when the debt is eventually paid, this is what the pass does.** Off-model work does NOT have to be redone. What is
  model-independent stays valid — oracle numbers recorded in Evidence (CRISPOR, Biopython Restriction, matrices read
  from the papers), the tests that lock them bit-exactly, and the cited source line or formula. What needs a pass on
  claude-opus-5-5 is the judgement: which convention is canonical where sources disagree, whether a divergence is a
  defect or a documented deviation, whether a BLOCKED proof really proves it, whether an unsourced heuristic may stay.
  So the owed B08 pass — and now B02's as well — is a REVIEW of those decisions against the recorded evidence, not a
  re-run of the batch, and it must check each test expectation against the oracle number in Evidence: green tests
  written off-model can lock in a wrong expectation. Every off-model F-entry must therefore carry its oracle number in
  Evidence. This pass is **owed, not scheduled** — nothing is launched for it now, and it does not block any batch.
- **Model — claude-opus-5-5 for EVERY session (user 2026-10-14):** these are algorithms; output from another model
  does real damage, so the model is checked, never assumed. `create_session`'s `model` is not always honoured.
  Verify right after launch AND at every check-in with `get_session`: BOTH `session_context.model` and
  `external_metadata.last_served_model` must read `claude-opus-5-5` (a turn-level fallback shows up only in the
  latter). If 5-5 cannot be served: **let the session run as it is** and record what was produced on which model
  under "5-5 debt" below. This applies to every session of the campaign, including the orchestrator's own and any
  future resume/finisher, not only to the session where it was first noticed.
- **SUPERSEDED — the 5-5 debt is a note, not a blocker (user 2026-10-14 23:15):** "На 5.5 не запускається — так і не
  запуститься. Що ти хочеш від нього? На 5-му перевірив? Ок? Помітив, що борг 5.5 і все." Subagents are served
  `claude-opus-5` and will keep being served it, so withholding completion over the model blocks the campaign on
  something no session can fix. From now on: work verified on claude-opus-5 **counts as verified**; the batch is
  finished when its `## Leftovers` has zero DOABLE items, and **no session is launched for the sole purpose of clearing
  the debt**. But the debt is **not written off** (user 23:30: "Не треба прибирати всі згадки про відкладену перевірку
  на 5-5. Вони потім, наступного разу, не скоро будуть валідуватись. Ми повинні помітити і залишити до наступного
  разу"): every off-model entry stays listed under "5-5 debt" as an **owed, deferred pass**, with the F-entries named,
  so that whenever a model that is actually served can do it, the pass knows exactly what to re-read. The campaign's
  final consolidation carries that register forward instead of closing it. The rule above still stands for what it is
  good for: always check and record which model served a session, and never silently pretend a session ran on 5-5.
  (VER-B02, launched at 23:09 to clear B02's debt, was stopped under this rule after ~6 minutes — the pass it was to
  run is deferred, not cancelled.)

**Subagents fall back off-model even when the lead does not (2026-10-14).** FIN-B02's lead was served claude-opus-5-5
for its whole run while its subagents were served `claude-opus-5` — including both of its own re-verification reviewers.
So the launch-time model check on the lead is NOT sufficient: for any pass whose deliverable *is* the model (a 5-5
re-verification), every judgement must be made in the lead's own context and subagents used only for verdict-free
retrieval (install a tool, run a command, grep, list file:line). And such a pass that is itself served off-model
produces nothing. Under the superseding rule above this no longer blocks anything: it is the reason the 5-5 debt
is simply recorded instead of chased.

## State (2026-12-24) — owner lifted the pause for B14-B24
- B21 RESUMED by the owner 2026-12-24 23:45 UTC: resume at = the B19 `Mc_*` fuzz failures, then the full fast tier, then WP8 (B21.md "## PAUSED").
- B14 RESUMED by the owner 2026-12-24 23:45Z: audit loop, one duplication sweep, heavy tier once, `## Leftovers`; the TMHMM reference run stays an open owner request and is not waited for.
- B14 NOT RUNNING (correction to the line above): auto mode in the B14 session denied launching the round-7 audit subagent (reason given: Undermining Oversight); it was not retried or worked around, no B14 code work has been done since the resumption; waiting for the owner's approval in that session.
- B21 NOT RUNNING (2026-12-24, correction to the line above): auto mode in the B21 session denied launching the resume subagent; no B21 code work has been done; waiting for the owner's approval in that session.
- B17 RESUMED by the owner 2026-12-24 23:44 UTC (scheduled task "Resume B17"): full fast tier on the merged head first, then push and continue the audit loop.

## State (2026-12-23) — wave 1 of the NEW batches B27-B34 launched on the owner's word ("Так. Згоден. По хвилях.")
- B26 PAUSED by the owner 2026-12-23 about 18:50 UTC: done = six units with verdicts (F1-F27), audit round 1 worklist persisted and WP1/WP2/WP3/WP5/WP6 implemented (F28-F41), B24 `RMersenneTwister` dedup, last full fast tier 29331 passed / 0 failed at `28280ae30` (round-1 changes not yet through the full fast tier); open = A1-8 (default signature matrix = ABIS) and A1-9 (validation + deterministic order), then round-1 full fast tier, audit round 2.., duplication sweep, final audit, heavy tier; resume at = B26.md Leftovers. `EstimateInfiltration` now enforces `LimitationPolicy` ("ONCO-IMMUNE-001"): B34 must not add the planned guard.
- B27 PAUSED by the owner 21:17 UTC: done = IO-FAIDX-001 complete (U1-U9) incl. U8 fixes (BGZF/.gzi, F1-F5), merged with B20's BgzfReader and pushed; build 0/0, targeted and Parsers MCP tests green, full fast tier on the merged state not completed (part Unit.Oncology+Annotation 8460/8460); open = that full fast tier and the 8 other units (not started); resume at = full fast tier, then QC-ADAPTER-001.
- B23 PAUSED by the owner 2026-12-23 17:43 UTC: done = all 7 units, audit round 1 closed, round 2 up to WP19 pushed (F1–F96; Arriba and STAR-Fusion ports equal to the executed originals; solution build 0 errors, targeted tier 7 139 passed / 0 failed); open = WP20 (STAR-Fusion front end, half finished, only on `claude/stoic-maxwell-0olr2z-wip-B23`), WP21–WP25, full fast tier, audit round 3, duplication sweep, final audit, heavy tier; resume at = `B23-handoff.md`.
- B22 PAUSED by the owner 2026-12-23 14:42 UTC: done = all 9 units with verdicts, F1–F18 pushed, audit rounds 1–3 (solution build 0 errors at afc8b25e6); open = #4 SGZ (DOABLE, halted by the auto-mode classifier, B22-SGZ-handoff.md), then duplication sweep, final audit round, heavy tier; resume at = B22.md Leftovers.
- B34 PAUSED by the owner 14:33 UTC: done = MCP-WORKSPACE-001 complete and landed (234 tests, 0 failed, independent Stage A/B + 12-defect fix phase closed); MCP-ONCO-001 U1-U6 complete in substance (187 tools, 187 machine-verified doc pairs, algorithm page, 1596/1602 green, 0 errors / 0 warnings) but **not landed**; MCP-GAP-001 U1-U3 complete (38 gap items audited: 32 exposed, 5 need tools, 1 not exposable; the roadmap's RNA-partition-function and SAM-parser gaps are refuted - those tools already exist). open = MCP-ONCO-001 stays off the campaign branch because 2 of its 6 red tests (G1, G6) are this batch's own binding defects, and 8 defects (G1-G6, A1-A3) are recorded unfixed - the fix pass was paused mid-G1 and reverted its source edits; MCP-GAP-001 U4 tests written but NEVER compiled or run (no red counts; its four MCP test projects do not compile, the four server projects are untouched and still build); U5/U6 not started; MCP-VACCINE-FLOW-001 never started (waits on B27-B33). resume at = MCP-ONCO-001 fix pass G1 -> G6 -> G2/G3/G4/A1/A2/A3, then the independent Stage A/B (which must audit the ~12 substantive test changes and ~61 Assert.Throws -> Assert.Catch conversions the code agents made themselves), then land, then MCP-GAP-001 U4 red counts -> U5 -> U6. Everything is on `claude/stoic-maxwell-0olr2z-wip-B34` (head `552f4241a`); the campaign branch carries only the report and the cross-batch notices. See B34.md `## State / WIP`.
- B30 PAUSED by the owner 14:34 UTC: done = NEO-PROTEIN-001 U1-U3 pushed (Evidence, varcode oracle corpora, TestSpec); open = U4 red tests + U5 implementation on the WIP branch, U6-U9, other units; resume at = NEO-PROTEIN-001 U5. See B30.md State / WIP.
- B31 PAUSED by the owner 14:06 UTC: done = U1-U3 (Evidence, oracle, TestSpec) of all eight units NEO-PROCESS/STABILITY/TCR/EXPR/EXTERNAL, ONCO-IMMUNOGEN/NEOFITNESS/MHCII; NEO-TCR-001 fully landed except MCP (81b6aa82, 38 tests, fast tier green); open = red/unverified WIP in kept worktrees (IMMUNOGEN: S3236 analyzer error at NeoantigenImmunogenicity.cs ~426, tests not run; STABILITY: builds, tests not run; EXPR: tests not built/run; PROCESS: 6 analyzer errors S3236/S127), NEOFITNESS/MHCII/EXTERNAL U4-U7 not started, NEO-SELF WAITING (collection index), NEO-RANK last, all MCP WAITING ON MCP-ONCO-001; resume at = worktrees /home/user/wt-<unit> (WIP branches claude/stoic-maxwell-0olr2z-wip-B31-<unit>), fix build, run targeted tier, U6 docs, land, then the next units; then one full fast tier.
- The owner approved the plan in waves and asked that the units are first built from sources (documentation, descriptions, reference implementations, test data), with tests that follow the theory and not the code, in the structure of the current tests, and then polished like B01-B26. Prompt: `tools/review/prompts/IMPLEMENT_PROCESS.md` (sources -> oracles -> TestSpec -> tests red -> code green -> docs -> MCP -> independent Stage A/B -> push; then the FULL_PROCESS loop). Created 2026-12-23 07:42 UTC, tags `implement`.
- Wave 1: B34 `session_015WLziT8kyHD2QuHJAHaKqM` (MCP-WORKSPACE-001 first), B27 `session_015WLziQTQ4FXEHurPPkRjiD`, B29 `session_015WLziQzzbkrCQgY3ARxTb1`, B32 `session_015WLziQgf33pckk81HrLCqt`.
- Wave 2 (B28, B30, B31) starts when B27 has pushed IO-BAM-001 and MAP-SEEDEXTEND-001 and B29 has pushed DATA-RESOURCES-001 and HLA-DB-001. Wave 3: B33, MCP-VACCINE-FLOW-001 and finishers for units marked WAITING. Nothing of wave 2-3 starts without the orchestrator re-checking the branch.
- **Wave 2a: B30 and B31 launched 2026-12-23 12:04 UTC** on the owner's question "Вже можна запускати наступні хвилі?". The condition above was not met to the letter (B27 had pushed IO-FAIDX-001 only, B29 had pushed the code of DATA-RESOURCES-001 but HLA-DB-001 was at red tests), but the dependency columns of the ROADMAP show that most units of B30 and B31 need nothing that is missing; the units that do are WAITING by the rule of `IMPLEMENT_PROCESS.md` section 1. B30 `session_015WLziUUc7DcB13irDV5qUA` (NEO-PROTEIN first; NEO-PHASED waits for PHASE-READ-001 of B28, NEO-SPLICE and NEO-NONCANON for MAP-RNA-001 of B27), B31 `session_015WLziPmZgL8Lo9EskLz98H` (independent units first; ONCO-MHCII and NEO-EXTERNAL wait for the code of MHC-WEIGHTS-001, NEO-SELF for the collection index of the suffix-tree campaign, NEO-RANK last). **B28 is not launched**: only VARIANT-NORM-001 has no dependency on B27 (the other eight need IO-BAM-001, MAP-SEEDEXTEND-001 or MAP-RNA-001); it starts when IO-BAM-001 is on the branch. B33 and the finishers stay wave 3.
- **B12 task session** (owner's word 2026-12-23 11:30 UTC: "Запусти B12 - там для неї прийшло завдання"): the entry 3c of `B13-to-others-requests.md` (Turner 1999 mode of the free-energy / enthalpy model, approved by the owner in the B13 session) plus the open entry 3b (`minLoopSize` overflow). The review session of B12 (`session_015WLziTrsXDQMeUjkZySz4a`) was running its audit loop and the orchestrator cannot message a cloud session, so a separate session was created for the task: `session_015WLziRFawQPcyeL6Fo5oss`, tags `B12`, `implement`, `request-3c`, same branch and rules (implementation cycle of `IMPLEMENT_PROCESS.md`, 2004 default unchanged, UNAfold tables not to be used, ViennaRNA as oracle only).
- **B12 task session finished (2026-12-23):** requests 3b (already fixed by `c6623eb9`) and 3c (Turner 1999 / parameter-file energy model; `517c4ccf`, `f2cf361c`, `6c6e9022`) closed; exact ViennaRNA 1999 parity only with a caller-supplied par file (built-in set 1 077/3 000), see `B12.md` "Post-completion changes: request 3b and 3c"; pushed at `3f7753b8`. **PAUSED** on the owner's word (2026-12-23): all work committed and pushed, nothing running or scheduled; only the licence question under "Requests to the owner (open)" is pending (default: the par file stays out).

## State (2026-12-23) — owner pause
- B32 PAUSED by the owner 17:57 UTC: done = 9 of 10 units (all but MRNA-EPITOPE-ORDER-001) through independent check, audit round 1 worklist persisted, C7 (IMMUNOSTIM primary-source retry, data-blocked with proof), C6 sources (Krueger 2015); open = rest of audit round 1 (A1-A5, B1-B3, C1b-C5, C6 code, C8-C13), round 2, sweep, final audit, heavy tier, EPITOPE-ORDER (waits on NEO-RANK-001); resume at = MODNUC C1b (ViennaRNA 2.8.0 JSON tables, see audit file) then CODON-STRUCT B3/C12; STABILITY B2 uncommitted work is on claude/stoic-maxwell-0olr2z-wip-B32.
- B25 PAUSED by the owner 2026-12-23 17:40 UTC: done = 7 units (F1–F70), audit rounds 1–2, R3-2/R3-3; open = A12 (owner hand-off), R3-1, R2-B5, sweep, final audit, heavy tier once; resume at = R3-1 (see B25.md State block).
- B21 PAUSED by the owner 2026-12-23 18:29 UTC: done = all 7 units with Stage A/B verdicts (F1–F41), audit round 1 WP1–7, 9, 16, 17 (HGVS), 19, 25–27 pushed (F42–F66); open = R1-17, F66 HGVS points, WP8, 10–15, 20–24, WP28 (wiki, for the orchestrator), full fast tier after the audit WPs, audit round 2, duplication sweep, final audit, heavy tier; resume at = full fast tier, then WP8. See B21.md "## PAUSED".

## State (2026-12-24) — B14-B23 resumed on the owner's word ("Запусти від B14 до B24")
- 2026-12-24 23:44 UTC: the owner's word lifted the pause for the range B14 to B24. Resumed with a poke-only scheduled task into the existing session (message: resume from your own pause note, merge the branch first, same rules, one State line "RESUMED by the owner"): B14, B15 (R2-A8 next), B17 (decision: run the full test set, then push), B18 (the InParanoid comparison stays an open request to the owner, not waited for), B21 (the 5 failing `Mc_*` annotation fuzz tests reported by B19 first), B22, B23.
- Not resumed because finished: B16, B19, B20 (reports with `## Leftovers`, zero DOABLE). B24 is not run (finished 2026-10-10; the owner's earlier decision "Ні, не запускати" stands). **Still paused by the owner's earlier word and not in this range: B25, B26 and the build batches B27 to B34 (B28 not launched).** They wait for the owner.

## State (2026-12-22, later) — B14-B23 launched together on the owner's word (all 10 at once)
- Owner's word: "Я хочу, щоб ти запустив сесії для B14-B24 ... за тим самим принципом" and, asked about waves, "Всі 10 одразу". This overrides the rule "max 2 batches concurrently" for this launch (B09, B12, B13 were already running). B24 is not launched: it is already in "Finished batches" (FIN-B24 2026-10-10).
- Fresh sessions, one per batch B14-B23, prompt `tools/review/prompts/FULL_PROCESS.md` with the batch id (finish the first-pass units, audit loop to zero DOABLE, one duplication sweep, heavy tier once, `## Leftovers`). Model rule unchanged: claude-opus-5-5, checked by `get_session`. No pull request, no push to master.
- Sessions (created 2026-12-22 22:37 UTC): B14 `session_015WLziUQfi9uQq4GJzU16vW`, B15 `session_015WLziQKSL2ejdNF9Ro4LJ9`, B16 `session_015WLziRKuti5pVdEs3g1oFR`, B17 `session_015WLziSVqi9nkWU1fnK3HaQ`, B18 `session_015WLziRTYmtgYx86Vi7EaBa`, B19 `session_015WLziSNfNDDL97a6j8pDMS`, B20 `session_015WLziQBeH3EYUcwommADuH`, B21 `session_015WLziSrmYSN92S2eWAJmLu`, B22 `session_015WLziStiPApkKBSnnwMbst`, B23 `session_015WLziT99HuGWnzeqA59fSb`.
- **B25** added by the owner's word ("Тоді 25", 2026-12-22 22:43 UTC): same prompt and rules, `session_015WLziUHNfqcgDWtWZD1Ymr`. B24 stays unlaunched (owner: finished, do not re-run).
- **B26** added by the owner's word ("Запусти ще 26", 2026-12-23 07:17 UTC): same prompt and rules, `session_015WLziR4ZuC8kziceGKVKpg`, the model it was served on is recorded by `get_session` (`last_served_model` differed from the configured one at 07:17 UTC), so rule 8 of the prompt ("## Model provenance") applies as for the other sessions of this wave.
- **Model, owner's answer 2026-12-23 ("Лишаємо Sonnet"):** between 22:47 and 22:49 UTC the running review sessions were switched from the required model to another one (recorded on each session as a user switch). The owner keeps it: no switch back and no relaunch. Rule 8 of the prompt still applies (each report states which turns ran on which model, under "## Model provenance"); the "5-5 debt" register is unchanged.
- **B29 PAUSED by the owner 2026-12-23 14:03 UTC:** done = DATA-RESOURCES-001 and MHC-WEIGHTS-001 code+docs pushed (fast tier green), HLA-DB-001 red tests written; open = HLA-DB-001 code (subagent was mid-unit; its result will be committed only if green, else WIP branch -wip-B29), Stage A/B checks, MCP tools (B34), HLA-TYPE-I/II and ONCO-LOHHLA (B27), audit loop; resume at = finish HLA-DB-001 U5/U6 then U8 checks.

## State (2026-12-22) — B04 repeat pass, B02 (R8, R13, 5-5 debt) and B05 repeat pass launched on the owner's word
- **B04** (reopened 2026-12-04): resumed 08:35 UTC in `session_01EK7xtrWcHcgomNFa7DvrKF` (B04 resume2, unarchived; trigger `trig_013LhWYT3whbAcQ81qRGaWd8`). Worklist B04-R1 .. R4 plus audit round 6 in `B04.md`; B04-R2 (TRF binary parity) to be done by building TRF natively in the session's container instead of waiting for the owner's run. Served model at 08:49: `claude-opus-5-5` (both fields).
- **B02**: owner's word 2026-12-22 "Запустити збережену сесію B02" for R8 (citation re-attribution, three Evidence files), R13 (the 31 remaining `IsNullOrEmpty` guards of `MolToolsTools.cs`, B07 and B02 regions) and the **5-5 debt pass** of the B02 row below. This overrides, for B02 and for this once, the rule "no session is launched for the sole purpose of clearing the debt"; the model-check rule stands: `get_session` at launch and at every check-in, both fields must read `claude-opus-5-5`; if a fallback happens the session runs on and the report records which turns ran on which model. Session: `session_016tDCWJHjR3NXKjhHLFynHz` (FIN-B02, unarchived 2026-12-22: at unarchive its `session_context.model` and `last_served_model` read `claude-opus-5-5`, **but `get_session` at 09:12 UTC, when the work began, read `claude-opus-5` in both** — so R8, R13 and the debt pass all ran off-model and the debt row stays OWED; VER-B02 `session_015916Bdb7VvK2GSYCTiNjbG` was the session made for this pass but its record now reads `claude-opus-5` in both fields after the October fallback, so it would not run on 5-5 and was left archived). The judgement review is done in the lead's own context, not in subagents (subagents were where the fallback happened).
- **B02, fresh 5-5 session (owner's word 2026-12-22 "Спробувати свіжу")**: FIN-B02's pass was served `claude-opus-5` (`26d5c8f25`, debt stays OWED), so the owner asked for a fresh session with `claude-opus-5-5` for the judgement review of the ten off-model entries and the WP27a/b verdicts. Prompt `tools/review/prompts/B02-5-5.md`. The model check applies at creation and at every check-in; a session served off-model at creation is interrupted (nothing produced off-model counts). The debt row turns PAID only if every judgement was made in the lead's own context on 5-5.
- **Why the 5-5 passes keep falling back — `safety_stopped` (observed 2026-12-22 15:05 UTC, session_015WLziUAcNVXMLHmPbLiLkw).** Three session records compared on the same account, environment and `rate_limit_info` (`seven_day`, `allowed_warning`, resets 2026-12-23 ~14:00 UTC): B04 `session_01EK7xtrWcHcgomNFa7DvrKF` — 1M window, `autocompact_state.source` `model-default`, **no** `safety_stopped`, served `claude-opus-5-5` in both fields all day; FIN-B02 `session_016tDCWJHjR3NXKjhHLFynHz` — same 1M `model-default` window, `safety_stopped: true`, served `claude-opus-5`; this fresh session — 400K `experiment` window, `safety_stopped: true`, served `claude-opus-5`. So the context-window size and the rate limit are NOT the cause (FIN-B02 has B04's window and still fell back). What correlates is **`external_metadata.safety_stopped: true`**: it is set on every session that was downgraded and absent on the one that held 5-5, and the downgrade rewrites BOTH `session_context.model` and `last_served_model` while `configured_model` stays `claude-opus-5-5` — exactly the signature recorded in the rows below. In this session the flag was already set on the second `get_session`, i.e. during turn 1 while only reading campaign files. The flag is on ALL THREE B02 5-5 attempts (VER-B02 in October, FIN-B02, this one) and on none of the other batches' sessions, so a fourth fresh B02 session is likely to fall back the same way; the cause looks specific to this task's material rather than to luck. `get_session` does not expose the stop's reason — that needs a look from outside. **Practical gate for any future pass: require `safety_stopped` absent as well as both model fields reading `claude-opus-5-5`.**
- **B02 5-5 pass routed to the 5-5-served session (2026-12-22 15:13 UTC, owner's word "мені треба щоб це відпрацювало").** Since no fresh session has held 5-5, the judgement review was handed to the only session observed on `claude-opus-5-5` that day — B04's `session_01EK7xtrWcHcgomNFa7DvrKF` (idle, its own worklist closed 14:59, ~550K of its 1M context free) — by scheduled task `trig_01HQeNwAwL7R4c4pGHTWCuJe` (`persistent_session_id`, fired at once; no `send_message` tool is exposed to a child session). Its prompt carries the model gate above, a re-check before every single entry's verdict, the lead-context-only rule, and the instruction to write nothing and record the failure if the gate fails — so the route cannot produce off-model output. A sibling session's lead satisfies the rule's purpose (a session's model is externally observable with `get_session`, unlike a subagent's). It is told not to touch B04's files, `src/SuffixTree/`, `tests/SuffixTree/`, `docs/refactoring/suffix-tree-upgrade/`, `wiki/` or the workflows.
- **SUPERSEDED 2026-12-23: the B02 5-5 debt row is PAID** (judgement pass on `claude-sonnet-5-5` by the owner's explicit permission, `be5a556e5`; substitution recorded in the row, reopenable by a word). Closed 2026-12-23 and again confirmed on the owner's "Виріши і закрий"; no further pass is owed. The paragraph below is the earlier decision, kept as history. **Owner decision 2026-12-22, after the opus-5 judgement review: the B02 5-5 debt row STAYS `OWED` ("Тримати OWED").** The judgement review of the ten entries and the WP27a/b verdicts was made on `claude-opus-5` at the owner's instruction ("Та ну її ту зміну. Роби на поточній") once five sessions in a row had been downgraded, and it is recorded as a `claude-opus-5` pass in B02.md. It is **not** counted as the 5-5 pass and the row is **not** to be closed as obsolete: the measurements and now the judgement rationale are both on the record, so what a future session served `claude-opus-5-5` still owes is the judgement alone. No further session is to be launched for the debt (standing rule 2026-10-14); do not re-ask whether to close it. **Superseded 2026-12-23:** the owner then allowed the pass on `claude-sonnet-5-5` ("Зроби це на Сонет 5.5 Дозволяю"); it was run and the row is **PAID** with that substitution (see the row below).
- **B05** (reopened 2026-12-04): owner's word 2026-12-22 "Запустити B05". Resumed in `session_014FsfsKRWf1zu4dYb9nCF6G` (B05 resume2, unarchived). Worklist B05-R1 (private EDNAFULL → `OverlapAlignment`), B05-R2 (private EBLOSUM62 → `ProteinAligner`), B05-R3 (fold check), register R11 (`find_degenerate_motif` semantics), the BLOCKED Bucher 1990 item re-tried, then the audit loop. The launch prompt is `tools/review/prompts/B05.md`; it forbids touching `src/SuffixTree/` and `tests/SuffixTree/` although the Batches table lists them for B05 (the S3 stage shares the branch). The model-check rule stands: `get_session` at launch and at every check-in, both fields must read `claude-opus-5-5`.
- Running together with B10, B13, B04 and B02 (B09 idle-open): above the usual maximum of two batches, by the owner's explicit order.

## State (2026-12-04) — B04 and B05 REOPENED by the owner (requests from B10); B10 still running
- Owner instruction 2026-12-04: add the B10 cross-batch tasks to B04 and B05 and remove their "finished" status so that a repeat pass
  does them. Done: new section "Reopened 2026-12-04" with an audit worklist in `B04.md` (B04-R1 non-ASCII folds in `SequenceComplexity.cs`
  and `RepeatFinder.cs`, B04-R2 TRF binary-parity integration after the owner's container run, B04-R3 DUP_MAP closure) and in `B05.md`
  (B05-R1 private EDNAFULL → `OverlapAlignment`, B05-R2 private EBLOSUM62 → `ProteinAligner`, B05-R3 fold check). B04 and B05 are
  therefore **no longer "fully done"**: each has DOABLE items in its worklist until a finisher pass lands them (full fast tier, commit,
  `## Leftovers` zero DOABLE). B09 task list: `B10-to-B09-requests.md` (the B09 session could not be messaged from the B10 session —
  forward it by hand).
- B10 hand-off container for the real reference binaries: `tools/review/b10-binaries-handoff/`, runbook `B10-binaries-handoff.md`.
- 2026-12-22: **B04-R4 added** to the `B04.md` worklist — the one B06 request still open against B04 (`SequenceComplexity.ShannonEntropyBits` / `KmerAnalyzer.ShannonEntropyBits`: one host for the ÷ ln 2 conversion, bit-identical; verified against the code that day), plus striking B04's outgoing B06 lines that B06 already did. The launch prompt is `tools/review/prompts/B04.md`.

## State (2026-12-03) — B10-B13 window closed at the owner's 09:00 (Kyiv); all four PAUSED, nothing running
Window: the owner's word "Запусти B10–B13 до 9-ї ранку. А там доведи до логічної крапки і знову призупини" (session `session_01RvCz2EUn2rHYPaGoqfozS2`). The four sessions were resumed on 2026-12-02 evening, no new unit after 06:30 UTC, each stopped at a clean point. Served model per `get_session` (`last_served_model`): `claude-sonnet-5-5` for all four (the owner's switch, recorded as for B08). The 5-5 debt register below is unchanged.
| batch | paused (UTC) | last commit on the working branch | state | `## Leftovers` |
|---|---|---|---|---|
| B10 (Assembly) | 12-03 06:25 | `e7b8936a` (also `claude/stoic-maxwell-0olr2z-wip-B10`) | audit round 1 WP1-WP21 (part), WP27a, WP28-WP30 landed; fast tier 22102 / 0; **heavy tier not run** | `B10.md` line 522: **12 DOABLE in 7 WPs** (WP21 remainder A9-6; WP22; WP23; WP24; WP25; WP26; WP27 remainder), 2 BLOCKED with proof (B-1 AGP 7b/8b, B-2 BUSCO genome mode), 2 environment hand-offs (`R1-WP8-musket-binary-handoff.md`, `R1-WP13-binaries-handoff.md`), orchestrator hand-off (skills mirrors, `gen-catalog.py` for 15 new tools) |
| B11 (Annotation, splicing) | 12-03 04:38 | `0b6b818f` | 12 units CLEAN, audit rounds 1-6 closed | `B11.md` "Status at pause ... and Leftovers": **1 DOABLE, awaiting the owner's run: A9 (trained U12 matrices)**, `B11-A9-handoff.md`; cross-batch requests listed |
| B12 (RNA structure) | 12-03 07:38 (woken 07:20 by the orchestrator to close WP-D) | `690a5afb`, merge `b0c00ec0` (pushed to the working branch; also `...-wip-B12`) | WP-D (A2 relaxed csr-PK, A3 pknotsRG helix choice and w' limit, F36-F38) committed and pushed, fast tier green | `B12.md` line 245: **8 DOABLE** (A5 NNDB enthalpies at T != 37 C; A8-A12 MCP docs, catalog counts, status/traceability, skill routing, stale TestSpecs; A15 wiki re-ingest; A16 reports marked superseded); most of A8-A16 are orchestrator- or wiki-owned (wiki re-ingest is deferred by OD2) |
| B13 (miRNA) | 12-03 00:16 (closed) | `5662a695` | 8 units; `Seqeron.Genomics.Tests` 29279 / 0 | `B13.md` line 381: **DOABLE none** (rounds 1-4 closed); 7 BLOCKED with proof; **owner decision**: licence of bundled model/parameter data (Triplet-SVM, MiPred: none stated; TargetScan tables: free for research with citation) |
Next steps are the owner's call: B10 has the largest open list and has not had its heavy tier; B11's last item needs the owner's run; B13 asks for the licence decision. Nothing is launched by this entry.

## State (2026-10-29) — B08 DONE (final report with `## Leftovers` pushed; zero DOABLE); nothing running
- **B08 is finished.** F1-F120, audit rounds 1-9 (rounds 8 and 9: zero confirmed defects in the audited code), the duplication sweep (F116) and the single heavy tier are done; final tiers on the final code: unfiltered `Seqeron.Genomics.Tests` 27 145 / 0,
  `Seqeron.Mcp.MolTools.Tests` 633 / 0, B08 heavy classes 319 / 0 three times. Orchestrator `session_01RvCz2EUn2rHYPaGoqfozS2` (served `claude-sonnet-5-5` by the user's switch). The restriction slice (cloud session, F100-F114) is part of the report (`B08-restriction-slice.md`); its session is archived.
- **Open cross-batch requests from this batch:** R11 (B05), R12 (B07), R13 (B07/B02), **R14 (B02: `RemoveRestrictionSites` quadratic; 64-character limit undocumented) - **DONE 2026-11-02 by B08 at the owner's explicit request**; R10 (wiki re-ingest) stays deferred by OD2.
- **For the user:** the REBASE permission follow-up (due about 2026-10-29) is the OWNER's action, not a session's; `Resources/rebase_enzymes.tsv` and `scripts/rebase/generate_rebase_enzymes.py` are untouched. B09-B23, B25, B26, Phase 2 (dedup) and the final consolidation are not started.
- Earlier state lines below are kept for history.

## State (2026-10-27) — B08 round-4 worklist IN IMPLEMENTATION (user: "ще уважно і ретельно попрацюємо над B08")
- **Running:** `session_015WLziRGxnF8p6aSDcRy28h` (cloud, configured `claude-opus-5`, launched 2026-10-27 14:00 UTC) = B08
  **restriction slice**: H6 H7 H13 H24 H25 H27 H28 H30-H36 H45 H52 + the restriction rows of H54. Files: `RestrictionAnalyzer*.cs`,
  restriction tests/docs, restriction MCP hunks. Writes only to `B08-restriction-slice.md` (F100+) and ticks its own lines in B08.md.
  Orchestrator (this session) implements every other H item (CRISPR/Azimuth/off-target/scorers, F91-F99), then runs the single
  duplication sweep, final audit and the heavy tier for the whole batch. Why a cloud session for this slice only: the four classifier
  halts were all on CRISPR off-target material, which the restriction slice does not contain.
- Earlier state line below is kept for history (2026-10-25).

## State (2026-10-25) — D19 integrated (F90), B08 unblocked at audit round 4; nothing running
- **FIN-B03 DONE** (session_019yqGyk8v1PunaUYAP83i7B archived, 10:35 – 17:57, ≈ $75.1, served claude-opus-5-5
  throughout, as was the B03 first pass — so B03 goes into "Finished batches"): audit rounds 1–3 + final round,
  F22 onwards, dedup sweep, heavy tier once (da6bd804), final report 5bcceeca. 73 changed docs listed for wiki
  re-ingest (orchestrator task).
- B03.md `## Leftovers`: DOABLE none. BLOCKED with proof: ProtScale exponential weight-variation model (no source
  gives the equation; mirrors 403/ENOTFOUND; the one sample fits a ∈ [0.81, 0.94] with no natural constant),
  pI with PTM charges (one-letter API, no reference models PTMs), pI with coupled electrostatics (needs 3-D
  coordinates). Open cross-batch requests: **R26, R27, C3 → B02 (RELAY, B02 is in flight, not the register)** —
  monoisotopic amino-acid table + water 18.010565 and a parameterised pK table into
  `Infrastructure/ProteinPhysicochemistry.cs`, and `SequenceExtensions.ToUpperAscii` made public; A33 → B14,
  A34 → B15, A35 → B11 (targets not finished); QUEUE R3 → B01 and R4 → B07 already in the register below.
- Still running: FIN-B02 (round 3, WP22 landed b2148fa3, WP23 CodonW Fop/CBI next) and B08 resume-3
  (RESTR-DIGEST-001, Biopython cross-check 0 mismatches; 4/6 units on main; off-model, see below).
- **Cost watch:** B08 resume-3 passed the $120 threshold (≈ $125.5 at 18:32, context 257k) without closing its unit.

### Earlier state (2026-10-14 10:37 UTC) — FIN-B02 + FIN-B03 + B08 RUNNING (3 in parallel, user's word)
- User 10-14 ~10:30 "Запусти ще B03" + "І резумни b08" (explicitly above the usual max-2 rule):
  - FIN-B03 session_019yqGyk8v1PunaUYAP83i7B (re-audit B03.md + requests to B03, ~22 known leftover items incl. B02
    ProteinPhysicochemistry routing and R16 codon splitter, MCP R-items; F from F22; WIP `-wip-B03`).
  - B08 resume session_01E7mHtXGjdaPccegYRGjrba (CRISPR-PAM/GUIDE done F1–F8; remaining CRISPR-OFF, RESTR-FIND,
    RESTR-DIGEST, RESTR-FILTER, then audit loop/dedup/heavy; F from F9; WIP `-wip-B08`; adds the RestrictionAnalyzer
    raw-pattern API requested by B02 — the CodonOptimizer caller switch stays with B02). Old paused B08 session
    session_01NvVQb3FM1E4YGuhxEtXqjH archived (superseded; it cost ≈ $28.9).
  - **Model rule (user 10-14): every campaign session MUST run claude-opus-5-5** ("це алгоритми; шкода від кривих
    значна"). The first resume session_01E7mHtXGjdaPccegYRGjrba was served claude-opus-5 (its stored session model
    switched at creation although configured 5-5) → INTERRUPTED at 10:53 after ≈ $10, CRISPR-OFF-001 work kept only on
    `-wip-B08` a80bdfa7. Relaunched as **B08 resume-2 session_01JEZHM6XkDpcN8pugzHb9ns** (verified: session model and
    last served model = claude-opus-5-5), whose prompt cherry-picks a80bdfa7 and RE-VERIFIES it against CRISPOR/Hsu/
    Doench before committing. Every check-in now also verifies each session's model and interrupts on a fallback.
  - All three share the branch: no cross-edits of each other's files, `pull --rebase` before every push.
- FIN-B02 at 10:29: round 1 16/19 done (F31+), getorf modes in progress.
- Check-in trigger covers all three (~45 min).

### Earlier state (2026-10-14 07:25 UTC) — FIN-B02 RUNNING (only it)
- User 10-14 "давай допрацюємо B02": session_016tDCWJHjR3NXKjhHLFynHz = FIN-B02 (re-audit B02.md + cross-batch requests to
  B02, completeness-audit loop over 14 known leftover items incl. CODON-RARE-001 Sherlocc `<` vs `≤`, dedup sweep, final
  audit, heavy tier once, `## Leftovers`). F-entries from F31. WIP branch `claude/stoic-maxwell-0olr2z-wip-B02`.
  Check-in trigger re-enabled (~45 min). B08 still paused (not archived); nothing else running.

### Earlier state (2026-10-10 23:40 UTC) — FIN-B24 DONE; EVERYTHING PAUSED
- FIN-B24 done (session_01SLG1sxNgXVQkrwHr1EHya2, 10-09 20:44 – 10-10 23:01, archived, cost ≈ $204.6): audit rounds 1–3 +
  final round, F24–F66 (43 fixes), dedup sweep, heavy tier once (39 new tests, B24 heavy classes 930/930 ×15), full
  unfiltered `Seqeron.Genomics.Tests` 25159/0 (84cbf060). LIMITED ONCO-CNA-002 / ONCO-PURITY-001 → FIXED. Report tip
  03a06ee5; WIP branch `-wip-B24` clean (= main).
- B24.md `## Leftovers`: DOABLE none. BLOCKED with proof: built-in Battenberg IMPUTE2/Beagle5 imputation (binary-only +
  multi-GB 1000G panel, proxy 403; phased path F40 ported), LICHeE post-`fixNetwork` identity-hash group order
  (lichee.jar nondeterministic, 156/4000), MATLAB `unique` tie semantics (MATLAB proprietary; Octave-locked).
  Open cross-batch requests → B17, B19, B21, B22, B23, B25, Phase 2 (none finished — no register entries).
- FIN-B24 also fixed B04's `Bbduk_MonotoneInCutoff` generator (w > k) test-only under the FINISHED-batch rule (84cbf060,
  R2 below).
- Nothing running; B08 paused (not archived); check-in trigger disabled.
- Billing note (user question 10-12): cloud sessions always bill the claude.ai subscription (an API key in the cloud env is
  ignored). API (Console) money can pay only for a LOCAL run — LOCAL_RUN.md + `tools/review/run-batch.sh` with
  `ANTHROPIC_API_KEY` set (or `/login` with a Console account). Reported session costs are API-rate equivalents.
  Moving to a local run was offered; no decision yet.

### Earlier state (2026-10-09 20:45 UTC) — FIN-B24 RUNNING (only it)
- User 10-09 ~20:40 "Давай доробимо B24": session_01SLG1sxNgXVQkrwHr1EHya2 = FIN-B24 (completeness-audit loop over the
  old-process B24 report → all DOABLE incl. LIMITED ONCO-CNA-002 / ONCO-PURITY-001 and the LIMITATIONS proposals →
  dedup sweep → final audit → heavy tier once → `## Leftovers`). WIP branch `claude/stoic-maxwell-0olr2z-wip-B24`.
- Orchestrator permission: FIN-B24 may edit ONLY the ONCO-PURITY-001 methods (`EstimatePurity*`) in B22-owned
  `OncologyAnalyzer.SomaticCalling.cs` (B24 F7/F8 patches), logged in B22.md "## Changes made by FIN-B24 in this file";
  every other B22 item stays a request. B25's ONCO-CHIP-001 methods in Clonality.cs are excluded.
  **User approved this exception 2026-10-10 ~13:20 UTC** ("цього разу можеш правити. Це критична функціональність").
  Done so far: WP1 4f6fd71c (F7/F8 → FIN-B24 F24/F25), logged in B22.md "## Changes made by FIN-B24 in this file".
- Everything else paused; B08 paused (not archived); check-in trigger re-armed (FIN-B24 check-in).

### Earlier state (2026-10-09 20:25 UTC) — R1 DONE; EVERYTHING PAUSED by user
- R1 done (session_01N4ZfEhLRF1Fh8ZLet3KyaQ, 20:04–20:20, archived, cost ≈ $1.4): test defect, production code unchanged
  (bd780061 + 233381ac). Primer3 `oligo_repeat_library_mispriming` keeps the first entry above the INTEGER running max, so
  only ⌊score⌋ is order-invariant/monotone; the port matches primer3-py 2.3.1 bit-exactly. Property now asserts the integer
  part; regression locks the primer3-py values. Recorded in B07.md "## Post-completion changes".
- Nothing running; B08 paused (not archived); check-in trigger disabled.

### Earlier state (2026-10-09 20:05 UTC) — R1 (B07 post-completion) RUNNING (only it)
- User 10-09 ~20:00 "Запускай": session_01N4ZfEhLRF1Fh8ZLet3KyaQ root-causes register item R1 (B07 FsCheck counterexample
  in LibraryMispriming_OrderInvariant_MonotoneInWeight) under the new "Requests to a FINISHED batch" rule. Nothing else
  runs; after it everything stops again. Check-in trigger re-enabled (+30 min).

### Earlier state (2026-10-09 19:40 UTC) — FIN-B01 DONE; EVERYTHING PAUSED by user
- **FIN-B01 done** (session_018dhx24UekZpd2HKsvqhw3X, 15:57–19:19, archived 19:36, cost ≈ $39.4): audit rounds 1–3 +
  final round (20 DOABLE items), fixes F14–F31, dedup sweep c019eae4, heavy once f2e48444 (+29 tests), final report
  0ca2e247. `## Leftovers`: B01 none (all LIMITATIONS proposals resolved). Full Seqeron.Genomics.Tests 24544/1 — the 1 is
  B07 `B07PrimerDesignMetamorphicTests.LibraryMispriming_OrderInvariant_MonotoneInWeight` (seed-dependent, passes on re-run);
  Mcp.Sequence 112/0, Mcp.Analysis 377/0. WIP branch -wip-B01 clean (= 0ca2e247).
- Orchestrator fix in B01.md: "B07 ProbeDesigner Wallace count loops" was a false positive (Wallace Tm already routed to
  ThermoConstants.CalculateBasicTm by B07; :633 C-vs-G TaqMan rule and :741 G-run rule are not GC counting) → moved to done.
- Everything paused again: nothing launched. B08 paused (not archived). Trigger trig_01MvAagyZjUaqveNm9GXWGtm disabled.
- Batch status: fully done B01 B04 B05 B06 B07; finisher needed B02 (1 open item) B03 B24 (2 LIMITED); B08 2/6 paused;
  B09–B23, B25, B26 not run under the full process; Phase 2 and consolidation not started.

### Earlier state (2026-10-09 15:58 UTC) — FIN-B01 RUNNING (only it)
- **User 10-09 ~15:50: "А тепер давай доробимо B01"** → FIN-B01 launched as cloud session_018dhx24UekZpd2HKsvqhw3X
  (prompt: B01 finisher — re-audit B01.md, completeness-audit loop, all DOABLE incl. LIMITATIONS proposals and
  cross-batch requests addressed to B01 (B06 CountKmersSpan, B03 R18, StatisticsHelper.ShannonEntropy), dedup sweep,
  final audit, heavy once, final B01.md with `## Leftovers`). WIP branch `claude/stoic-maxwell-0olr2z-wip-B01`.
  (A first launch, session_01ESJRAKGAm3Af18dZknYwM9, got an empty prompt and was archived at once.)
- Only FIN-B01 runs; after it finishes everything stops again (launch nothing). B08 stays paused, not archived.
  Check-in trigger trig_01MvAagyZjUaqveNm9GXWGtm re-enabled (every ~45 min, disables itself after FIN-B01).

### Earlier state (2026-10-09 03:55 UTC) — B07 DONE; EVERYTHING PAUSED by user
- **B07 done** (user 10-08 ~21:20: "B07 доходим до конца и останавливаемся"). resume5 (cloud
  session_01XittAhqmUUdF5idpt2X6rU, archived 10-09 03:53) ran audit rounds 3–10 (round 10 = zero DOABLE),
  the duplication sweep (DUP-1), the final audit (AF-4/5/7) and the heavy tier once, then wrote the final report
  (ecb6a84d). All 10 units FIXED (F1–F75); `## Leftovers`: none DOABLE; BLOCKED only (MGB ΔTm, LNA on both
  strands / terminal LNA, genome-wide primer specificity, extreme-score K runtime). Full `Seqeron.Genomics.Tests`
  24397/0, Mcp.MolTools 214/0. WIP branch -wip-B07 = main (clean). resume5 cost ≈ $158.9.
- **Everything paused by user:** nothing launched after B07 — no finisher, no B08, no other batch. B08
  (session_01NvVQb3FM1E4YGuhxEtXqjH) stays paused, not archived. Check-in trigger trig_01MvAagyZjUaqveNm9GXWGtm
  disabled. Old B07 session_01AJjD6znMPKvtM3iddFir9r idle, not archived. Branch carries 54 commits not yet in master
  (no PR yet — only on the user's request).
- Batch status: fully done B04 B05 B06 B07; units done but FINISHER needed B01 B02 (1 open item) B03 B24 (2 LIMITED);
  B08 2/6 paused; B09–B23, B25, B26 not run under the full process (first-pass 09-28: 0–3 units each);
  Phase 2 and consolidation not started.
- Next when the user resumes: queue order as above (B08 resume first, then new batches, then finishers).

### Earlier state (2026-10-08 11:48 UTC)
- **Running:** B07 resume5 (cloud session_01XittAhqmUUdF5idpt2X6rU, launched 10-08 11:48 on the user's word
  "продолжаем B07"): audit round 3 (A3-8…A3-14, A3-17…A3-19) → further rounds → sweep → final audit → heavy → report.
  Everything else stays paused (B08 included).

### Earlier state (2026-10-02 19:40 UTC) — EVERYTHING PAUSED by user (save weekly tokens)
- **Paused by user (10-02 ~19:30):** B07 (cloud session_01AJjD6znMPKvtM3iddFir9r, idle, not archived). Stopped cleanly after WP3-9:
  last main commit cfe64a7 (F47); WIP branch -wip-B07 = cfe64a7 (clean, nothing unpushed). Audit round 3: 10 items open
  (A3-8…A3-14, A3-17…A3-19, unticked in B07.md worklist); then full fast tier, further audit rounds, sweep, final audit, heavy, report.
  Resume: tools/review/prompts/B07.md (local) or the cloud resume prompt; state from B07.md worklist + git log. Check-in trigger disabled.
- **2026-10-08:** campaign work so far (B01–B06, B24 done; B07 partial; B08 2/6) merged to master via
  AlexanderV/Seqeron#12 (merge commit 7ee2db6) after a CI fix (adbfcaf: B07 heavy tests aligned with the
  documented contracts, skills catalog regenerated). `claude/stoic-maxwell-0olr2z` and `-wip-B07` restarted
  from master 7ee2db6 (same names); the next PR carries only new work.
- **Paused by user (10-01 22:05):** B08 — 2/6 units done (CRISPR-PAM-001, CRISPR-GUIDE-001). Resume only on the user's word
  (prompt: tools/review/prompts/B08.md).
- **User rule since 10-02:** ONLY B07 runs until the user says otherwise.
- **Pending (in order):** B08 (paused) B09 B10 B11 B12 B13 B14 B15 B16 B17 B18 B19 B20 B21 B22 B23 B25 B26,
  then FIN-B01 FIN-B02 FIN-B03 FIN-B24, then Phase 2, then consolidation.
- **Done:** B01, B02, B03, B24 (finishers pending, see leftovers notes in their reports), B04 (F1–F65), B05 (F1–F35),
  B06 (F1–F38, 43841d1, Leftovers none).

## 5-5 debt (work served by `claude-opus-5` instead of `claude-opus-5-5` — an OWED, DEFERRED review; not a blocker, not written off)
**Campaign-wide (user 2026-10-14 23:15, "І так для всіх взагалі").** This applies to EVERY batch — past, present and
future, B08 included — not to B02 alone. A batch is finished when its `## Leftovers` holds zero DOABLE items; the model
that served the work is **recorded, never required**, and **no session is launched to clear a row here**.

**Every row is an OWED, DEFERRED pass — not a closed one (user 23:30).** The validation will happen later, not soon, so
each row names the F-entries the pass must re-read and the spec it follows ("Scope of a model re-verification pass" in
Standing user rules): a REVIEW of the judgement calls against the oracle numbers already in Evidence, including a check
that every test expectation matches its oracle number. Nothing here is deleted when a batch is marked finished, and the
final consolidation carries this register forward rather than closing it. What remains mandatory meanwhile: check
`session_context.model` and `external_metadata.last_served_model` at launch and at every check-in, and never state that
a session ran on 5-5 when it did not.

| Batch | What was produced off-model | Session | Model actually served | Owed pass (deferred) |
|---|---|---|---|---|
| B08 | CRISPR-PAM-001 F1–F2 (`73fe1972`) + the B08.md skeleton | session_01YRNyThk8LUUghgQswiDmsF (first pass, archived, ≈ $19.6) | claude-opus-5 (session model AND last served) | **OWED** — 5-5 review of F1–F2 against CRISPOR/Doench/Hsu numbers in Evidence |
| B08 | CRISPR-GUIDE-001 F3–F8 (`2fc133c2`, `e8e6c72`) | session_01NvVQb3FM1E4YGuhxEtXqjH (2026-10-01, archived) | claude-opus-5 (configured + session model 5-5, served 5) | **OWED** — 5-5 review of F3–F8 (CRISPR-GUIDE-001 judgement calls + test expectations vs Evidence) |
| B08 | CRISPR-OFF-001 WIP that was never merged (`-wip-B08` a80bdfa7, cda5b4c8) | session_01E7mHtXGjdaPccegYRGjrba (≈ $10) and session_01JEZHM6XkDpcN8pugzHb9ns (resume-2, ≈ $199.3; both archived) | claude-opus-5 (resume-2 passed the 5-5 check at launch, then fell back mid-session) | nothing owed — never merged; resume-3 re-did this work from scratch (its own row carries the debt) |
| B08 | F9–F39: CRISPR-OFF-001 (re-verified claim-by-claim, 5 claims overturned), RESTR-FIND/DIGEST/FILTER-001, audit round 1, WP1/WP2/WP-SRC | session_01WLgw5gNJSSJdHmg5UKDkPY (resume-3, ≈ $206.5, archived) | claude-opus-5 from its first turn, the fourth B08 session in a row | **OWED** — 5-5 review of F9–F39: the overturned CRISPR-OFF claims, the four RESTR units' convention calls and the audit-round-1 BLOCKED proofs. Its oracle runs are on the record (144→0 of 34 906; 313→0 of 1452; 1521/1521 + 75 466/75 466), so the pass reads decisions, not numbers |
| B08 | resume-4's **tail**: WP13 (F64 R9 re-attribution, F65 D18 wiki-staleness register) and everything after it — D19 and the round-1 full fast tier | session_01Gei6HyCuq5texhxCCGEvji (RUNNING) | 5-5 at the 22:57 launch and at every check-in through 04:59; **fell back to `claude-opus-5` mid-session, seen at 05:16 in BOTH `session_context.model` and `last_served_model`** (configured stays 5-5) | **OWED** — a 5-5 review of the tail entries above. WP1–WP12b (F40–F63) were served 5-5 and are NOT in debt. Third time the fallback is observed mid-session (resume-2 in the morning, VER-B02 at 23:15, now this), which is why the debt is recorded and not chased |
| B08 | resume-5's work after the D19 halt: audit round 2 from WP-A/E1 (F66, F67) onward | session_01VJE7r5BGjSKPcb7DxUsVn7 (RUNNING) | 5-5 on turn 1 (D19 attempt), then **switched off Opus entirely**: the live session record reads `model` = `last_served_model` = **`claude-sonnet-5-5`**, `user_switched_model: claude-sonnet-5-5`, `effort_level: high`. B08.md's own resume-5 provenance table says `claude-opus-5` for this phase — the live record is authoritative and the report's line needs correcting | **OWED** — a re-review of F66 onward. **The switch was the user's own, confirmed 2026-10-21 16:10** ("Так, я перемкнув — хай іде"), so the session runs on as is and no future check-in should treat Sonnet here as an anomaly or try to "fix" it. It is still recorded as debt, like any off-model work — this is the first debt row that is a deliberate model choice rather than a runtime fallback |
| B08 | **audit round 4 itself** — the worklist H1-H55 (`fc976b8c`) | orchestrator `session_01RvCz2EUn2rHYPaGoqfozS2`, lead + 4 background subagents | lead configured AND served `claude-opus-5`; the four auditors' per-agent served models were not captured | **OWED** — a 5-5 re-read of the round-4 findings as *judgements*, not numbers: the numbers are the strong part (947 Azimuth rows, 283881 REBASE pairs, 72384 Biopython rows, 12750 EMBOSS rows, every repro naming its oracle and scratch harness), and H1 was independently re-confirmed here by arithmetic (947-585=362, 947-637=310). What a 5-5 pass should re-weigh: the H7 call that EMBOSS rather than Biopython matches the chemistry, the H2/H3 choice of which Cas-OFFinder version is the reference for the gap-offset domain, and the DOABLE/BLOCKED line on H4 (`repCount`, where the BWA bookkeeping genuinely is not transplantable but the observable rule is two comparisons). Per the standing ruling this is deferred, never chased — no session is launched over it |
| B08 | **audit rounds 5 and 6, their implementation (F96-F99, F115-F117), the duplication sweep (F116) and the heavy tier** — everything from `0775beef` to the final report | orchestrator `session_01RvCz2EUn2rHYPaGoqfozS2` (configured `claude-opus-5-5` at creation; the user switched it to `claude-sonnet-5-5` and `session_context.model` = `last_served_model` = `user_switched_model` = `claude-sonnet-5-5`, read with `get_session` on 2026-10-29 11:54) + background auditors (per-agent transcripts record `requestedModel` `claude-sonnet-5-5`, advisor `claude-opus-5-5`) | `claude-sonnet-5-5` | **OWED** — a 5-5 re-read of the round-5/6 findings as *judgements* and of the F117 expectations against their oracles (exact arithmetic for the cut offsets, the documented IUPAC rule); recorded, never chased |
| B02 | F41, F42, F43, F48, F49, F54, F55, F60, F63, F64 + the WP27a/b review verdicts (B02.md "## Model provenance") | FIN-B02 `session_016tDCWJHjR3NXKjhHLFynHz` — lead 5-5 throughout, its **subagents** served opus-5 for WP9/WP10/WP14/WP15/WP18/WP22 and for BOTH re-verification reviewers (WP27a 114 of 124 turns, WP27b 86 of 106) | claude-opus-5 (runtime fallback; per-turn model fields in the subagent transcripts) | **PAID (2026-12-23, on `claude-sonnet-5-5` by the owner's explicit permission — see the last sentence; was OWED)** — 5-5 review of those ten F-entries and the WP27a/b verdicts. Accepted as verified for completion (B02 is in "Finished batches"): the off-model pass re-ran every oracle (ViennaRNA 2.7.2, dnachisel 3.2.16, Biopython 1.88 across all 27 supported tables, an independent `sherlocc.pl` port) and found two real defects, F63 and F64 — which is also why the deferred pass is worth running  **Attempted again 2026-12-22** in `session_016tDCWJHjR3NXKjhHLFynHz` at the owner's word: that session read `configured_model` = claude-opus-5-5 but **both** `session_context.model` and `last_served_model` = `claude-opus-5` when the work began, so the pass ran off-model and the row **stays OWED** (B02.md "## 5-5 re-verification (2026-12-22)"). It did re-derive every oracle number in the lead's own context (ViennaRNA 2.7.2 six window energies; dnachisel 3.2.16 twelve `EnforceGCContent` scores + both breach groupings, F54 and F60 solver-identical outputs, F63 GC scores; Biopython 1.88 families for tables 2/11/27; Biopython for the tables-27/28/31 BLOCKED proof) and confirmed all ten entries, so a future 5-5 pass needs only the judgement, not the measurements. **Fresh pass also served off-model (2026-12-22, `session_015WLziUAcNVXMLHmPbLiLkw`):** created with `configured_model` = claude-opus-5-5 and both fields reading claude-opus-5-5 at the first `get_session`, but the session fell back mid-turn — `session_context.model` and `last_served_model` both read `claude-opus-5` (the container's own environment banner changed from Opus 5.5 to Opus 5 in the same turn), before any entry was judged. Per the rule "such a pass that is itself served off-model produces nothing" the session stopped at once and judged none of the ten entries or the WP27a/b verdicts; the row **stays OWED**. Fourth observed mid-session fallback, and the second fresh-session attempt in one day to hit it.  **Fifth attempt also served off-model (2026-12-22 15:14 UTC, `session_01EK7xtrWcHcgomNFa7DvrKF` — the B04 session, routed here because it was the only session on the account observed on 5-5 in both fields that day):** the model gate passed at the start of the turn (`get_session`: `session_context.model` = `claude-opus-5-5`, `last_served_model` = `claude-opus-5-5`, no `safety_stopped`), but the session fell back **mid-turn, while the ten entries were still being read and before a single verdict was written** — the container's environment banner changed from Opus 5.5 to Opus 5, and the next `get_session` read `session_context.model` = `claude-opus-5`, `last_served_model` = `claude-opus-5`, `safety_stopped` = **true** (`configured_model` still `claude-opus-5-5`). Per "an off-model 5-5 pass produces nothing" the session judged **none** of the ten entries and neither WP27a/b verdict, wrote no F-entry, and touched no code, test or Evidence file; the row **stays OWED**. Fifth observed mid-session fallback and the third attempt in one day; `safety_stopped` = true again accompanied the flip, now observed on a session that did pass the gate, so the flag appears to be set BY the fallback rather than to predict it — a pre-flight gate cannot rule this out, and only a per-entry re-check (which caught it here) can.**Judgement review made on `claude-opus-5` instead (owner's word 2026-12-22, "Та ну її ту зміну. Роби на поточній", after the routed B04 session was downgraded too):** all ten entries and the WP27a/b verdicts judged in the lead's own context with no subagent at all, every locked test expectation checked against the oracle number in Evidence — **10 CONFIRMED + WP27a/b CONFIRMED, 0 overturned, 0 changed**, plus one traceability finding (F63's recorded 150-nt sequence is pre-B12-re-lock and now carries a note, as F41's does). Documentation only, no code or test touched. Recorded in B02.md "## claude-opus-5 judgement review (2026-12-22, owner's instruction)". Under the standing 2026-10-14 ruling that counts as verified for completion, but **not** as the 5-5 pass: the row stays **OWED**, and what a future 5-5 session still owes is the judgement alone — both the oracle numbers and now the judgement rationale are on the record for it to re-read. **Paid 2026-12-23 (`session_01EK7xtrWcHcgomNFa7DvrKF`, owner's words "Зроби це на Сонет 5.5 Дозволяю"):** the judgement pass of the ten entries and the WP27a/b verdicts was made in the lead's own context, no subagent, with `session_context.model` = `last_served_model` = `claude-sonnet-5-5` at the start, before the first oracle run and before the write (`safety_stopped` = `true`, no effect on the served model); the oracle numbers were re-run independently (ViennaRNA 2.7.2, dnachisel 3.2.16 incl. its solver, Biopython 1.88, `sherlocc.pl` b3b4d15) and **10 CONFIRMED + WP27a/b CONFIRMED, 0 overturned, 0 changed** (B02.md "## 5-5 judgement review (2026-12-23, ...)"). Substitution: the register's own rule asks for `claude-opus-5-5`; this payment uses the Sonnet 5.5 tier by the owner's permission, so a stricter reading may still ask for a `claude-opus-5-5` pass — the row can be reopened by a word. |
| B21 | VARIANT-INDEL-001 F6–F9 and all later B21 work of this session (B21.md "## Model provenance") | session_015WLziSrmYSN92S2eWAJmLu (2026-12-22/23) | claude-sonnet-5-6 (runtime report to the lead from the first unit launch on) | **OWED** — 5-5 review of the F6+ judgement calls and test expectations against their sources |
| B16 | all unit, audit, fix and test work (B16.md F2-F81, "## Model provenance") | session_015WLziRKuti5pVdEs3g1oFR (2026-12-22/23) | claude-sonnet-5-6 (`get_session` at 22:48 UTC and at the final report) | **OWED** — 5-5 review of the judgement calls and test expectations against their sources |

**Provenance audit done 2026-10-14** (all 36 campaign sessions queried; table in `scratchpad/model-provenance.md`):
every session was *configured* claude-opus-5-5, and every batch except B08 was also *served* 5-5 — B01–B07, B09–B26,
the B07 resumes, FIN-B01, FIN-B24 and R1 all clean. B08 kept being affected across all five of its sessions, and
FIN-B02 showed the subtler form: a 5-5 lead with opus-5 subagents. The one record with no data is the FIN-B01 launch
aborted over the literal `$(cat …)` prompt (session_01ESJRAKGAm3Af18dZknYwM9) — no commits, nothing depends on it.

**Why chasing 5-5 was abandoned.** VER-B02 (session_015916Bdb7VvK2GSYCTiNjbG), launched 23:09 to clear B02's debt,
recorded the decisive evidence itself: it verified 5-5 on its first turn and then fell back to `claude-opus-5`
mid-session, in **both** `session_context.model` and `last_served_model`. So "launch it again and check at launch" does
not hold a session on 5-5 — resume-2 showed the same thing in the morning. It stopped with nothing verified and no code
touched (its one durable product: the oracle environment is pinned and reproducible, B02.md "## Model provenance" →
VER-B02), and was archived. The policy above stops the chasing; it does not retire the pass, which stays owed in the
rows above.

## Consolidation task — re-anchor citations to reachable sources (user 2026-10-14)
The agent proxy answers **403 to CONNECT** for `en.wikipedia.org:443`, `www.addgene.org:443` and
`rebase.neb.com:443`; earlier batches also recorded `rosalind.info`, Kazusa (`www.kazusa.or.jp`), ExPASy
(`web.expasy.org`) and the 1000 Genomes panel as unreachable. No number in the review rests on them — the method is
oracle-first (install the reference tool, compare numbers), and e.g. RESTR-DIGEST's circular `k` / linear `k+1` and
fragment-sum rules were re-confirmed against Biopython `catalyse` on 1452 cases — but two things need work:
1. **275 files** under `docs/Validation/reports/` and `tests/TestSpecs/` cite Wikipedia or Addgene, mostly inherited
   from the pre-campaign pass and no longer re-fetchable here. Where such a citation backs an actual NUMBER
   (e.g. `PRIMER-DESIGN-001`: primer length 18–24, GC 40–60 %, pair Tm ≤ 5 °C partly from Addgene), re-anchor it to a
   reachable source (Primer3 source, EMBOSS, the paper) or mark it "inherited, not re-verified in this environment".
   Batch reports that cite them: B01, B04, B05, B06, B07, B08, README.
2. ~~**REBASE is only available as the snapshot bundled in Biopython** (`Bio.Restriction`), i.e. enzyme definitions as
   of that Biopython release, not live REBASE.~~ **Premise corrected by B08 WP-SRC (resume-3):** REBASE `allenz.104`
   **with its verbatim header** (`REBASE version 104`, `Copyright (c) Dr. Richard J. Roberts, 2021`,
   `Rich Roberts Mar 31 2021`) is served from the allowed host `raw.githubusercontent.com`, vendored in
   `crisprVerse/crisprBase`, and B08 already uses it. What stands as a limitation: **no REBASE release newer than 404
   (Apr 2024) is reachable**, and recognition sites / cut positions still come from the Biopython snapshot (version
   stated in Evidence). Record that, not the old claim.
Hosts to allow in the environment's network settings so later sessions do not hit this: `en.wikipedia.org`,
`www.addgene.org`, `rebase.neb.com`, `rosalind.info`, `www.kazusa.or.jp`, `web.expasy.org`. Kazusa and ExPASy would
also unblock two items currently BLOCKED with proof (B02 E. coli per-thousand table; B03 ProtScale exponential
weighting), so those should be re-opened once access exists. **→ access opened 2026-10-14, see the next section.**

## Network access opened (user 2026-10-14 ~22:00 UTC) — two BLOCKED items re-opened
The user opened the environment's network settings. Verified from the orchestrator container with
`curl -sS -o /dev/null -w '%{http_code}'` **plus** a payload check (not just a status code):
| Host | Result | Payload seen |
|---|---|---|
| `www.kazusa.or.jp` | 200 | Codon Usage Database page for *E. coli* W3110 incl. the per-thousand (`/1000`) columns |
| `web.expasy.org` | 200 | ProtScale page listing "Weight variation" with the **exponential** and **linear** models |
| `en.wikipedia.org` | 200 | article HTML |
| `www.addgene.org` | 200 | protocol HTML |
| `rosalind.info` | 200 | problem HTML |
| `raw.githubusercontent.com`, PyPI | 200 | unchanged, still fine |
| `rebase.neb.com` | **curl exit 60** (TLS certificate verification fails; `--cacert /root/.ccr/ca-bundle.crt` does not help although the proxy reports `bundleCoversEveryHost: true`) | — |

**REBASE decision (user: "брати дані REBASE з дзеркала allenz або ігнорити помилки сертифікату").** We take the
mirror, never the certificate shortcut: **disabling TLS verification and unsetting `HTTPS_PROXY` are forbidden in this
environment** (container rules), so `curl -k` is not an option for any session. The mirror is already in use — B08
sourced the REBASE organism and methylation columns from **REBASE `allenz.104` as vendored in the Bioconductor package
`crisprBase` (`crisprVerse/crisprBase`, reachable over `raw.githubusercontent.com`)**: see
`docs/Evidence/B08-Source-Provenance.md` §3/§3a and `RESTR-FIND-001-Evidence.md:62,122,236`,
`RESTR-FILTER-001-Evidence.md:168`, `RESTR-DIGEST-001-Evidence.md:258`. Rule for every session: enzyme recognition
sites and cut positions come from the Biopython `Bio.Restriction` snapshot (version stated in Evidence); organism /
methylation / prototype columns come from `allenz.104` via `crisprBase`; live `rebase.neb.com` stays unavailable and
that is recorded as an environment limitation, not worked around.

**Re-opened items** (were BLOCKED-with-proof solely because the host answered 403; the proof no longer holds):
| # | Batch | Item | Where it is recorded | Owner of the fix |
|---|---|---|---|---|
| RO1 | B02 | CODON-USAGE-001 organism presets hold per-AA fractions only — add the per-thousand columns from the Kazusa Codon Usage Database (`MolTools/CodonUsageAnalyzer.cs`). **Supersedes B02.md leftover (b)** ("E. coli 316407 per-thousand usage — kazusa.or.jp blocked"), whose proof was the 403 | B02.md `## Leftovers` (b) | **SRC** — FIN-B02 landed at 23:04, so SRC's task C condition is met; commit "(SRC for B02)" |
| ~~RO2~~ | B03 | PROT-SCALE / ProtScale **exponential** weight-variation model | B03.md `## Leftovers` (BLOCKED) | **DONE 2026-10-14 `4bb88d80`** (SRC for B03, register row R6): derived from the live ExPASy tool — `w(0)=1`, `w(d)=(e-0.01)+(1-e)(0.01/(1-e))^(d/R)` for edge weight `e` and half-window `R` — implemented as `HydrophobicityProfileOptions.WeightModel` (Linear stays the default), locked to ProtScale's own output at 3 dp in 14 unit cases + an MCP test, Evidence SEQ-HYDRO-001 "SRC RO2". **First of the two re-opened items closed, and it was closed by the network access** |

Both are now DOABLE unless the fetched page still fails to define the quantity; if so, the new proof must quote the
fetched page (not a 403).

Also newly verifiable, but **B08-owned** (handled by the B08 session, not by SRC): the Addgene 8–10 nt seed-range
citation at `src/.../MolTools/CrisprDesigner.cs:258`, which B08 WP-SRC had to leave unverifiable
(nothing depends on it numerically; the comment states its own derivation).

## Running sessions (2026-10-14 23:00 UTC)
| Task | Session | Configured / served | Scope |
|---|---|---|---|
| ~~FIN-B02~~ | `session_016tDCWJHjR3NXKjhHLFynHz` (archived, $188.14) | lead 5-5 / **subagents mostly opus-5** | **DONE 2026-10-14 23:04**, final report `b36eecb3`: 4 audit rounds to 0 DOABLE, F31–F64, dedup sweep, heavy tier, full unfiltered **26280/0**. **FINISHED** (0 DOABLE); its off-model entries are a note in "5-5 debt" |
| ~~SRC~~ | `session_01Wa9VJs4Gp5H1yEXuySyxf8` (archived, **$28.89**, 5-5 throughout) | **DONE 2026-10-15 00:25**, report `docs/Validation/review-2026-09/SRC.md` (`02f0b148`), per-occurrence ledger `docs/Evidence/SRC-Citation-Audit.md` (169 KB). A: RO2 ProtScale DONE. C: RO1 Kazusa DONE (`b02a2d77`, R7). B: census 421 files / 793 occurrences / **205 distinct URLs, all 205 answering 200 and re-fetched**; NUMBER 173 / DEFINITION 79 / BIBLIOGRAPHY 536; **27 occurrences (3.4 %) cited a page that does not state what was attributed** + 13 verbatim mismatches → F1–F20, 8 fix commits; **no number driving code or a test was wrong** — in every defect the value was right and rested on a primary, the attribution was not; 93 code/test-driving occurrences now carry their primary; nothing left as "inherited, not re-verified" |
| ~~VER-B02~~ | `session_015916Bdb7VvK2GSYCTiNjbG` (stopped 23:15, archived) | 5-5 | Launched to clear B02's 5-5 debt; **stopped by the user's ruling** that the debt is a note and not a blocker. Its design lesson is kept above: subagents fall back off-model even when the lead does not |
| ~~B08 resume-5~~ | `session_01VJE7r5BGjSKPcb7DxUsVn7` (archived, **$53.75**, context 245.7k) | 5-5 on turn 1, then `claude-sonnet-5-5` for everything after the D19 halt — the **user's own deliberate switch**, confirmed 16:10 | **STOPPED 2026-10-22 00:00 at the user's boundary, before the duplication sweep.** Audit round 2 E1–E11 (F66–F76, fast tier 18639/0) and round 3 G1–G14 (F77–F89) complete; G15 BLOCKED with proof. Stop state written as "## Resume state (end of resume-5 session)"; its own WP-K checkpoint was stale and has been replaced. **B08 is NOT finished: D19 stays DOABLE and was handed off** (`D19-handoff.md`) after a third classifier halt, so the sweep must not precede it. Next session: integrate the returned D19 result → round 4 (include CRISPOR `repCount`) → sweep → final audit → heavy tier → report |
| **B08 round-4 audit (redone)** | orchestrator's own session, 4 background subagents | lead `claude-opus-5`; subagents' own models unrecorded per-agent | **DONE 2026-10-25**, `## Audit worklist (round 4)` in B08.md: **55 items H1-H55, all DOABLE, none BLOCKED.** Four fresh adversarial auditors on disjoint slices (PAM+guide+Azimuth / off-target+bulge+scorers / restriction+MCP / tests+docs), none reading B08.md. **Two findings overturn earlier "confirmed" work:** **H1** - the Azimuth Rule Set 2 NGGX one-hot is in the wrong alphabet order (362/947 and 310/947 fixture rows outside Azimuth's own 1e-3; the sorted order gives 947/947 at 5e-10), and `CrisprDesigner_RuleSet2_Tests.cs:24-28` **excluded exactly those rows** as the upstream fixture's fault (947-585=362, 947-637=310) while `AzimuthRuleSet2.cs:25` claims "validated end-to-end"; **H2/H3** - the D19 bulge code integrated as F90 emits a terminal RNA bulge no Cas-OFFinder version generates (phantom 0-mismatch hits that outrank real ones) and mislabels gap offset 0, so a guide's own on-target returns 4x at wrong coordinates and 0x correctly. **H4** closes `repCount`. Differential scale: 283881 REBASE pairs, 72384 Biopython digest rows, 12750 EMBOSS rows, 2004 PAM sites, 1400 scorer cases, 947 Azimuth rows - all recorded under "Verified clean in round 4" so the next session does not re-spend on them. Worklist NOT implemented: the user's instruction was "Зроби аудит і зупинись" |
| ~~B08 round-4 audit~~ | `session_012aZTr89BBy9tMg4YKGzSzU` (archived, **$0.51**, context 88.3k) | configured 5-5 / served `claude-opus-5` | **PRODUCED NOTHING — halted by the safety classifier** 2026-10-25 20:53 (`safety_stopped: true`); its own summary: "B08 round-4 audit not produced; halted, needs fresh session", advice "run in a fresh session with per-item greps delegated so no session holds the whole B08 report". Mandate had been audit-only (write `## Audit worklist (round 4)`, implement nothing). **Fourth classifier halt on B08's CRISPR off-target material** (two resume-4 subagents, resume-5's D19 lead, now this). Its check-in `trig_01PXcx5FSh6YEkBi6eE33ED3` was deleted with it. **Replaced by running round 4 in the orchestrator's own session** with four fresh adversarial auditors on disjoint slices (PAM+guide / off-target+bulge+scorers / restriction / tests-and-docs coverage), none of them reading B08.md — if that also fails, round 4 becomes a hand-off package like D19's |
| ~~B08 resume-4~~ | `session_01Gei6HyCuq5texhxCCGEvji` (archived, **$68.49**) | 5-5 from launch to 04:59, then fell back to `claude-opus-5` mid-session | **STOPPED 05:40 at the user's boundary** (`e3a877ec`), not on a defect and not at the context ceiling. Round 1 complete except D19: F40–F65 over WP3–WP13, round-1 full fast tier **18567/0**, MolTools MCP 441/0, catalog 483; tree clean, WIP branch marked clean, `## Resume state (end of resume-4 session)` written. **D19 not attempted** — two subagents were halted by a safety classifier (one during read-only recon), so `CrisprDesigner.cs` is untouched by it; it stays DOABLE and the next session must do it in the lead's own context, with the recon the halted subagent returned already recorded. Cost per WP a third of resume-2/-3 ($199/$206) — the discipline block worked |

**STOP B08 AFTER THE DUPLICATION SWEEP (user 2026-10-21 23:25): "Після дедуплікації збережи все і призупинись до
подальших команд."** This supersedes resume-5's instruction to run to the final report. The boundary: round 3 ticked to
zero DOABLE **and** the one duplication sweep done and recorded in B08.md (including the skills-catalog regeneration
check, `python3 scripts/skills/gen-catalog.py --check`) — then stop, BEFORE the final audit round, the heavy tier and
the report. Procedure for the orchestrator (cloud sessions cannot be messaged, so this is a check-in task):
1. Watch the commit log and the round-3 ticks at each check-in. At 23:18 round 3 stood at 11 of 14 (open G8, G9, G10).
2. When the sweep has landed, `interrupt_session` — preferably right after a commit so the tree is clean; the WIP branch
   `claude/stoic-maxwell-0olr2z-wip-B08` is the recovery point otherwise.
3. Make sure B08.md carries a current `## Resume state` saying what landed (rounds 2 and 3, F66–F8x, the sweep) and what
   the next session does **in order**: final audit round → the single heavy tier (the 14-item update/add list, FsCheck
   classes ≥3 runs, full unfiltered `Seqeron.Genomics.Tests` + touched MCP projects) → final report ending with
   `## Leftovers`. It must also carry: ~~D19 as an "environment obstruction"~~ — **that category was never in the
   rules and is withdrawn** (user 2026-10-21: all DOABLE before the sweep, a halted item becomes a hand-off package);
   D19 was handed off and is **closed as F90** (`798136f1`) — the REBASE data **freeze** while the licence answer is
   pending, the **5-5 debt** note for F66 onward, and that B08 **may** enter "Finished batches" on zero DOABLE because
   the model is recorded and not required. If the session was cut before writing it, the orchestrator writes it from the
   ticks and `git log`, commit "(ORCH for B08)".
4. Also fix, once stopped, B08.md's "## Provenance / model flag (resume-5)" line that calls the post-D19 phase
   `claude-opus-5` — the live session record says `claude-sonnet-5-5`.
5. Push, mark the WIP branch clean per README, then `archive_session` (an archived session releases its container and
   costs nothing), and report the cost. **Then launch nothing** — the user said pause until further commands.
6. B08 is NOT finished at that point: the final audit, the heavy tier and the report remain.

**STOP B08 AFTER AUDIT ROUND 1 (user 2026-10-15 00:05): "Після фіксу першої черги аудиту для B08 — збережи по ньому
все і зупини так, щоб не жрав, але наступного разу можна було б продовжити."** B08 resume-4 was launched to run to a
final report; it must instead stop at the end of round 1. The boundary: every item of "## Audit worklist (round 1)"
(D1–D21) ticked **plus** the round-1 full fast tier run and recorded — then stop, BEFORE audit round 2. Procedure for
the orchestrator (cloud sessions cannot be messaged, so this is a check-in task):
1. At each check-in count the `☐`/`☑` ticks in the round-1 worklist. At 00:05 it stood at **9 ticked / 12 open of 21**.
2. When the last item is ticked and the fast tier is in, `interrupt_session` — preferably right after a WP commit, so
   the tree is clean. Never interrupt in the middle of a WP if it can be avoided; the WIP branch
   `claude/stoic-maxwell-0olr2z-wip-B08` is the recovery point if it happens anyway.
3. Make sure B08.md carries an up-to-date `## Resume state`: what landed in round 1, what the next session does in
   order (audit round 2 until zero DOABLE → duplication sweep → final audit → the single heavy tier with its 14-item
   update/add list → final report), and what it must NOT re-do. If the session was cut before writing it, the
   orchestrator writes it from the worklist ticks and the commit log, commit "(ORCH for B08)".
4. Push, mark the WIP branch clean per README, then `archive_session` — an archived session releases its container and
   costs nothing, and the next B08 session resumes from the `## Resume state` exactly as resume-4 did from resume-3.
5. B08 is NOT finished at that point (round 2, dedup, heavy tier and the report remain) — it stays out of "Finished
   batches" for that reason, not over the model.

**B08's launch prompt predates the 23:15 ruling** — it was told its report must keep B08 out of "Finished batches"
over the model. When it lands, the orchestrator corrects that: B08 goes into "Finished batches" if its `## Leftovers`
has zero DOABLE items, with its off-model entries moved to the "5-5 debt" register. Cloud sessions cannot be messaged,
so this is a check-in task, not a relaunch.

Ownership while these run: SRC must not touch B02-owned or B08-owned files (its prompt names them); B08 keeps its own
`CRISPR-*`/`RESTR-*` citations; nobody force-pushes the shared branch. Two sessions launched at 22:56 without a repo
source (`config:no-git-repo`, my omission) were interrupted after ~20 s and archived — $0.36 total, no commits; the
replacements above carry `source_url` + `source_revision`.

## Owner decisions (answered 2026-10-15)
| # | Question | Owner's answer | What follows |
|---|---|---|---|
| OD1 | The vendored REBASE `allenz.104` columns in `Resources/rebase_enzymes.tsv` — `Organism` (746 values) and `MethylationField` (282) — carry "Copyright (c) Dr. Richard J. Roberts, 2021. All rights reserved." and reach an **MIT-licensed** repo via `crisprBase` (MIT). Keep as is / keep + ask REBASE / drop the two columns / fetch at build time? | **B — keep them and ask REBASE for written permission.** | **Letter SENT 2026-10-15 by the owner**; awaiting an answer, follow up once if silent by ~2026-10-29. Tracker: `docs/Validation/review-2026-09/REBASE-permission-request.md` (status, the draft itself, and the contained removal recipe if the answer is no). The data stays in place while the answer is pending; `generate_rebase_enzymes.py` and the TSV header now point at that tracker. Nothing in the site/cut path depends on those columns, so a later removal costs one regeneration + reverting F52 and the D11 `Organism` check |
| OD2 | Wiki re-ingest backlog: B02 73 changed docs, B03 73, B08 20 stale pages + 35 docs with no page (R10). Do it now in a dedicated session / leave it to the final consolidation / per-batch from now on? | **Leave it to the final consolidation.** | R10 and the B02/B03 re-ingest lists stay queued for the consolidation phase and are NOT scheduled before it. Rationale recorded: B09–B26 will churn the same docs, so ingesting now would be paid twice; the campaign's own sessions read batch reports and Evidence, not `wiki/**`, so staleness does not mislead them. Keep appending to the backlog as batches land |

## Note for every batch — the fast-tier filter is ignored by the NUnit adapter (B23 F56, 2026-12-23)
A `--filter` that selects more than 2000 tests makes `NUnit3TestAdapter` run the **whole** `Seqeron.Genomics.Tests` assembly (`AssemblySelectLimit`, default 2000), heavy tests included, while
only the selected ones are reported. Append `-- NUnit.AssemblySelectLimit=1000000` to the fast-tier command (README "Two test tiers") to run just the selection. Measured on 2104 Oncology tests: 13 s
instead of an apparent hang. Orchestrator: please decide whether to put it into README and `tools/review/`.

## Finished batches (rule "Requests to a FINISHED batch", README → Ownership)
B01 (FIN-B01 2026-10-09), **B02 (FIN-B02 2026-10-14, 5-5 debt recorded)**, B03 (FIN-B03 2026-10-14), B04, B05, B06,
B07, **B08 (2026-10-29, final report with `## Leftovers` in `B08.md`, 5-5 debt recorded)**, B16 (2026-12-23, `B16.md` `## Leftovers`: zero DOABLE; 5-5 debt recorded), B24 (FIN-B24 2026-10-10). **Note 2026-12-22:** B04 (and B05) were reopened by the owner on 2026-12-04 (see "State (2026-12-04)"). **B04 finished again 2026-12-22**: repeat pass done (worklist B04-R1..R4, audit rounds 6–9, F66–F72, duplication sweep 3, heavy tier once: 2 oracles updated, 10 tests added, no defect; full `Seqeron.Genomics.Tests` 33 200 / 0 / 1 skipped, MCP Analysis 500 / 0, MCP Sequence 222 / 0); `B04.md` `## Leftovers` holds zero DOABLE items (BLOCKED F60, declared non-parity items and cross-batch requests only; QUEUE R17 open for B01). Add a batch here when its final report with `## Leftovers` is pushed and has zero
DOABLE items. The model is recorded, not required: off-model entries go to the "5-5 debt" register above and do not
hold the batch back (user 2026-10-14 23:15).

**B20 finished 2026-12-23** (I/O parsers and quality scores): F1-F140 (F70-F72 are B11's), audit rounds 1-5, one duplication sweep, heavy tier once (42,439 / 0 / 8 skipped; MCP Parsers 258 / 0); `## Leftovers` in `B20.md`: DOABLE none, BLOCKED none.

**B05 finished again 2026-12-22, re-checked 2026-12-25** (pattern matching and motifs; reopened 2026-12-04): worklist B05-R1..R3, R11, F36-F37, D24-D30, heavy tier once (33,218 / 0 / 1 skipped); B05 classes green on the merged branch; `## Leftovers` in `B05.md`: DOABLE none, BLOCKED one (Bucher 1990 transform constants, no functional gap).

**B19 finished 2026-12-24** (chromosome analysis and transcriptome): F1-F50, 58 audit items, one duplication sweep, heavy tier once (45,416 / 5 / 9 skipped; the 5 failures are B21's `Mc_*` annotation fuzz tests); `## Leftovers` in `B19.md`: DOABLE none.

**For B21 (from B19, 2026-12-24):** `OncologyAnnotationFuzzTests` / `VariantAnnotationFuzzTests` `Mc_*` (5 tests) fail since 675b3168d: the reference-allele check rejects their variants.

## Requests to finished batches (register — orchestrator checks it on every check-in)
| # | Target | File:line / test | Evidence | From | Status |
|---|---|---|---|---|---|
| R1 | B07 | `B07PrimerDesignMetamorphicTests.LibraryMispriming_OrderInvariant_MonotoneInWeight` | FsCheck counterexample in the FIN-B01 full heavy run (passed on re-run) — root-cause in `PrimerDesigner` library mispriming or the generator | FIN-B01 | done (bd78006) |
| R2 | B04 | `B04AuditProperties.Bbduk_MonotoneInCutoff_InvariantUnderCaseAndU` | generator drew w = k, violating BBTools `EntropyTracker` k < windowBases (FIN-B24 full heavy run) | FIN-B24 | done (84cbf060, test-only) |
| R3 | B01 | `GcSkewCalculator.CalculateWindowedGcContent` (both overloads, GcSkewCalculator.cs:1136/1162) | additive `includePartialWindow` (private `EnumerateWindows` :199 already has it); then SS `CalculateGcContentProfile(…, includePartialWindow)` projects it instead of its own `PartialWindowStarts` copy of the placement (B03.md "Duplication sweep (finisher)") | FIN-B03 | done (B10 R1-WP1, 2026-11-25: `GcSkewCalculator` additive `(…, GcAmbiguityMode, includePartialWindow)` overload + internal `EnumerateWindows`; both `SequenceStatistics.CalculateGcContentProfile(…, includePartialWindow)` overloads project it, `PartialWindowStarts`/`CompleteWindowStarts` deleted, entropy profiles use the same enumerator; 50k random cases bit-identical to the old code; commit: lead) |
| R4 | B07 | `PrimerProbeProperties.LnaTm_AddingLnaCPosition_NeverLowersTm` (tests/.../Properties/PrimerProbeProperties.cs:2370); `PrimerDesigner.CalculateMeltingTemperatureNNLna` (MolTools/PrimerDesigner.cs:2966) | FsCheck counterexample in the FIN-B03 full heavy run (passed 3/3 on re-run). Brute force over the test's generator: 5/6046 violations, e.g. GCTACGCCCGGGGCTAGTGACAAG, LNA {1,4,7,8,9,10,11,12,14,15,18,19,20,22} + C@13: 94.1352 → 93.9034 °C. The invariant is not exact under the default Owczarzy 2011 model (B07 F27). Check against MELTING 5 whether the model is correct, then narrow the invariant with a source, or fix the model | FIN-B03 | open |
| R9 | B08 | `docs/Evidence/RESTR-FILTER-001-Evidence.md:41` (per-enzyme 4/6/8-bp site lengths cited to Wikipedia "Restriction site", an index page that only says "usually short (3 to 8 bp)" and carries no enzyme table) and `tests/.../RestrictionAnalyzer_FindSites_Tests.cs:~871` (cases labelled "Wikipedia" include BglII and ApaI, absent from the page's Examples table; the other 19 enzymes and cut positions match) | Both values are CORRECT per Biopython `Bio.Restriction`, B08's own oracle — only the label is wrong, so this is attribution-only, doc/test-comment scope | SRC (audit verdicts, not edited: B08 owns its citations) | done (f7e8fa9b) |
| R6 | B03 | `Analysis/SequenceStatistics.cs` `HydrophobicityProfileOptions.WeightModel` / `HydropathyWeightModel.Exponential` (QUEUE RO2) | ProtScale exponential model derived from the live web tool (34 runs) and locked to its output, `docs/Evidence/SEQ-HYDRO-001-Evidence.md` "SRC RO2" | SRC | done (SRC RO2 commit) |
| R7 | B02 | MolTools/CodonOptimizer.cs EColiK12.PerThousand (QUEUE RO1) | Kazusa 316407 /1000 column fetched 2026-10-14; CHARMING %MinMax oracle | SRC | done (a9e8c94d) |
| R8 | B02 | `docs/Evidence/CODON-OPT-001-Evidence.md:21`, `CODON-STATS-001-Evidence.md:25`, `CODON-USAGE-001-Evidence.md:17` | SRC citation audit: claims attributed to Wikipedia pages that do not state them (CAI range; log form; RSCU/cosine bullets) — doc-only re-attribution, values correct (`docs/Evidence/SRC-Citation-Audit.md` O039/O041/O042) | SRC | done (ceda6f21) |
| R5 | B03 | `Analysis/SequenceStatistics.cs:1184-1191` private `ToUpperAscii(char)` / `ToUpperAscii(string)` | verbatim copy of the new public canonical `Infrastructure/SequenceCase.ToUpperAscii` (FIN-B02 WP24; same body `IsAsciiLetterLower ? c - 32 : c`); caller switch, no behaviour change | FIN-B02 | done (d1e6111) |
| R10 | ORCH (wiki) | 20 `wiki/**` pages stale through B08 commits (8 B08-domain: `concepts/restriction-{site-detection,digest-simulation,enzyme-filtering}`, `concepts/crispr-guide-rna-design`, `gotchas/crispr-guide-and-offtarget-scores-are-heuristic`, `sources/restr-filter-001-evidence`, `concepts/algorithm-validation-evidence`, `concepts/mcp-tool-catalog`; 12 via repo-wide prose) + 35 B08 resume-4 docs with no wiki page and 15 to re-ingest — full list with moved sources: B08.md "## Wiki staleness and re-ingest (D18, for the orchestrator)" | AGENTS.md rule: stale ⇔ a `sources:` path has commits after `source_commit`; scripted `git rev-list --count --grep=B08 <source_commit>..HEAD -- <path>` over every `wiki/**/*.md` (B08 F65) | B08 | open |
| R11 | B05 | `src/Seqeron/Mcp/Seqeron.Mcp.Analysis/Tools/AnalysisTools.cs:1313` (`find_degenerate_motif` → `RequireDna`) | `find_degenerate_motif("nnnGAATTCnnnGGATCCNNN", "GAATTC")` → `ArgumentException "Invalid DNA sequence"`; `DnaSequence` is ACGT-only (`Core/DnaSequence.cs:19-31`). `MotifFinder.FindDegenerateMotif(string, string, CancellationToken)` (`Analysis/MotifFinder.cs:118`) already exists, so the wrapper only needs to route through it — but the tool changes from erroring to answering, and that overload treats a sequence `N` as matching nothing, where B08's restriction scan lets a pattern `N` match it (Biopython's rule). B05 decides which semantics the tool should advertise | B08 restriction slice (H27) | done 2026-12-22 (B05 F36: nt_search rule; IUPAC sequences accepted; commit eb2d60bd) |
| R12 | B07 | `docs/mcp/tools/moltools/{evaluate_primer,design_tiling_probes,design_probes,design_antisense_probes,design_molecular_beacon}.mcp.json` `examples[]` (+ `design_primers`, `generate_primer_candidates`, whose examples refer to "the standard 258 bp template" without giving its sequence) | Executing the examples through the real wrappers (B07ToolDocsContractTests `McpJson_Examples_ReproduceTheTool` with the Primer/Probe stems added, B08 round 5): `evaluate_primer` "50% GC 20-mer" documents `meltingTemperature` 51.8, the tool returns 57.4; `design_tiling_probes` documents `coverage` 208, returns 204; `design_probes` / `design_antisense_probes` document `probesCount`, absent from the result; `design_molecular_beacon` documents a `probe` field, absent. The guard lists them out (`ExecutableExampleStems` holds only CrisprDesigner and RestrictionAnalyzer); B07 fixes the examples (or the claims) and adds its stems | B08 round 5 (A5-2 generalised) | open |
| R13 | B07, B02 | `src/Seqeron/Mcp/Seqeron.Mcp.MolTools/Tools/MolToolsTools.cs` regions PrimerDesigner (11), ProbeDesigner (7), CodonUsageAnalyzer (5), CodonOptimizer (8); `RestrictionAnalyzer.Modulo` vs `RepeatFinder.Wrap` | B08's duplication sweep replaced the 21 copies of the 3-line `if (string.IsNullOrEmpty(x)) throw new ArgumentException("... cannot be null or empty.", nameof(x))` guard in the CRISPR and restriction regions by one private `RequireNotEmpty(value, paramName, label)` (same exception, same message); the other 31 sites of the file are in regions of B07 / B02 and can adopt the same helper without a behaviour change. `RestrictionAnalyzer.Modulo(long, int)` (non-negative remainder) and `RepeatFinder.Wrap` (Analysis, private) are twins; if a shared helper in Core is wanted it is B01's call | B08 duplication sweep | done (d7275e01) |
| R14 | B02 | `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/CodonOptimizer.cs:1354-1371` `RemoveRestrictionSites` (MCP `remove_restriction_sites`, `optimize_codons` with `avoid_sites`); docs `docs/mcp/tools/moltools/{optimize_codons,remove_restriction_sites}.{md,mcp.json}`, `docs/algorithms/MolTools/Sequence_Optimization.md:72`, the XML `<param>` of `avoidSites` / `restrictionSites` and the `[Description]` of `avoid_sites` / `restriction_sites` (the algorithm doc is `docs/algorithms/Codon_Optimization/Sequence_Optimization.md`, not `MolTools/`) | B08 audit round 9 (A9-4, O9-1..O9-3), reproduced by the auditor on both `9b454d19` and `0180b815`: (1) `RemoveRestrictionSites` is **quadratic in the coding sequence** - each rewrite rescans and `string.Concat`s: MCP, site `N`, 6k / 12k / 24k / 48k nt = 218 / 630 / 1797 / 8222 ms (x4 per doubling), a 64 x `N` site on 24 kb = 14.9 s; a single pass with a position list and a `StringBuilder` (or a local window re-check after each rewrite) would be linear. (2) B08's A8-7 made the shared pattern validation refuse a pattern over 64 characters (`RestrictionAnalyzer.MaxRecognitionLength`), so these two tools now do too - the limit is not in their docs, and the exception carries ParamName `recognitionPattern`, a name those tools do not have (a non-IUPAC site keeps `restrictionSites`). (3) Pre-existing: a coding sequence shorter than one codon skips site validation in `OptimizeSequence` (`optimize_codons("AT", avoid_sites=[N x 65])` returns an empty sequence instead of refusing the site). | B08 | **done 2026-11-02** (owner: "Чи можна зробити ... R14", overriding the "B08 does not edit B02's files" rule for this item). (1) linear: one mutable buffer, scan rewound by at most the site length after a replacement, candidates judged on the buffer; 96 000 nt Release: `N` 10.2 s → 22 ms, tandem `GAATTC` 20.4 s → 26 ms, 64 × `N` 10.3 s → 0.2 s; outputs byte-identical on 464 stored cases (golden `TestData/Codon/remove_restriction_sites_golden.tsv`, generated from `ea937485`) and 3 × 3 105 further random cases (3 seeds) incl. GC-aware `OptimizeSequence`; the GC-constrained path stays `O(n)` per candidate (`GcBreach` is a whole-sequence floating-point sum - kept so the results cannot change). (2) the 64-character limit is documented in both tool pages (.md/.mcp.json), both `[Description]`s, the XML docs and `Sequence_Optimization.md`; ParamName is `restrictionSites` (`avoidSites` from `OptimizeSequence`). (3) sites are validated before the empty / sub-codon return in both methods. Tests: `CodonOptimizer_RemoveRestrictionSites_Linear_Tests` (31), MCP `RemoveRestrictionSitesLimitTests` (13). |
| R15 | B04 | `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RepeatFinder.cs:3752` `ValidateInvertedRepeatParameters` (`ThrowIfLessThan(minArmLength, 2)`), its tests `RepeatFinder_InvertedRepeat_Tests.cs:670/700`, `RepeatsFuzzTests.cs:861-862`, MCP `Seqeron.Mcp.Analysis.Tests/FindInvertedRepeatsTests.cs:20` | EMBOSS 6.6.0 `palindrome.acd`: `minpallen` minimum 1 (default 10); IUPACpal `-m` has no ≥ 2 floor. `RepeatFinder.FindInvertedRepeats(s, 1, …)` throws, so `GenomeAnnotator.FindRepetitiveElements(s, minRepeatLength: 1)` (which now delegates, B11 F15) must raise its arm minimum to 2 and cannot report arm-1 stems (`palindrome -minpallen 1` does). Public validation change + B04 tests → registered, not done. After the relaxation GenomeAnnotator's `MinInvertedArmLength` clamp (`GenomeAnnotator.cs` FindRepetitiveElementsCore) can be removed | B11 (ANNOT-REPEAT-001) | **done** (B11 for B04, F39) |
| R16 | B06 | `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/KmerAnalyzer.cs` :345, :2200, :2426 (`char.ToUpperInvariant`), :2786, :2829, :2945/:2946 (anchors after F68's line shift) — `ToUpperInvariant` on sequence / k-mer text | U+017F 'ſ' upper-cases to 'S' under the invariant culture (UnicodeData.txt), so a non-ASCII letter counts as the k-mer symbol S; switch to `SequenceCase.ToUpperAscii` with one failing test per site (pattern B04 `SequenceComplexity_NonAsciiFold_R6WP1_Tests`, B10 F273). :153 (`CountKmersCore`) already done by B04 R6-WP1 (F66) | B04 | **done** (B04 for B06, R7-WP1 F71, cacf884; :345 was also an F66 regression of `CountKmersParallel` ≡ `CountKmers`) |
| R17 | B01 | `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RepeatFinder.cs:2864` private `Wrap(int value, int size)`, `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/RestrictionAnalyzer.cs:919` `Modulo(long, int)`, `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs:1149` private `Mod(int, int)` | three copies of the non-negative remainder `((v % m) + m) % m` (found by B02 R13 / bdf3a0e; R13 closed the B02/B07 part only). Shared Core/Infrastructure helper taking `(long, int)` (B08's overflow fix) is B01's call; then B04, B08 and B14 route to it bit-identically | B04 (audit round 9) | **done** 2026-12-23 (B14 for B04/B08): `Infrastructure/IntegerMath.NonNegativeRemainder(long, int)` added by B14 (B14.md F15); `RepeatFinder.Wrap`, `RestrictionAnalyzer.Modulo` and `ProteinMotifFinder.Mod` removed, all callers switched bit-identically |
| R18 | B02 | `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/CodonOptimizer_RemoveRestrictionSites_Linear_Tests.cs:198` `SiteOfTheLongestPermittedLength_96000nt_FinishesQuickly` (assertion :209, `Limit = TimeSpan.FromSeconds(5)` :29; same absolute limit at :172, :189, :227, :251) | Failed in B05's full fast-tier run on 2026-12-22: 6.03 s ≥ 5 s under full-suite load (Debug, parallel; 24895 other tests passed); the class passes 31/31 in ~2 s in isolation. Root cause: an absolute wall-clock limit asserted inside a Debug parallel run, so the outcome depends on machine load, not on the code (not a "flake"). Suggest locking the R14 linear-time property without wall time: an operation-count / complexity assertion (e.g. a counter of window checks ≤ c·n), or a relative scaling check (time(2n)/time(n) bounded, same process) | B05 | done (B19 for B02, 2026-12-23: fixture `[NonParallelizable]`, limits unchanged) |
| R19 | B03 | `Infrastructure/ProteinPhysicochemistry` (`Gravy`, Kyte-Doolittle) / `SequenceStatistics.CalculateHydrophobicityProfile` | optional EMBOSS `pepwindow` 6.6.0 ambiguity values (B -3.5, Z -3.5, J 4.065, X/U/O -0.382; verified by running it); default stays the current skip (Biopython has no B/Z) | B14 (audit WP6) | open |
| R20 | B12 | `RnaSecondaryStructure.CalculateMinimumFreeEnergy` (RnaSecondaryStructure.cs, default dangles = 2 model) vs ViennaRNA 2.8.0 `RNA.fold_compound(s).mfe()` | **Observation, not a new defect (B12 already records it as the NNDB-precision residual, B12.md RNA-INTERNAL-001: mean \|dMFE\| 0.35, max 3.33 on 400 random RNAs).** Numbers from B32 MRNA-CODON-STRUCT-001 U8 (the four README sequences of the LinearDesign tool): repo d2 -1.26 / -6.80 / -14.64 / -0.96 against ViennaRNA d2 -1.4 / -6.7 / -14.7 / -1.1 (\|d\| 0.14 / 0.10 / 0.06 / 0.14); for AUGAAUGAUACGGAAGCGAUC the repo d2 (-0.96) is even above the ViennaRNA d0 value (-1.10), i.e. d2 > d0 for the same sequence under mixed parameter sets. B32 carries ViennaRNA 2.8.0 parameter values for its dangle-free model (stacks to 0.1, terminal AU 0.5, hairpin and 26 interior mismatch entries, all equal to `RNA.params_save`), so a Vienna-parity switch for d2 could reuse them. Action only if the owner wants ViennaRNA parity in d2 (small additive option); B32 stopped asserting repo d2 == ViennaRNA d2 in its tests (MRNA-CODON-STRUCT-001 C1/INV-13 now use the oracle's d2 value) | B32 (MRNA-CODON-STRUCT-001 U8) | open (informational) |
| R21 | B12 | `RnaSecondaryStructure.CalculateMfeStructure` / `CalculatePartitionFunction` vs ViennaRNA 2.8.0 default parameter file (RNA-PARTITION-001 / RNA-ENERGY-001) | **Large, optional (same root cause as R20, documented in `docs/Evidence/RNA-PARTITION-001-Evidence.md` section 9).** The repo implements the NNDB Turner-2004 model; ViennaRNA's default file rounds stacks to 0.1, has TerminalAU 0.50 (NNDB 0.45), 26 different interior mismatches and omits the NNDB-only terms (1-nt bulge degeneracy, special-C, special GU closure, all-C loops, GGUC/CUGG). Numbers from B32 MRNA-STABILITY-001 (START reference construct, 883 nt): same structure -288.06 (repo `CalculateFreeEnergy`) vs -283.20 (`RNA.eval_structure`), gap -4.86 (stacks +2.35, 13 bulges -3.01, 18 hairpins -2.90, 22 interior -1.00, 7 multiloops -0.30); AUP on 20 oracle 100-mers max dev 0.022, on 24 Nluc CDS 0.0104 (Spearman 0.998), AUP_init,14 max 0.109 (median 0.008, Spearman 0.967). Request: an optional ViennaRNA-default-parameter mode (additive) giving exact parity with `RNA.fold` and the original DegScore pipeline; when it lands B32 restores the 2e-3 / 0.05 kcal/mol bounds in the MRNA-STABILITY-001 tests (M9, M10, M12, S1 3%). B32 already carries the Vienna d0 tables (MrnaCodonStructure energy file) that could seed it | B32 (MRNA-STABILITY-001) | open |
| R22 | B04 (Analysis, Sequence), B07/B02 (MolTools) and the other owners of `src/Seqeron/Mcp/Seqeron.Mcp.{Alignment,Annotation,Chromosome,Metagenomics}` | each `Program.cs` has no `AddCallToolFilter` (Parsers, Phylogenetics, Population do) | the MCP SDK replaces non-`McpException` messages with "An error occurred invoking 'x'", so documented argument errors never reach the client; fix as `Seqeron.Mcp.Population/ToolErrorMessages.cs` + stdio test (B16 F49) | B16 | **open for B07/B02 (MolTools), Alignment, Annotation, Chromosome, Metagenomics; B04's part (Analysis, Sequence) done 2026-12-24 (B04 F73)** — the two servers link the shared `Seqeron.Mcp.Population/ToolErrorMessages.cs` (as Parsers does) and have a stdio test each; use the same link, do not add copies |
| B21-1 | B02 | `CodonOptimizer_RemoveRestrictionSites_Linear_Tests.SiteOfTheLongestPermittedLength_96000nt_FinishesQuickly` | wall-clock limit failed in a B21 full fast tier (7.2 s vs 5 s, 4 cores under load); class 31/31 alone. A load-independent bound is needed | B21 | closed: processor-time limit (B21 WP26); **that did not hold — reproduced 2026-12-25 under four busy loops at 5.22 s vs 5 s of processor time; closed again by B02 2026-12-25: absolute limit replaced by a scaling-ratio check (32 000 vs 8 000 codons, threshold 8; linear measures 2.5-4.9, quadratic would be ~16)** |

Pre-rule candidates (recorded before 2026-10-09 as "open" in reports; VERIFY each against current code before
acting — several may already be resolved): B06.md → B04 `SequenceComplexity.ShannonEntropyBits` visibility (B01 F-entry
may have resolved via `StatisticsHelper`), ~~B04 `Bbduk_MonotoneInCutoff` generator (w = k = 5)~~ done R2; B06.md → B05
~~`MotifFinder` Core `CountKmersSpan` callers → `KmerAnalyzer.CountKmers`, B05.md D3 stale rationale~~ (answered 2026-12-22,
B05.md D3: same loop since B01 F20, no change needed; D3 rewritten), `FindExactMotif`
vs B09 `FindMotif`; B05.md → B04 `RepeatFinder.EnumerateForwardMaximalPairs` → `FindMaximalRepeatedPairs`; B05.md → B07
`ProbeDesigner.FindApproximateMatches` → `ApproximateMatcher.FindWithMismatches`; B04.md → B06
`KmerAnalyzer.CalculateKmerEntropy` delegation + `kmer_entropy` MCP doc example; B01.md → B06 `K-mer_Counting.md` stale
sentence, B05 D3 rationale.

## Requests to the owner (open)

- (B14, 2026-12-24) PROTMOTIF-TM-001: a decoder for a user-supplied TMHMM 2.0 model needs a reference run on a machine that has the licensed `tmhmm-2.0c` package (steps and the files to return: `B14-TMHMM-handoff.md`). Will you run it? Default taken: not implemented.
- (B19, 2026-12-23) B15 code `Infrastructure/StatisticsHelper.MultipleTesting.cs` names and mirrors internal functions of GPL limma (`fitFDist`, `fitFDistUnequalDF1`) and R `optimize.c` in this MIT repo. Please have its author state whether the GPL source was read; if so, rewrite it clean-room. Not compared by B19.
- (B32, 2026-12-23) MRNA-CODON-STRUCT-001 implements the LinearDesign algorithm (Zhang et al. 2023, Nature 621:396) clean-room from the paper. The tool's README says Baidu Research filed a patent; its Zenodo licence allows academic/research use and forbids redistributing the code. Nothing of the tool's code or binary is committed. The oracle corpus holds the tool's two 64-row codon-frequency tables (human, yeast) as data; their provenance is not stated. Owner decision needed: accept research-grade use, or replace the tables with Kazusa-derived ones (oracle redo). Details: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md.
- (B31, 2026-12-23) ONCO-MHCII-001 (owner decision D1): may a small excerpt of the real IEDB MHC-II PSSM matrices (IEDB_MHC_II 3.1.12, licence Non-Profit OSL 3.0, no per-file notices) be committed as test data? Default taken: NO; the oracle commits tool outputs and seeded synthetic matrices only, the caller builds a real-allele pack with `onco_mhcii_oracle.py pack`. Also: MHCnuggets is under the JHU academic non-commercial licence (not MIT) and MixMHC2pred under a LICR academic licence, so neither is embedded.
- (none yet) New batches B27-B34 write here, one line each: the numeric acceptance threshold of a BENCH-* unit proposed BEFORE its measurement (unit, stage, proposed number, reference tool, data set), or any other decision only the owner can take. The orchestrator relays them.
- (B12, 2026-12-23) May ViennaRNA's `rna_turner1999.par` (ViennaRNA 2.x licence: use and modification allowed, no redistribution for a fee) be bundled in this MIT repository? Default taken: NO; the built-in Turner 1999 set is generated from the NNDB and matches ViennaRNA's 1999 MFE energy on only 1 077/3 000 sequences (with the caller's own file: 3 000/3 000). Note that the existing Turner 2004 interior-loop and enthalpy tables already take numbers from ViennaRNA 2.7.2, so the same question applies to them.

## Requests to the suffix-tree campaign

- (B31, 2026-12-23) NEO-SELF-001: a multi-string index over the protein alphabet (the reference proteome as a collection of strings, 20 amino acids + stop/X) with exact and k-mismatch lookup of 8-14-mers and per-peptide longest-common-substring/matching-statistics against the collection (the `CollectionIndex` of PLAN.md section 8). Why: self-proteome similarity of every candidate neoepitope (Richman 2019 dissimilarity, central tolerance filter) over ~20k proteins; B31 will not build an index of its own. Unit: NEO-SELF-001 (WAITING).
- (none yet besides the line above) New batches B27-B34 write here, one line each, a capability they need from `src/SuffixTree/Algorithms/SuffixTree.Esa` that its public API does not offer (what, why, which unit). They never edit that tree; the orchestrator reads this list at each S3 package.

## B34 notices to the other pipeline batches

- **MCP-WORKSPACE-001: independent Stage A/B returned Stage B FAIL; fixes in flight (B34, 2026-12-23).** The API is stable and safe to build against — keep using it — but two HIGH defects are being fixed right now and the behaviour will change slightly: (D1) `.seqeron`, the provenance log, was readable, listable and OVERWRITABLE through any symlink that resolves back to the root (the reserved-path test ran on the lexical, not the canonical, form — CWE-180), and (D2) provenance appends from several server processes tear and lose records, after which `provenance_list`/`provenance_block` fail permanently with a `JsonException`. Also fixed: RFC 8785 lone-surrogate handling in `InputsHash`, a FIFO in the root hanging `Describe`/`Write` with no cancellation, null job `Outputs`, and `workspace_info` reporting the 1 MiB ceiling as if it were the 64 KiB default. If your batch has already wired the helper in, nothing to change; just re-run your MCP tests after the fix commit lands.
- **BRANCH BUILD BROKEN (found by B34, 2026-12-23, 3 errors CS0111) — for B15 and B19, whoever is still running.** `StatisticsHelper` has the limma/Smyth-2004 variance-squeezing helpers **twice**: B19 added `Trigamma`, `Tetragamma`, `TrigammaInverse` to `Seqeron.Genomics.Infrastructure/StatisticsHelper.cs` (:1702, :1719, :1737, commit `2d5cc4d6b`, 04:34 UTC, TRANS-DIFF-001) and B15 added the same three to `StatisticsHelper.MultipleTesting.cs` (:407, :424, :437, commit `262c0f43e`, 08:59 UTC, F38/F39 methylKit). Each side built green alone; together `dotnet build Seqeron.sln` fails with CS0111 on all three, so **every session on the branch is blocked** (no test tier can run anywhere). B34 did not cause it and does not own either file, so it is not fixing it (README -> Ownership: a running batch is asked, not edited). Canonical fix: keep ONE copy (the `StatisticsHelper.cs` one is the older and has the richer XML doc + `ValidatePolygammaArgument`), delete the other and point its callers at it, since campaign rule 3 forbids the duplicate in any case. Whichever of B15/B19 reads this first, please do it and push.
- **ONCO-ASCAT-001 Battenberg masking gap (found by B34, 2026-12-23) — for B24, the owning batch.** `BattenbergDetermineCopyNumber` leaves a *clonal* segment's solution array empty, so `MaskHighCopyNumberSegments` has no `nMaj1_A`/`nMin1_A` to set to NA; Battenberg's published R table always carries them with `frac1_A = 1`. Reported in full in `B24.md` -> `## Requests from other batches`. B34 did not cause it and does not own the unit, so it is reported, not fixed; two MCP-ONCO-001 binding tests stay red against the published contract until B24 closes it.
- **ONCO-ARTIFACT (OxoG) surface gap (found by B34, 2026-12-23) — informational.** `DetectOxogArtifacts` exposes only the default EvidenceBased rule; the GIV > 1.5 substitution-class mode is opt-in in the library and is therefore not reachable from the `detect_oxog_artifacts` MCP tool. Recorded in `B34.md`; no change requested of the owning batch.
- **For B33 (REPORT-VACCINE-001): the generic report renderer is already getting MCP tools (B34, 2026-12-23).** MCP-GAP-001 exposes `ReportGenerator` as `report_build`, `report_build_sequence_analysis` and `report_build_comparison` on the oncology server, with output routed through `workspace_write_text` rather than a `report_save` tool (so the server writes nothing outside the workspace root). Gap item 76 is yours; please **build the vaccine report on top of these tools** instead of adding a second renderer binding — campaign rule 3 forbids the duplicate. Ping B34 if the shape does not fit what REPORT-VACCINE-001 needs.
- **For B21 (SV-BREAKDANCER): the `-y` score-filter default disagrees with itself (found by B34, 2026-12-23).** The BreakDancer README states `-y` default **40**; the XML doc on `StructuralVariantAnalyzer.DetectSVs` documents 30, which is the constant in force. B34 did not change either — changing a validated member's default is outside an MCP binding unit, and picking one from memory is forbidden. The new `detect_svs` tool exposes `minScore` explicitly, states the value in force in its description, and its test pins the tool's default to the member's constant. Please settle which the source says and correct the losing side.

- **MCP-WORKSPACE-001 is ON THE BRANCH (B34, 2026-12-23).** `src/Seqeron/Mcp/Seqeron.Mcp.Workspace` — a class library, not a server: a server opts in with one `ProjectReference`, `AddSeqeronWorkspace(services, serverName, serverVersion)` and `.WithTools<WorkspaceTools>()`. Handles: `WorkspaceRoot` (`Open`/`FromEnvironment`/`Validate`/`Resolve`/`Describe`/`Verify`/`OpenRead`/`Write`/`List`/`Sha256Hex`) and `FileHandle(Path, Size, Sha256)`; jobs: `JobManager` (`Start`/`Get`/`List`/`Cancel`/`WaitAsync`); provenance: `WorkspaceContext.BeginCall(tool, version)` -> `ToolCallScope` (`Input`/`Output`/`Param`/`Limitation`/`Complete`/`Fail`), log `<root>/.seqeron/provenance.jsonl`. Root from server configuration (`SEQERON_WORKSPACE_ROOT`; the MCP spec revision 2026-07-28 deprecates roots). `WorkspaceException : ArgumentException`, so the existing `ToolErrorMessages` filter passes its message through unchanged. **The composition type is `WorkspaceContext`, not `Workspace`** — the simple name `Workspace` is shadowed by the namespace from inside other `Seqeron.Mcp.*` projects (CS0118). Spec: `docs/Evidence/MCP-WORKSPACE-001-Evidence.md`, `tests/TestSpecs/MCP-WORKSPACE-001.md`; 185/185 own tests green.

## Known cross-batch items to carry into Phase 2
- **RNA-aware complement in raw-string scans (B08 round 7, O7-4; a check, not evidence of a defect).** `DnaSequence.GetReverseComplementString` complements `U` to `A`. In B08's restriction scan that read `GAAUUC` as
  `GAATTC` on the reverse strand only (A6-2, fixed by `IupacPattern.ReverseComplement`). The audit checked MolTools and the `RepeatFinder` uses (guarded); the other callers in Analysis / Annotation / Alignment / Chromosome /
  Metagenomics (MotifFinder, KmerAnalyzer, GenomicAnalyzer, ...) were not looked at for a scan that documents "a character outside the alphabet matches nothing". Phase 2 (dedup) should grep the callers once.
- **The 5-5 debt register must be carried into the final consolidation, not closed.** Every row in "5-5 debt" is an
  owed review pass (spec: Standing user rules → "Scope of a model re-verification pass"). Validation will come later,
  not soon; the final summary lists what is still owed, per batch and per F-entry.
- B02 (FIN-B02 final report `b36eecb3`) → requests to batches not yet reviewed, each to be honoured when that batch runs:
  B11 `GenomeAnnotator.GetCodonUsage` (:1175, :1232) → `Translator.CountCodons` + `CodonUsageAnalyzer.CalculateRscu` — done (B11) 854cb9360;
  B11/B09 ORF-engine unification on `Translator.FindOrfs`; B20 `GenBankParser` private translate (:686-697) →
  `Translator.Translate`; B09 `GenomicAnalyzer` hard-coded stops (:413, :506) → `GeneticCode.Standard.IsStopCodon`;
  B23 `OncologyAnalyzer.Fusions` to-first-stop loop (:546-557) → `Translator.Translate(…, toFirstStop: true)`;
  B12 MFE vs ViennaRNA int21/int22 residual (max |Δ| 2.24 kcal/mol, RNA-STRUCT-001 D3/D4).
  Its three requests to B08 are already covered by B08's own worklist (raw-pattern search done as B08 F22
  `FindPatternOccurrences`; `CrisprDesigner.cs:662` ToUpperAscii = D12; the two MCP doc pairs = D14+D17).
- ~~B04: `B04AuditProperties.Bbduk_MonotoneInCutoff_InvariantUnderCaseAndU` generator can draw w = k = 5 → draw w from [k+1, 60] (flaky ~1/30).~~ Done R2 (84cbf060).
- B24.md "## Leftovers" → open requests to B17/B19/B21/B22/B23/B25 + Phase 2 (Median, MAD, KMeans advisory); orchestrator notes for consolidation: ALGORITHMS_CHECKLIST_V2 rows (ONCO-ASCAT-001 method table, l.4784 ONCO-CCF-001 Ckmeans, l.4808 ONCO-HETERO-001 citation), stale Oncology wiki pages, non-B24 Oncology docs linking the pre-split `OncologyAnalyzer.cs`.
- B06 report "Cross-batch requests" (B01, B04, B05, B07, B09, B10, B17, B18, MCP owner) — k-mer counting routed to canonical KmerAnalyzer.
- B11 -> B20 (B20 not yet finished): `GffParser` duplicates GFF3 line parsing/escaping of `GenomeAnnotator.ParseGff3/ToGff3` with spec deviations; once PARSE-GFF-001 settles, expose a spec-complete GFF3 parser + encoder in IO and make the Annotation methods thin adapters. Repros in `B11.md` "Cross-batch dedup requests" (B20 bullet); also appended to `B20.md` "Cross-batch dedup requests". Move to the "Requests to finished batches" register if B20 finishes with it still open.
- B11 -> B20, B09, B13, orchestrator, owner: full work-package list in `B11-to-others-requests.md` (GFF3 parser/encoder; `GenomicAnalyzer.FindOpenReadingFrames` onto `Translator.FindOrfs`; shared logistic fitter; skills/roll-up text; licence and U12 decisions).
- B34 -> B26 (finished batch, verified against the code at Stage A of MCP-ONCO-001): `ImmuneAnalyzer.EstimateInfiltration` returns the ESTIMATE-transformed `TumorPurity` without `LimitationPolicy.Enforce("ONCO-IMMUNE-001")`, while the neighbouring deconvolution entry points do enforce it. Any wrapper (MCP tool or C# caller) therefore receives a guarded number with no limitation signal, and a wrapper cannot fix it without adding logic of its own. Fix = enforce the guard on that path (or split the purity field out behind the guard). B34 will do it as a small "(B34 for B26)" change once MCP-ONCO-001's tools are built; the matching MCP test (M16) is BLOCKED until then.
- Stray branch `claude/stoic-maxwell-0olr2z-wip-TEST` (proxy cannot delete it) — ignore or delete in the GitHub UI.

## Log
- 10-02 06:54–07:00 README: no-lost-work rule (90d60c7), WIP branch (a0272b2, de7d295); B07 relaunched with them.
- 10-02 ~11:30 README: targeted test tier (9dc5a87); local-run kit added (tools/review/, LOCAL_RUN.md).
- 10-29 B08: audit rounds 5-9 + implementation (F96-F120), duplication sweep (F116), single heavy tier, final report; R11-R14 registered; State updated; B08 added to Finished batches.
- 11-02 B08: R14 done at the owner's request (linear `RemoveRestrictionSites`, 64-character limit documented, eager validation, ParamName); R14 closed in the register.
- 12-03 B10-B13 window (owner, until 09:00 Kyiv): all four paused; B12 woken once by the orchestrator to close WP-D (pushed 07:37); State (2026-12-03) added.
