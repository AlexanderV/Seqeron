# B25 A12 hand-off: the original OncoKB Java as reference for ONCO-ACTION-001

Status: **open**. Nothing in this file was run against OncoKB.

## Why this is a hand-off
The permission system of the B25 session refused to build and run the OncoKB Java. The refusal was not worked around: the
Java was only read. Someone with a machine of their own, and a licensed OncoKB database dump, can run the comparison.

What Seqeron already compares with: the published test tables (F23, F50, F51), and a Python transcription of the reference
rules by the same author, which gave the same result on all 796 matching cases below (0 differences, order included; it took
the parsed fields from Seqeron). Neither is a run of the original program.

## Published source
- OncoKB server: https://github.com/oncokb/oncokb, commit `d9ef66396efef913d5ab4028444caa6d86d73a28`, AGPL-3.0. Do not copy
  OncoKB code into this repository.
- Chakravarty D, et al. (2017). OncoKB: A Precision Oncology Knowledge Base. JCO Precis Oncol 2017:1-16.
  https://doi.org/10.1200/PO.17.00011

## Files
All in `tools/review/oracles/B25/a12/`:

| File | Content |
|---|---|
| `Program.cs`, `ActionA12Oracle.csproj` | Writes the cases with the Seqeron results. Fixed seed; a second run gave identical files. |
| `expected/names.tsv` | 738 alteration names: consequence, residues, positions, normalized spelling. |
| `expected/matching.tsv` | 796 queries on 80 invented catalogues: relevant alterations, and the list without alternative alleles (`for_therapy`). |
| `expected/levels.tsv` | 250 sets of evidence rows for one tumour type: the level each therapy keeps. |
| `OncoKbA12HandoffTest.java` | JUnit driver that runs the cases through OncoKB. **Not compiled**: written from the method signatures. |

To write the case files again:
`dotnet run --project tools/review/oracles/B25/a12 -- tools/review/oracles/B25/a12/expected`

## What you need
Java 8, Maven, MySQL 8.0.36 and the OncoKB data dump (licensed; request it from OncoKB, see its README). Every OncoKB class used
here loads the Spring context, which opens the database. The `names` and `matching` parts use an invented gene, so an
empty schema may be enough for them; this was not tried. The `levels` part needs BRAF V600E in the database.

## Commands
Set `SEQERON` to the path of this repository. Use a database that serves nothing else: OncoKB's README warns that some
of its tests insert dummy data.

```bash
git clone https://github.com/oncokb/oncokb && cd oncokb
git checkout d9ef66396efef913d5ab4028444caa6d86d73a28
cp -r core/src/main/resources/properties-EXAMPLE core/src/main/resources/properties
cp core/src/main/resources/properties-EXAMPLE/log4j.properties core/src/main/resources/log4j.properties

mysql -u root -p -e "CREATE DATABASE oncokb_core_test"
mysql -u root -p oncokb_core_test < /path/to/oncokb_dump.sql

mkdir -p /tmp/a12 && cp "$SEQERON"/tools/review/oracles/B25/a12/expected/*.tsv /tmp/a12/
cp "$SEQERON"/tools/review/oracles/B25/a12/OncoKbA12HandoffTest.java core/src/test/java/org/mskcc/cbio/oncokb/util/

DB="-Djdbc.driverClassName=com.mysql.jdbc.Driver -Djdbc.username=root -Djdbc.password=<password>"
URL="-Djdbc.url=jdbc:mysql://localhost:3306/oncokb_core_test?useUnicode=yes&characterEncoding=UTF-8"

# 1. Is the installation sound? OncoKB's own tests for these rules.
mvn -ntp -pl core test $DB "$URL" -Dtest='AnnotateAlterationTest,AlterationUtilsTest,FindRelevantAlterationsTest,FindRelevantAlterationsIndependentTest,HotspotUtilsTest,EvidenceUtilsTest'

# 2. The comparison.
mvn -ntp -pl core test $DB "$URL" -Da12.cases=/tmp/a12 -Dtest=OncoKbA12HandoffTest
```

If the driver does not compile, correct the driver, not the case files, and send the change back. With step 1, a failure in
`FindRelevantAlterationsTest` can come from a dump that is newer or older than the commit; note which rows fail.

## Pass criteria
The driver writes `/tmp/a12/report-names.txt`, `report-matching.txt` and `report-levels.txt`. The first line of each is
`<part>: different=<n> orderOnly=<n>`.

- **Pass:** `different=0` in all three.
- `ORDER` lines are allowed when only residue entries (such as `C12` and `C12 {excluding C12E}`) change places. OncoKB takes them from a hash
  set; Seqeron keeps the curated order. Any other order difference is a finding.
- Every `DIFFERENT` line is a finding for ONCO-ACTION-001. Do not change the expected files to make it disappear.

Left out on purpose, as they are declared differences: names without a reference residue (`600E`), and catalogues with
several deletions of which more than one could match. Not covered: effects inherited from other entries, hotspots, tags and level
3B, because they need curated rows in the database; step 1 covers them partly.

## How to report back
Send the three report files, the summary lines of both Maven runs, the version of the data dump and any change to the driver. Do not
send database content: it is licensed. The next session then records the numbers in
`docs/Evidence/ONCO-ACTION-001-Evidence.md`, fixes findings in `OncologyAnalyzer.ProteinAlterations.cs`, `.AlterationMatching.cs`,
`.AlterationRelevance.cs` or `.Actionability.cs` with a test per finding, and ticks A12 in `B25.md`.
