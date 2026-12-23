// B25 A12 hand-off driver for the original OncoKB (commit d9ef66396efef913d5ab4028444caa6d86d73a28).
// Written for Seqeron from the published method signatures. NOT compiled or run by the author.
// Copy to core/src/test/java/org/mskcc/cbio/oncokb/util/ ; see B25-A12-oncokb-handoff.md.
package org.mskcc.cbio.oncokb.util;

import junit.framework.TestCase;
import org.mskcc.cbio.oncokb.model.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.Collectors;

public class OncoKbA12HandoffTest extends TestCase {
    private static final Path CASES = Paths.get(System.getProperty("a12.cases", "/tmp/a12"));
    private static final ReferenceGenome GENOME = ReferenceGenome.GRCh37;

    private final List<String> report = new ArrayList<>();
    private int different = 0;
    private int orderOnly = 0;

    public void testNames() throws IOException {
        for (String[] c : read("names.tsv", 8)) {
            Alteration a = alteration(syntheticGene(false), c[1]);
            check(c[0] + " " + c[1], String.join("|", Arrays.copyOfRange(c, 2, 8)),
                String.join("|", a.getConsequence().getTerm(), text(a.getRefResidues()), text(a.getVariantResidues()),
                    text(a.getProteinStart()), text(a.getProteinEnd()), a.getAlteration()), false);
        }
        finish("names");
    }

    public void testMatching() throws IOException {
        for (String[] c : read("matching.tsv", 6)) {
            Gene gene = syntheticGene("1".equals(c[1]));
            List<Alteration> catalog = new ArrayList<>();
            for (String name : c[2].split("\\|")) {
                catalog.add(alteration(gene, name));
            }
            Alteration query = alteration(gene, FusionUtils.normalizeSeparator(c[3]).getName());

            List<Alteration> relevant = new ArrayList<>(
                ApplicationContextSingleton.getAlterationBo().findRelevantAlterations(GENOME, query, catalog, true));
            check(c[0] + " relevant " + c[3], c[4], names(relevant), true);

            Alteration matched = AlterationUtils.findExactlyMatchedAlteration(GENOME, query, catalog);
            if (matched == null && FusionUtils.isFusion(query.getAlteration())) {
                matched = AlterationUtils.getRevertFusions(GENOME, query, catalog);
            }
            AlterationUtils.removeAlternativeAllele(GENOME, matched == null ? query : matched, relevant);
            check(c[0] + " therapy " + c[3], c[5], names(relevant), true);
        }
        finish("matching");
    }

    public void testLevels() throws IOException {
        Alteration v600e = AlterationUtils.findAlteration(GeneUtils.getGeneByHugoSymbol("BRAF"), GENOME, "V600E", false);
        assertNotNull("The database must contain BRAF V600E", v600e);
        TumorType tumorType = new TumorType();
        tumorType.setMainType("Melanoma");
        tumorType.setSubtype("Melanoma");
        tumorType.setId(453);

        for (String[] c : read("levels.tsv", 3)) {
            Set<Evidence> evidences = new HashSet<>();
            int id = 1;
            for (String row : c[1].split("\\|")) {
                String[] f = row.split(":");
                List<Drug> drugs = new ArrayList<>();
                for (String drug : f[0].split("\\+")) {
                    drugs.add(new Drug(drug));
                }
                Treatment treatment = new Treatment();
                treatment.setDrugs(drugs);
                Evidence evidence = new Evidence();
                evidence.setId(id++);
                evidence.setAlterations(Collections.singleton(v600e));
                evidence.setLevelOfEvidence(LevelOfEvidence.valueOf("LEVEL_" + f[1]));
                evidence.setCancerTypes(Collections.singleton(tumorType));
                evidence.setTreatments(Collections.singletonList(treatment));
                evidences.add(evidence);
            }

            SortedSet<String> kept = new TreeSet<>();
            for (Evidence e : EvidenceUtils.keepHighestLevelForSameTreatments(evidences, GENOME, v600e, tumorType)) {
                String drugs = e.getTreatments().iterator().next().getDrugs().stream()
                    .map(Drug::getDrugName).collect(Collectors.joining("+"));
                kept.add(drugs + ":" + e.getLevelOfEvidence().name().replace("LEVEL_", ""));
            }
            check(c[0] + " " + c[1], c[2], String.join("|", kept), false);
        }
        finish("levels");
    }

    // The gene is not in OncoKB, so that no curated evidence and no hotspot changes the result.
    private static Gene syntheticGene(boolean isOncogene) {
        Gene gene = new Gene();
        gene.setHugoSymbol("ZZTEST1");
        gene.setEntrezGeneId(999999999);
        if (isOncogene) {
            gene.setGeneType(GeneType.ONCOGENE);
        }
        return gene;
    }

    private static Alteration alteration(Gene gene, String name) {
        Alteration alteration = new Alteration();
        alteration.setGene(gene);
        alteration.setAlteration(name);
        AlterationUtils.annotateAlteration(alteration, name);
        return alteration;
    }

    private static String names(List<Alteration> alterations) {
        return alterations.stream().map(Alteration::getAlteration).collect(Collectors.joining("|"));
    }

    private static String text(Object value) {
        return value == null ? "" : value.toString();
    }

    private static List<String[]> read(String file, int columns) throws IOException {
        List<String[]> rows = new ArrayList<>();
        List<String> lines = Files.readAllLines(CASES.resolve(file), StandardCharsets.UTF_8);
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(line, columns, fields.length);
            rows.add(fields);
        }
        return rows;
    }

    private void check(String id, String seqeron, String oncokb, boolean isList) {
        if (seqeron.equals(oncokb)) {
            return;
        }
        boolean sameSet = isList && new HashSet<>(Arrays.asList(seqeron.split("\\|")))
            .equals(new HashSet<>(Arrays.asList(oncokb.split("\\|"))));
        if (sameSet) {
            orderOnly++;
        } else {
            different++;
        }
        report.add((sameSet ? "ORDER" : "DIFFERENT") + "\t" + id + "\tseqeron=" + seqeron + "\toncokb=" + oncokb);
    }

    private void finish(String part) throws IOException {
        report.add(0, part + ": different=" + different + " orderOnly=" + orderOnly);
        Files.write(CASES.resolve("report-" + part + ".txt"), report, StandardCharsets.UTF_8);
        assertEquals(report.get(0), 0, different);
    }
}
