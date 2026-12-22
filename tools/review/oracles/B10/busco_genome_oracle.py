#!/usr/bin/env python3
"""Independent oracle for B10 R10-WP5 (F840-F859): BUSCO genome mode, default eukaryote (Miniprot) pipeline.

Hand transcription (typed from the BUSCO 6.1.0 sources read as TEXT from gitlab.com/ezlab/busco; nothing downloaded was executed) of
  busco/analysis/GenomeAnalysis.py   validate_output, get_exon_records, reconstruct_hmmer_results, trim_sequence, handle_overlaps,
                                     handle_diff_busco_overlap, get_entries_to_remove, find_unused_exons, adjust_exon_categories
  busco/busco_tools/base.py          GenePredictor.get_matches / detect_overlap / find_overlaps
  busco/busco_tools/hmmer.py         parse_hmmer_output, sort_hmmer_results, sum_hmm_len, get_gene_id, _check_overlap, _sort_matches (odb10,
                                     odb12.2, legacy odb12), process_output/unpack_hmmer_records, _remove_duplicates, _remove_low_scoring_matches,
                                     consolidate_busco_lists (miniprot branch), _get_stop_codon_percent_and_avg_identity
  busco/busco_tools/miniprot.py      MiniprotAlignRunner.parse_output (80 % overlap filter) and the --gff/--trans record layout (format.c of
                                     lh3/miniprot: mp_write_paf, mp_write_residue (##STA), mp_write_gff)
numpy is used exactly as BUSCO uses it (structured arrays, np.sort(order=), np.intersect1d, np.unique); the one deviation is
np.argsort(kind="stable") for numpy's default argsort, whose order of tied keys is not defined (numpy 2.x uses CPU-specific SIMD sorts;
`selfcheck` shows how often the default differs from the stable order): ties of the overlap max-scores are ordered stable-ascending then reversed.

Modes (python3 -I busco_genome_oracle.py <mode> ...):
  classify <seed> <n> <out.jsonl>   random gene sets + synthetic hmmsearch domain tables -> BUSCO categories (rows of busco_genome_classify_oracle.jsonl)
  format   <align_oracle.jsonl> <out.jsonl>   PAF / ##STA / CDS content of the miniprot_align_oracle cases (busco_miniprot_format_oracle.jsonl)
  selfcheck                                   how often np.argsort's default order of ties differs from the stable order
"""
import json
import random
import sys
from collections import defaultdict

import numpy as np

STATS = defaultdict(int)
DT = [("gene_id", "U500"), ("target_id", "U500"), ("contig_id", "U500"), ("low_coord", "i4"), ("high_coord", "i4"),
      ("strand", "U1"), ("score", "f4"), ("run_number", "i4")]


# ------------------------------------------------------------------------------------------------ hmmer.py
def sum_hmm_len(hmm_coords):
    hmm_regions_sorted = sorted(hmm_coords, key=lambda x: x[0])
    hmm_regions_used = []
    for region in hmm_regions_sorted:
        for used in hmm_regions_used:
            if used[0] <= region[0] <= used[1]:
                if region[1] > used[1]:
                    used[1] = region[1]
                break
        else:
            hmm_regions_used.append(list(region))
    return sum([region[1] - region[0] + 1 for region in hmm_regions_used])


def get_gene_id(target):  # mode genome
    parts = target.split("|")
    if len(parts) > 2:
        return "|".join(parts[1:-1])
    return parts[-2]


def _check_overlap(matched_genes, gene2):
    contig2, coords2 = gene2.rsplit(":", 1)
    for gene1 in matched_genes:
        contig1, coords1 = gene1.rsplit(":", 1)
        if contig1 != contig2:
            continue
        start1, end1 = coords1.split("-")
        start2, end2 = coords2.split("-")
        if int(end2) - int(start2) > int(end1) - int(start1):
            start1, end1, start2, end2 = start2, end2, start1, end1
        if int(start1) <= int(start2) <= int(end1) or int(start1) <= int(end2) <= int(end1):
            return True
    return False


class Hmmer:
    def __init__(self, cutoff_dict, version):
        self.cutoff_dict = cutoff_dict
        self.version = version  # odb10 | odb12_2 | odb12
        self.is_complete = {}
        self.is_very_large = {}
        self.is_fragment = {}
        self.matched_genes_complete = {}
        self.matched_genes_vlarge = {}
        self.matched_genes_fragment = {}
        self.single_copy_buscos = {}
        self.multi_copy_buscos = {}
        self.fragmented_buscos = {}
        self._already_used_genes = set()
        self.gene_details = None

    def sort_hmmer_results(self, arr):
        hmm_match_lengths = {}
        match_scores = {}
        matches = np.unique(arr["target_name"])
        for match in matches:
            all_domain_hits = arr[arr["target_name"] == match]
            scores = np.unique(all_domain_hits["score"])
            top_scoring_domain_hits = all_domain_hits[all_domain_hits["score"] == max(scores)]
            hmm_coords = []
            for hit in top_scoring_domain_hits:
                hmm_coords.append((hit["hmm_coord_from"], hit["hmm_coord_to"]))
            match_len = sum_hmm_len(hmm_coords)
            hmm_match_lengths[match] = match_len
            match_scores[match] = max(scores)
        target_hits_sorted = sorted(matches, key=lambda x: (-hmm_match_lengths[x], -match_scores[x]))
        return target_hits_sorted, hmm_match_lengths

    def parse_hmmer_output(self, rows, busco_query):
        processed_genes = []
        matched_genes = []
        records = defaultdict(list)
        if not rows:
            return records
        arr = np.array([(r["target"], r["tlen"], r["qlen"], r["score"], r["hmm_from"], r["hmm_to"], r["env_from"], r["env_to"]) for r in rows],
                       dtype=[("target_name", "U500"), ("tlen", "i4"), ("qlen", "i4"), ("score", "f8"), ("hmm_coord_from", "i4"),
                              ("hmm_coord_to", "i4"), ("env_coord_from", "i4"), ("env_coord_to", "i4")])
        target_hits_sorted, hmm_match_lengths = self.sort_hmmer_results(arr)
        for target in target_hits_sorted:
            all_domain_hits = arr[arr["target_name"] == target]
            gene_id = get_gene_id(target)
            score = all_domain_hits[0]["score"]
            tlen = all_domain_hits[0]["tlen"]
            if not target in processed_genes:
                if _check_overlap(matched_genes, gene_id):
                    continue
            if score < float(self.cutoff_dict[busco_query]["score"]):
                continue
            hmm_coords = [(hit["hmm_coord_from"], hit["hmm_coord_to"]) for hit in all_domain_hits]
            env_coords = [(hit["env_coord_from"], hit["env_coord_to"]) for hit in all_domain_hits]
            records[gene_id].append({
                "hmm_matched_length": hmm_match_lengths[target], "hmm_profile_length": all_domain_hits[0]["qlen"],
                "hmm_coords": hmm_coords, "env_coords": env_coords, "score": score, "tlen": tlen, "frame": None,
                "orig gene ID": target, "ref gene ID": target})
            if gene_id not in matched_genes:
                matched_genes.append(gene_id)
                processed_genes.append(target)
        return records

    def _sort_matches(self, matched_record, busco_query):
        busco_complete = defaultdict(list)
        busco_vlarge = defaultdict(list)
        busco_fragment = defaultdict(list)
        matched_genes_complete = defaultdict(list)
        matched_genes_vlarge = defaultdict(list)
        matched_genes_fragment = defaultdict(list)
        for gene_id, record in matched_record.items():
            orig_gene_ids = set([r["orig gene ID"] for r in record])
            for orig_gene_id in orig_gene_ids:
                subrecord = [r for r in record if r["orig gene ID"] == orig_gene_id]
                size = subrecord[0]["hmm_matched_length"]
                if self.version == "odb10":
                    zeta = (self.cutoff_dict[busco_query]["length"] - size) / self.cutoff_dict[busco_query]["sigma"]
                    if -2 <= zeta <= 2:
                        busco_type, match_type = busco_complete, matched_genes_complete
                    elif zeta < -2:
                        busco_type, match_type = busco_vlarge, matched_genes_vlarge
                    else:
                        busco_type, match_type = busco_fragment, matched_genes_fragment
                elif self.version == "odb12_2":
                    profile_length = subrecord[0]["hmm_profile_length"]
                    median_length = self.cutoff_dict[busco_query]["length"]
                    smad = self.cutoff_dict[busco_query]["sigma"]
                    margin = min(25.0, 2 * smad)
                    size = subrecord[0]["tlen"]
                    lower_bound = min(0.9 * median_length, median_length - margin, 0.8 * profile_length)
                    upper_bound = 1.5 * median_length
                    if lower_bound <= size <= upper_bound:
                        busco_type, match_type = busco_complete, matched_genes_complete
                    elif size > upper_bound:
                        busco_type, match_type = busco_vlarge, matched_genes_vlarge
                    else:
                        busco_type, match_type = busco_fragment, matched_genes_fragment
                else:
                    profile_length = subrecord[0]["hmm_profile_length"]
                    if size >= 0.8 * profile_length:
                        busco_type, match_type = busco_complete, matched_genes_complete
                    else:
                        busco_type, match_type = busco_fragment, matched_genes_fragment
                busco_type[gene_id].append(dict({"bitscore": subrecord[0]["score"], "length": size}))
                for key, val in subrecord[0].items():
                    if not key in busco_type[gene_id][-1]:
                        busco_type[gene_id][-1][key] = val
                match_type[gene_id].append(busco_query)
        return (busco_complete, busco_vlarge, busco_fragment, matched_genes_complete, matched_genes_vlarge, matched_genes_fragment)

    def unpack(self, per_busco):
        self.is_complete = defaultdict(lambda: defaultdict(list))
        self.is_fragment = defaultdict(lambda: defaultdict(list))
        self.is_very_large = defaultdict(lambda: defaultdict(list))
        self.matched_genes_complete = defaultdict(list)
        self.matched_genes_vlarge = defaultdict(list)
        self.matched_genes_fragment = defaultdict(list)
        for busco_query, records in per_busco:
            (bc, bv, bf, mc, mv, mf) = records
            if len(bc) > 0:
                self.is_complete[busco_query].update(bc)
            if len(bv) > 0:
                self.is_very_large[busco_query].update(bv)
            if len(bf) > 0:
                self.is_fragment[busco_query].update(bf)
            for i in range(3):
                small = [mc, mv, mf][i]
                large = [self.matched_genes_complete, self.matched_genes_vlarge, self.matched_genes_fragment][i]
                for gene_id in small:
                    if gene_id in large:
                        large[gene_id].extend(small[gene_id])
                    else:
                        large[gene_id] = small[gene_id]
        self.is_complete = dict(self.is_complete)
        self.is_fragment = dict(self.is_fragment)
        self.is_very_large = dict(self.is_very_large)
        self.matched_genes_complete = dict(self.matched_genes_complete)
        self.matched_genes_vlarge = dict(self.matched_genes_vlarge)
        self.matched_genes_fragment = dict(self.matched_genes_fragment)

    def merge_dicts(self):
        merged_dict = defaultdict(lambda: defaultdict(list))
        for hmmer_dict in [self.is_complete, self.is_very_large, self.is_fragment]:
            for busco_id, busco_matches in hmmer_dict.items():
                for gene_id, matches in busco_matches.items():
                    merged_dict[busco_id][gene_id].extend(matches)
        return dict(merged_dict)

    def _update_used_gene_set(self, busco_dict):
        for entries in busco_dict.values():
            for gene_id in entries:
                self._already_used_genes.add(gene_id)

    def _remove_lower_ranked_duplicates(self, busco_dict):
        if busco_dict is self.is_very_large:
            higher_rank_buscos = self.is_complete.keys()
            matched_genes = self.matched_genes_vlarge
        else:
            higher_rank_buscos = list(self.is_complete.keys()) + list(self.is_very_large.keys())
            matched_genes = self.matched_genes_fragment
        for busco_id in list(busco_dict.keys()):
            matches = busco_dict[busco_id]
            if busco_id in higher_rank_buscos:
                busco_dict.pop(busco_id)
                for gene_id in matches:
                    matched_genes[gene_id] = [x for x in matched_genes[gene_id] if x != busco_id]
                    if len(matched_genes[gene_id]) == 0:
                        matched_genes.pop(gene_id)
                continue
            for gene_id in list(matches.keys()):
                if gene_id in self._already_used_genes:
                    busco_dict[busco_id].pop(gene_id)
                    matched_genes[gene_id] = [x for x in matched_genes[gene_id] if x != busco_id]
                    if len(busco_dict[busco_id]) == 0:
                        busco_dict.pop(busco_id)
                    if len(matched_genes[gene_id]) == 0:
                        matched_genes.pop(gene_id)

    def get_matched_genes_dict(self, busco_dict):
        if busco_dict is self.is_complete:
            return self.matched_genes_complete
        if busco_dict is self.is_very_large:
            return self.matched_genes_vlarge
        return self.matched_genes_fragment

    def _remove_remaining_duplicate_matches(self, busco_dict):
        matched_genes = self.get_matched_genes_dict(busco_dict)
        busco_matches_to_remove = []
        for gene_id, buscos in matched_genes.items():
            if len(buscos) > 1:
                busco_bitscores = []
                busco_matches = []
                for busco in buscos:
                    if not busco in busco_matches:
                        matches = busco_dict[busco][gene_id]
                        for match in matches:
                            busco_bitscores.append(match["bitscore"])
                        busco_matches.append(busco)
                if len(set(buscos)) == 1:
                    continue
                best_match_ind = max(range(len(busco_bitscores)), key=busco_bitscores.__getitem__)
                buscos = [x for x in buscos if x != busco_matches[best_match_ind]]
                for duplicate in list(set(buscos)):
                    busco_dict[duplicate].pop(gene_id)
                    if len(busco_dict[duplicate]) == 0:
                        busco_dict.pop(duplicate)
                    busco_matches_to_remove.append((gene_id, duplicate))
        for gene_id, busco_id in busco_matches_to_remove:
            matched_genes[gene_id].remove(busco_id)
            if len(matched_genes[gene_id]) == 0:
                matched_genes.pop(gene_id)

    def _remove_duplicates(self):
        self._update_used_gene_set(self.is_complete)
        self._remove_lower_ranked_duplicates(self.is_very_large)
        self._update_used_gene_set(self.is_very_large)
        self._remove_lower_ranked_duplicates(self.is_fragment)
        self._remove_remaining_duplicate_matches(self.is_complete)
        self._remove_remaining_duplicate_matches(self.is_very_large)
        self._remove_remaining_duplicate_matches(self.is_fragment)

    @staticmethod
    def _get_best_scoring_match(gene_matches):
        return max(((gene_id, match["bitscore"]) for gene_id, matches in gene_matches.items() for match in matches), key=lambda x: x[1])

    def _remove_low_scoring_matches(self, busco_dict):
        empty_buscos = []
        matched_genes = self.get_matched_genes_dict(busco_dict)
        for busco_id, matches in busco_dict.items():
            if len(matches) > 1:
                _, max_bitscore = self._get_best_scoring_match(matches)
                for gene_id in list(matches.keys()):
                    match_info = matches[gene_id]
                    matches_to_remove = []
                    for m, match in enumerate(match_info):
                        if match["bitscore"] < 0.85 * max_bitscore:
                            matches_to_remove.append(m)
                    for ind in sorted(matches_to_remove, reverse=True):
                        del match_info[ind]
                    if len(busco_dict[busco_id][gene_id]) == 0:
                        empty_buscos.append((busco_id, gene_id))
        for busco_id, gene_id in empty_buscos:
            busco_dict[busco_id].pop(gene_id)
            matched_genes[gene_id].remove(busco_id)
            if len(matched_genes[gene_id]) == 0:
                matched_genes.pop(gene_id)

    def filter(self):
        self._remove_duplicates()
        self._remove_low_scoring_matches(self.is_complete)
        self._remove_low_scoring_matches(self.is_very_large)
        self._remove_low_scoring_matches(self.is_fragment)

    def _gene_match_has_internal_stop(self, match_details):
        for match in match_details:
            ref_gene_id = match.get("ref gene ID")
            stop_codon_count = self.gene_details.get(ref_gene_id, {}).get("stop_codon_count", 0)
            if stop_codon_count > 0:
                return True
        return False

    def consolidate_busco_lists(self):
        for busco_dict in [self.is_complete, self.is_very_large]:
            for busco_id, gene_matches in busco_dict.items():
                if len(gene_matches) == 1:
                    self.single_copy_buscos[busco_id] = busco_dict[busco_id]
                else:
                    no_stop_matches = {gene_id: match_details for gene_id, match_details in gene_matches.items()
                                       if not self._gene_match_has_internal_stop(match_details)}
                    if len(no_stop_matches) == 1:
                        self.single_copy_buscos[busco_id] = no_stop_matches
                    elif len(no_stop_matches) > 1:
                        self.multi_copy_buscos[busco_id] = no_stop_matches
                    else:
                        self.multi_copy_buscos[busco_id] = busco_dict[busco_id]
        for busco_id, gene_matches in self.is_fragment.items():
            if len(gene_matches) > 1:
                best_fragment, _ = self._get_best_scoring_match(gene_matches)
                self.fragmented_buscos[busco_id] = {best_fragment: self.is_fragment[busco_id][best_fragment]}
            else:
                self.fragmented_buscos[busco_id] = gene_matches

    def stats(self):
        single_stop = multi_stop = 0
        identities = []
        for busco_id, matches in self.single_copy_buscos.items():
            for gene_id, match in matches.items():
                ref = match[0]["ref gene ID"]
                identities.append(self.gene_details[ref]["identity"])
                if self.gene_details[ref]["stop_codon_count"] > 0:
                    single_stop += 1
        for busco_id, matches in self.multi_copy_buscos.items():
            for gene_id, match in matches.items():
                ref = match[0]["ref gene ID"]
                identities.append(self.gene_details[ref]["identity"])
                if self.gene_details[ref]["stop_codon_count"] > 0:
                    multi_stop += 1
                    break
        for busco_id, matches in self.fragmented_buscos.items():
            for gene_id, match in matches.items():
                identities.append(self.gene_details[match[0]["ref gene ID"]]["identity"])
        count = single_stop + multi_stop
        e_percent = 0
        if count > 0:
            complete_count = len(self.single_copy_buscos) + len(self.multi_copy_buscos)
            e_percent = round(100 * count / complete_count, 1)
        avg = round(sum(identities) / len(identities), 2) if len(identities) > 0 else None
        return e_percent, avg


# ------------------------------------------------------------------------------------------------ base.py / GenomeAnalysis.py
def get_matches(results_seq):
    results_sorted = np.sort(results_seq, order=["low_coord"])
    for row1 in results_sorted:
        low_coord = row1["low_coord"]
        high_coord = row1["high_coord"]
        current_seqid = row1["gene_id"]
        matches = results_sorted[(results_sorted["low_coord"] >= low_coord) & (results_sorted["low_coord"] < high_coord)]
        yield row1, current_seqid, matches


def detect_overlap(record_arr, seq):
    results_seq = record_arr[record_arr["contig_id"] == seq]
    overlaps = []
    entries_to_remove = []
    handled_gene_ids = set()
    for row1, current_seqid, matches in get_matches(results_seq):
        exon_id1 = "{}|{}-{}".format(row1["gene_id"], row1["low_coord"], row1["high_coord"])
        if exon_id1 in entries_to_remove:
            continue
        for row2 in matches:
            exon_id2 = "{}|{}-{}".format(row2["gene_id"], row2["low_coord"], row2["high_coord"])
            if exon_id2 in handled_gene_ids:
                continue
            if exon_id1 == exon_id2:
                continue
            elif ((row1["gene_id"].rsplit("|", 1)[-2] != row2["gene_id"].rsplit("|", 1)[-2])
                  and (row1["strand"] == row2["strand"])
                  and (row1["low_coord"] % 3 == row2["low_coord"] % 3)):
                if row1["score"] > row2["score"]:
                    entries_to_remove.append(exon_id2)
                    overlaps.append((row2, row1))
                else:
                    entries_to_remove.append(exon_id1)
                    overlaps.append((row1, row2))
        handled_gene_ids.add(exon_id1)
    return overlaps


def find_overlaps(structured_arr):
    seq_ids = np.unique(structured_arr["contig_id"])
    overlaps = []
    for seq_id in seq_ids:
        overlaps += detect_overlap(structured_arr, seq_id)
    max_bitscores = []
    for overlap in overlaps:
        max_bitscores.append(max([x["score"] for x in overlap]))
    sort_order = np.argsort(max_bitscores, kind="stable")[::-1]
    return [overlaps[i] for i in sort_order]


class Analysis:
    def __init__(self, hmmer):
        self.hmmer = hmmer
        self.gene_details = hmmer.gene_details
        self.gene_update_mapping = defaultdict(dict)

    def get_exon_records(self, busco_dict):
        matched_records = {}
        exon_records = []
        for busco_id, gene_match in busco_dict.items():
            for gene_id, details in gene_match.items():
                matched_records[gene_id] = self.gene_details[details[0]["ref gene ID"]]
                exon_coords = matched_records[gene_id]["exon_coords"]
                for entry in exon_coords:
                    taken_coord1 = int(entry[0])
                    taken_coord2 = int(entry[1])
                    low_coord = min(taken_coord1, taken_coord2)
                    high_coord = max(taken_coord1, taken_coord2)
                    exon_records.append((details[0]["ref gene ID"], busco_id, matched_records[gene_id]["contig_id"], low_coord, high_coord,
                                         matched_records[gene_id]["strand"], details[0]["score"], matched_records[gene_id]["run_number"]))
        exon_records_arr = np.array(exon_records, dtype=DT)
        return np.sort(exon_records_arr, order=["low_coord"])

    def validate_output(self):
        hmmer_results = self.hmmer.merge_dicts()
        if len(hmmer_results) > 0:
            exon_records = self.get_exon_records(hmmer_results)
            overlaps = find_overlaps(exon_records)
            STATS["overlaps"] += len(overlaps) > 0
            if len(overlaps) > 0:
                entries_to_remove = self.handle_overlaps(overlaps, exon_records, hmmer_results)
                STATS["removed"] += len(entries_to_remove) > 0
                entries_to_remove = np.array(entries_to_remove, dtype=exon_records.dtype)
                complete, mc = self.reconstruct_hmmer_results(entries_to_remove, exon_records, self.hmmer.is_complete)
                v_large, mv = self.reconstruct_hmmer_results(entries_to_remove, exon_records, self.hmmer.is_very_large)
                fragmented, mf = self.reconstruct_hmmer_results(entries_to_remove, exon_records, self.hmmer.is_fragment)
                self.hmmer.is_complete = complete
                self.hmmer.is_very_large = v_large
                self.hmmer.is_fragment = fragmented
                self.hmmer.matched_genes_complete = mc
                self.hmmer.matched_genes_vlarge = mv
                self.hmmer.matched_genes_fragment = mf

    def reconstruct_hmmer_results(self, entries_to_remove, exon_records, hmmer_result_dict):
        hmmer_result_dict_new = defaultdict(dict)
        matched_genes_new = defaultdict(list)
        for busco_id, matches in hmmer_result_dict.items():
            busco_group = exon_records[exon_records["target_id"] == busco_id]
            for gene_id, details in matches.items():
                orig_gene_id = details[0]["ref gene ID"]
                busco_gene_group = busco_group[busco_group["gene_id"] == orig_gene_id]
                new_gene_start, new_gene_stop = gene_id.rsplit(":", 1)[-1].split("|")[0].split("-")
                new_gene_low = new_gene_start
                new_gene_high = new_gene_stop
                start_trim = 0
                end_trim = 0
                intersection = np.intersect1d(busco_gene_group, entries_to_remove)
                if len(intersection) > 0:
                    if np.array_equal(np.sort(intersection, order=["low_coord"]), np.sort(busco_gene_group, order=["low_coord"])):
                        continue
                    ordered_exons = np.sort(busco_gene_group, order=["low_coord"])
                    strand = ordered_exons[0]["strand"]
                    for exon in ordered_exons:
                        if exon in intersection:
                            if strand == "+":
                                start_trim += exon["high_coord"] - exon["low_coord"] + 1
                            else:
                                end_trim += exon["high_coord"] - exon["low_coord"] + 1
                        else:
                            new_gene_low = exon["low_coord"]
                            break
                    for exon in ordered_exons[::-1]:
                        if exon in intersection:
                            if strand == "+":
                                end_trim += exon["high_coord"] - exon["low_coord"] + 1
                            else:
                                start_trim += exon["high_coord"] - exon["low_coord"] + 1
                        else:
                            new_gene_high = exon["high_coord"]
                            break
                    new_long_gene_id = "{}:{}-{}|{}".format(orig_gene_id.rsplit(":", 1)[0], new_gene_low, new_gene_high, strand)
                    new_short_gene_id = "{}:{}-{}".format(gene_id.rsplit(":", 1)[0], new_gene_low, new_gene_high)
                else:
                    new_long_gene_id = orig_gene_id
                    new_short_gene_id = gene_id
                details = matches[gene_id]
                details[0]["ref gene ID"] = new_long_gene_id
                details[0]["env_coords"] = [(x[0] - int(start_trim / 3), x[1] - int(start_trim / 3)) for x in details[0]["env_coords"]]
                hmmer_result_dict_new[busco_id].update({new_short_gene_id: details})
                matched_genes_new[new_short_gene_id].append(busco_id)
                if new_short_gene_id != gene_id:
                    STATS["trimmed"] += 1
                    self.gene_details[new_long_gene_id] = dict(self.gene_details[orig_gene_id])
                    self.gene_details[new_long_gene_id]["contig_start"] = new_gene_low
                    self.gene_details[new_long_gene_id]["contig_end"] = new_gene_high
                    self.gene_details[new_long_gene_id]["exon_coords"] = []
                    for exon_coords in self.gene_details[orig_gene_id]["exon_coords"]:
                        old_low = min((int(exon_coords[0]), int(exon_coords[1])))
                        old_high = max((int(exon_coords[0]), int(exon_coords[1])))
                        if old_low >= int(new_gene_low) and old_high <= int(new_gene_high):
                            self.gene_details[new_long_gene_id]["exon_coords"].append(exon_coords)
                    old_aa = self.gene_details[orig_gene_id]["aa_seq"]
                    trimmed_aa = old_aa[int(start_trim / 3): len(old_aa) - int(end_trim / 3)]
                    self.gene_update_mapping[busco_id][gene_id] = {"new_gene_coords": new_long_gene_id, "start_trim": start_trim, "end_trim": end_trim}
                else:
                    trimmed_aa = self.gene_details[orig_gene_id]["aa_seq"]
                self.gene_details[new_long_gene_id]["aa_seq"] = trimmed_aa
        return hmmer_result_dict_new, matched_genes_new

    def handle_overlaps(self, overlaps, exon_records, hmmer_results):
        entries_to_remove = []
        for overlap_entry in overlaps:
            if overlap_entry[0] in entries_to_remove or overlap_entry[1] in entries_to_remove:
                continue
            else:
                entries_to_remove.extend(self.handle_diff_busco_overlap(overlap_entry, exon_records, hmmer_results))
        return entries_to_remove

    def handle_diff_busco_overlap(self, overlap, exon_records, hmmer_results):
        match1, match2 = overlap
        exons1 = exon_records[exon_records["gene_id"] == match1["gene_id"]]
        exons2 = exon_records[exon_records["gene_id"] == match2["gene_id"]]
        busco_match1 = match1["target_id"]
        busco_match2 = match2["target_id"]
        gene_id1 = get_gene_id(match1["gene_id"])
        gene_id2 = get_gene_id(match2["gene_id"])
        strand1 = match1["strand"]
        strand2 = match2["strand"]
        d1 = hmmer_results[busco_match1][gene_id1]
        d2 = hmmer_results[busco_match2][gene_id2]
        if busco_match1 in self.gene_update_mapping and gene_id1 in self.gene_update_mapping[busco_match1]:
            start_trim1 = self.gene_update_mapping[busco_match1][gene_id1]["start_trim"]
            end_trim1 = self.gene_update_mapping[busco_match1][gene_id1]["end_trim"]
        else:
            start_trim1 = end_trim1 = 0
        if busco_match2 in self.gene_update_mapping and gene_id2 in self.gene_update_mapping[busco_match2]:
            start_trim2 = self.gene_update_mapping[busco_match2][gene_id2]["start_trim"]
            end_trim2 = self.gene_update_mapping[busco_match2][gene_id2]["end_trim"]
        else:
            start_trim2 = end_trim2 = 0
        if d1[0]["score"] > d2[0]["score"]:
            priority_match, secondary_match = d1, d2
            priority_exons = np.sort(exons1, order=["low_coord"])
            if strand1 == "-":
                priority_exons = priority_exons[::-1]
            secondary_exons = np.sort(exons2, order=["low_coord"])
            if strand2 == "-":
                secondary_exons = secondary_exons[::-1]
            priority_gene_trim = (start_trim1, end_trim1)
            secondary_gene_trim = (start_trim2, end_trim2)
        else:
            priority_match, secondary_match = d2, d1
            priority_exons = np.sort(exons2, order=["low_coord"])
            if strand2 == "-":
                priority_exons = priority_exons[::-1]
            secondary_exons = np.sort(exons1, order=["low_coord"])
            if strand1 == "-":
                secondary_exons = secondary_exons[::-1]
            priority_gene_trim = (start_trim2, end_trim2)
            secondary_gene_trim = (start_trim1, end_trim1)
        priority_used_exons, priority_unused_exons = self.find_unused_exons(priority_match[0]["env_coords"], priority_exons, priority_gene_trim)
        secondary_used_exons, secondary_unused_exons = self.find_unused_exons(secondary_match[0]["env_coords"], secondary_exons, secondary_gene_trim)
        priority_used_exons = np.array(priority_used_exons, dtype=exon_records.dtype)
        priority_unused_exons = np.array(priority_unused_exons, dtype=exon_records.dtype)
        secondary_used_exons = np.array(secondary_used_exons, dtype=exon_records.dtype)
        secondary_unused_exons = np.array(secondary_unused_exons, dtype=exon_records.dtype)
        entries_to_remove = []
        used_exons = np.concatenate((priority_used_exons, secondary_used_exons))
        overlaps = find_overlaps(used_exons)
        if len(overlaps) > 0:
            entries_to_remove = secondary_exons
            return entries_to_remove
        entries_to_remove = self.get_entries_to_remove(secondary_used_exons, priority_unused_exons, entries_to_remove)
        entries_to_remove = self.get_entries_to_remove(priority_used_exons, secondary_unused_exons, entries_to_remove)
        entries_to_remove = self.get_entries_to_remove(priority_unused_exons, secondary_unused_exons, entries_to_remove)
        return entries_to_remove

    def get_entries_to_remove(self, priority_exons, secondary_exons, entries_to_remove=None):
        if entries_to_remove is None:
            entries_to_remove = []
        exons_to_check = np.concatenate((priority_exons, secondary_exons))
        overlaps = find_overlaps(exons_to_check)
        if len(overlaps) > 0:
            for overlap in overlaps:
                if overlap[0] in entries_to_remove or overlap[1] in entries_to_remove:
                    continue
                if overlap[0] in secondary_exons or overlap[1] in secondary_exons:
                    entries_to_remove.extend(secondary_exons)
        return entries_to_remove

    def find_unused_exons(self, env_coords, exons, gene_trim):
        remaining_hmm_region = 0
        unused_exons = []
        used_exons = []
        idx = 0
        hmm_coords = env_coords[idx]
        start_trim, end_trim = gene_trim[0] / 3, gene_trim[1] / 3
        exon_cumul_len = 0
        for entry in exons:
            exon_matched = False
            exon_size_nt = int(entry["high_coord"]) - int(entry["low_coord"]) + 1
            exon_size_aa = round(exon_size_nt / 3)
            exon_cumul_len += exon_size_aa
            if remaining_hmm_region > exon_size_aa:
                remaining_hmm_region -= exon_size_aa
                exon_matched = True
            elif remaining_hmm_region:
                exon_matched = True
            elif hmm_coords:
                while hmm_coords[0] - start_trim < exon_cumul_len + 1:
                    exon_matched = True
                    if hmm_coords[1] - start_trim <= exon_cumul_len + 1:
                        try:
                            idx += 1
                            hmm_coords = env_coords[idx]
                        except IndexError:
                            hmm_coords = None
                            break
                        continue
                    else:
                        remaining_hmm_region = hmm_coords[1] - start_trim - exon_size_aa + 1
                        break
            if exon_matched:
                used_exons.append(entry)
            else:
                unused_exons.append(entry)
        if len(used_exons) > 0:
            used_exons, unused_exons = self.adjust_exon_categories(used_exons, unused_exons)
        return used_exons, unused_exons

    @staticmethod
    def adjust_exon_categories(used_exons, unused_exons):
        used_exons_start = [x["low_coord"] for x in used_exons]
        used_exons_end = [x["high_coord"] for x in used_exons]
        start = min(used_exons_start)
        stop = max(used_exons_end)
        exons_relabeled = set()
        for exon_unused in unused_exons:
            exon_id = "{}|{}-{}".format(exon_unused["gene_id"], exon_unused["low_coord"], exon_unused["high_coord"])
            if (exon_unused["low_coord"] >= start and exon_unused["low_coord"] < stop) or (
                    exon_unused["high_coord"] > start and exon_unused["high_coord"] < stop):
                used_exons.append(exon_unused)
                exons_relabeled.add(exon_id)
        new_unused_exons = []
        for exon_unused in unused_exons:
            exon_id = "{}|{}-{}".format(exon_unused["gene_id"], exon_unused["low_coord"], exon_unused["high_coord"])
            if exon_id not in exons_relabeled:
                new_unused_exons.append(exon_unused)
        return used_exons, new_unused_exons


# ------------------------------------------------------------------------------------------------ pipeline on a case
def run_case(c):
    cutoff = {i: {"score": v["score"], "length": v["length"], "sigma": v["sigma"]} for i, v in c["cutoffs"].items()}
    hmmer = Hmmer(cutoff, c["version"])
    gd = {}
    for g in c["genes"]:
        gd[g["gene_id"]] = {"contig_id": g["contig"], "contig_start": g["start"], "contig_end": g["end"], "strand": g["strand"],
                            "exon_coords": [tuple(e) for e in g["exons"]], "stop_codon_count": g["stop"], "identity": float(np.float32(g["identity"])),
                            "run_number": 1, "aa_seq": "A" * g["aa_len"]}
    hmmer.gene_details = gd
    per = []
    for busco in sorted(c["rows"].keys(), key=lambda b: b + ".out"):
        rows = c["rows"][busco]
        rec = hmmer.parse_hmmer_output(rows, busco)
        per.append((busco, hmmer._sort_matches(rec, busco)))
    hmmer.unpack(per)
    Analysis(hmmer).validate_output()
    hmmer.filter()
    hmmer.consolidate_busco_lists()
    e_percent, avg = hmmer.stats()
    calls = []
    s = d = f = m = 0
    for b in c["ids"]:
        if b in hmmer.single_copy_buscos:
            kind, src = "Single", hmmer.single_copy_buscos[b]; s += 1
        elif b in hmmer.multi_copy_buscos:
            kind, src = "Duplicated", hmmer.multi_copy_buscos[b]; d += 1
        elif b in hmmer.fragmented_buscos:
            kind, src = "Fragmented", hmmer.fragmented_buscos[b]; f += 1
        else:
            calls.append({"id": b, "class": "Missing", "genes": [], "best": None}); m += 1
            continue
        best = max(match["bitscore"] for ms in src.values() for match in ms)
        calls.append({"id": b, "class": kind, "genes": list(src.keys()), "best": float(best)})
    return {"calls": calls, "single": s, "duplicated": d, "fragmented": f, "missing": m, "stop_percent": e_percent, "avg_identity": avg}


# ------------------------------------------------------------------------------------------------ case generator
def c_version(cutoffs):
    return "odb12" if all(v["length"] == 0.0 for v in cutoffs.values()) else "x"


def gen_case(rng, idx):
    nb = rng.randint(2, 7)
    ids = ["%dat33154" % (1000 + 7 * i) for i in range(nb)]
    version = rng.choice(["odb10", "odb10", "odb12_2", "odb12"])
    cutoffs = {}
    for b in ids:
        if version == "odb10":
            cutoffs[b] = {"score": rng.choice([25.0, 40.5, 60.25]), "length": rng.choice([150.0, 220.0, 300.0]), "sigma": rng.choice([10.0, 25.0, 40.0])}
        elif version == "odb12_2":
            cutoffs[b] = {"score": rng.choice([25.0, 40.5, 60.25]), "length": rng.choice([150.0, 220.0, 300.0]), "sigma": rng.choice([4.0, 9.0, 20.0])}
        else:
            cutoffs[b] = {"score": rng.choice([25.0, 40.5, 60.25]), "length": 200.0, "sigma": 1.0}
    contigs = rng.sample(["ctgA", "ctgB", "scaf|7", "chr1"], rng.randint(1, 3))
    genes, rows = [], {b: [] for b in ids}
    placed = []  # (contig, strand, exons, busco)
    qlens = {b: int(cutoffs[b]["length"]) + rng.randint(40, 200) for b in ids}
    base = {b: round(rng.uniform(45, 130), 1) for b in ids}

    def make_gene(busco, copy_no, template=None):
        if template is not None:
            contig, strand, tex = template
            shift = 3 * rng.randint(-4, 4)
            exons = [(a + shift, b + shift) for (a, b) in tex]
            if rng.random() < 0.5 and len(exons) > 1:
                exons = exons[rng.randint(0, 1):]
            exons = [(a, b) for a, b in exons if b > a and a > 0]
            if not exons:
                exons = [(tex[0][0] + shift, tex[0][1] + shift)]
        else:
            contig = rng.choice(contigs)
            strand = rng.choice("+-")
            pos = rng.randint(1, 4) * 1000 + rng.randint(0, 5000)
            exons = []
            n_ex = rng.randint(1, 4)
            total_nt = 3 * int(cutoffs[busco]["length"] * rng.uniform(0.7, 1.4))
            for _ in range(n_ex):
                ln = max(30, total_nt // n_ex + 3 * rng.randint(-10, 10)) + rng.choice([0, 0, 1, 2])
                exons.append((pos, pos + ln - 1))
                pos += ln + rng.randint(40, 300)
        target = "%s_%d:%05x" % (busco, rng.randint(0, 3), rng.randint(0, 99999))
        cs, ce = exons[0][0] - 1, exons[-1][1]
        gid = "%s|%s:%d-%d|%s" % (target, contig, cs, ce, strand)
        if any(g["gene_id"] == gid for g in genes):
            return None
        aa_len = sum(b - a + 1 for a, b in exons) // 3 + 1
        stop = rng.choice([0, 0, 0, 1, 5]) if rng.random() < 0.4 else 0
        g = {"gene_id": gid, "contig": contig, "strand": strand, "start": cs, "end": ce,
             "exons": [(a, b, rng.randint(50, 400), strand) for a, b in exons], "stop": stop, "identity": round(rng.uniform(0.3, 1.0), 4), "aa_len": aa_len}
        genes.append(g)
        placed.append((contig, strand, exons, busco))
        # domain rows
        score = round(base[busco] * rng.uniform(0.8, 1.05), 1)
        if rng.random() < 0.1:
            score = cutoffs[busco]["score"] - 5
        qlen = qlens[busco]
        want = int(cutoffs[busco]["length"] * (1 + rng.uniform(-1.2, 1.2) * cutoffs[busco]["sigma"] / cutoffs[busco]["length"]))
        if version == "odb12":
            want = int(qlen * rng.uniform(0.6, 1.0))
        want = max(8, min(qlen - 2, want))
        start = rng.randint(1, qlen - want)
        cuts = sorted(rng.sample(range(start + 1, start + want), min(rng.randint(0, 2), want - 1))) if want > 6 else []
        bounds = [start] + cuts + [start + want]
        segs = []
        for a, b2 in zip(bounds[:-1], bounds[1:]):
            segs += [a, b2]
        for k in range(0, len(segs) - 1, 2):
            hf, ht = segs[k], segs[k + 1]
            ef = rng.randint(1, max(1, aa_len - 5))
            et = min(aa_len, ef + (ht - hf) + rng.randint(0, 6))
            rows[busco].append({"target": gid, "tlen": aa_len, "qlen": qlen, "score": score, "hmm_from": hf, "hmm_to": ht, "env_from": ef, "env_to": et})
        return g

    for b in ids:
        for k in range(rng.choice([0, 1, 1, 2, 2, 3])):
            make_gene(b, k)
    # overlapping genes of other BUSCOs (shared exons, same strand/frame) trigger validate_output
    for _ in range(rng.randint(0, 4)):
        if not placed:
            break
        contig, strand, exons, owner = rng.choice(placed)
        others = [b for b in ids if b != owner]
        if others:
            make_gene(rng.choice(others), 9, template=(contig, strand, exons))
    for b in ids:  # hmmsearch lists targets in its own order: shuffle the rows of different targets but keep each target's domains together
        by = defaultdict(list)
        for r in rows[b]:
            by[r["target"]].append(r)
        keys = list(by.keys())
        rng.shuffle(keys)
        rows[b] = [r for k in keys for r in by[k]]
    rows = {b: r for b, r in rows.items() if r}
    return {"ids": ids, "version": version, "cutoffs": cutoffs, "genes": genes, "rows": rows}


def classify_main(seed, n, out):
    rng = random.Random(seed)
    cnt = defaultdict(int)
    with open(out, "w") as f:
        for i in range(n):
            c = gen_case(rng, i)
            e = run_case(c)
            f.write(json.dumps({"case": c, "expected": e}) + "\n")
            cnt["total"] += 1
            cnt[c["version"]] += 1
            for call in e["calls"]:
                cnt[call["class"]] += 1
            if e["stop_percent"]: cnt["with_stop"] += 1
    print(dict(cnt), dict(STATS))


# ------------------------------------------------------------------------------------------------ format.c (L1)
AA = "ARNDCQEGHILKMFPSTWYV*X"
BASES = "ACGT"


def codon_aa(n1, n2, n3, table):
    if n1 > 3 or n2 > 3 or n3 > 3:
        return "X"
    return table[n1 * 16 + n2 * 4 + n3]


STD = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"  # ACGT order, ncbi table 1


def trans_line(strand_nt, vs, ve, cigar):
    """mp_write_residue str[4]: strand_nt = virtual strand codes, [vs, ve) the aligned span, cigar = [(len, op)]."""
    nt = strand_nt[vs: ve + 3]
    out = []
    nl = 0
    for ln, op in cigar:
        if op in ("M", "D"):
            for l in range(ln):
                i = nl + 3 * l
                out.append(codon_aa(nt[i], nt[i + 1], nt[i + 2], STD))
            nl += 3 * ln
        elif op in ("F", "G", "N"):
            nl += ln
        elif op == "U":
            out.append(codon_aa(nt[nl], nt[nl + ln - 2], nt[nl + ln - 1], STD)); nl += ln
        elif op == "V":
            out.append(codon_aa(nt[nl], nt[nl + 1], nt[nl + ln - 1], STD)); nl += ln
    if len(nt) == ve - vs + 3 and not (out and out[-1] == "*"):
        out.append(codon_aa(nt[nl], nt[nl + 1], nt[nl + 2], STD))
    return "".join(out)


def format_main(align_jsonl, out):
    n = 0
    with open(align_jsonl) as f, open(out, "w") as o:
        for line in f:
            d = json.loads(line)
            c, e = d["case"], d["expected"]
            if e["status"] != "ok":
                continue
            ctg = c["contig"]
            rev = c["rev"]
            strand = ctg if not rev else [3 - x if x < 4 else 4 for x in ctg[::-1]]
            ctg_len = len(ctg)
            vs, ve = e["vs"], e["ve"]
            has_stop = e["qe"] == len(c["protein"]) and e["dist_stop"] == 0
            cds = []
            feats = e["feats"]
            for j, ft in enumerate(feats):
                fvs, fve = ft[0], ft[1]
                if has_stop and j + 1 == len(feats):
                    fve += 3
                a, b = (ctg_len - fve, ctg_len - ft[0]) if rev else (fvs, fve)
                cds.append([a + 1, b, ft[6]])
            ts, te = (ctg_len - ve, ctg_len - vs) if rev else (vs, ve)
            rec = {"case": {"contig": ctg, "rev": rev, "protein_len": len(c["protein"]),
                            "res": {"vs": vs, "ve": ve, "qs": e["qs"], "qe": e["qe"], "cigar": e["cigar"], "feats": feats,
                                    "dp_score": e["dp_score"], "dp_max": e["dp_max"], "n_iden": e["n_iden"], "n_plus": e["n_plus"],
                                    "n_fs": e["n_fs"], "n_stop": e["n_stop"], "blen": e["blen"], "dist_stop": e["dist_stop"],
                                    "dist_start": e["dist_start"]}},
                   "expected": {"strand": "-" if rev else "+", "ts": ts, "te": te, "sta": trans_line(strand, vs, ve, [(l, op) for l, op in e["cigar"]]),
                                "cds": cds, "identity": float("%.4f" % (e["n_iden"] * 3 / e["blen"])) if e["blen"] else None,
                                "match": e["n_iden"] * 3, "has_stop": has_stop}}
            o.write(json.dumps(rec) + "\n")
            n += 1
    print("format cases", n)


def selfcheck():
    rng = random.Random(5)
    bad = 0
    for _ in range(20000):
        n = rng.randint(1, 16)
        v = np.array([rng.choice([1.5, 2.5, 3.5, 7.0]) for _ in range(n)], dtype=np.float32)
        if list(np.argsort(v)) != list(np.argsort(v, kind="stable")):
            bad += 1
    print("argsort default != stable in", bad, "of 20000 lists of <= 16 floats (numpy", np.__version__ + ")")


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "classify":
        classify_main(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif m == "format":
        format_main(sys.argv[2], sys.argv[3])
    elif m == "selfcheck":
        selfcheck()
