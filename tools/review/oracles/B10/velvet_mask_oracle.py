#!/usr/bin/env python3
"""Independent Python transcription of Velvet 1.2.10 graphStats.c lowCoverageRegions + the lower-case walk of exportLongNodeSequence (R10-WP16, F953).
Source opened as text: graphStats.c findLowCoverageRegions / getShortReadCoords / getShortReadTwinCoords / getLongReadCoords / sortCoords / lowCoverageRegions /
exportLongNodeSequence. Rows: random read intervals (starts, stops sorted as C does), cut-off, node length -> the regions (start, finish) and the 0/1 case mask of the
positions k..len+k-2 of an all-'A' node. Usage: velvet_mask_oracle.py N seed > velvet_mask_oracle.jsonl   (python3 -I)."""
import json, random, sys


def low_coverage_regions(starts, stops, cutoff, node_length):
    length = len(starts)
    i_start = i_stop = 0
    current = 0
    regions = []  # [start, finish]
    open_mask = False
    while i_start < length and i_stop < length:
        if starts[i_start] == stops[i_stop]:
            i_start += 1; i_stop += 1
        elif starts[i_start] < stops[i_stop]:
            if current == cutoff - 1 and regions:
                regions[-1][1] = starts[i_start] - 1
                open_mask = False
            current += 1; i_start += 1
        else:
            if current == cutoff and stops[i_stop] != node_length:
                regions.append([stops[i_stop], stops[i_stop]])
                open_mask = True
            current -= 1; i_stop += 1
    while i_start < length:
        if current == cutoff - 1 and regions:
            regions[-1][1] = starts[i_start] - 1
            open_mask = False
        elif current >= cutoff:
            break
        current += 1; i_start += 1
    while i_stop < length:
        if current == cutoff + 1:
            regions.append([stops[i_stop], stops[i_stop]])
            open_mask = True
        elif current < cutoff:
            break
        current -= 1; i_stop += 1
    if open_mask:
        regions[-1][1] = node_length
    return regions


def case_mask(regions, node_length):
    """exportLongNodeSequence: for position p of the spelled text (p >= k) index = p - k + 1 in [1, node_length]: lower case where mask.start <= index (after popping regions with index >= finish)."""
    out = []
    ri = 0
    for index in range(1, node_length + 1):
        while ri < len(regions) and index >= regions[ri][1]:
            ri += 1
        out.append(1 if ri < len(regions) and index >= regions[ri][0] else 0)
    return out


def main():
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    for _ in range(n):
        node_length = rng.choice([30, 60, 120, 300])
        cutoff = rng.choice([1, 1, 2, 3, 5])
        reads = rng.randrange(0, 40)
        read_len = rng.choice([10, 25, 40])
        starts, stops = [], []
        for _ in range(reads):
            s = rng.randrange(-5, node_length)
            starts.append(s); stops.append(s + read_len - 1 if rng.random() < 0.9 else rng.randrange(-10, node_length))
        starts.sort(); stops.sort()
        regions = low_coverage_regions(starts, stops, cutoff, node_length)
        print(json.dumps({'starts': starts, 'stops': stops, 'cutoff': cutoff, 'nodeLength': node_length, 'regions': regions, 'mask': case_mask(regions, node_length)}))


if __name__ == '__main__':
    main()
