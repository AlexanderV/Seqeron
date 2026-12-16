#!/usr/bin/env python3
"""Real-glibc oracle for `GlibcMergeSort` (R16-WP15, F1484): the order glibc's own `qsort` (libc.so.6 through ctypes; glibc 2.39, merge sort) gives for Velvet's `compareRefCoords` under `-strand_specific`
(not a strict weak order: a strand mismatch answers 1 or 0) and for a plain consistent comparator.

One row per call (jsonl): name, kind (refcoords | ints), items (refcoords: [name, start, finish, positive]; ints: values), order (the permutation qsort produced: indexes of the input items in output order).
Elements are 40-byte structs (> 32 bytes, so glibc sorts through pointers like it does for Velvet's 33-byte ReferenceCoordinate).

Usage: python3 -I glibc_qsort_oracle.py OUT.jsonl [SEED [COUNT]]   (Linux with glibc; then gzip_corpora.py)."""
import ctypes, json, random, sys


class Item(ctypes.Structure):
    _fields_ = [('name', ctypes.c_char * 8), ('start', ctypes.c_int64), ('finish', ctypes.c_int64), ('positive', ctypes.c_int32), ('index', ctypes.c_int32), ('pad', ctypes.c_int64)]


CMP = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p)


def compare_ref_coords(pa, pb):
    a = ctypes.cast(pa, ctypes.POINTER(Item))[0]; b = ctypes.cast(pb, ctypes.POINTER(Item))[0]
    if a.name != b.name:
        return -1 if a.name < b.name else 1
    if a.positive != b.positive:
        return 1 if a.positive > b.positive else 0
    if a.finish > -1 and a.finish < b.start:
        return -1
    if b.finish > -1 and a.start > b.finish:
        return 1
    return 0


def compare_ints(pa, pb):
    a = ctypes.cast(pa, ctypes.POINTER(Item))[0]; b = ctypes.cast(pb, ctypes.POINTER(Item))[0]
    return (a.start > b.start) - (a.start < b.start)


if __name__ == '__main__':
    libc = ctypes.CDLL('libc.so.6')
    libc.qsort.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t, CMP]
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 160119)
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 120
    out = open(sys.argv[1], 'w')
    for ci in range(count):
        n = rng.choice([0, 1, 2, 3, 5, 8, 13, 21, 40, 100])
        if ci % 4 == 3:
            items = [rng.randrange(0, 12) for _ in range(n)]
            arr = (Item * max(n, 1))()
            for i, v in enumerate(items):
                arr[i].start = v; arr[i].index = i
            fn = CMP(compare_ints); kind = 'ints'
        else:
            items = []
            for i in range(n):
                a = rng.randrange(1, 400); b = a + rng.randrange(0, 80)
                items.append([rng.choice(['chrA', 'chrB']), a, b, rng.randrange(0, 2)])
            arr = (Item * max(n, 1))()
            for i, (nm, a, b, pos) in enumerate(items):
                arr[i].name = nm.encode(); arr[i].start = a; arr[i].finish = b; arr[i].positive = pos; arr[i].index = i
            fn = CMP(compare_ref_coords); kind = 'refcoords'
        libc.qsort(ctypes.cast(arr, ctypes.c_void_p), n, ctypes.sizeof(Item), fn)
        out.write(json.dumps(dict(name=f'qsort{ci}', kind=kind, items=items, order=[arr[i].index for i in range(n)])) + '\n')
