#!/usr/bin/env python3
"""Decompress a .gz file (gzip CRC and size are verified) and, with --punch, give the disk space of the consumed part of the .gz back
while decompressing (fallocate PUNCH_HOLE), so the peak disk use is about the unpacked size instead of unpacked + packed.
--punch destroys the .gz as it goes: use it only after the md5 of the .gz was verified, and only when the disk cannot hold both.
All-zero 64 KiB blocks of the output are not written (sparse file: same content, less disk; HDF5 files contain many such blocks).
Usage: unpack_gz.py [--punch] <in.gz> <out>        (used by run.sh fetch-dfam; Python >= 3.8, standard library only)"""
import ctypes, os, sys, zlib

CHUNK = 1 << 24            # 16 MiB reads
BLOCK = 1 << 16            # zero-block granularity of the sparse output
ZERO = bytes(BLOCK)


def write_sparse(fout, data):
    """Write data, turning all-zero BLOCK-sized pieces into holes (seek). Returns bytes handled."""
    mv = memoryview(data)
    for i in range(0, len(mv), BLOCK):
        piece = mv[i:i + BLOCK]
        if len(piece) == BLOCK and piece == ZERO: fout.seek(BLOCK, 1)
        else: fout.write(piece)
    return len(mv)
PUNCH_EVERY = 1 << 28      # release consumed space every 256 MiB


def main(argv):
    punch = "--punch" in argv; argv = [a for a in argv if a != "--punch"]
    if len(argv) != 2: sys.exit(__doc__)
    src, dst = argv
    libc = ctypes.CDLL(None, use_errno=True) if punch else None
    fin = open(src, "r+b" if punch else "rb", buffering=0); fout = open(dst, "wb"); total = 0
    d = zlib.decompressobj(wbits=31); consumed = punched = 0; members = 0
    while True:
        buf = fin.read(CHUNK)
        if not buf: break
        consumed += len(buf)
        while buf:
            total += write_sparse(fout, d.decompress(buf)); buf = d.unused_data
            if d.eof:                      # a gzip file may hold several members
                members += 1; d = zlib.decompressobj(wbits=31)
                if buf: continue
            break
        if punch and consumed - punched >= PUNCH_EVERY:
            n = (consumed - punched) & ~4095       # whole 4 KiB blocks
            # FALLOC_FL_PUNCH_HOLE (0x02) | FALLOC_FL_KEEP_SIZE (0x01)
            if libc.fallocate(fin.fileno(), 3, ctypes.c_longlong(punched), ctypes.c_longlong(n)) != 0:
                sys.exit("fallocate(PUNCH_HOLE) failed: " + os.strerror(ctypes.get_errno()))
            punched += n
    total += write_sparse(fout, d.flush()); fout.truncate(total); fout.close(); fin.close()
    if not d.eof and members == 0: sys.exit("truncated gzip stream")
    print(f"unpacked {consumed} bytes -> {total} bytes ({os.stat(dst).st_blocks * 512} on disk)", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
