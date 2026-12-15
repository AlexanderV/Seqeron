"""B10 R10-WP12 (A22-10) oracle: SequenceAssembler.ReadAdaptersFasta vs the real cutadapt 5.2 `read_adapters_fasta` (dnaio 1.2.x FastaReader).
Each case is a FASTA text (edge cases: multi-line records, CRLF, blank lines, empty header, multi-word / tab headers, no trailing newline,
trailing whitespace, a text that does not start with '>') written to a temp file and read with the installed cutadapt; the result is the
list of (name, sequence) pairs or {"error": true} when dnaio raises.
Usage: python3 -I adapters_fasta_oracle.py OUT.jsonl SEED N  (needs cutadapt + dnaio)."""
import json, os, random, sys, tempfile
from cutadapt.parser import read_adapters_fasta

def gen(rng):
    nrec = rng.choice([0, 1, 1, 2, 3, 5])
    eol = rng.choice(["\n", "\n", "\r\n", "\r"])
    out = []
    if rng.random() < 0.08:
        out.append(rng.choice(["ACGT", "# comment", "\n"]) + eol)
    for _ in range(nrec):
        hdr = rng.choice(["a1", "adapter_1 some description", "x\tdesc", "", " ", " lead", "name  two  spaces", "p5 | 3'"])
        out.append(">" + hdr + eol)
        seq = "".join(rng.choice("ACGTN") for _ in range(rng.randint(0, 60)))
        w = rng.choice([7, 20, 80, 1000])
        for i in range(0, len(seq), w):
            out.append(seq[i:i + w] + eol)
        if rng.random() < 0.15: out.append(eol)
        if rng.random() < 0.1: out.append("# inner comment" + eol)
        if rng.random() < 0.1: out.append("   " + rng.choice(["ACGT", ">late header"]) + "  " + eol)
        if rng.random() < 0.08: out.append("AC GT" + eol)
    text = "".join(out)
    if rng.random() < 0.3 and text.endswith(eol): text = text[:-len(eol)]
    return text

def main():
    outp, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    with open(outp, "w") as fh, tempfile.TemporaryDirectory() as d:
        for k in range(n):
            text = gen(rng)
            path = os.path.join(d, "a.fa")
            with open(path, "wb") as f: f.write(text.encode())
            try:
                recs = [[nm, sq] for nm, sq in read_adapters_fasta(path)]
                row = dict(text=text, records=recs)
            except Exception as e:
                row = dict(text=text, error=type(e).__name__)
            fh.write(json.dumps(row) + "\n")

if __name__ == "__main__":
    main()
