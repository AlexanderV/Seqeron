#!/usr/bin/env python3
"""Differential check of the MCP tool `bwa_mem` (its bwa mem option parameters) against the real `bwa mem` 0.7.17.

usage: bwa_mem_mcp_options_oracle.py <Seqeron.Mcp.Alignment.dll> <workdir> [runs] [seed]
Every run: random reference (with repeats), random single- or paired-end reads, random subset of the options;
all SAM lines except @PG are compared."""
import json, os, random, subprocess, sys

dll, work = sys.argv[1], sys.argv[2]
runs = int(sys.argv[3]) if len(sys.argv) > 3 else 200
rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 42003)
os.makedirs(work, exist_ok=True)
server = subprocess.Popen(["dotnet", dll], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
ident = 0


def rpc(method, params):
    global ident
    ident += 1
    server.stdin.write(json.dumps({"jsonrpc": "2.0", "id": ident, "method": method, "params": params}) + "\n")
    server.stdin.flush()
    while True:
        message = json.loads(server.stdout.readline())
        if message.get("id") == ident:
            return message


rpc("initialize", {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "oracle", "version": "1"}})


def seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def mutate(s, rate):
    out = []
    for c in s:
        x = rng.random()
        if x < rate:
            out.append(rng.choice("ACGT"))
        elif x < rate * 1.3:
            continue
        elif x < rate * 1.6:
            out += [c, seq(rng.randint(1, 4))]
        else:
            out.append(c)
    return "".join(out) or "A"


# MCP parameter -> (bwa flag, generator)
OPTIONS = {
    "minSeedLength": ("-k", lambda: rng.randint(10, 30)),
    "bandWidth": ("-w", lambda: rng.choice([0, 1, 5, 20, 200])),
    "zDropoff": ("-d", lambda: rng.choice([1, 10, 50, 400])),
    "reseedFactor": ("-r", lambda: rng.choice([0.5, 1.0, 2.5, 10])),
    "maxMemIntv": ("-y", lambda: rng.choice([0, 1, 5, 100])),
    "maxSeedOccurrences": ("-c", lambda: rng.choice([1, 2, 10, 10000])),
    "maxChainGap": ("-G", lambda: rng.choice([0, 10, 100, 50000])),
    "chainDropRatio": ("-D", lambda: rng.choice([0.0, 0.2, 0.9, 1.0])),
    "minChainWeight": ("-W", lambda: rng.choice([0, 20, 40, 100])),
    "maxMateRescues": ("-m", lambda: rng.choice([0, 1, 5, 100])),
    "mismatchPenalty": ("-B", lambda: rng.choice([0, 1, 2, 7, 12])),
    "unpairedPenalty": ("-U", lambda: rng.choice([0, 3, 40])),
    "matchScore": ("-A", lambda: rng.choice([2, 3, 5])),
    "minScore": ("-T", lambda: rng.choice([0, 20, 60])),
}
PAIRS = {  # two-value options: (flag, first, second, generator)
    "-O": ("gapOpen", "gapOpenInsertion", lambda: rng.choice([0, 1, 4, 10])),
    "-E": ("gapExtension", "gapExtensionInsertion", lambda: rng.choice([1, 2, 4])),
    "-L": ("clipPenalty", "clipPenalty3", lambda: rng.choice([0, 3, 9, 30])),
}

failures = compared = both_failed = 0
used = {}
for run in range(runs):
    names = ["c%d" % i for i in range(rng.randint(1, 3))]
    unit = seq(rng.randint(50, 300))
    refs = [seq(rng.randint(100, 900)) + mutate(unit, 0.03) + seq(rng.randint(100, 900)) + mutate(unit, 0.05) + seq(rng.randint(50, 400))
            for _ in names]
    paired = rng.random() < 0.5
    rate = rng.choice([0.01, 0.04, 0.08])
    reads, mates = [], []
    for _ in range(rng.randint(1, 30)):
        source = rng.choice(refs)
        length = rng.randint(40, 300)
        start = rng.randrange(0, max(1, len(source) - 2 * length))
        if paired:
            insert = max(length, int(rng.gauss(2 * length, 30)))
            reads.append(mutate(source[start:start + length], rate))
            mates.append(mutate(revcomp(source[start:start + insert][-length:]), rate * rng.choice([1, 4])))
        else:
            part = source[start:start + length]
            if rng.random() < 0.2:  # chimera
                other = rng.choice(refs)
                part += revcomp(other[:rng.randint(30, 150)])
            reads.append(mutate(part, rate))

    args, flags = {}, []
    for name in rng.sample(sorted(OPTIONS), rng.randint(1, 5)):
        flag, gen = OPTIONS[name]
        args[name] = gen()
        flags += [flag, str(args[name])]
    for flag, (first, second, gen) in PAIRS.items():
        if rng.random() < 0.2:
            args[first] = gen()
            value = str(args[first])
            if rng.random() < 0.5:
                args[second] = gen()
                value += "," + str(args[second])
            flags += [flag, value]
    if rng.random() < 0.2:
        mode = rng.choice(["pacbio", "ont2d", "intractg"])
        args["readType"] = mode
        flags += ["-x", mode]
    if rng.random() < 0.3:
        args["keepSupplementaryMapq"] = True
        flags.append("-q")
    if rng.random() < 0.3:
        args["allAlignments"] = True
        flags.append("-a")
    for name in args:
        used[name] = used.get(name, 0) + 1

    ref_path = os.path.join(work, "ref.fa")
    with open(ref_path, "w") as handle:
        handle.write("".join(">%s\n%s\n" % pair for pair in zip(names, refs)))
    files = []
    for tag, group in (("1", reads), ("2", mates)):
        if group:
            files.append(os.path.join(work, "r%s.fa" % tag))
            with open(files[-1], "w") as handle:
                handle.write("".join(">read%d\n%s\n" % (i + 1, s) for i, s in enumerate(group)))
    subprocess.run(["bwa", "index", ref_path], check=True, capture_output=True)
    real = subprocess.run(["bwa", "mem"] + flags + [ref_path] + files, capture_output=True, text=True, timeout=120)
    args.update(referenceNames=names, referenceSequences=refs, reads=reads)
    if paired:
        args["reads2"] = mates
    result = rpc("tools/call", {"name": "bwa_mem", "arguments": args})["result"]
    if result.get("isError") or real.returncode != 0:
        if result.get("isError") and real.returncode != 0:
            both_failed += 1
        else:
            failures += 1
            print("run", run, flags, "real exit", real.returncode, "ours", result["content"][0]["text"][:200])
        continue
    payload = json.loads(result["content"][0]["text"])
    ours = [h for h in payload["header"] if not h.startswith("@PG")] + [r["sam"] for r in payload["records"]]
    theirs = [line for line in real.stdout.splitlines() if not line.startswith("@PG")]
    compared += len(theirs)
    if ours != theirs:
        failures += 1
        bad = next((i for i, (a, b) in enumerate(zip(ours, theirs)) if a != b), min(len(ours), len(theirs)))
        print("run", run, flags, "line", bad, "\n ours", ours[bad:bad + 1], "\n real", theirs[bad:bad + 1])

server.kill()
print("runs %d, lines %d, both failed %d, differences %d" % (runs, compared, both_failed, failures))
print("option use", dict(sorted(used.items())))
sys.exit(1 if failures else 0)
