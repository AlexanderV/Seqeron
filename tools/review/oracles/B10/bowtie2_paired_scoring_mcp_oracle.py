#!/usr/bin/env python3
"""Differential check of the MCP tool `align_read_pair` (its Bowtie 2 scoring / DP options --rdg --rfg --ma --score-min --gbar
--dpad --no-exact-upfront --no-1mm-upfront) against the real `bowtie2`.

usage: bowtie2_paired_scoring_mcp_oracle.py <Seqeron.Mcp.Alignment.dll> <workdir> [runs] [seed]
Every run: a random reference, one read pair with substitutions and indels, a random subset of the options; position, CIGAR,
AS score, MAPQ, TLEN and FLAG of both mates are compared."""
import json, os, random, subprocess, sys

dll, work = sys.argv[1], sys.argv[2]
runs = int(sys.argv[3]) if len(sys.argv) > 3 else 300
rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 43001)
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


def mutate(s, subs, indels):
    s = list(s)
    for _ in range(rng.randint(0, subs)):
        s[rng.randrange(len(s))] = rng.choice("ACGT")
    for _ in range(rng.randint(0, indels)):
        i = rng.randrange(1, len(s) - 1)
        if rng.random() < 0.5:
            del s[i:i + rng.randint(1, 4)]
        else:
            s[i:i] = list(seq(rng.randint(1, 4)))
    return "".join(s)


mismatches, compared, aligned = 0, 0, 0
for run in range(runs):
    ref = seq(rng.randint(600, 2000))
    if rng.random() < 0.3:  # a repeat, so that XS / MAPQ matter
        a = rng.randrange(0, len(ref) - 250)
        ref += seq(100) + mutate(ref[a:a + 250], 3, 0)
    length = rng.randint(50, 120)
    frag = rng.randint(length + 10, 450)
    start = rng.randrange(0, len(ref) - frag)
    r1 = mutate(ref[start:start + length], 5, 2)
    r2 = mutate(revcomp(ref[start + frag - length:start + frag]), 5, 2)
    local = rng.random() < 0.5
    args = {"reference": ref, "read1": r1, "read2": r2, "name1": "r", "name2": "r", "placementMode": "local" if local else "end-to-end"}
    cli = ["--local"] if local else ["--end-to-end"]
    if rng.random() < 0.5:
        a, b = rng.randint(0, 12), rng.randint(1, 6)
        args.update(readGapOpen=a, readGapExtend=b)
        cli += ["--rdg", f"{a},{b}"]
    if rng.random() < 0.5:
        a, b = rng.randint(0, 12), rng.randint(1, 6)
        args.update(refGapOpen=a, refGapExtend=b)
        cli += ["--rfg", f"{a},{b}"]
    if local and rng.random() < 0.5:
        v = rng.randint(1, 5)
        args["matchBonus"] = v
        cli += ["--ma", str(v)]
    if rng.random() < 0.5:
        v = rng.choice(["G,20,8", "L,0,1.2", "G,30,5"] if local else ["L,-0.6,-0.6", "L,0,-0.3", "L,-10,-0.9", "C,-40,0"])
        args["scoreMin"] = v
        cli += ["--score-min", v]
    if rng.random() < 0.4:
        v = rng.randint(1, 12)
        args["gapBarrier"] = v
        cli += ["--gbar", str(v)]
    if rng.random() < 0.4:
        v = rng.choice([0, 1, 3, 8, 30])
        args["dpad"] = v
        cli += ["--dpad", str(v)]
    if rng.random() < 0.3:
        args["exactUpFront"] = False
        cli += ["--no-exact-upfront"]
    if rng.random() < 0.3:
        args["oneMismatchUpFront"] = False
        cli += ["--no-1mm-upfront"]

    base = os.path.join(work, "ref")
    open(base + ".fa", "w").write(">ref\n" + ref + "\n")
    subprocess.run(["bowtie2-build", "-q", base + ".fa", base], check=True, capture_output=True)
    for i, r in ((1, r1), (2, r2)):
        open(os.path.join(work, f"r{i}.fq"), "w").write(f"@r/{i}\n{r}\n+\n{'I' * len(r)}\n")
    sam = subprocess.run(["bowtie2", "-x", base, "-1", os.path.join(work, "r1.fq"), "-2", os.path.join(work, "r2.fq")] + cli,
                         check=True, capture_output=True, text=True).stdout
    want = {}
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        f = line.split("\t")
        flag = int(f[1])
        mate = 1 if flag & 64 else 2
        if flag & 4:
            want[mate] = None
            continue
        tags = dict((t.split(":", 2)[0], t.split(":", 2)[2]) for t in f[11:])
        want[mate] = (int(f[3]) - 1, f[5], int(tags["AS"]), int(f[4]), int(f[8]), flag)

    reply = rpc("tools/call", {"name": "align_read_pair", "arguments": args})
    result = reply.get("result", {})
    if result.get("isError") or not result.get("content"):
        mismatches += 1
        print("ERROR", run, cli, json.dumps(reply)[:300])
        continue
    got_raw = result.get("structuredContent") or json.loads(result["content"][0]["text"])
    got = {}
    for mate in (1, 2):
        m = got_raw.get(f"mate{mate}")
        got[mate] = None if not m else (m["position"], m["cigar"], m["score"], m["mapq"], m["templateLength"], m["samFlag"])
    compared += 2
    aligned += sum(want[m] is not None for m in (1, 2))
    if got != want:
        mismatches += 1
        print("DIFF", run, " ".join(cli), "\n  bowtie2", want, "\n  seqeron", got)
server.terminate()
print(f"runs {runs} mate records {compared} aligned {aligned} differing runs {mismatches}")
