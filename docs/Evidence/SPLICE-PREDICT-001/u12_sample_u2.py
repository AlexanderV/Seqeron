import sys, hashlib, random, urllib.request, ssl
# stream GRCh38_U2.fasta, sha256 the whole stream, reservoir-sample N records (Algorithm R, seed S)
url, out, N, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rng = random.Random(seed)
req = urllib.request.Request(url, headers={"User-Agent": "Seqeron-review/1.0"})
h = hashlib.sha256(); size = 0; n = 0; res = []
hdr = None; seq = []
def flush():
    global n
    if hdr is None: return
    rec = (hdr, "".join(seq)); n += 1
    if len(res) < N: res.append(rec)
    else:
        j = rng.randrange(n)
        if j < N: res[j] = rec
buf = b""
with urllib.request.urlopen(req) as r:
    while True:
        chunk = r.read(1<<20)
        if not chunk: break
        h.update(chunk); size += len(chunk)
        buf += chunk
        *lines, buf = buf.split(b"\n")
        for l in lines:
            l = l.decode().strip()
            if l.startswith(">"):
                flush(); hdr = l; seq = []
            else: seq.append(l)
if buf.strip(): seq.append(buf.decode().strip())
flush()
with open(out, "w") as f:
    for hd, s in res: f.write(hd+"\n"+s+"\n")
print("records", n, "bytes", size, "sha256", h.hexdigest(), "sampled", len(res))
