# Orchestrator model check of SesaBuildLock (S2.12c round 3). usage: lock_model_check.py <parties> <cycles per party> <attempts> keep|nokeep
# BFS over every interleaving of single syscalls (open, flock, exists, set time through the handle, read time through the name, delete name, close). A violation is two parties inside at once.
import sys
from collections import deque

# Model of SesaBuildLock.Acquire/Dispose (S2.12c round 3: two counters, the retry of a failed open does not count towards the keep rule). Atomic steps = single syscalls.
# files: tuple of (locked_by or -1, mtime) per file id; mtime in {'o' other, ('t',p) token of party p's current attempt}
# name: file id or None.   party: (pc, fd(file id or None), cycles_left, attempts)
P = int(sys.argv[1]); CYC = int(sys.argv[2]); ATT = int(sys.argv[3]); KEEP = sys.argv[4] == 'keep'
# pcs: 0 open, 1 flock, 2 exists-after-fail, 3 setmtime, 4 readname, 5 inside, 6 delete name, 7 close fd, 8 done
def key(s): return s
init = (None, (), tuple((0, None, CYC, 1) for _ in range(P)))
def inside(parties): return sum(1 for q in parties if q[0] in (5, 6))   # holders that count as inside (before dispose step 7... only 5 is inside the critical section)
def inside5(parties): return sum(1 for q in parties if q[0] == 5)
seen = {init}; dq = deque([init]); viol = None; parent = {init: None}
def push(ns, s, label):
    global viol
    if ns not in seen:
        seen.add(ns); parent[ns] = (s, label); dq.append(ns)
        if inside5(ns[2]) > 1 and viol is None: viol = ns
while dq and viol is None:
    s = dq.popleft(); name, files, parties = s
    for p in range(P):
        pc, fd, cyc, att = parties[p]
        def setp(np_, nname=name, nfiles=files):
            ps = list(parties); ps[p] = np_
            return (nname, nfiles, tuple(ps))
        if pc == 0:
            if name is None:
                nfiles = files + ((-1, 'o'),); fid = len(files)
                push(setp((1, fid, cyc, att), nname=fid, nfiles=nfiles), s, f"p{p} open(create f{fid})")
            else:
                push(setp((1, name, cyc, att)), s, f"p{p} open(f{name})")
        elif pc == 1:
            lb, mt = files[fd]
            if lb == -1:
                nf = list(files); nf[fd] = (p, mt)
                push(setp((3, fd, cyc, att), nfiles=tuple(nf)), s, f"p{p} flock ok f{fd}")
            else:
                push(setp((2, None, cyc, att)), s, f"p{p} flock fail f{fd}")
        elif pc == 2:
            if name is not None:
                # refusal: the caller starts a new Acquire (attempts reset); cycle continues
                push(setp((0, None, cyc, 1)), s, f"p{p} refused (name exists)")
            else:
                # round 3: a failed open with the name gone takes the next attempt and resets the counter of the keep rule (it has a bound of its own, 1,000, that the model leaves out)
                push(setp((0, None, cyc, 1)), s, f"p{p} retry open-failed (keep counter reset)")
        elif pc == 3:
            nf = list(files)
            # new token: invalidate older tokens of p
            nf = [(lb, ('o' if m == ('t', p) else m)) for lb, m in nf]
            nf[fd] = (nf[fd][0], ('t', p))
            push(setp((4, fd, cyc, att), nfiles=tuple(nf)), s, f"p{p} setmtime(handle f{fd})")
        elif pc == 4:
            names = name is not None and files[name][1] == ('t', p)
            if names:
                push(setp((5, fd, cyc, att)), s, f"p{p} names=true f{fd} -> HOLD")
            elif att == ATT and KEEP:
                push(setp((5, fd, cyc, att)), s, f"p{p} KEEP foreign f{fd}")
            else:
                nf = list(files); nf[fd] = (-1, nf[fd][1])
                push(setp((0, None, cyc, att + 1 if att < ATT else 1), nfiles=tuple(nf)), s, f"p{p} names=false, close f{fd}, retry")
        elif pc == 5:
            push(setp((6, fd, cyc, att)), s, f"p{p} leave section")
        elif pc == 6:
            push(setp((7, fd, cyc, att), nname=None), s, f"p{p} Delete(name) (name was f{name})")
        elif pc == 7:
            nf = list(files); nf[fd] = (-1, nf[fd][1])
            push(setp((0 if cyc > 1 else 8, None, cyc - 1, 1), nfiles=tuple(nf)), s, f"p{p} close f{fd}")
print(f"P={P} cycles={CYC} attempts={ATT} keep={KEEP}: states={len(seen)} violation={'YES' if viol else 'no'}")
if viol:
    path = []; cur = viol
    while parent[cur]: cur, lab = parent[cur][0], parent[cur][1]; path.append(lab)
    print("\n".join(reversed(path)))
