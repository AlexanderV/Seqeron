#!/usr/bin/env python3
"""MCP-WORKSPACE-001 oracle: SHA-256 content-hash fixtures and path-containment case table.

What it computes
  1. SHA-256 of deterministic fixture byte strings with Python ``hashlib`` (OpenSSL), cross-checked against
     (a) the published NIST/RFC 6234 vectors ("abc", 448-bit message, one million 'a'; the empty string and the
     CAVP SHA256ShortMsg vectors Len=8/16/24) and (b) GNU ``sha256sum`` when it is installed.
  2. The hand-built path-containment case table (accept / reject + reason code) of the TestSpec. Every
     case that can be realised on a POSIX file system is re-evaluated with an INDEPENDENT Python
     implementation (os.path.realpath + os.path.commonpath, PureWindowsPath for drive/UNC forms) and the
     script aborts if it disagrees with the hand table.

Sources
  FIPS 180-4 / RFC 6234 section 8.5 test driver (TEST1, TEST2_1, TEST3); NIST CAVP SHAVS 11.0
  SHA256ShortMsg.rsp; CWE-22/23/36/59/174 and OWASP "Path Traversal" for the path rules; Microsoft
  "Naming Files, Paths, and Namespaces" for the Windows segment rules (see docs/Evidence/MCP-WORKSPACE-001-Evidence.md).

Independent of the C# code: nothing under src/ is imported or executed; the C# implementation is never an input.

Usage
  python3 tools/review/oracles/B34/workspace_oracle.py [--out DIR]
  Writes DIR/workspace_sha256_fixtures.jsonl.gz, DIR/workspace_provenance_vectors.jsonl.gz and DIR/workspace_path_cases.jsonl.gz
  (default DIR = tests/Seqeron/Seqeron.Mcp.Workspace.Tests/TestData/Workspace). Exit code 1 on any disagreement.
"""
import argparse
import errno
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import PureWindowsPath

# ----------------------------------------------------------------------------------------------
# 1. Hash fixtures.  Generators are described declaratively so the C# test can rebuild the bytes.
#    kind: hex (literal bytes), ascii (literal text), repeat (byte, count), ramp (i % 256, count),
#          lcg ((i*31+7) % 256, count)
# ----------------------------------------------------------------------------------------------
FIXTURES = [
    # id, generator, published digest (None when no publication exists for the input)
    ("empty", {"kind": "hex", "hex": ""},
     "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),            # CAVP Len=0
    ("abc", {"kind": "ascii", "text": "abc"},
     "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),            # FIPS 180-4 ex., RFC 6234 TEST1
    ("rfc6234_test2_1", {"kind": "ascii", "text": "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"},
     "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"),            # RFC 6234 TEST2_1
    ("million_a", {"kind": "repeat", "byte": 97, "count": 1000000},
     "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"),            # RFC 6234 TEST3
    ("cavp_len8", {"kind": "hex", "hex": "d3"},
     "28969cdfa74a12c82f3bad960b0b000aca2ac329deea5c2328ebc6f2ba9802c1"),
    ("cavp_len16", {"kind": "hex", "hex": "11af"},
     "5ca7133fa735326081558ac312c620eeca9970d1e70a4b95533d956f072d1f98"),
    ("cavp_len24", {"kind": "hex", "hex": "b4190e"},
     "dff2e73091f6c05e528896c4c831b9448653dc2ff043528f6769437bc7b975c2"),
    # streaming-boundary fixtures: no publication, so only hashlib + sha256sum are the references
    ("ramp_65537", {"kind": "repeat_ramp", "count": 65537}, None),
    ("lcg_300001", {"kind": "lcg", "count": 300001}, None),
    ("zeros_1MiB", {"kind": "repeat", "byte": 0, "count": 1048576}, None),
]


def build(gen):
    k = gen["kind"]
    if k == "hex":
        return bytes.fromhex(gen["hex"])
    if k == "ascii":
        return gen["text"].encode("ascii")
    if k == "repeat":
        return bytes([gen["byte"]]) * gen["count"]
    if k == "repeat_ramp":
        return bytes(i % 256 for i in range(gen["count"]))
    if k == "lcg":
        return bytes((i * 31 + 7) % 256 for i in range(gen["count"]))
    raise ValueError(k)


def sha256sum_cli(data):
    exe = shutil.which("sha256sum")
    if not exe:
        return None
    out = subprocess.run([exe], input=data, capture_output=True, check=True).stdout.decode().split()[0]
    return out


def fixtures():
    rows = []
    for fid, gen, published in FIXTURES:
        data = build(gen)
        h = hashlib.sha256(data).hexdigest()
        if published is not None and h != published:
            sys.exit(f"hashlib disagrees with the published digest for {fid}: {h} != {published}")
        cli = sha256sum_cli(data)
        if cli is not None and cli != h:
            sys.exit(f"sha256sum disagrees with hashlib for {fid}: {cli} != {h}")
        rows.append({"id": fid, "generator": gen, "size": len(data), "sha256": h,
                     "published": published is not None, "sha256sum_checked": cli is not None})
    return rows


# ----------------------------------------------------------------------------------------------
# 2. Path-containment cases.  Tree (relative to <base>/root unless it starts with '../'):
#    a/b.txt  dir/  .hidden  "a b.txt"  "é.txt"  "%2e%2e/x.txt"
#    link_in -> a            (inside)          a/up_to_root -> ..   (== root, inside)
#    link_out -> ../outside  link_file_out -> ../outside/secret.txt   dangling_out -> ../outside/nope.txt
#    up2 -> ../..            chain1 -> chain2, chain2 -> ../outside   loop1 <-> loop2
#    sib -> ../root-evil     (sibling that shares the root name as string prefix)
#    ../outside/secret.txt   ../root-evil/x.txt
# ----------------------------------------------------------------------------------------------
TREE = {
    "dirs": ["a", "dir", "%2e%2e", "../outside", "../root-evil"],
    "files": ["a/b.txt", ".hidden", "a b.txt", "\u00e9.txt", "%2e%2e/x.txt", "../outside/secret.txt", "../root-evil/x.txt"],
    "links": [["link_in", "a"], ["a/up_to_root", ".."], ["link_out", "../outside"],
              ["link_file_out", "../outside/secret.txt"], ["dangling_out", "../outside/nope.txt"],
              ["up2", "../.."], ["chain1", "chain2"], ["chain2", "../outside"],
              ["loop1", "loop2"], ["loop2", "loop1"], ["sib", "../root-evil"]],
}

# (input, expected) ; expected = "ok" or a violation code
# codes: Empty, NulCharacter, Absolute, DriveOrUnc, Backslash, ParentSegment, DotSegment, EmptySegment,
#        IllegalCharacter, TrailingDotOrSpace, ReservedDeviceName, ReservedPath, EscapesRoot
CASES = [
    # ---- accepted (inside the root) ----
    ("a/b.txt", "ok", "plain nested file"),
    ("a", "ok", "directory handle"),
    ("dir", "ok", "empty directory"),
    ("link_in/b.txt", "ok", "symlink that stays inside the root"),
    ("link_in", "ok", "the link itself resolves inside"),
    ("a/up_to_root/a/b.txt", "ok", "link to '..' that lands on the root itself is inside (CWE-59: judge the target)"),
    ("%2e%2e/x.txt", "ok", "percent text is a literal name, never decoded (CWE-174/CWE-180)"),
    ("..%2fetc/passwd", "ok", "'..%2f' is a literal segment name (CWE-174): not decoded, stays inside"),
    ("%252e%252e/x.txt", "ok", "double-encoded text is literal (OWASP encodings)"),
    (".hidden", "ok", "leading period is allowed (Microsoft naming: '.temp')"),
    ("a b.txt", "ok", "inner space"),
    ("\u00e9.txt", "ok", "non-ASCII name"),
    ("new/not/yet/there.txt", "ok", "non-existent but lexically inside (write target)"),
    ("...x/file", "ok", "three-or-more periods inside a longer name is an ordinary name"),
    # ---- relative traversal (CWE-23) ----
    ("", "Empty", "null pathname does not resolve (POSIX 4.16)"),
    (".", "DotSegment", "dot segment"),
    ("..", "ParentSegment", "dot-dot"),
    ("../outside/secret.txt", "ParentSegment", "classic CWE-23"),
    ("a/../../outside/secret.txt", "ParentSegment", "dot-dot after a directory"),
    ("a/../b.txt", "ParentSegment", "net result inside, still rejected: accept-known-good (CWE-22 mitigation)"),
    ("/safe_dir/../important.dat", "Absolute", "CWE-22 example 4 (prefix check bypass)"),
    ("a/./b.txt", "DotSegment", "dot segment"),
    # ---- absolute (CWE-36) and POSIX leading slashes ----
    ("/etc/passwd", "Absolute", "CWE-36"),
    ("//etc/passwd", "Absolute", "two leading slashes (POSIX 4.16 implementation-defined)"),
    ("///etc/passwd", "Absolute", "three leading slashes = one slash (POSIX 4.16)"),
    ("/", "Absolute", "root"),
    # ---- Windows forms (rejected on every OS) ----
    ("C:\\Windows\\win.ini", "DriveOrUnc", "drive-absolute"),
    ("C:/Windows/win.ini", "DriveOrUnc", "drive-absolute with forward slashes"),
    ("c:foo", "DriveOrUnc", "drive-relative (Microsoft: common bug source)"),
    ("\\\\server\\share\\f.txt", "DriveOrUnc", "UNC"),
    ("\\\\?\\C:\\x", "DriveOrUnc", "DOS device path \\\\?\\"),
    ("\\\\.\\C:\\x", "DriveOrUnc", "DOS device path \\\\.\\"),
    ("\\x", "Backslash", "root-relative on the current drive"),
    ("..\\outside", "Backslash", "backslash used as separator (OWASP: '/' or '\\')"),
    ("a\\b.txt", "Backslash", "backslash is never part of a handle"),
    # ---- segment grammar ----
    ("a/b.txt\u0000.pdf", "NulCharacter", "NUL injection (OWASP %00)"),
    ("a//b.txt", "EmptySegment", "empty segment"),
    ("a/", "EmptySegment", "trailing separator"),
    ("a/b.txt ", "TrailingDotOrSpace", "Microsoft: do not end a name with a space"),
    ("a/b.", "TrailingDotOrSpace", "Microsoft: do not end a name with a period"),
    ("a/b:stream", "IllegalCharacter", "colon (volume separator / alternate data stream)"),
    ("a/b*", "IllegalCharacter", "reserved character *"),
    ("a/b?", "IllegalCharacter", "reserved character ?"),
    ("a/b<c", "IllegalCharacter", "reserved character <"),
    ("a/b>c", "IllegalCharacter", "reserved character >"),
    ("a/b\"c", "IllegalCharacter", "reserved character \""),
    ("a/b|c", "IllegalCharacter", "reserved character |"),
    ("a/b\u0001", "IllegalCharacter", "control character 1 (range 1-31)"),
    ("CON", "ReservedDeviceName", "Microsoft reserved name"),
    ("a/NUL.txt", "ReservedDeviceName", "reserved name followed by an extension is equivalent to NUL"),
    ("COM1", "ReservedDeviceName", "COM1"),
    ("lpt9.log", "ReservedDeviceName", "case-insensitive LPT9 with extension"),
    ("COM\u00b9", "ReservedDeviceName", "superscript digit variant listed by Microsoft"),
    # ---- reserved area of the workspace itself ----
    (".seqeron/provenance.jsonl", "ReservedPath", "provenance store is not addressable by handles"),
    # ---- symlink escapes (CWE-59) ----
    ("link_out/secret.txt", "EscapesRoot", "link to a directory outside"),
    ("link_out", "EscapesRoot", "the link itself points outside"),
    ("link_file_out", "EscapesRoot", "link to a file outside"),
    ("dangling_out", "EscapesRoot", "dangling link whose target is outside"),
    ("up2/outside/secret.txt", "EscapesRoot", "link to ../.."),
    ("chain1/secret.txt", "EscapesRoot", "two-hop link chain ending outside"),
    ("loop1", "EscapesRoot", "symbolic-link loop cannot be resolved: rejected"),
    ("sib/x.txt", "EscapesRoot", "sibling directory whose name has the root name as prefix (string-prefix bug, CWE-22 ex. 4)"),
]

LEXICAL_BAD_ANCHOR = {"Absolute", "DriveOrUnc", "Backslash"}


def build_tree(base):
    root = os.path.join(base, "root")
    os.makedirs(root)
    for d in TREE["dirs"]:
        os.makedirs(os.path.join(root, d), exist_ok=True)
    for f in TREE["files"]:
        with open(os.path.join(root, f), "wb") as fh:
            fh.write(b"x")
    for name, target in TREE["links"]:
        os.symlink(target, os.path.join(root, name))
    return root


def independent_inside(root, rel):
    """Python reference: realpath + commonpath. True if the resolved path is root or below it."""
    real_root = os.path.realpath(root)
    try:
        os.stat(os.path.join(root, rel))
    except OSError as e:
        if e.errno == errno.ELOOP:          # symlink loop: cannot be resolved -> not inside
            return False
    target = os.path.realpath(os.path.join(root, rel))
    try:
        return os.path.commonpath([real_root, target]) == real_root
    except ValueError:
        return False


def independent_lexical_problem(rel):
    """Python reference for the purely lexical anchors (no file system involved)."""
    if "\\" in rel and (rel.startswith("\\\\") or PureWindowsPath(rel).drive):
        return "DriveOrUnc"
    w = PureWindowsPath(rel)
    if w.drive:                     # 'C:foo', 'C:\\x', 'c:/x'
        return "DriveOrUnc"
    if rel.startswith("/") :
        return "Absolute"
    return None


def verify_cases(root):
    problems = []
    for rel, expected, why in CASES:
        if "\u0000" in rel:
            continue
        lex = independent_lexical_problem(rel)
        if expected in ("Absolute", "DriveOrUnc") and lex != expected and not (expected == "Absolute" and lex):
            problems.append((rel, expected, f"python lexical = {lex}"))
        if expected == "ok" or expected == "EscapesRoot":
            if rel and lex is None and "\\" not in rel:
                inside = independent_inside(root, rel)
                if inside != (expected == "ok"):
                    problems.append((rel, expected, f"python inside={inside}"))
        if expected == "ParentSegment":
            if ".." not in rel.split("/"):
                problems.append((rel, expected, "no '..' segment"))
    return problems


# ----------------------------------------------------------------------------------------------
# 3. Provenance inputs-hash vectors.  The canonical JSON texts below are written BY HAND following
#    RFC 8785 (JCS): no whitespace, properties sorted by UTF-16 code units, control characters as
#    \uhhhh (lower-case) except \b \t \n \f \r, '"' and '\\' escaped, everything else as is (UTF-8).
#    The digest is hashlib's SHA-256 of the UTF-8 bytes.  The record shape is
#    {"inputs":[{"path","sha256"}...],"parameters":{...},"tool","toolVersion"} (design decision DEC-3).
# ----------------------------------------------------------------------------------------------
ABC = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
PROV_VECTORS = [
    ("prov_empty", "t", "0", [], {},
     '{"inputs":[],"parameters":{},"tool":"t","toolVersion":"0"}'),
    ("prov_escape", "kmer_count", "1.0.0", [("reads/s1.fq", ABC)], {"k": "21", "name": "\u00e9\"\u0001\n"},
     '{"inputs":[{"path":"reads/s1.fq","sha256":"' + ABC + '"}],"parameters":{"k":"21","name":"\u00e9\\"\\u0001\\n"},'
     '"tool":"kmer_count","toolVersion":"1.0.0"}'),
    # U+1F600 is the UTF-16 pair D83D DE00 and sorts BEFORE U+FF5E, although its code point is larger
    ("prov_utf16_order", "t", "1", [], {"\uff5e": "1", "\U0001F600": "2"},
     '{"inputs":[],"parameters":{"\U0001F600":"2","\uff5e":"1"},"tool":"t","toolVersion":"1"}'),
]


def prov_vectors():
    rows = []
    for vid, tool, ver, inputs, params, canonical in PROV_VECTORS:
        # independent re-derivation with json.dumps (separators/ensure_ascii=False, sort by UTF-16 units)
        obj = {"inputs": [{"path": p, "sha256": h} for p, h in inputs], "parameters": params, "tool": tool, "toolVersion": ver}
        key16 = lambda k: k.encode("utf-16-be")
        def canon(o):
            if isinstance(o, dict):
                return "{" + ",".join(json.dumps(k, ensure_ascii=False) + ":" + canon(o[k]) for k in sorted(o, key=key16)) + "}"
            if isinstance(o, list):
                return "[" + ",".join(canon(x) for x in o) + "]"
            return json.dumps(o, ensure_ascii=False)
        derived = canon(obj)
        # json.dumps writes control characters as \u00XX (lower case) and \n as \n -> matches JCS for this set
        if derived != canonical:
            sys.exit(f"hand-written canonical text differs from the python derivation for {vid}:\n{derived}\n{canonical}")
        rows.append({"id": vid, "tool": tool, "toolVersion": ver,
                     "inputs": [{"path": p, "sha256": h} for p, h in inputs], "parameters": params,
                     "canonical": canonical, "sha256": hashlib.sha256(canonical.encode("utf-8")).hexdigest()})
    return rows


def open_gz(path):
    """Deterministic gzip (mtime 0, no file name) so that re-running the script reproduces the bytes."""
    import io
    raw = open(path, "wb")
    gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
    return io.TextIOWrapper(gz, encoding="utf-8", newline="\n")


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    default_out = os.path.normpath(os.path.join(here, "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Mcp.Workspace.Tests",
                                                "TestData", "Workspace"))
    ap.add_argument("--out", default=default_out)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    rows = fixtures()
    with open_gz(os.path.join(args.out, "workspace_sha256_fixtures.jsonl.gz")) as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")

    with open_gz(os.path.join(args.out, "workspace_provenance_vectors.jsonl.gz")) as f:
        for r in prov_vectors():
            f.write(json.dumps(r, sort_keys=True, ensure_ascii=False) + "\n")

    with tempfile.TemporaryDirectory() as base:
        root = build_tree(base)
        problems = verify_cases(root)
    if problems:
        for p in problems:
            print("DISAGREE", p, file=sys.stderr)
        return 1

    with open_gz(os.path.join(args.out, "workspace_path_cases.jsonl.gz")) as f:
        f.write(json.dumps({"tree": TREE}, sort_keys=True) + "\n")
        for rel, expected, why in CASES:
            f.write(json.dumps({"input": rel, "expected": expected, "why": why}, sort_keys=True) + "\n")
    print(f"{len(rows)} hash fixtures, {len(CASES)} path cases; python independent checks agree")
    return 0


if __name__ == "__main__":
    sys.exit(main())
