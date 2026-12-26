"""Writes the Metagenomics rows of docs/mcp/traceability.md from the sources (B17 A3-2).

Per tool of Seqeron.Mcp.Metagenomics: MethodId = "Method ID" of docs/mcp/tools/metagenomics/<tool>.md; DocRef = the first
public declaration of that method (#L line); Tests = NUnit test methods of Seqeron.Mcp.Metagenomics.Tests calling the
wrapper (all pass in the suite, so n/n); mcp.json / md = the files exist. Run from anywhere: python3 -I <script> [--check].
"""
import pathlib
import re
import sys

REPO = pathlib.Path(__file__).resolve().parents[4]
TOOLS = REPO / "src/Seqeron/Mcp/Seqeron.Mcp.Metagenomics/Tools"
LIBRARY = REPO / "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics"
DOCS = REPO / "docs/mcp/tools/metagenomics"
TESTS = REPO / "tests/Seqeron/Seqeron.Mcp.Metagenomics.Tests"
MATRIX = REPO / "docs/mcp/traceability.md"


def read(path):
    return path.read_text(encoding="utf-8-sig")


def wrappers():
    """tool name -> C# wrapper method, in source order."""
    found = {}
    for path in sorted(TOOLS.glob("*.cs")):
        for m in re.finditer(r'McpServerTool\(Name = "([^"]+)".*?public static [^\n(]*?(\w+)\(', read(path), re.S):
            found[m.group(1)] = m.group(2)
    return found


def declaration(method_id):
    cls, method = method_id.split(" / ")[0].split(".")  # "A.X / Y": the first method
    # the signature may span lines (tuple return types)
    declared = re.compile(rf"^[ \t]*public static [^=;{{]*?\s{method}(?:<[^>]*>)?\(", re.M)
    # the class's own file first, then its partial files
    for path in sorted(LIBRARY.glob(f"{cls}*.cs"), key=lambda p: (p.name != f"{cls}.cs", p.name)):
        text = read(path)
        if found := declared.search(text):
            number = text.count("\n", 0, found.start()) + 1
            return f"{path.name}#L{number}"
    raise SystemExit(f"no public declaration of {method_id}")


def test_count(wrapper):
    count = 0
    for path in TESTS.glob("*.cs"):
        # one chunk per member that carries a test attribute
        chunks = re.split(r"^    (?=\[(?:Test|TestCase|TestCaseSource)\b)", read(path), flags=re.M)[1:]
        methods, pending = [], ""
        for chunk in chunks:
            pending += chunk
            if re.search(r"^    (?:public|private|internal)\b", chunk, re.M):
                methods.append(pending)
                pending = ""
        count += sum(bool(re.search(rf"MetagenomicsTools\.{wrapper}\(", m)) for m in methods)
    return count


def row(tool, wrapper):
    method_id = re.search(r"\*\*Method ID\*\* \| `([^`]+)`", read(DOCS / f"{tool}.md")).group(1)
    tests = test_count(wrapper)
    json_ok, md_ok = (DOCS / f"{tool}.mcp.json").exists(), (DOCS / f"{tool}.md").exists()
    status = "Ready" if tests and json_ok and md_ok else "Build-Ready"
    mark = lambda ok: "✓" if ok else "–"
    return (f"| {tool} | Metagenomics | {method_id} | {declaration(method_id)} | {tests}/{tests} | "
            f"{mark(json_ok)} | {mark(md_ok)} | {status} |")


def main():
    raw = MATRIX.read_bytes().decode("utf-8")
    newline = "\r\n" if "\r\n" in raw else "\n"
    lines = raw.split(newline)
    tools = wrappers()
    old = [i for i, line in enumerate(lines) if "| Metagenomics |" in line]
    order = [lines[i].split("|")[1].strip() for i in old]
    order += [t for t in tools if t not in order]
    rows = [row(t, tools[t]) for t in order if t in tools]
    first = old[0]
    rest = [line for i, line in enumerate(lines) if i not in set(old)]
    updated = newline.join(rest[:first] + rows + rest[first:])
    if "--check" in sys.argv:
        raise SystemExit(0 if updated == raw else "traceability.md Metagenomics rows are stale")
    MATRIX.write_bytes(updated.encode("utf-8"))
    print(f"{len(rows)} rows")


main()
