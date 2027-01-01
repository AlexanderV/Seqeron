#!/usr/bin/env python3
"""Send every example of the Alignment and Chromosome MCP tool docs to the real server.

Both sources are run: ``examples`` of each ``docs/mcp/tools/<dir>/<tool>.mcp.json`` and the
fenced JSON call/response blocks of the ``Example`` section of each ``<tool>.md``. The response
must equal the documented one (same keys, same values; numbers to a relative 1e-9).
An example whose documented output is ``{"error": ...}`` must make the server return an error.

Usage (servers are built on demand by scripts/skills/seqeron_mcp_client.py, or point
SEQERON_MCP_CMD_ALIGNMENT / SEQERON_MCP_CMD_CHROMOSOME at built DLLs):

    python3 tools/review/oracles/B10/mcp_doc_examples.py [--only NAME_REGEX] [--actual OUT.json]

Exit status 1 when any example differs. ``.md`` sections without a runnable JSON block are
listed (they are prose summaries of the .mcp.json examples) and do not fail the run.
"""

import argparse
import glob
import json
import math
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "skills"))
from seqeron_mcp_client import SeqeronToolClient, SeqeronToolError  # noqa: E402

SERVERS = {"alignment": "Alignment", "chromosome": "Chromosome"}
FENCE = re.compile(r"^```(\w*)[^\n]*\n(.*?)^```", re.M | re.S)


def md_examples(path):
    """(name, arguments, expected|None, problem|None) for each call block of the Example section."""
    text = open(path, encoding="utf-8").read()
    start = re.search(r"^## Examples?\b.*$", text, re.M)
    if not start:
        return []
    end = re.compile(r"^## (?!#)", re.M).search(text, start.end())
    section = text[start.end(): end.start() if end else len(text)]
    out, pending, previous_end, heading, responded = [], None, 0, "example", True
    for block in FENCE.finditer(section):
        label = section[previous_end:block.start()]
        previous_end = block.end()
        headings = list(re.finditer(r"^### (.*)$", label, re.M))
        if headings:
            heading = headings[-1].group(1)
            label = label[headings[-1].end():]
        if block.group(1) not in ("json", ""):
            continue
        is_response = re.search(r"\*\*(Response|Output|Result)\b", label) is not None
        try:
            value = json.loads(block.group(2))
        except ValueError as error:
            if block.group(1) == "json":
                out.append((heading, None, None, f"{'response' if is_response else 'call'} is not JSON: {error}"))
                pending = None
            continue
        if is_response:
            if pending is None:
                out.append((heading, None, None, "response without a runnable call"))
            else:
                out.append((heading, pending, value, None))
            pending = None
        else:
            if pending is not None:
                out.append((heading, pending, None, None))
            if isinstance(value, dict) and "arguments" in value:
                value = value["arguments"]
            pending = value
    if pending is not None:
        inline = re.search(r"Response:\s*`(\{.*?\})`", section[previous_end:])
        out.append((heading, pending, json.loads(inline.group(1)) if inline else None, None))
    return out


def json_examples(path):
    doc = json.load(open(path, encoding="utf-8"))
    return [(e.get("name", e.get("title", "example")), e.get("input"), e.get("output"), None)
            for e in doc.get("examples", [])]


def differences(expected, actual, where="$"):
    if isinstance(expected, bool) or isinstance(actual, bool):
        if expected is not actual:
            yield f"{where}: documented {expected!r}, got {actual!r}"
    elif isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        if not math.isclose(expected, actual, rel_tol=1e-9, abs_tol=1e-12):
            yield f"{where}: documented {expected!r}, got {actual!r}"
    elif isinstance(expected, dict) and isinstance(actual, dict):
        for key in expected.keys() - actual.keys():
            if expected[key] is not None:
                yield f"{where}.{key}: documented {short(expected[key])}, absent in response"
        for key in actual.keys() - expected.keys():
            if actual[key] is not None:
                yield f"{where}.{key}: not documented, got {short(actual[key])}"
        for key in expected.keys() & actual.keys():
            yield from differences(expected[key], actual[key], f"{where}.{key}")
    elif isinstance(expected, list) and isinstance(actual, list):
        if len(expected) != len(actual):
            yield f"{where}: documented {len(expected)} items, got {len(actual)}: {short(actual)}"
        for i, (e, a) in enumerate(zip(expected, actual)):
            yield from differences(e, a, f"{where}[{i}]")
    elif expected != actual:
        yield f"{where}: documented {short(expected)}, got {short(actual)}"


def short(value):
    s = json.dumps(value, ensure_ascii=False)
    return s if len(s) <= 160 else s[:157] + "..."


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", help="regular expression on '<dir>/<tool>'")
    parser.add_argument("--actual", help="write every actual response to this JSON file")
    args = parser.parse_args()
    if args.actual:
        args.actual = os.path.abspath(args.actual)
    # The servers run in ROOT and some examples (bwa_index) write files there; remove what appears.
    existing = set(os.listdir(ROOT))
    ran = bad = 0
    prose, actuals = [], []
    with SeqeronToolClient(project_root=ROOT) as client:
        for folder, server in SERVERS.items():
            docs = os.path.join(ROOT, "docs", "mcp", "tools", folder)
            for path in sorted(glob.glob(os.path.join(docs, "*.md")) + glob.glob(os.path.join(docs, "*.mcp.json"))):
                is_json = path.endswith(".json")
                tool = os.path.basename(path)[: -len(".mcp.json" if is_json else ".md")]
                if args.only and not re.search(args.only, f"{folder}/{tool}"):
                    continue
                examples = json_examples(path) if is_json else md_examples(path)
                if not examples:
                    prose.append(os.path.relpath(path, ROOT))
                for index, (name, arguments, expected, problem) in enumerate(examples):
                    label = f"{folder}/{os.path.basename(path)} #{index + 1} ({name})"
                    ran += 1
                    if problem is None:
                        try:
                            actual = client.call(server, tool, arguments)
                        except SeqeronToolError as error:
                            actual = {"error": str(error)}
                        actuals.append({"file": os.path.relpath(path, ROOT), "index": index, "actual": actual})
                        if expected is None:
                            problem = "no documented output"
                        elif isinstance(expected, dict) and "error" in expected:
                            problem = None if "error" in actual else f"documented an error, got {short(actual)}"
                        else:
                            found = list(differences(expected, actual))
                            problem = "; ".join(found[:6]) if found else None
                    if problem:
                        bad += 1
                        print(f"FAIL {label}: {problem}")
    for name in set(os.listdir(ROOT)) - existing:
        if os.path.isfile(os.path.join(ROOT, name)):
            os.remove(os.path.join(ROOT, name))
    if args.actual:
        json.dump(actuals, open(args.actual, "w", encoding="utf-8"))
    print(f"{ran} examples, {bad} failing; {len(prose)} doc files without a runnable example:")
    for path in prose:
        print("  " + path)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
