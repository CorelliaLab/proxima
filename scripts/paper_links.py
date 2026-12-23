"""Build or verify the public paper-to-code index. Uses only the standard library."""
import argparse
import ast
import json
from pathlib import Path
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs/PAPER_CODE_INDEX.md"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def render():
    doc = json.loads((ROOT / "web/src/demos/Proxima.xray.json").read_text(encoding="utf8"))
    nodes = {n["id"]: n for n in doc["nodes"]}
    sources = doc["sources"]
    for path, text in sources.items():
        require((ROOT / "study" / path).read_text(encoding="utf8") == text,
                f"Snapshot and source differ in {path}. Regenerate the snapshot.")
    funcs = {path: {(f.name, f.lineno) for f in ast.walk(ast.parse(text))
                    if isinstance(f, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef))}
             for path, text in sources.items() if path.endswith(".py")}
    rows = []
    for edge in doc["edges"]:
        a, b = nodes[edge["source"]], nodes[edge["target"]]
        if "Section" not in a["tags"] or b["filePath"] not in funcs:
            continue
        require(edge["kind"] == "READS" and "related implementation" in edge["label"], edge)
        source, target = a["filePath"], b["filePath"]
        line, start = edge["line"], b["span"]["startLine"]
        require(line == a["span"]["startLine"] and
                sources[source].splitlines()[line - 1].strip() == a["signature"], edge)
        if b["kind"] != "file":
            require((b["name"], start) in funcs[target], edge)
        paper = a
        while paper["kind"] != "file":
            paper = nodes[paper["parentId"]]
        section = a["name"].replace("|", "&#124;")
        label = Path(target).name + ("" if b["kind"] == "file" else " · " + b["name"])
        left = f"[{section}](../study/{quote(source)}?plain=1#L{line})"
        right = f"[`{label}`](../study/{quote(target)}#L{start})"
        rows.append((paper["name"], line, left, right, b["kind"] == "file"))
    require(rows, "No paper links found")
    count = sum(row[-1] for row in rows)
    lines = ["# From paper sections to Python", "",
             f"{len(rows)} curated links · {count} files · {len(rows)-count} individual definitions", "",
             "Choose the left link for the paper and the right link for its implementation. "
             "These are reading recommendations. Following one does not establish that a claim is correct. "
             "Papers without direct code links are omitted.", "",
             "[How the links work](PAPERS_TO_CODE.md) · [Open X-Ray](https://corellialab.github.io/proxima/)", ""]
    for paper in dict.fromkeys(row[0] for row in rows):
        lines += ["## " + paper, "", "| Section | Python source |", "| --- | --- |"]
        for title, _, left, right, _ in sorted(rows):
            if title == paper:
                lines.append(f"| {left} | {right} |")
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = render()
    if args.check:
        require(OUTPUT.read_text(encoding="utf8") == result, "Index changed. Regenerate and review it.")
        print("Embedded sources, link endpoints and index match.")
    else:
        OUTPUT.write_text(result, encoding="utf8")
