#!/usr/bin/env python3
"""Writes the licence texts of every package linked into the programs for a target.

    .github/scripts/licences.py x86_64-unknown-linux-gnu THIRD-PARTY-LICENSES.txt

Fails when a package has no text or a licence that ALLOWED lacks.
"""

import json
import re
import subprocess
import sys
from collections import defaultdict
from fnmatch import fnmatch
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEXTS = ROOT / ".github/licences"

ALLOWED = {
    "0BSD", "Apache-2.0", "BSD-2-Clause", "BSD-3-Clause", "BSL-1.0", "CC-BY-4.0", "ISC", "MIT",
    "MIT-0", "OFL-1.1", "Ubuntu-font-1.0", "Unicode-3.0", "Unlicense", "Zlib",
}  # fmt: skip

# Packages without a text of their own at the top. The first pattern that fits counts.
SUPPLIED = [
    ("accesskit_winit", [ROOT / "LICENSE-APACHE", TEXTS / "accesskit.txt"]),
    ("accesskit*", [TEXTS / "accesskit.txt"]),
    ("clipboard-win", [TEXTS / "clipboard-win.txt"]),
    ("enum-map*", [TEXTS / "enum-map.txt"]),
    ("moyo", [TEXTS / "moyo.txt"]),
    ("profiling", [TEXTS / "profiling.txt"]),
    ("rsplot", [TEXTS / "rsplot.txt"]),
    ("spirv", [ROOT / "LICENSE-APACHE"]),
    *((name, [TEXTS / "mimalloc.txt"]) for name in ("mimalloc", "libmimalloc-sys")),
    *((name, [TEXTS / "objc2.txt"]) for name in ("block2", "dispatch*", "objc-sys", "objc2*")),
    *((name, [TEXTS / "egui.txt"]) for name in ("ecolor", "eframe", "egui*", "emath", "epaint*")),
]

# `epaint_default_fonts` has the texts of its fonts beside them.
TEXT_NAME = re.compile(
    r"(.*(licen[cs]e|copying|copyright|unlicense|notice).*|ofl|ufl|hack-regular)(\.txt|\.md)?", re.I
)
NOT_LINKED = {"tests", "test", "examples", "benches", "doc", "docs"}


def packages(target):
    metadata = json.loads(
        subprocess.check_output(
            ["cargo", "metadata", "--locked", "--features", "gui", "--format-version", "1"]
            + ["--filter-platform", target],
            cwd=ROOT,
        )
    )
    known = {package["id"]: package for package in metadata["packages"]}
    nodes = {node["id"]: node for node in metadata["resolve"]["nodes"]}
    todo = [i for i, p in known.items() if p["name"] == "braggfit"]
    seen = set()
    while todo:
        package = todo.pop()
        if package not in seen:
            seen.add(package)
            todo += [
                dep["pkg"]
                for dep in nodes[package]["deps"]
                if any(kind["kind"] is None for kind in dep["dep_kinds"])
            ]
    linked = [known[i] for i in seen if known[i]["source"]]
    return sorted(linked, key=lambda p: (p["name"], p["version"]))


def allowed(expression):
    """Whether one of the ways that an SPDX expression leaves is within ALLOWED."""
    # An exception (WITH) only adds rights.
    plain = re.sub(r"\bWITH\s+[\w.-]+", "", (expression or "").replace("/", " OR "))
    words = re.findall(r"[()]|[\w.+-]+", plain)
    terms = []
    for word in words:
        if word in ("AND", "OR"):
            terms.append(word.lower())
        elif word in "()":
            terms.append(word)
        else:
            terms.append(str(word in ALLOWED))
    return bool(terms) and eval(" ".join(terms), {"__builtins__": {}})


def texts(package):
    folder = Path(package["manifest_path"]).parent
    own = sorted(
        path
        for path in folder.rglob("*")
        if path.is_file()
        and TEXT_NAME.fullmatch(path.name)
        and not NOT_LINKED & set(path.relative_to(folder).parts[:-1])
    )
    if not any(path.parent == folder for path in own):
        own += next((files for name, files in SUPPLIED if fnmatch(package["name"], name)), [])
        if not any(path.parent in (folder, TEXTS, ROOT) for path in own):
            return []
    return [path.read_text(encoding="utf-8", errors="replace").strip() for path in own]


def main():
    target, out = sys.argv[1:]
    wrong = []
    users = defaultdict(list)
    linked = packages(target)
    for package in linked:
        name = f"{package['name']} {package['version']}"
        if not allowed(package["license"]):
            wrong.append(f"{name}: the licence {package['license']!r} is not in ALLOWED")
        found = texts(package)
        if not found:
            wrong.append(f"{name}: no licence text; add one to .github/licences and SUPPLIED")
        for text in dict.fromkeys(found):
            users[re.sub(r"\s+", " ", text), text].append(name)
    if wrong:
        sys.exit("\n".join(wrong))

    merged = defaultdict(list)
    first = {}
    for (key, text), names in users.items():
        first.setdefault(key, text)
        merged[key] += names
    rule = "=" * 80
    with open(out, "w", encoding="utf-8", newline="\n") as file:
        file.write(f"The packages linked into BraggFit for {target}, and their licences.\n\n")
        for package in linked:
            file.write(f"{package['name']} {package['version']}: {package['license']}\n")
        for key, names in merged.items():
            file.write(f"\n{rule}\n{', '.join(names)}\n{rule}\n\n{first[key]}\n")
    print(f"{target}: {len(linked)} packages, {len(merged)} texts")


main()
