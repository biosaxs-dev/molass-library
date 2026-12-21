"""
Build the task index of the public API from the docstrings (molass-library#490).

The source of truth is the docstring of each public function or method: its summary line, an optional ``Use when:`` line (a task phrase),
the ``See also`` block (#488) and the issue numbers named in its first paragraph. The sources are parsed with :mod:`ast`, so the build
imports nothing (no optional heavy dependency is needed) and it does not depend on what is installed.

``python -m molass.api.build`` rewrites ``molass/api_index.json`` and ``molass/API_INDEX.md``; ``--check`` only compares (exit code 1
when either is stale), which is what the test of the index does.
"""
import ast
import json
import os
import re
import sys
import warnings

PACKAGE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))     # .../molass
INDEX_PATH = os.path.join(PACKAGE_DIR, "api_index.json")
MARKDOWN_PATH = os.path.join(PACKAGE_DIR, "API_INDEX.md")
BASELINE_PATH = os.path.join(os.path.dirname(PACKAGE_DIR), "tests", "generic", "005_api", "api_index_baseline.json")

# subpackages of the public API that are indexed (plus the functions of ``molass/__init__.py``)
PUBLIC_AREAS = ("DataObjects", "LowRank", "Decompose", "Diagnostics", "Guinier", "SAXS", "Testing", "Rigorous")

SUMMARY_MAX = 170
_USE_WHEN = re.compile(r"^\s*Use when:\s*(.*\S)\s*$")
_SECTION_RULE = re.compile(r"^\s*-{3,}\s*$")
_ISSUE = re.compile(r"#(\d+)")


def _summary(doc):
    paragraph = doc.strip().split("\n\n")[0]
    text = " ".join(line.strip() for line in paragraph.splitlines())
    if len(text) > SUMMARY_MAX:
        cut = text.rfind(". ", 0, SUMMARY_MAX)
        text = text[:cut + 1] if cut > 40 else text[:SUMMARY_MAX].rsplit(" ", 1)[0] + " ..."
    return text


def _use_when(lines):
    for k, line in enumerate(lines):
        m = _USE_WHEN.match(line)
        if m:
            parts = [m.group(1)]
            for follow in lines[k + 1:]:
                if not follow.strip() or _SECTION_RULE.match(follow) or not follow.startswith((" ", "\t")):
                    break
                parts.append(follow.strip())
            return " ".join(parts)
    return ""


def _see_also(lines):
    names = []
    for k, line in enumerate(lines[:-1]):
        if line.strip().lower() == "see also" and _SECTION_RULE.match(lines[k + 1]):
            for follow in lines[k + 2:]:
                if not follow.strip():
                    break
                m = re.match(r"^(\w[\w.]*)\s*(:|$)", follow)
                if m:
                    names.append(m.group(1))
            break
    return names


def _signature(node):
    if isinstance(node, ast.ClassDef):
        inits = [m for m in node.body if isinstance(m, ast.FunctionDef) and m.name == "__init__"]
        return _signature(inits[0]) if inits else ""
    args = ast.unparse(node.args)
    for first in ("self, ", "cls, "):
        if args.startswith(first):
            return args[len(first):]
    return "" if args in ("self", "cls") else args


def _entry(module, qualname, node, kind):
    doc = ast.get_docstring(node, clean=True)
    if not doc:
        return None
    lines = doc.splitlines()
    first_paragraph = doc.strip().split("\n\n")[0]
    return dict(name=qualname, module=module, kind=kind, signature=_signature(node), summary=_summary(doc),
                use_when=_use_when(lines), see_also=_see_also(lines),
                issues=sorted({int(n) for n in _ISSUE.findall(first_paragraph)}))


def _is_public(name):
    return not name.startswith("_")


def _kind(node):
    decorators = {ast.unparse(d) for d in node.decorator_list}
    return "property" if "property" in decorators else "function"


def entries_of_module(module, path):
    with open(path, encoding="utf-8") as fh:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SyntaxWarning)       # invalid escapes of old sources are not the index's business
            tree = ast.parse(fh.read(), filename=path)
    entries, undocumented = [], []

    def add(qualname, node, kind):
        entry = _entry(module, qualname, node, kind)
        if entry is None:
            undocumented.append(f"{module}.{qualname}")
        else:
            entries.append(entry)

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and _is_public(node.name):
            add(node.name, node, "function")
        elif isinstance(node, ast.ClassDef) and _is_public(node.name):
            add(node.name, node, "class")
            for member in node.body:
                if isinstance(member, (ast.FunctionDef, ast.AsyncFunctionDef)) and _is_public(member.name):
                    add(f"{node.name}.{member.name}", member, _kind(member))
    return entries, undocumented


def _module_files():
    yield "molass", os.path.join(PACKAGE_DIR, "__init__.py")
    for area in PUBLIC_AREAS:
        root = os.path.join(PACKAGE_DIR, area)
        for folder, dirs, files in os.walk(root):
            dirs[:] = sorted(d for d in dirs if _is_public(d) and d != "tests")
            for fname in sorted(files):
                if not fname.endswith(".py") or (fname.startswith("_") and fname != "__init__.py"):
                    continue
                rel = os.path.relpath(os.path.join(folder, fname), PACKAGE_DIR)[:-3].replace(os.sep, ".")
                module = "molass." + (rel[:-len(".__init__")] if rel.endswith(".__init__") else rel)
                yield module, os.path.join(folder, fname)


def build_index():
    """The index as a dict: ``entries`` (sorted by module, then source order) and ``undocumented`` (the public names without a docstring, which are not entries)."""
    entries, undocumented = [], []
    for module, path in _module_files():
        found, missing = entries_of_module(module, path)
        entries.extend(found)
        undocumented.extend(missing)
    return dict(entries=entries, undocumented=undocumented)


def baseline_names(index):
    """The public names that had neither a summary nor a ``Use when:`` line when the check was introduced (``BASELINE_PATH``)."""
    return sorted(index["undocumented"] + [f"{e['module']}.{e['name']}" for e in index["entries"] if not e["use_when"]])


def index_text(index):
    return json.dumps(index, indent=1, ensure_ascii=False) + "\n"


def area_of(entry):
    parts = entry["module"].split(".")
    return ".".join(parts[:2])


def markdown_text(index):
    """``API_INDEX.md``: the entries that have a ``Use when:`` line, by area. The other public names are found with ``molass.api.find``."""
    entries = index["entries"]
    with_use = [e for e in entries if e["use_when"]]
    lines = ["# molass API index (generated)", "",
             "Generated from the docstrings (`Use when:` lines) by `python -m molass.api.build`: do not edit. "
             f"{len(with_use)} of {len(entries)} documented public names have a `Use when:` line and are listed here; "
             "search all of them with `molass.api.find(\"what you want to do\")` or `python -m molass.api \"what you want to do\"`.", ""]
    areas = {}
    for e in with_use:
        areas.setdefault(area_of(e), []).append(e)
    for area in sorted(areas):
        lines += [f"## {area}", ""]
        for e in areas[area]:
            call = e["name"] if e["kind"] == "property" else f"{e['name']}({e['signature']})"
            issue = " (" + ", ".join(f"#{n}" for n in e["issues"][:2]) + ")" if e["issues"] else ""
            see = f" See also: {', '.join(e['see_also'])}." if e["see_also"] else ""
            lines.append(f"- **{e['use_when']}**{issue}: `{call}` in `{e['module']}`. {e['summary']}{see}")
        lines.append("")
    return "\n".join(lines)


def _read(path):
    try:
        with open(path, encoding="utf-8", newline="") as fh:
            return fh.read()
    except OSError:
        return None


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    index = build_index()
    texts = {INDEX_PATH: index_text(index), MARKDOWN_PATH: markdown_text(index)}
    stale = [p for p, text in texts.items() if (_read(p) or "").replace("\r\n", "\n") != text]
    if "--check" in argv:
        for p in stale:
            print(f"stale: {p} (run python -m molass.api.build)")
        return 1 if stale else 0
    if "--write-baseline" in argv:
        # run once when the check is introduced: later runs must not hide a new name without a Use when line
        with open(BASELINE_PATH, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(baseline_names(index), indent=0) + "\n")
        print(f"wrote {BASELINE_PATH}")
        return 0
    for p, text in texts.items():
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    n = len(index["entries"])
    print(f"{n} entries ({sum(1 for e in index['entries'] if e['use_when'])} with Use when, {len(index['undocumented'])} public names without a docstring skipped)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
