"""
Find a public function by the task, not by the name (molass-library#490).

>>> import molass.api
>>> molass.api.find("frame window of a component")      # doctest: +SKIP

The same from a shell: ``python -m molass.api "frame window of a component"``. The index (``molass/api_index.json``) is generated from the docstrings by
``python -m molass.api.build``; ``molass/API_INDEX.md`` is the same index as one markdown file for the instructions of an AI agent. An entry is as good as its
``Use when:`` line (a task phrase in the docstring); the others are found by name, summary and ``See also``.
"""
import json
import math
import os
import re

_INDEX_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "api_index.json")
_STOP = frozenset("a an the of is are to for in on and or how do does i what which with by it be you your need my this that from can use when".split())
_WEIGHTS = dict(use_when=3.0, name=2.0, summary=1.0, see_also=0.5)
_cache = {}


_SUFFIXES = ("ations", "ation", "ated", "ates", "ate", "ings", "ing", "ions", "ion", "ed", "es", "s")


def _stem(word):
    for suffix in _SUFFIXES:
        if word.endswith(suffix) and len(word) - len(suffix) >= 4 and not word.endswith("ss"):
            word = word[:-len(suffix)]
            break
    return word[:-1] if len(word) > 4 and word.endswith("e") else word


def _tokens(text):
    words = re.findall(r"[A-Za-z]+|\d+", re.sub(r"([a-z])([A-Z])", r"\1 \2", text.replace("_", " ")))
    return [_stem(w.lower()) for w in words if w.lower() not in _STOP]


def load_index():
    """The entries of ``api_index.json`` (a list of dicts: ``name``, ``module``, ``kind``, ``signature``, ``summary``, ``use_when``, ``see_also``, ``issues``)."""
    if "entries" not in _cache:
        with open(_INDEX_PATH, encoding="utf-8") as fh:
            entries = json.load(fh)["entries"]
        fields = []
        for e in entries:
            fields.append({field: set(_tokens(" ".join(e[field]) if field == "see_also" else e[field])) for field in _WEIGHTS})
        df = {}
        for f in fields:
            for tok in set().union(*f.values()):
                df[tok] = df.get(tok, 0) + 1
        _cache.update(entries=entries, fields=fields, df=df)
    return _cache["entries"]


class ApiHits(list):
    """The best entries of :func:`find`, best first; ``print()`` / ``repr`` shows the signature, the summary and the ``Use when:`` line of each."""

    def __str__(self):
        if not self:
            return "no match: try other words, or read API_INDEX.md"
        lines = []
        for e in self:
            lines.append(f"{e['module']}.{e['name']}" if e["kind"] == "property" else f"{e['module']}.{e['name']}({e['signature']})")
            lines.append(f"    {e['summary']}")
            if e["use_when"]:
                lines.append(f"    Use when: {e['use_when']}")
            if e["see_also"]:
                lines.append(f"    See also: {', '.join(e['see_also'])}")
        return "\n".join(lines)

    __repr__ = __str__


def find(query, n=5):
    """Search the index for ``query`` (words of the task, for example ``"is rank 2 justified"``) and return the best ``n`` entries, best first.

    Plain keyword scoring: a word counts more when it is rare in the index and when it is in the ``Use when:`` line (3) or the name (2) rather than the summary (1)
    or the ``See also`` names (0.5); words of the query that are in the entry all add up. ``print(molass.api.find(...))`` shows them.

    Returns
    -------
    ApiHits
        A list of the entries (dicts); ``str()`` is the text for a person.
    """
    entries = load_index()
    fields, df = _cache["fields"], _cache["df"]
    words = list(dict.fromkeys(_tokens(query)))
    total = len(entries)
    scored = []
    for k, (e, f) in enumerate(zip(entries, fields)):
        score = 0.0
        for w in words:
            if w in df:
                idf = math.log(1 + total / df[w])
                score += idf * max((weight for field, weight in _WEIGHTS.items() if w in f[field]), default=0.0)
        if score > 0:
            scored.append((score, -k, e))
    scored.sort(key=lambda t: (t[0], t[1]), reverse=True)
    return ApiHits(e for _, _, e in scored[:n])
