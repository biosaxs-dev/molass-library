"""
The task index of the public API (molass-library#490): generated from the docstrings, searched with ``molass.api.find``.

Adding a public function or method of the indexed areas needs a docstring with a summary line and a ``Use when:`` line (a task phrase);
the names that had none when the check was introduced are in ``api_index_baseline.json``. After a change of a docstring run
``python -m molass.api.build`` and commit ``molass/api_index.json`` and ``molass/API_INDEX.md``.
"""
import json
import os
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.api import build, find, load_index

HERE = os.path.dirname(os.path.abspath(__file__))


def test_the_index_is_up_to_date():
    assert build.main(["--check"]) == 0, "docstrings changed: run `python -m molass.api.build` and commit api_index.json and API_INDEX.md"


def test_a_new_public_name_has_a_summary_and_a_use_when_line():
    with open(os.path.join(HERE, "api_index_baseline.json"), encoding="utf-8") as fh:
        baseline = set(json.load(fh))
    index = build.build_index()
    missing = [name for name in build.baseline_names(index) if name not in baseline]
    assert not missing, ("add a docstring with a summary line and a `Use when: <task phrase>` line to: " + ", ".join(missing[:10])
                         + " (then `python -m molass.api.build`)")


@pytest.mark.parametrize("query, expected", [
    ("frame window of a component", ["Decomposition.get_component_windows"]),
    ("is rank 2 justified", ["Decomposition.second_direction_report", "Decomposition.recommend_ranks", "Decomposition.rank2_report"]),
    ("known truth simulation", ["simulate_ssd", "interparticle_frames", "sedlak_sigma"]),
    ("Guinier window of a component", ["Decomposition.get_rg_info"]),
    ("Rg inflation", ["Decomposition.second_direction_report"]),
    ("composition change Rg inflation", ["Decomposition.composition_change_report"]),
    ("Rg too large", ["Decomposition.second_direction_report"]),
])
def test_the_task_phrase_finds_the_entries(query, expected):
    hits = [e["name"] for e in find(query)]
    assert all(name in hits for name in expected), f"{query!r} gave {hits}"


def test_the_window_query_gives_get_component_windows_first():
    assert find("frame window of a component")[0]["name"] == "Decomposition.get_component_windows"


def test_find_returns_printable_hits_and_nothing_for_nonsense():
    hits = find("frame window of a component", n=2)
    assert len(hits) == 2 and "get_component_windows" in str(hits[0])
    assert "Use when:" in str(hits)
    assert not find("qqqqzzzz")


def test_the_index_file_is_what_find_reads():
    with open(build.INDEX_PATH, encoding="utf-8") as fh:
        data = json.load(fh)
    assert len(load_index()) == len(data["entries"]) > 500
