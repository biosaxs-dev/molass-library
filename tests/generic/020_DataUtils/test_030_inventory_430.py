"""DataUtils.inventory() and the walk_folders fixes (molass-library#430)."""
import os

import pytest

from molass.DataUtils import inventory, DEFAULT_EXCLUDE
from molass.DataUtils.FolderWalker import walk_folders, default_filter


def _fill(folder, n_dat, uv=False):
    folder.mkdir(parents=True)
    for i in range(n_dat):
        (folder / f"f_{i:05d}.dat").write_text("x")
    if uv:
        (folder / "SAMPLE_UV280_01.txt").write_text("x")


@pytest.fixture(scope="module")
def data_root(tmp_path_factory):
    root = tmp_path_factory.mktemp("data_root")
    _fill(root / "20230101", 100, uv=True)                      # a measurement with a UV file
    _fill(root / "sub" / "20230202", 95)                        # nested, no UV file
    _fill(root / "20230303" / "analysis-000", 100)              # an analysis output
    _fill(root / "20230404-stain", 100)                         # a copy
    _fill(root / "20230505", 20)                                # too few frames
    _fill(root / "tiny", 5)                                     # below the candidate rule: not listed
    _fill(root / "20230606_micro", 100)                         # excluded by walk_folders' default_filter
    _fill(root / "a" / "b" / "c" / "d" / "e" / "20230707", 100) # deeper than depth=4: not listed
    return root


def test_inventory_rows_and_reasons(data_root):
    rows = inventory(str(data_root))
    by_id = {r["id"]: r for r in rows}
    assert "tiny" not in by_id and not any("20230707" in i for i in by_id)
    kept = [r for r in rows if r["excluded_reason"] is None]
    assert sorted(r["id"] for r in kept) == ["20230101", "20230606_micro", "sub__20230202"]
    assert by_id["20230101"]["n_frames"] == 100 and by_id["20230101"]["has_uv"]
    assert not by_id["sub__20230202"]["has_uv"]
    assert by_id["20230303__analysis-000"]["excluded_reason"] == "name contains 'analysis'"
    assert by_id["20230404-stain"]["excluded_reason"] == "name contains '-stain'"
    assert by_id["20230505"]["excluded_reason"] == "only 20 .dat files (< 90)"
    assert all(os.path.isabs(r["folder"]) for r in rows)
    assert [r["id"] for r in rows] == sorted(r["id"] for r in rows)


def test_inventory_parameters(data_root):
    assert all(r["excluded_reason"] is None or "only" in r["excluded_reason"]
               for r in inventory(str(data_root), exclude=()))
    rows = inventory(str(data_root), min_frames=10)
    assert {r["id"]: r["excluded_reason"] for r in rows}["20230505"] is None
    assert all(r["id"].count("__") == 0 for r in inventory(str(data_root), depth=1))
    assert "-skip" in DEFAULT_EXCLUDE


def test_default_filter_excludes_micro_folders():
    assert not default_filter(r"D:\Data\20230606_micro")        # excluded, as the docstring says
    assert default_filter(r"D:\Data\20230101")


def test_walk_folders_rejects_and_passes_the_filter_on(data_root):
    found = sorted(os.path.basename(f) for f in walk_folders(str(data_root)))
    assert "20230606_micro" not in found                        # the filter is passed on in the recursion
    assert {"20230101", "20230202", "20230505", "analysis-000"} <= set(found)
    assert list(walk_folders(str(data_root / "20230606_micro"))) == []      # a rejected root yields nothing
    no_sub = list(walk_folders(str(data_root), filter=lambda f: "sub" not in os.path.basename(f)))
    assert not any(os.path.basename(f) == "20230202" for f in no_sub)
