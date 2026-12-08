"""molass-library#256: a bar in a real notebook kernel is saved as its finished text (not in the fast subset: it starts a kernel)."""
import os
import subprocess
import sys

import pytest


def test_a_saved_notebook_shows_the_finished_bar(tmp_path):
    """Run a notebook with a bar in a real kernel and read the saved output (no frozen first frame)."""
    nbformat = pytest.importorskip("nbformat")
    pytest.importorskip("nbconvert")
    pytest.importorskip("ipykernel")
    nb = nbformat.v4.new_notebook()
    nb.cells = [nbformat.v4.new_code_cell(
        "import time\nfrom molass.Global.Tqdm import tqdm\nfor _ in tqdm(range(30), desc='work'):\n    time.sleep(0.05)\nprint('after')")]
    path = tmp_path / "bar.ipynb"
    nbformat.write(nb, str(path))
    env = dict(os.environ, MOLASS_PROGRESS="1")
    done = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                           "--ExecutePreprocessor.timeout=180", str(path)], capture_output=True, text=True, env=env, cwd=str(tmp_path))
    assert done.returncode == 0, done.stderr[-800:]
    outputs = nbformat.read(str(path), as_version=4).cells[0].outputs
    text = "".join("".join(o.get("text", "")) for o in outputs if o.output_type == "stream")
    assert "30/30" in text and "100%" in text and "after" in text
    assert not any("widget-view" in " ".join(o.get("data", {})) for o in outputs if o.output_type == "display_data")
