"""load_analysis() says that it is a long call and reports its stages (molass-library#446). The rebuild is replaced by a fake: no data, no rebuild."""
import pytest

import molass
from molass.Rigorous import AnalysisFolder, RecipeRunner


class Stop(Exception):
    pass


@pytest.fixture(autouse=True)
def restore_progress():
    yield
    molass.set_progress(None)


def _patch_rebuild(monkeypatch, seen):
    def fake_rebuild(folder, in_folder=None, debug=False, progress_cb=None):
        seen['cb'] = progress_cb
        if progress_cb is not None:
            progress_cb("Loading the data", 0.0)
            progress_cb("Quick decomposition", 0.5)
            progress_cb("Done", 1.0)
        raise Stop

    monkeypatch.setattr(RecipeRunner, "rebuild_decomposition_from_recipe", fake_rebuild)


def test_the_first_line_says_that_the_call_is_long_and_the_stages_follow(tmp_path, monkeypatch, capsys):
    seen = {}
    _patch_rebuild(monkeypatch, seen)
    molass.set_progress(None)                     # the default, and the captured output is not a terminal
    with pytest.raises(Stop):
        molass.load_analysis(str(tmp_path))
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].startswith("load_analysis: rebuilding the decomposition from recipe.json; this is a long call")
    assert "light=True" in lines[0] and "set_progress(False)" in lines[0]
    assert [l.split(" (")[0] for l in lines[1:]] == ["load_analysis: Loading the data", "load_analysis: Quick decomposition",
                                                      "load_analysis: rebuilt the decomposition"]
    assert all(l.endswith(" s)") for l in lines[1:])


def test_set_progress_false_silences_the_notices(tmp_path, monkeypatch, capsys):
    seen = {}
    _patch_rebuild(monkeypatch, seen)
    molass.set_progress(False)
    with pytest.raises(Stop):
        molass.load_analysis(str(tmp_path))
    assert capsys.readouterr().out == ""
    assert seen['cb'] is None                     # nothing is reported to anybody


def test_a_progress_callback_of_the_caller_gets_the_stages_and_nothing_is_printed(tmp_path, monkeypatch, capsys):
    seen, calls = {}, []
    _patch_rebuild(monkeypatch, seen)

    def cb(stage, fraction):
        calls.append(stage)

    with pytest.raises(Stop):
        molass.load_analysis(str(tmp_path), progress_cb=cb)
    assert seen['cb'] is cb and calls == ["Loading the data", "Quick decomposition", "Done"]
    assert capsys.readouterr().out == ""


def test_the_notices_follow_the_progress_setting_not_the_terminal():
    from molass.Global.Tqdm import notices_enabled
    molass.set_progress(None)
    assert notices_enabled()                      # default: on, whatever the output is
    molass.set_progress(True)
    assert notices_enabled()
    molass.set_progress(False)
    assert not notices_enabled()


def test_the_docstring_states_the_duration_the_notices_and_the_poor_fit_warning():
    doc = AnalysisFolder.load_analysis.__doc__
    assert "tens of seconds to minutes" in doc and "set_progress(False)" in doc and "starting decomposition" in doc
    assert "light=True" in doc
