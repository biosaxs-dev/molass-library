"""molass-library#256: in a Jupyter kernel the bars are text bars in the stdout stream, whose last state survives in the saved notebook."""
import io

import pytest

import molass.Global.Tqdm as T


def test_in_a_kernel_the_bar_is_a_text_bar_that_ends_in_its_last_state(monkeypatch):
    monkeypatch.setattr(T, "_in_jupyter_kernel", lambda: True)
    monkeypatch.delenv("MOLASS_PROGRESS_STYLE", raising=False)
    stream = io.StringIO()
    bar = T.tqdm(range(5), file=stream, disable=False)
    assert isinstance(bar, T._text_tqdm) and not hasattr(bar, "container")          # no ipywidgets container
    assert list(bar) == list(range(5))
    assert "5/5" in stream.getvalue() and "100%" in stream.getvalue()
    assert bar.mininterval == 1.0


def test_the_widget_style_can_be_asked_for_and_a_terminal_is_unchanged(monkeypatch):
    monkeypatch.setattr(T, "_in_jupyter_kernel", lambda: True)
    monkeypatch.setenv("MOLASS_PROGRESS_STYLE", "widget")
    assert T._widget_style() and not isinstance(T.tqdm(range(2), file=io.StringIO(), disable=True), type(None))
    monkeypatch.setattr(T, "_in_jupyter_kernel", lambda: False)
    monkeypatch.delenv("MOLASS_PROGRESS_STYLE", raising=False)
    bar = T.tqdm(range(2), file=io.StringIO(), disable=False)
    assert bar.mininterval == 0.1                                                  # the default of tqdm: not touched
