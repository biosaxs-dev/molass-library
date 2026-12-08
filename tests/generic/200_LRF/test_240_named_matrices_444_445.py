"""get_xr_matrices() / get_uv_matrices() return namedtuples (molass-library#444) and the docstring says where the frame numbers are (#445). Simulated data; no local data."""
import numpy as np
import pytest


@pytest.fixture(scope="module")
def decomp():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    return simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])


def test_get_xr_matrices_is_a_namedtuple_that_still_unpacks_and_indexes(decomp):
    res = decomp.get_xr_matrices()
    assert type(res).__name__ == "XrMatrices" and res._fields == ("M", "C", "P", "Pe")
    M, C, P, Pe = res                                    # unpacking as before
    assert res[1] is res.C and res[2] is res.P           # positional use as before, and by name
    assert M.shape == (len(decomp.xr.qv), len(decomp.xr.jv))
    assert C.shape == (1, len(decomp.xr.jv)) and P.shape == (len(decomp.xr.qv), 1) and Pe.shape == P.shape
    assert isinstance(res, tuple) and len(res) == 4
    assert np.array_equal(decomp.get_xr_matrices().P, P)


def test_the_ranks_branch_returns_the_same_type_with_copies(decomp):
    res = decomp.get_xr_matrices(ranks=[1])
    assert type(res).__name__ == "XrMatrices"
    again = decomp.get_xr_matrices(ranks=[1])
    assert np.array_equal(res.P, again.P) and res.P is not again.P       # cached per rank vector, but the arrays are copies


def test_get_uv_matrices_is_a_namedtuple_too(decomp):
    res = decomp.get_uv_matrices()
    assert type(res).__name__ == "UvMatrices" and res._fields == ("M", "C", "P", "Pe")
    M, C, P, Pe = res
    assert res.C is C and res.P is P


def test_the_docstring_names_the_frame_numbers_and_the_field_order(decomp):
    doc = decomp.get_xr_matrices.__doc__
    assert "decomp.xr.jv" in doc and "decomp.xr.qv" in doc                # #445: next to each other
    assert "C before P" in doc and "get_xr_matrices().P" in doc          # #444
    assert decomp.xr.jv.shape == (decomp.xr.M.shape[1],)                  # what the docstring claims
