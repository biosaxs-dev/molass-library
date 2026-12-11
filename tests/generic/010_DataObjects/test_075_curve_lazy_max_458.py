"""Curve.max_i / max_x / max_y are computed on first access (#458); they were None until get_max_y() had run (#452)."""
import numpy as np
from molass.DataObjects.Curve import Curve


def make():
    x = np.arange(10.0)
    y = np.array([0, 1, 2, 5, 9, 4, 3, 2, 1, 0], dtype=float)
    return Curve(x, y)


def test_max_attributes_are_available_without_a_prior_get():
    c = make()
    assert c.max_y == 9.0 and c.max_x == 4.0 and c.max_i == 4


def test_getters_and_attributes_agree_and_assignment_still_works():
    c = make()
    assert c.get_max_xy() == (c.max_x, c.max_y)
    c.max_y = 1.5
    assert c.get_max_y() == 1.5


def test_subclass_without_super_init_is_lazy_too():
    class Sub(Curve):
        def __init__(self, x, y):
            self.x, self.y = x, y

    c = Sub(np.arange(3.0), np.array([1.0, 3.0, 2.0]))
    assert c.max_y == 3.0
