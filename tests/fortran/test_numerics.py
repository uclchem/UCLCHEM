import numpy as np
import pytest
import uclchemwrap

is_equal_data = [
    (0.3, 0.3, None, True),
    (0.3, 0.1 + 0.2, 1e-10, True),
    (0.3, 0.1 + 0.2, 0, False),
]


@pytest.mark.parametrize(("a", "b", "atol", "expected"), is_equal_data)
def test_is_equal(a, b, atol, expected):
    assert bool(uclchemwrap.numerics.is_equal(a, b, atol=atol)) == expected


def test_evaluate_polynomial():
    rng = np.random.default_rng()
    for size in range(1, 10):
        coeffs = rng.random(size)
        x = rng.random()
        y_horner = uclchemwrap.numerics.evaluate_polynomial(coeffs, x)
        y = np.polynomial.Polynomial(coeffs)(x)

        assert np.isclose(y_horner, y, atol=1e-12, rtol=1e-10)


def test_linear_interp():
    rng = np.random.default_rng()
    x0, x1 = rng.random(2)
    x0, x1 = min(x0, x1), max(x0, x1)
    y0, y1 = rng.random(2)

    x = rng.uniform(x0, x1)

    y = uclchemwrap.numerics.linear_interp(x, y0, y1, x0, x1)
    y_np = np.interp(x, [x0, x1], [y0, y1])
    assert y == pytest.approx(y_np)

    y = uclchemwrap.numerics.linear_interp(x, y0, y1, 0, 1)
    y_np = np.interp(x, [0, 1], [y0, y1])
    assert y == pytest.approx(y_np)


def test_integrate_trapezoid():
    rng = np.random.default_rng()
    for size in range(2, 10):
        x, y = np.split(rng.random((2, size)), 2)
        x = np.sort(x)
        integral = uclchemwrap.numerics.integrate_trapezoid(x, y)

        assert np.isclose(integral, np.trapezoid(y, x))


def test_logspace():
    rng = np.random.default_rng()
    for size in range(2, 10):
        start, stop = rng.random(2)
        x = uclchemwrap.numerics.logspace(start, stop, size)

        assert np.allclose(x, np.logspace(start, stop, num=size))


def test_pair_insertion_sort():
    rng = np.random.default_rng()
    for size in range(2, 10):
        x = rng.random(size)
        x_original = x.copy()
        uclchemwrap.numerics.pair_insertion_sort(x)

        x_sort = np.sort(x_original)
        assert np.all(x == x_sort)


def test_pair_insertion_sort_with_perm():
    rng = np.random.default_rng()
    for size in range(2, 10):
        x = rng.random(size)
        x_original = x.copy()

        perms = uclchemwrap.numerics.pair_insertion_sort_with_perm(x)

        x_argsort = np.argsort(x_original)
        x_sort = np.sort(x_original)

        assert np.all(x == x_sort)
        assert np.all(perms == x_argsort + 1)


def test_smooth_max_real_scale_invariant():
    rng = np.random.default_rng()
    x = rng.random(2)
    results = []
    for order_of_magnitude in [-10, -5, 0, 5, 10]:
        smooth_max = uclchemwrap.numerics.smooth_max_two_real(
            x[0] * 10**order_of_magnitude, x[1] * 10**order_of_magnitude
        )
        results.append(smooth_max / 10**order_of_magnitude)
    assert np.allclose(results, results[0])


def test_smooth_max_array_scale_invariant():
    rng = np.random.default_rng()
    x = rng.random(5)
    results = []
    for order_of_magnitude in [-10, -5, 0, 5, 10]:
        smooth_max = uclchemwrap.numerics.smooth_max_real_1d_array(
            x * 10**order_of_magnitude
        )
        results.append(smooth_max / 10**order_of_magnitude)
    assert np.allclose(results, results[0])


def test_both_smooth_max_give_same_result():
    rng = np.random.default_rng()
    for _ in range(10):
        x = rng.random(2)
        smooth_max_from_real = uclchemwrap.numerics.smooth_max_two_real(x[0], x[1])
        smooth_max_from_array = uclchemwrap.numerics.smooth_max_real_1d_array(
            [x[0], x[1]]
        )
        assert smooth_max_from_array == pytest.approx(smooth_max_from_real)
