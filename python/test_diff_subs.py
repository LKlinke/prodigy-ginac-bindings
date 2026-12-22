# Dist.diff and Dist.subs: what Prodigy's ratio operator (x*d/dx) and unif(0, n) (I(n*x)) need besides the integral
import pytest

import prodigy_ginac as pg


def test_diff():
    d = pg.Dist("p/(1-(1-p)*n*x)", "p")
    assert d.diff("x") == pg.Dist("p*(1-p)*n/(1-(1-p)*n*x)^2", "p")
    assert d.diff("p") == pg.Dist("(1-n*x)/(1-(1-p)*n*x)^2", "p")
    assert d.diff("y") == pg.Dist("0")
    assert pg.Dist("exp(k-1)*log(1-k)").diff("k") == pg.Dist("exp(k-1)*log(1-k)-exp(k-1)/(1-k)")
    for no_name in ("2*x", "Pi"):
        with pytest.raises(ValueError):
            d.diff(no_name)


def test_subs():
    d = pg.Dist("log(2)-log(2-n)")
    assert d.subs("n", "n*x") == pg.Dist("log(2)-log(2-n*x)")
    assert d.subs("n", "0") == pg.Dist("0")
    assert d.subs("y", "x") == d
    parametric = pg.Dist("p/(1-(1-p)*n)", "p")
    assert parametric.subs("p", "1/2") == pg.Dist("1/(2-n)")
    # a new name is a variable, a known parameter stays one
    substituted = parametric.subs("n", "n*z*p")
    assert substituted.is_known_as_var("z") and substituted.is_known_as_param("p")


def test_uniform_up_to_an_unbounded_bound():
    # x = unif(0, n) after n = geometric(1/2): F = (I(n) - I(n*x))/(n*(1 - x)) with I the integral of G = 1/(2 - n)
    integral = pg.Dist("1/(2-n)").integral_from_zero("n")
    f = (integral - integral.subs("n", "n*x")) * pg.Dist("1/(n*(1-x))")
    assert f == pg.Dist("(log(2-n*x)-log(2-n))/(n*(1-x))")
