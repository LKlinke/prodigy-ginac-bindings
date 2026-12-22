# Updates evaluate the gf at x = 1, where it may have a removable singularity (issue #20).
import pytest

import prodigy_ginac as pg

# x ~ uniform{1, 2, 3}, y = 1, written with the factor (x - 1) not cancelled
GF = "x*(x^3-1)/(3*(x-1))*y"


def test_assign_variable():
    assert pg.Dist(GF).update_var("x", "y") == pg.Dist("x*y")


def test_assign_literal():
    assert pg.Dist(GF).update_var("x", "5") == pg.Dist("x^5*y")


def test_assign_sum():
    assert pg.Dist(GF).update_sum("x", "y", "2") == pg.Dist("x^3*y")


def test_assign_other_variable():
    assert pg.Dist(GF).update_var("y", "x") == pg.Dist("(x*y + x^2*y^2 + x^3*y^3)/3")


def test_mass():
    assert pg.Dist(GF).mass() == "1"


def test_genuine_pole_still_raises():
    with pytest.raises(ValueError):
        pg.Dist("x/(1-x)").update_var("x", "5")


# Removable singularities of non-rational gfs at x = 1 (issues #24 and #35): normal() does not cancel them, the value
# is the constant term of the series at x = 1


def test_logarithm_after_uniform_up_to_an_unbounded_bound():
    # x = unif(0, n) after n = geometric(1/2) (Prodigy's uniform operator); the limit at x = 1 is 1/(2-n)
    d = pg.Dist("(log(2-n*x)-log(2-n))/(n*(1-x))")
    assert d.marginal("n") == pg.Dist("1/(2-n)")
    assert d.update_var("x", "0") == pg.Dist("1/(2-n)")
    assert d.update_var("x", "n") == pg.Dist("1/(2-n*x)")


@pytest.mark.parametrize("k, r", [(1, "1"), (2, "1/x"), (3, "(1+x^2)/(3-x)^2")])
def test_mass_with_vanishing_logarithm(k, r):
    # (1-x)^k * log(1-x) * r(x) -> 0 at x = 1 for rational r without a pole at 1
    assert pg.Dist(f"1 + (1-x)^{k}*log(1-x)*({r})").mass() == "1"
    assert pg.Dist(f"y/2 + y*(1-x)^{k}*log(1-x)*({r}) + 1/2").mass() == "1"


def test_mass_of_the_gf_of_prodigy_608():
    assert pg.Dist("1 + (1-x)/x*log(1-x)").mass() == "1"


@pytest.mark.parametrize("gf", ["log(1-x)", "log(1-x)/(1-x)", "sqrt(1-x)/(1-x)"])
def test_divergent_values_still_raise(gf):
    with pytest.raises(ValueError):
        pg.Dist(gf).mass()
