# Small interface fixes: "**" in expressions (#27), normal() and numer_denom() (#25), messages of integer division
# (#28) and iid (#28, #29)
import pytest

import prodigy_ginac as pg


@pytest.mark.parametrize("python, ginac", [
    ("x**2", "x^2"),
    ("-x**2 + 1", "-(x^2) + 1"),
    ("2*x**3*y**0.5", "2*x^3*y^(1/2)"),
    ("(1-p)**2*x", "(1-p)^2*x"),
])
def test_power_operator_of_python(python, ginac):
    assert pg.Dist(python, ["p"]) == pg.Dist(ginac, ["p"])
    assert pg.find_symbols(python) == pg.find_symbols(ginac)


def test_normal_keeps_factors_and_cancels():
    # compared as expressions: the printed order of factors depends on the order in which symbols were created
    assert pg.Dist(pg.normal("(p*x - p)/(x^2 - 1)", ["p"]), ["p"]) == pg.Dist("p/(1+x)", ["p"])
    assert "x^2" not in pg.normal("(p*x - p)/(x^2 - 1)", ["p"])
    numerator, denominator = pg.numer_denom("(p*x - p)/(x^2 - 1)", ["p"])
    assert numerator == "p"
    assert pg.Dist(denominator) == pg.Dist("1+x")
    d = pg.Dist("(1-p)^2*x/(2-2*x) + (1-p)^2*x/(2-2*x)", ["p"])
    assert d.normal() == d
    assert pg.normal(d) == d
    n, den = d.numer_denom()
    assert n * pg.Dist("1/(1-x)") == d * den * pg.Dist("1/(1-x)")


def test_division_message_names_the_values():
    with pytest.raises(ValueError, match=r"z := x / y: 3 is not divisible by 2 \(x = 3, y = 2"):
        pg.Dist("1/2*x^4*y^2 + 1/2*x^3*y^2").update_division("z", "x", "y", None)
    with pytest.raises(ValueError, match="z := x / 2: 3 is not divisible by 2"):
        pg.Dist("1/2*x^4 + 1/2*x^3").update_division("z", "x", "2", None)


def test_iid_mass_above_and_below_one():
    with pytest.raises(ValueError, match="mass 1, but its mass is 3/2, which is above 1"):
        pg.Dist("x").updateIid("y", pg.Dist("3/4*n + 3/4"), "x")
    with pytest.raises(ValueError, match="mass is 1/2, which is below 1"):
        pg.Dist("x").updateIid("y", pg.Dist("1/4*n + 1/4"), "x")


def test_iid_with_parametric_mass_composes():
    # #29 case 1: the mass p + q is no proof that it differs from 1; the result holds where p + q = 1
    r = pg.Dist("x").updateIid("y", pg.Dist("p*n + q", ["p", "q"]), "x")
    assert r == pg.Dist("x*(p*y + q)", ["p", "q"])


# #29, case 2: the sample may contain other variables of the state, which keep their meaning (as SymPy composes it)
@pytest.mark.parametrize("gf, assigned, sample, count, expected", [
    ("x^2*c", "y", "1/2 + c*y/2", "2", "x^2*c*(1/2 + c*y/2)^2"),
    ("x^2*c", "y", "1/2 + c*y/2", "x", "x^2*c*(1/2 + c*y/2)^2"),         # x the count: x -> x*sample
    ("x*c/(2-c)", "y", "c*y", "x", "x*c^2*y/(2-c)"),
    ("x*c", "x", "(1/2 + x/2)*c", "x", "(1/2 + x/2)*c^2"),                 # x := iid(.., x)
    ("x*c*y^3", "y", "1/3 + 2/3*c*y", "x", "x*c*(1/3 + 2/3*c*y)"),       # y known: marginalized first
    ("x*c", "y", "1/2 + c*T/2", "x", "x*c*(1/2 + c*y/2)"),               # a placeholder T as the sample variable
    ("1/(2-n)", "x", "1/2 + c/2", "n", "1/(2 - n*(1/2 + x/2))"),         # c is no state variable: the placeholder
    ("x*c", "y", "1/2 + c/2", "x", "x*c*(1/2 + c/2)"),                   # no sample variable: y stays 0
])
def test_iid_of_a_sample_with_state_variables(gf, assigned, sample, count, expected):
    assert pg.Dist(gf).updateIid(assigned, pg.Dist(sample), count) == pg.Dist(expected)


@pytest.mark.parametrize("sample", ["T*U", "y*T"])
def test_iid_refuses_samples_with_unknown_variables(sample):
    with pytest.raises(ValueError, match="neither"):
        pg.Dist("x").updateIid("y", pg.Dist(sample), "x")


# #39: is_polynomial and isFiniteSupport answer from the same form (as stored, else after normal())
@pytest.mark.parametrize("gf, finite", [
    ("(1 - x^3)/(1 - x)", True),
    ("(1 - x^3*y^2)/(1 - x*y)", False),           # 1 - x^3*y^2 is no multiple of 1 - x*y
    ("(1 - x^4*y^4)/(1 - x*y)", True),
    ("(x^2 - y^2)/(x - y)/2", True),
    ("p*(1 - x^5)/((1 - x)*(1 + p))", True),
    ("1/(2 - x)", False),
    ("(1 - x^3)/(1 - x) + 1/(2 - y)", False),
    ("x^2 + y", True),
])
def test_is_polynomial_cancels_fractions(gf, finite):
    # isFiniteSupport (C++ only) is compared with it in test/TestDist.cpp
    variables = {"x", "y"} if "y" in gf else {"x"}
    assert (pg.Dist(gf, ["p"]).is_polynomial(variables) == pg.troolean.true) is finite
