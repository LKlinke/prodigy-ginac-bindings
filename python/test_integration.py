# integral_from_zero: the definite integral from 0 that Prodigy's state-dependent probabilities need (counter
# operator 1/(k + a), ratio x/n, unif(0, n) with unbounded n; Prodigy #611).
#
# data/integration_sympy.json holds the 50 distinct integrands that Prodigy's tests and example catalog integrate
# (measured in the design analysis of Prodigy #611), each with the route by which Prodigy's SymPy code certified it and
# SymPy's certified result, or null where Prodigy declines it. It is test data only: SymPy is not needed here, the
# results are compared by value at rational points, not by shape. One entry is marked "hand": in Prodigy's test the
# SymPy proposal for it was rejected on purpose (a monkeypatch), the integral itself is -log(1 - n*u).
import json
import re
from decimal import Decimal, getcontext
from pathlib import Path

import pytest

import prodigy_ginac as pg

DIGITS = 50
TOLERANCE = Decimal("1e-40")
getcontext().prec = DIGITS + 10

DATA = json.loads((Path(__file__).parent / "data" / "integration_sympy.json").read_text())
CERTIFIED = [d for d in DATA if d["sympy_result"] is not None]
DECLINED = [d for d in DATA if d["sympy_result"] is None]

# small rational values: every log argument and denominator of the measured integrals is positive near the origin
VALUES = ["1/7", "1/5", "1/11", "1/13", "1/17", "1/19", "1/23", "1/29", "1/31"]


def _names(*expressions):
    return sorted(set(re.findall(r"[A-Za-z_]\w*", " ".join(expressions))) - {"exp", "log"})


def _difference_at(expression, names, shift):
    values = {name: VALUES[(i + shift) % len(VALUES)] for i, name in enumerate(names)}
    _, re_part, im_part = pg._evaluate(expression, values, DIGITS)
    return max(abs(Decimal(re_part)), abs(Decimal(im_part)))


def test_data_covers_the_measured_classes():
    assert len(DATA) == 50
    assert len(CERTIFIED) == 43
    assert {d["sympy_route"] for d in CERTIFIED} == {"exp-poly-formula", "sympy-integrate", "partial-fractions", "hand"}


@pytest.mark.parametrize("case", CERTIFIED, ids=lambda d: d["integrand"][:60])
def test_measured_integrals_equal_sympys(case):
    result = pg.integral_from_zero(case["integrand"], case["var"], case["params"])
    difference = f"({result}) - ({case['sympy_result']})"
    names = _names(case["integrand"], case["sympy_result"])
    for shift in range(3):
        assert _difference_at(difference, names, shift) < TOLERANCE, (result, case["sympy_result"])


@pytest.mark.parametrize("case", DECLINED, ids=lambda d: d["integrand"][:60])
def test_measured_integrals_that_prodigy_declines_are_declined(case):
    with pytest.raises(pg.IntegrationError, match="integral from 0 in"):
        pg.integral_from_zero(case["integrand"], case["var"], case["params"])


def _ordered(t):
    """t with the children of sums and products sorted: GiNaC's order depends on the creation order of the symbols"""
    kind = t[0]
    if kind in ("add", "mul"):
        return (kind, sorted((_ordered(c) for c in t[1]), key=repr))
    if kind == "power":
        return (kind, _ordered(t[1]), _ordered(t[2]))
    if kind == "function":
        return (kind, t[1], [_ordered(c) for c in t[2]])
    return t


def _terms(expression):
    return _ordered(pg.expression_tree(expression))


@pytest.mark.parametrize("integrand, var, expected", [
    # the logs: log(P) - log(P(0)) with P primitive and P(0) > 0, so values print as log(2)
    ("1/(2-n)", "n", "log(2) - log(2-n)"),
    ("1/(4-2*n)", "n", "1/2*log(2) - 1/2*log(2-n)"),
    ("1/(n-2)", "n", "log(2-n) - log(2)"),
    ("-log(1-red)", "red", "red - (red-1)*log(1-red)"),
    ("ok*exp(k/2)", "k", "2*ok*exp(k/2) - 2*ok"),
])
def test_shapes_of_results(integrand, var, expected):
    assert _terms(pg.integral_from_zero(integrand, var)) == _terms(expected)


def test_integration_error_is_a_not_implemented_error_naming_the_integrand():
    assert issubclass(pg.IntegrationError, NotImplementedError)
    with pytest.raises(NotImplementedError, match=r"integral from 0 in k of .*exp\(k\).*not polynomial in k"):
        pg.integral_from_zero("exp(k)/(2-k)", "k")
    with pytest.raises(pg.IntegrationError, match="not analytic at the origin"):
        pg.integral_from_zero("p/(1-(1-p)*n)", "n", ["p"])
    with pytest.raises(pg.IntegrationError, match="power of a logarithm"):
        pg.integral_from_zero("log(1-k)^2", "k")


def test_dist():
    d = pg.Dist("1/(2-n)")
    assert d.integral_from_zero("n") == pg.Dist("log(2)-log(2-n)")
    assert pg.integral_from_zero(d, "n") == pg.Dist("log(2)-log(2-n)")
    with pytest.raises(pg.IntegrationError):
        pg.Dist("p/(1-(1-p)*n)", "p").integral_from_zero("n")
    # in a parameter: the origin is that of the variables only
    assert pg.Dist("n/(1-p*n)", "p").integral_from_zero("p") == pg.Dist("-log(1-p*n)", "p")
    # the tree for Prodigy
    tree = pg.expression_tree(d.integral_from_zero("n"))
    assert tree[0] == "add"
    assert {child[0] for child in tree[1]} <= {"function", "mul"}


def test_bad_names():
    with pytest.raises(ValueError):
        pg.integral_from_zero("k", "2*k")
    with pytest.raises(ValueError):
        pg.integral_from_zero("k", "k", ["Pi"])
