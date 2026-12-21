# lsolve and Dist.solve_parameters: linear parameter systems, for Prodigy's parameter proposals (I = Psi(I))
import pytest

import prodigy_ginac as pg


def same(value, expected):
    """Whether two expressions are equal (their difference normalises to 0)."""
    return pg.normal(f"({value})-({expected})", []) == "0"


def test_unique():
    assert pg.lsolve(["a + b - 1", "a - b"], ["a", "b"]) == {"a": "1/2", "b": "1/2"}
    # rational coefficients, consistent extra equation
    assert pg.lsolve(["a/3 - 1/6", "2*a - 1", "b + a/2"], ["a", "b"]) == {"a": "1/2", "b": "-1/4"}
    # decimals are read exactly
    assert pg.lsolve(["0.1*a - 1"], ["a"]) == {"a": "10"}


def test_symbolic_coefficients():
    solution = pg.lsolve(["p*a - 1", "a + b - p"], ["a", "b"])
    assert set(solution) == {"a", "b"}
    assert same(solution["a"], "1/p") and same(solution["b"], "p - 1/p")
    # generic: a = 1 and a = p together only for p = 1
    assert pg.lsolve(["a - 1", "a - p"], ["a"]) is None


def test_none():
    assert pg.lsolve(["a + b - 1", "a + b - 2"], ["a", "b"]) is None
    assert pg.lsolve(["1"], ["a"]) is None


def test_underdetermined():
    # the free unknown is left out and occurs in the value of the other
    solution = pg.lsolve(["a + b - 1"], ["a", "b"])
    assert len(solution) == 1
    (name, value), = solution.items()
    free = "b" if name == "a" else "a"
    assert same(f"{value} + {free}", "1")
    assert pg.lsolve(["a - 2"], ["a", "c"]) == {"a": "2"}
    assert pg.lsolve([], ["a", "b"]) == {}
    assert pg.lsolve(["a - a"], ["a"]) == {}


def test_parameter_free():
    assert pg.lsolve(["0", "p - p"], []) == {}
    assert pg.lsolve(["p"], []) is None


def test_nonlinear_refused():
    for equations, unknowns in [(["a*b - 1"], ["a", "b"]), (["a^2 - 1"], ["a"]), (["1/a - 2"], ["a"]),
                                (["exp(a) - 2"], ["a"]), (["a - 1", "(a + 1)*(b - 1)"], ["a", "b"])]:
        with pytest.raises(NotImplementedError, match="not linear.*#44"):
            pg.lsolve(equations, unknowns)
    # nonlinear in the other names is fine, and products that cancel are linear
    assert same(pg.lsolve(["a*x^2 - exp(x)"], ["a"])["a"], "exp(x)/x^2")
    assert pg.lsolve(["(a + 1)*(b + 1) - a*b - 3", "a - b"], ["a", "b"]) == {"a": "1", "b": "1"}
    with pytest.raises(ValueError):
        pg.lsolve(["a"], ["2*a"])


def test_solve_parameters():
    # Prodigy's example: a*x + b against x/2 + 1/3
    difference = pg.Dist("a*x + b", ["a", "b"]) - pg.Dist("x/2 + 1/3")
    assert difference.solve_parameters(["a", "b"]) == {"a": "1/2", "b": "1/3"}
    assert pg.solve_parameters(difference, ["a", "b"]) == {"a": "1/2", "b": "1/3"}
    # I = c/(1 - x/2) and Psi(I) = 1/2 + x/2*I
    template = pg.Dist("c/(1-x/2)", ["c"])
    assert (template - (pg.Dist("1/2") + pg.Dist("x/2") * template)).solve_parameters(["c"]) == {"c": "1/2"}
    # a parameter that is not an unknown is a symbolic coefficient
    assert (pg.Dist("a*x + b", ["a", "b", "p"]) - pg.Dist("p*x", ["p"])).solve_parameters(["a", "b"]) \
        == {"a": "p", "b": "0"}
    # two variables, a rational function
    assert (pg.Dist("(a*x*y + b*y)/(1 - x/2)", ["a", "b"]) - pg.Dist("x*y/(1 - x/2)")).solve_parameters(["a", "b"]) \
        == {"a": "1", "b": "0"}
    # none, underdetermined, no unknowns
    assert (pg.Dist("a*x", ["a"]) - pg.Dist("x + 1")).solve_parameters(["a"]) is None
    assert len((pg.Dist("(a + b)*x", ["a", "b"]) - pg.Dist("x")).solve_parameters(["a", "b"])) == 1
    assert (pg.Dist("x/2") - pg.Dist("x/2")).solve_parameters([]) == {}
    assert (pg.Dist("x/2") - pg.Dist("x/3")).solve_parameters([]) is None
    # refused: nonlinear, not rational in the variables; a variable is no unknown
    with pytest.raises(NotImplementedError, match="not linear"):
        (pg.Dist("a^2*x", ["a"]) - pg.Dist("x/4")).solve_parameters(["a"])
    with pytest.raises(NotImplementedError, match="not a polynomial in the variables"):
        (pg.Dist("a*exp(x-1)", ["a"]) - pg.Dist("exp(x-1)")).solve_parameters(["a"])
    with pytest.raises(ValueError):
        pg.Dist("a*x", ["a"]).solve_parameters(["x"])


def test_denominator_filter():
    # a = b = 1 solves the coefficient equations but makes the denominator identically zero: no proposal
    assert pg.Dist("((a-b)*x + a-1)/((b-1)*x + a-b)", ["a", "b"]).solve_parameters(["a", "b"]) is None
    # a partial solution whose denominator is zero only for some values of the free unknown is kept
    solution = pg.Dist("(a+b-1)*x/(b-2)", ["a", "b"]).solve_parameters(["a", "b"])
    assert len(solution) == 1
    (name, value), = solution.items()
    assert same(f"{value} + {'b' if name == 'a' else 'a'}", "1")
