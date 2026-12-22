# solve_system and solve_parameters: polynomial systems in parameters, for Prodigy's parameter proposals (I = Psi(I))
import itertools
import json
import math
import random
import re
import signal
import time
from pathlib import Path

import pytest

import prodigy_ginac as pg

REAL_SYSTEMS = json.loads((Path(__file__).parent / "data" / "parameter_systems.json").read_text())


def same(value, expected):
    """Whether two expressions are equal (their difference normalises to 0)."""
    return pg.normal(f"({value})-({expected})", []) == "0"


def number(text, point):
    """The value of an expression at a point, in python's floating-point numbers (independent of the solver)."""
    return eval(re.sub(r"\^", "**", text), {"sqrt": math.sqrt, "exp": math.exp, **point})


def points(names, count=3):
    """Random points for symbols, in (0, 1): there the probabilities and square roots of the examples are defined."""
    generator = random.Random(1)
    return [{name: generator.uniform(0.1, 0.9) for name in names} for _ in range(count)]


def solves(equation, solution, names):
    """Whether the solution makes the equation zero at random points of the other names."""
    for point in points(names):
        values = {name: number(text, point) for name, text in solution.items()}
        if abs(number(equation, {**point, **values})) > 1e-6:
            return False
    return True


def covers(solution, special, names):
    """Whether 'special' (values for all unknowns) is a member of the family 'solution', at random points."""
    for point in points(names):
        values = {**point, **{name: number(text, point) for name, text in special.items()}}
        if any(abs(number(text, values) - values[name]) > 1e-6 for name, text in solution.items()):
            return False
    return True


def only(result):
    """The only solution of a complete result."""
    assert result.complete and result.reason == ""
    solution, = result.solutions
    return solution


def has_none(result):
    return result.complete and result.solutions == []


# -- linear systems -------------------------------------------------------

def test_unique():
    assert only(pg.solve_system(["a + b - 1", "a - b"], ["a", "b"])) == {"a": "1/2", "b": "1/2"}
    # rational coefficients, consistent extra equation
    assert only(pg.solve_system(["a/3 - 1/6", "2*a - 1", "b + a/2"], ["a", "b"])) == {"a": "1/2", "b": "-1/4"}
    # products that cancel are linear
    assert only(pg.solve_system(["(a + 1)*(b + 1) - a*b - 3", "a - b"], ["a", "b"])) == {"a": "1", "b": "1"}
    # decimals are read exactly
    assert only(pg.solve_system(["0.1*a - 1"], ["a"])) == {"a": "10"}


def test_symbolic_coefficients():
    solution = only(pg.solve_system(["p*a - 1", "a + b - p"], ["a", "b"]))
    assert set(solution) == {"a", "b"}
    assert same(solution["a"], "1/p") and same(solution["b"], "p - 1/p")
    assert same(only(pg.solve_system(["a*x^2 - exp(x)"], ["a"]))["a"], "exp(x)/x^2")
    # generic: a = 1 and a = p together only for p = 1
    assert has_none(pg.solve_system(["a - 1", "a - p"], ["a"]))


def test_none():
    assert has_none(pg.solve_system(["a + b - 1", "a + b - 2"], ["a", "b"]))
    assert has_none(pg.solve_system(["1"], ["a"]))
    assert has_none(pg.solve_system(["p"], []))


def test_underdetermined():
    # the free unknown is left out and occurs in the value of the other
    solution = only(pg.solve_system(["a + b - 1"], ["a", "b"]))
    assert len(solution) == 1
    (name, value), = solution.items()
    free = "b" if name == "a" else "a"
    assert same(f"{value} + {free}", "1")
    assert only(pg.solve_system(["a - 2"], ["a", "c"])) == {"a": "2"}
    # already satisfied: one solution without conditions
    assert only(pg.solve_system([], ["a", "b"])) == {}
    assert only(pg.solve_system(["a - a"], ["a"])) == {}
    assert only(pg.solve_system(["0", "p - p"], [])) == {}


# -- nonlinear systems -----------------------------------------------------------------------------

def test_one_solution():
    assert same(only(pg.solve_system(["a*b - 1"], ["a", "b"]))["a"], "1/b")
    assert only(pg.solve_system(["1/a - 2"], ["a"])) == {"a": "1/2"}
    assert only(pg.solve_system(["a - 1", "(a + 1)*(b - 1)"], ["a", "b"])) == {"a": "1", "b": "1"}


def test_several_solutions():
    result = pg.solve_system(["a^2 - 1/4"], ["a"])
    assert result.complete and sorted(s["a"] for s in result.solutions) == ["-1/2", "1/2"]
    # a double root once
    assert only(pg.solve_system(["(a - 1)^2"], ["a"])) == {"a": "1"}
    # the other factor 2*b^2 + b + 1 has no real root
    assert only(pg.solve_system(["a*b - 1", "a - 2*b^2 + b"], ["a", "b"])) == {"a": "1", "b": "1"}
    result = pg.solve_system(["a^2 - a*b", "b^2 - 1"], ["a", "b"])
    assert {(s["a"], s["b"]) for s in result.solutions} == {("0", "1"), ("0", "-1"), ("1", "1"), ("-1", "-1")}


def test_square_roots():
    result = pg.solve_system(["a^2 - 12", "a*b - 6"], ["a", "b"])
    assert result.complete
    assert {(s["a"], s["b"]) for s in result.solutions} == {("2*sqrt(3)", "sqrt(3)"), ("-2*sqrt(3)", "-sqrt(3)")}
    # the same root in two unknowns
    result = pg.solve_system(["a^2 - 12", "b^2 - 3"], ["a", "b"])
    assert result.complete and len({(s["a"], s["b"]) for s in result.solutions}) == 4
    # no real solution
    assert has_none(pg.solve_system(["a^2 + 1"], ["a"]))
    # of a symbolic coefficient, whatever its sign; a square is no root
    assert {s["a"] for s in pg.solve_system(["a^2 - p"], ["a"]).solutions} == {"sqrt(p)", "-sqrt(p)"}
    squares = pg.solve_system(["a^2 - p^2 - 2*p - 1"], ["a"]).solutions
    assert len(squares) == 2 and all(same(f"({s['a']})^2", "(1+p)^2") and "sqrt" not in s["a"] for s in squares)


def test_square_roots_in_the_equations():
    assert only(pg.solve_system(["a*sqrt(8) - sqrt(2)"], ["a"])) == {"a": "1/2"}
    assert only(pg.solve_system(["a*sqrt(p) - p"], ["a"])) == {"a": "sqrt(p)"}
    # sqrt(2) and 1 are independent, a rational equation in a and b is not enough
    result = pg.solve_system(["a*sqrt(2) + b - 1", "a - sqrt(2)"], ["a", "b"])
    assert only(result) == {"a": "sqrt(2)", "b": "-1"}
    # a root of the equations and another one in the solutions
    result = pg.solve_system(["a^2 - 2", "b - a*sqrt(3)"], ["a", "b"])
    assert result.complete and len(result.solutions) == 2
    assert all(solves(e, s, []) for e in ["a^2 - 2", "b - a*sqrt(3)"] for s in result.solutions)


@pytest.mark.parametrize("equations, unknowns, found", [
    (["(a - 1)*(a^3 - 2)"], ["a"], [{"a": "1"}]),              # degree 3; the solutions of the other cases are kept
    (["a^2 - 2", "b^2 - 3"], ["a", "b"], []),                 # a second square root
    (["a^2 - 2*a - 2", "b^2 - 1 + a"], ["a", "b"], []),       # a root of a root
    (["a^2 + b^2 - 1"], ["a", "b"], []),                      # a curve
    (["a^2*I - 1"], ["a"], []),                               # complex coefficients: linear equations only
])
def test_not_solved(equations, unknowns, found):
    result = pg.solve_system(equations, unknowns)
    assert not result.complete and "no unknown can be isolated" in result.reason
    assert result.solutions == found


def test_dependent_terms_are_not_complete():
    result = pg.solve_system(["a*exp(x) - exp(2*x)"], ["a"])
    assert not result.complete and "may depend on each other" in result.reason
    solution, = result.solutions
    assert solves("a*exp(x) - exp(2*x)", solution, ["x"])


def test_scaled_template():
    # (a0 + a1*b)/(c0 + c1*x) for a geometric loop: numerator and denominator can be scaled by any factor
    equation = "(a0+a1*b)/(c0+c1*x+c2*b)-(1+x/2*(a0/(c0+c1*x))+b/2*(a0/(c0+c1*x)))"
    unknowns = ["a0", "a1", "c0", "c1", "c2"]
    solution = only(pg.Dist(equation, unknowns).solve_parameters(unknowns))
    free, = set(unknowns) - set(solution)
    scaled = {"a0": "2", "a1": "1", "c0": "2", "c1": "-1", "c2": "0"}
    assert free != "c2" and covers(solution, scaled, [])


def test_errors():
    for equation in ["exp(a) - 2", "sqrt(a) - 1", "p^a - 1"]:
        with pytest.raises(NotImplementedError, match="not rational in the unknowns"):
            pg.solve_system(["b - 1", equation], ["a", "b"])
    with pytest.raises(ValueError, match="not a symbol"):
        pg.solve_system(["a"], ["2*a"])
    for limit in [-1, math.nan]:
        with pytest.raises(ValueError, match="time limit"):
            pg.solve_system(["a"], ["a"], time_limit=limit)


def test_result_object():
    result = pg.solve_system(["a^2 - 4", "a - 2"], ["a"])
    assert repr(result) == "SystemSolutions(solutions=[{'a': '2'}], complete=True, reason='')"
    with pytest.raises(AttributeError):
        result.complete = False


# -- solve_parameters ------------------------------------------------------------------------------

def test_solve_parameters():
    # Prodigy's example: a*x + b against x/2 + 1/3
    difference = pg.Dist("a*x + b", ["a", "b"]) - pg.Dist("x/2 + 1/3")
    assert only(difference.solve_parameters(["a", "b"])) == {"a": "1/2", "b": "1/3"}
    assert only(pg.solve_parameters(difference, ["a", "b"])) == {"a": "1/2", "b": "1/3"}
    # I = c/(1 - x/2) and Psi(I) = 1/2 + x/2*I
    template = pg.Dist("c/(1-x/2)", ["c"])
    assert only((template - (pg.Dist("1/2") + pg.Dist("x/2") * template)).solve_parameters(["c"])) == {"c": "1/2"}
    # a parameter that is not an unknown is a symbolic coefficient
    assert only((pg.Dist("a*x + b", ["a", "b", "p"]) - pg.Dist("p*x", ["p"])).solve_parameters(["a", "b"])) \
        == {"a": "p", "b": "0"}
    # two variables, a rational function
    assert only((pg.Dist("(a*x*y + b*y)/(1 - x/2)", ["a", "b"]) - pg.Dist("x*y/(1 - x/2)"))
                .solve_parameters(["a", "b"])) == {"a": "1", "b": "0"}
    # none, underdetermined, no unknowns
    assert has_none((pg.Dist("a*x", ["a"]) - pg.Dist("x + 1")).solve_parameters(["a"]))
    assert len(only((pg.Dist("(a + b)*x", ["a", "b"]) - pg.Dist("x")).solve_parameters(["a", "b"]))) == 1
    assert only((pg.Dist("x/2") - pg.Dist("x/2")).solve_parameters([])) == {}
    assert has_none((pg.Dist("x/2") - pg.Dist("x/3")).solve_parameters([]))
    # refused: an unknown in a function; a variable is no unknown
    with pytest.raises(NotImplementedError, match="not rational in the unknowns"):
        (pg.Dist("exp(a*x)", ["a"]) - pg.Dist("exp(x)")).solve_parameters(["a"])
    with pytest.raises(ValueError):
        pg.Dist("a*x", ["a"]).solve_parameters(["x"])


def test_solve_parameters_nonlinear():
    result = (pg.Dist("a^2*x", ["a"]) - pg.Dist("x/4")).solve_parameters(["a"])
    assert result.complete and {s["a"] for s in result.solutions} == {"1/2", "-1/2"}
    # unknowns in the denominator, with a probability p
    difference = pg.Dist("(a + b*x)/(1 + c*x)", ["a", "b", "c"]) - pg.Dist("1/(1 - p*x)", ["p"])
    result = difference.solve_parameters(["a", "b", "c"])
    assert result.complete
    assert any(covers(s, {"a": "1", "b": "0", "c": "-p"}, ["p"]) for s in result.solutions)


def test_solve_parameters_with_functions_of_the_variables():
    assert only((pg.Dist("a*exp(x-1)", ["a"]) - pg.Dist("exp(x-1)")).solve_parameters(["a"])) == {"a": "1"}
    # a square root in a variable: both coefficients, that of the root and the rational one, vanish
    assert only(pg.Dist("(1-2*p)*sqrt(1-c^2) + (2*p-1)*c", ["p"]).solve_parameters(["p"])) == {"p": "1/2"}
    assert has_none(pg.Dist("(1-2*p)*sqrt(1-c^2) + (3*p-1)*c", ["p"]).solve_parameters(["p"]))
    # the square of the root is known: sqrt(1-c^2)^2 + c^2 = 1
    assert only(pg.Dist("a*sqrt(1-c^2)*sqrt(1-c^2) + a*c^2 - 1", ["a"]).solve_parameters(["a"])) == {"a": "1"}
    # exp(2*x) = exp(x)^2 is not used, so "no solution" is no answer here
    result = pg.Dist("a*exp(x)*exp(x) - exp(2*x)", ["a"]).solve_parameters(["a"])
    assert result.solutions == [{"a": "1"}] or not result.complete


def test_denominator_filter():
    # a = b = 1 solves the coefficient equations but makes the denominator identically zero: no proposal
    assert has_none(pg.Dist("((a-b)*x + a-1)/((b-1)*x + a-b)", ["a", "b"]).solve_parameters(["a", "b"]))
    # a partial solution whose denominator is zero only for some values of the free unknown is kept
    solution = only(pg.Dist("(a+b-1)*x/(b-2)", ["a", "b"]).solve_parameters(["a", "b"]))
    assert len(solution) == 1
    (name, value), = solution.items()
    assert same(f"{value} + {'b' if name == 'a' else 'a'}", "1")
    # one of two solutions; a denominator of an equation
    assert only(pg.Dist("(a^2-1)*x/(a-1)^2", ["a"]).solve_parameters(["a"])) == {"a": "-1"}
    assert only(pg.solve_system(["(a^2 - a)/b", "b - a"], ["a", "b"])) == {"a": "1", "b": "1"}


# -- systems of Prodigy's invariant search ----------------------------------------------------------

@pytest.mark.parametrize("system", REAL_SYSTEMS, ids=lambda s: s["id"])
def test_real_system(system):
    """Templates N/D = Psi(N/D) of Prodigy's search, one per outcome: no solution, two, one after dropping zeros of the
    denominator, a large family, families with square roots and a parameter, not complete. 'reference' are SymPy's solutions that make no denominator zero
    (for up3_1, which SymPy does not finish, the solution of this solver)."""
    unknowns, others = system["unknowns"], system["variables"] + system["parameters"]
    result = pg.Dist(system["equation"], unknowns + system["parameters"]).solve_parameters(unknowns)
    assert result.complete == system["complete"], result.reason
    for solution in result.solutions:
        free = [u for u in unknowns if u not in solution]
        assert solves(system["equation"], solution, others + free)
    for reference in system["reference"]:
        assert any(covers(solution, reference, system["parameters"]) for solution in result.solutions), reference
    if not system["reference"]:
        assert result.solutions == []


# -- randomised: a system with a known solution ------------------------------------------------------

@pytest.mark.parametrize("seed", [10, 17])  # of 40 seeds, those that reached code of the solver no other test did
def test_known_solution_is_found(seed):
    generator = random.Random(seed)
    unknowns = ["a", "b", "c"][:generator.randint(1, 3)]
    known = {u: f"{generator.randint(-4, 4)}/{generator.randint(1, 3)}" for u in unknowns}
    monomials = ["*".join(m) for d in (1, 2) for m in itertools.combinations_with_replacement(unknowns, d)]
    equations = []
    for _ in range(len(unknowns) + generator.randint(0, 1)):
        left = " + ".join(f"({generator.randint(-3, 3)})*{m}" for m in generator.sample(monomials, min(3, len(monomials))))
        right = re.sub(r"[abc]", lambda m: f"({known[m.group()]})", left)
        equations.append(f"{left} - ({right})")
    result = pg.solve_system(equations, unknowns, time_limit=5)
    for solution in result.solutions:
        free = [u for u in unknowns if u not in solution]
        try:
            assert all(solves(e, solution, free) for e in equations)
        except ValueError:  # the square root of a negative number at the random point
            continue

    def is_known(solution):
        try:
            return covers(solution, known, [])
        except (ZeroDivisionError, ValueError):  # the known solution is a pole of this family
            return False

    assert any(map(is_known, result.solutions)) or not result.complete


# -- stopping --------------------------------------------------------------------------------------

def long_system():
    """Five dense quadratic equations in five unknowns, whose eliminants grow for a long time."""
    generator = random.Random(1)
    unknowns = list("abcde")
    monomials = ["*".join(m) for d in (1, 2) for m in itertools.combinations_with_replacement(unknowns, d)]
    return ["+".join(f"({generator.randint(-9, 9)})*{m}" for m in monomials) + f"+{generator.randint(1, 9)}"
            for _ in unknowns], unknowns


def test_time_limit():
    equations, unknowns = long_system()
    start = time.monotonic()
    result = pg.solve_system(equations, unknowns, time_limit=0.3)
    assert time.monotonic() - start < 5
    assert not result.complete and "time limit reached" in result.reason
    # the solutions found before are kept: short factors such as z - 1 are taken first
    result = pg.solve_system([f"(z - 1)*({e})" for e in equations], ["z"] + unknowns, time_limit=0.3)
    assert result.solutions == [{"z": "1"}] and not result.complete
    result = pg.Dist("a*x - x", ["a"]).solve_parameters(["a"], time_limit=0)
    assert result.solutions == [] and not result.complete


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs SIGALRM")
def test_a_signal_handler_ends_the_computation():
    # Prodigy's time limit: the handler of SIGALRM raises a BaseException
    class Stop(BaseException):
        pass

    def handler(_signum, _frame):
        raise Stop

    equations, unknowns = long_system()
    previous = signal.signal(signal.SIGALRM, handler)
    start = time.monotonic()
    signal.setitimer(signal.ITIMER_REAL, 0.3)
    try:
        with pytest.raises(Stop):
            pg.solve_system(equations, unknowns, time_limit=30)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert time.monotonic() - start < 2  # the system takes 4 s without the handler
