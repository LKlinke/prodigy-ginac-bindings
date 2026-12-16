# expression_tree and canonical: read access to GiNaC expressions as nested tuples, so that Prodigy can convert
# results into its own AST without a computer algebra system.
from fractions import Fraction

import pytest

import prodigy_ginac as pg

ONE_HALF = ("rational", "1", "2")


def tree(s, params=()):
    return pg.expression_tree(s, list(params))


def test_symbol():
    assert tree("x") == ("symbol", "x")
    assert tree("p", ["p"]) == ("symbol", "p")


def test_integer():
    assert tree("123") == ("integer", "123")
    assert tree("-7") == ("integer", "-7")
    assert tree("0") == ("integer", "0")


def test_large_integer():
    big = "123456789012345678901234567890123456789"
    assert tree(big) == ("integer", big)
    assert tree("2^200") == ("integer", str(2 ** 200))


def test_rational():
    assert tree("1/2") == ONE_HALF
    assert tree("-6/4") == ("rational", "-3", "2")
    assert tree("0.25") == ("rational", "1", "4")  # decimals are read exactly
    assert tree(f"1/{3 ** 50}") == ("rational", "1", str(3 ** 50))


def test_add():
    kind, terms = tree("x + y + 1")
    assert kind == "add"
    assert sorted(terms) == sorted([("symbol", "x"), ("symbol", "y"), ("integer", "1")])


def test_mul():
    kind, factors = tree("2*x*y")
    assert kind == "mul"
    assert sorted(factors) == sorted([("symbol", "x"), ("symbol", "y"), ("integer", "2")])


def test_power():
    assert tree("x^3") == ("power", ("symbol", "x"), ("integer", "3"))
    assert tree("1/x") == ("power", ("symbol", "x"), ("integer", "-1"))
    assert tree("x^y") == ("power", ("symbol", "x"), ("symbol", "y"))


def test_sqrt_is_a_power():
    assert tree("sqrt(x)") == ("power", ("symbol", "x"), ONE_HALF)
    assert tree("sqrt(2)") == ("power", ("integer", "2"), ONE_HALF)


@pytest.mark.parametrize("name", ["exp", "log", "sin", "cos", "tan", "abs"])
def test_functions(name):
    # p is a parameter: GiNaC regards variables as positive and would simplify abs(x+1) to x+1
    kind, function, args = tree(f"{name}(p+1)", ["p"])
    assert (kind, function) == ("function", name)
    assert len(args) == 1 and sorted(args[0][1]) == [("integer", "1"), ("symbol", "p")]


def test_other_functions_by_their_ginac_name():
    assert tree("atan(x)") == ("function", "atan", [("symbol", "x")])
    assert tree("binomial(n, k)") == ("function", "binomial", [("symbol", "n"), ("symbol", "k")])


def test_nested_functions():
    assert tree("exp(log(x)^2)") == (
        "function", "exp", [("power", ("function", "log", [("symbol", "x")]), ("integer", "2"))])
    assert tree("sin(cos(p))", ["p"]) == ("function", "sin", [("function", "cos", [("symbol", "p")])])


def test_function_evaluations_ginac_applies():
    # GiNaC evaluates functions eagerly where it can; the tree shows the result
    assert tree("exp(0)") == ("integer", "1")
    assert tree("log(exp(x))") == ("symbol", "x")  # x is a variable, i.e. positive


@pytest.mark.parametrize("name", ["Pi", "Euler", "Catalan"])
def test_constants(name):
    assert tree(name) == ("constant", name)
    assert tree(f"2*{name}") == ("mul", [("constant", name), ("integer", "2")])


@pytest.mark.parametrize("name", ["Pi", "Euler", "Catalan"])
def test_name_of_a_constant_cannot_be_declared(name):
    # GiNaC's parser reads these names as constants, whatever the symbol table says, so a parameter of that name is
    # rejected, as by Dist(s, params) (Prodigy issue #594; not changed here)
    with pytest.raises(ValueError, match="not a symbol"):
        tree(name, [name])
    with pytest.raises(ValueError, match="not a symbol"):
        pg.Dist(f"{name}*x + 1 - {name}", [name])
    assert ("constant", name) in _leaves(pg.expression_tree(pg.Dist(f"{name}*x")))


def test_constant_from_a_computation():
    # arithmetic progressions of non-rational gfs substitute x -> exp(2*Pi*I*m/k)*x
    parts = pg.Dist("exp(x)").arithmetic_progression("x", "3")
    unit = ("function", "exp", [("mul", [("constant", "Pi"), ("complex", ("integer", "0"), ("rational", "2", "3"))])])
    assert any(_contains(pg.expression_tree(p), unit) for p in parts)


def test_float():
    kind, text = pg._expression_tree_evalf("1/3")
    assert kind == "float"
    assert float(text) == pytest.approx(1 / 3)


def test_complex():
    assert tree("I") == ("complex", ("integer", "0"), ("integer", "1"))
    assert tree("1/2 - 3*I") == ("complex", ONE_HALF, ("integer", "-3"))
    kind, re, im = pg._expression_tree_evalf("1/3 + I/7")
    assert (kind, re[0], im[0]) == ("complex", "float", "float")


def test_complex_factor():
    assert tree("I*x") == ("mul", [("symbol", "x"), ("complex", ("integer", "0"), ("integer", "1"))])


def test_unknown():
    assert tree("{x, 1}") == ("unknown", "lst", "{x,1}")


def test_dist():
    d = pg.geometric("x", "1/2")
    assert _ordered(pg.expression_tree(d)) == _ordered(tree("1/(2-x)"))
    assert str(pg.canonical(d)) == str(d)


def test_tree_methods():
    d = pg.Dist("p*x + (1-p)", ["p"])
    assert d.mass_tree() == tree(d.mass(), ["p"])
    assert d.E_tree("x") == ("symbol", "p")
    assert d.E_tree("x") == tree(d.E("x"), ["p"])
    terms = d.get_terms_tree({"x"})
    assert sorted(terms) == sorted((tree(prob, ["p"]), vals) for prob, vals in d.get_terms({"x"}))


def test_coefficients_are_dists():
    it = pg.geometric("x", "p").coefficient_iterator("x")
    first = pg.expression_tree(it.next())
    assert _ordered(first) == _ordered(tree(str(pg.geometric("x", "p").coefficient_iterator("x").next()), ["p"]))


def test_canonical_rational_functions():
    a = pg.canonical("(1-p)^2/4", ["p"])
    b = pg.canonical("1/4 - 1/2*p + 1/4*p^2", ["p"])
    assert _ordered(tree(a, ["p"])) == _ordered(tree(b, ["p"]))
    assert _ordered(tree(a, ["p"])) == _ordered(tree("1/4 - 1/2*p + 1/4*p^2", ["p"]))
    assert _ordered(tree(pg.canonical("(x^2-1)/(x-1)"))) == _ordered(tree("x+1"))
    c = tree(pg.canonical("1/(1-p*x) - p/(1-p*x)", ["p"]), ["p"])
    assert _same_value(c, tree("(1-p)/(1-p*x)", ["p"]))
    assert _same_up_to_sign(c, tree("(1-p)/(1-p*x)", ["p"]))


def test_canonical_dist():
    a = pg.canonical(pg.Dist("(1-p)^2/4*x", ["p"]))
    b = pg.canonical(pg.Dist("(1/4 - 1/2*p + 1/4*p^2)*x", ["p"]))
    assert _ordered(pg.expression_tree(a)) == _ordered(pg.expression_tree(b))
    assert a.is_known_as_param("p") and a.is_known_as_var("x")
    assert pg.expression_tree(a.canonical()) == pg.expression_tree(a)
    d = pg.Dist("1/(2-x) - 1/(2-x)^2")
    assert d.canonical() == d
    assert _same_value(pg.expression_tree(d.canonical()), tree("(1-x)/(4-4*x+x^2)"))
    # parsing creates the symbols anew, which may flip the sign of the sum factors (see Dist::canonical)
    assert _same_up_to_sign(pg.expression_tree(d.canonical()), tree(pg.canonical(str(d))))


def test_canonical_is_idempotent():
    # the strings may differ in order and in the sign of sum factors: parsing creates new symbols, and GiNaC orders
    # by creation (see Dist::canonical)
    s = pg.canonical("(1-p)/(1-p*x) * (1+x)/2", ["p"])
    assert _same_up_to_sign(tree(pg.canonical(s, ["p"]), ["p"]), tree(s, ["p"]))
    assert _same_value(tree(pg.canonical(s, ["p"]), ["p"]), tree("(1-p)/(1-p*x) * (1+x)/2", ["p"]))


def _leaves(t):
    kind = t[0]
    if kind in ("add", "mul"):
        return [leaf for c in t[1] for leaf in _leaves(c)]
    if kind == "power":
        return _leaves(t[1]) + _leaves(t[2])
    if kind == "function":
        return [leaf for c in t[2] for leaf in _leaves(c)]
    return [t]


def _contains(t, sub):
    if t == sub:
        return True
    kind = t[0]
    if kind in ("add", "mul"):
        return any(_contains(c, sub) for c in t[1])
    if kind == "power":
        return _contains(t[1], sub) or _contains(t[2], sub)
    if kind == "function":
        return any(_contains(c, sub) for c in t[2])
    return False


def _ordered(t):
    """t with the children of sums and products sorted, to compare trees whose symbols were created in other orders"""
    kind = t[0]
    if kind in ("add", "mul"):
        return (kind, sorted((_ordered(c) for c in t[1]), key=repr))
    if kind == "power":
        return (kind, _ordered(t[1]), _ordered(t[2]))
    if kind == "function":
        return (kind, t[1], [_ordered(c) for c in t[2]])
    return t


def _value(t, env):
    """the exact value of a tree of sums, products, integer powers and rationals at the point env"""
    kind = t[0]
    if kind == "integer":
        return Fraction(int(t[1]))
    if kind == "rational":
        return Fraction(int(t[1]), int(t[2]))
    if kind == "symbol":
        return env[t[1]]
    if kind == "add":
        return sum((_value(c, env) for c in t[1]), Fraction(0))
    if kind == "mul":
        res = Fraction(1)
        for c in t[1]:
            res *= _value(c, env)
        return res
    if kind == "power":
        assert t[2][0] == "integer"
        return _value(t[1], env) ** int(t[2][1])
    raise AssertionError(t)


def _same_value(a, b):
    points = [{"x": Fraction(1, 3), "p": Fraction(2, 7)}, {"x": Fraction(-5, 2), "p": Fraction(9, 4)},
              {"x": Fraction(7, 11), "p": Fraction(-1, 5)}]
    return all(_value(a, env) == _value(b, env) for env in points)


def _same_up_to_sign(a, b):
    """a and b are equal up to the order of terms and factors and the signs of sums and numbers"""
    return _unsigned(a) == _unsigned(b)


def _unsigned(t):
    kind = t[0]
    if kind == "integer":
        return ("integer", t[1].lstrip("-"))
    if kind == "rational":
        return ("rational", t[1].lstrip("-"), t[2])
    if kind == "add":
        terms = [_unsigned(c) for c in t[1]]
        return ("add", sorted(terms, key=repr))
    if kind == "mul":
        factors = sorted((f for f in (_unsigned(c) for c in t[1]) if f != ("integer", "1")), key=repr)
        return factors[0] if len(factors) == 1 else ("mul", factors)
    if kind == "power":
        return ("power", _unsigned(t[1]), t[2])
    return t


# expression_tree(dist) is the form str(dist) prints (GiNaC's normal() of the gf), never an expanded one: Prodigy
# prints results from the tree, often without canonical() (too expensive, and GiNaC cannot be interrupted)

def _nodes(t):
    kind = t[0]
    if kind in ("add", "mul"):
        return 1 + sum(_nodes(c) for c in t[1])
    if kind == "power":
        return 1 + _nodes(t[1]) + _nodes(t[2])
    if kind == "function":
        return 1 + sum(_nodes(c) for c in t[2])
    return 1


def _terms(t):
    """the number of summands in all sums of t"""
    kind = t[0]
    if kind == "add":
        return len(t[1]) + sum(_terms(c) for c in t[1])
    if kind == "mul":
        return sum(_terms(c) for c in t[1])
    if kind == "power":
        return _terms(t[1]) + _terms(t[2])
    return 0


_POINTS = [{"x": Fraction(1, 3), "y": Fraction(2, 5), "p": Fraction(2, 7), "q": Fraction(3, 8)},
           {"x": Fraction(-5, 2), "y": Fraction(7, 3), "p": Fraction(9, 4), "q": Fraction(-1, 6)},
           {"x": Fraction(7, 11), "y": Fraction(-3, 4), "p": Fraction(-1, 5), "q": Fraction(5, 9)}]


def _poor_scale():
    # pgfexamples/control_flow/poor_scale.ppy of Prodigy, as its analysis computes it:
    # x = geometric(1/2); if (x > 1000) { skip; } else { x = 0; }
    d = pg.geometric("x", "1/2")
    return d.filterGreater("x", "1000") + d.filterLeq("x", "1000").update_var("x", "0")


def _printed_dists():
    return [
        ("factored", pg.Dist("(1-p)^25*(1-q)^25*x", ["p", "q"])),
        ("geometric", pg.geometric("x", "p")),
        ("product", pg.geometric("x", "1/2") * pg.geometric("y", "1/3")),
        ("sum of fractions", pg.Dist("1/(2-x) - 1/(2-x)^2")),
        ("bernoulli", pg.Dist("p*x + (1-p)", ["p"])),
        ("filtered", pg.geometric("x", "1/2").filterGreater("x", "20")),
        ("updated", pg.geometric("x", "p").update_var("y", "x")),
        ("poor_scale", _poor_scale()),
    ]


def test_factored_dist_keeps_its_structure():
    d = pg.Dist("(1-p)^25*(1-q)^25*x", ["p", "q"])
    kind, factors = pg.expression_tree(d)
    assert kind == "mul"
    assert sorted(f[0] for f in factors) == ["power", "power", "symbol"]
    assert all(f[2] == ("integer", "25") for f in factors if f[0] == "power")
    assert _terms(pg.expression_tree(d)) == 4  # two sums of two terms, not 676 terms


@pytest.mark.parametrize("name, d", _printed_dists(), ids=[name for name, _ in _printed_dists()])
def test_tree_is_the_printed_form(name, d):
    t = pg.expression_tree(d)
    params = [p for p in ("p", "q") if d.is_known_as_param(p)]
    printed = tree(str(d), params)
    assert all(_value(t, env) == _value(printed, env) for env in _POINTS)
    # parsing str(d) creates the symbols anew, which may flip the sign of sum factors (see Dist::canonical)
    assert _same_up_to_sign(t, printed)
    assert _terms(t) <= _terms(printed)


def test_poor_scale_tree_is_compact():
    d = _poor_scale()
    assert len(str(d)) < 1000
    assert _nodes(pg.expression_tree(d)) < 30  # the expanded series has more than 5000 nodes
    assert _same_up_to_sign(pg.expression_tree(d), tree(str(d)))

