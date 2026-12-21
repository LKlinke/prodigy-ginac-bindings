# real_form: real values that GiNaC writes with complex numbers (e.g. roots of unity in Poisson modulo n) rewritten
# without them, so that Prodigy can convert them into its language, which has no complex numbers.
from decimal import Decimal, getcontext
from fractions import Fraction

import pytest

import prodigy_ginac as pg

DIGITS = 60
TOLERANCE = Decimal("1e-45")
getcontext().prec = DIGITS + 10

# rational points for the parameter l (Poisson rate) and the variable x; 0 makes every exp and cos exact
POINTS_L = ["0", "1/2", "3", "7/3"]
POINTS_X = ["0", "1", "1/3", "5/2"]


def _contains_complex(t):
    kind = t[0]
    if kind == "complex":
        return True
    if kind in ("add", "mul"):
        return any(_contains_complex(c) for c in t[1])
    if kind == "power":
        return _contains_complex(t[1]) or _contains_complex(t[2])
    if kind == "function":
        return any(_contains_complex(c) for c in t[2])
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


def _same_tree(a, b, params=("l",)):
    """the same expression up to the order of terms and factors (parsing creates the symbols anew)"""
    return _ordered(pg.expression_tree(a, list(params))) == _ordered(pg.expression_tree(b, list(params)))


def _value(s, values):
    """exact result (as text) and real and imaginary part with DIGITS digits"""
    exact, re, im = pg._evaluate(s, values, DIGITS)
    return exact, Decimal(re), Decimal(im)


def _rational(text):
    try:
        return Fraction(text)
    except ValueError:
        return None


def _assert_same_value(original, rewritten, values):
    """same exact value where both are rational, else the same numerical value; the imaginary part of the original
    vanishes and the rewritten value has none"""
    exact_o, re_o, im_o = _value(original, values)
    exact_r, re_r, im_r = _value(rewritten, values)
    assert im_r == 0
    if _rational(exact_o) is not None and _rational(exact_r) is not None:
        assert _rational(exact_o) == _rational(exact_r)
    assert abs(re_o - re_r) < TOLERANCE * max(1, abs(re_o)), (original, rewritten, values)
    assert abs(im_o) < TOLERANCE * max(1, abs(re_o)), (original, values)


def _poisson_mod(n):
    return pg.Dist("exp(l*(x-1))", ["l"]).arithmetic_progression("x", str(n))


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6])
def test_poisson_mod_n_masses(n):
    for k, part in enumerate(_poisson_mod(n)):
        mass = part.mass()
        real = pg.real_form(mass, ["l"])
        assert pg.is_real_form(real, ["l"]), (n, k, mass)
        assert "I" not in real
        assert not _contains_complex(pg.expression_tree(real, ["l"]))
        for l in POINTS_L:
            _assert_same_value(mass, real, {"l": l})


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6])
def test_poisson_mod_n_dists(n):
    for k, part in enumerate(_poisson_mod(n)):
        real = part.real_form()
        assert real.is_real_form(), (n, k, str(part))
        assert pg.is_real_form(real)
        assert not _contains_complex(pg.expression_tree(real))
        assert real.is_known_as_param("l") and real.is_known_as_var("x")
        for l in POINTS_L[1:]:
            for x in POINTS_X:
                _assert_same_value(str(part), str(real), {"l": l, "x": x})


def test_poisson_mod_n_masses_exactly():
    # GiNaC evaluates cos and sin at multiples of Pi/3 and Pi/4 itself (cos(2/3*Pi) = -1/2, ...)
    mass3 = pg.real_form(_poisson_mod(3)[0].mass(), ["l"])
    assert pg.canonical(f"{mass3} - (1/3 + 2/3*exp(-3/2*l)*cos(sqrt(3)/2*l))", ["l"]) == "0"
    mass4 = pg.real_form(_poisson_mod(4)[0].mass(), ["l"])
    assert pg.canonical(f"{mass4} - (1/4 + 1/2*exp(-l)*cos(l) + 1/4*exp(-2*l))", ["l"]) == "0"
    # cos(2/5*Pi) = (sqrt(5)-1)/4 by GiNaC, sin(2/5*Pi) = sqrt(5/8 + sqrt(5)/8) by sin^2 + cos^2 = 1 (#32)
    mass5 = pg.real_form(_poisson_mod(5)[0].mass(), ["l"])
    assert "sin" not in mass5 and "Pi" not in mass5 and "sqrt(5)" in mass5
    sin_stays = ("1/5 + 2/5*exp(l*(cos(2/5*Pi) - 1))*cos(l*sin(2/5*Pi))"
                 " + 2/5*exp(l*(cos(4/5*Pi) - 1))*cos(l*sin(4/5*Pi))")
    for l in POINTS_L:
        _assert_same_value(sin_stays, mass5, {"l": l})


@pytest.mark.parametrize("s, expected", [
    ("exp(2/3*I*Pi) + exp(-2/3*I*Pi)", "-1"),
    ("exp(2/3*I*Pi) + exp(4/3*I*Pi)", "-1"),
    ("exp(2/5*I*Pi) + exp(8/5*I*Pi)", "-1/2+1/2*sqrt(5)"),
    # 22/5 = 2/5 modulo 2
    ("exp(22/5*I*Pi) + exp(-2/5*I*Pi)", "-1/2+1/2*sqrt(5)"),
    # -exp(3/5*I*Pi) = exp(-2/5*I*Pi): conjugate terms that differ by the factor -1 = exp(I*Pi)
    ("exp(2/5*I*Pi) - exp(3/5*I*Pi)", "-1/2+1/2*sqrt(5)"),
    # of b and -b, the angle is the one with more terms written without a minus sign (#32)
    ("exp(I*l + 2/5*I*Pi) - exp(-I*l + 3/5*I*Pi)", "2*cos(l + 2/5*Pi)"),
    ("(1+I*l)^3 + (1-I*l)^3", "2-6*l^2"),
    ("1/(1+I*l) + 1/(1-I*l)", "2/(1+l^2)"),
    ("exp(I*l)^2 + exp(-2*I*l)", "2*cos(2*l)"),
    ("cos(I*l)", "1/2*exp(l)+1/2*exp(-l)"),
    ("I*sin(I*l)", "-1/2*exp(l)+1/2*exp(-l)"),
    ("I*(exp(-I*l) - exp(I*l))/2", "sin(l)"),
])
def test_exact_rewrites(s, expected):
    real = pg.real_form(s, ["l"])
    assert pg.is_real_form(real, ["l"])
    alternatives = expected if isinstance(expected, tuple) else (expected,)
    assert any(pg.canonical(f"({real}) - ({e})", ["l"]) == "0" for e in alternatives), real
    for l in POINTS_L:
        _assert_same_value(s, real, {"l": l})


@pytest.mark.parametrize("s", [
    "I",
    "I*x",
    "1+I",
    "exp(I*l)",
    "exp(2/3*I*Pi)",
    "exp(l*(-1+exp(2/3*I*Pi)))",
    "exp(I*l) + exp(I*l*x)",
    "sin(I*l)",
    "1/(1+I*l)",
])
def test_non_real_is_not_rewritten(s):
    # the imaginary part does not vanish: unchanged and flagged
    assert not pg.is_real_form(s, ["l"])
    real = pg.real_form(s, ["l"])
    assert not pg.is_real_form(real, ["l"])
    assert _same_tree(real, s)


@pytest.mark.parametrize("s", [
    # real, but log and non-integer powers of complex numbers are not split
    "log(I*x) + log(-I*x)",
    "(1+I)^(1/2)*(1-I)^(1/2)",
    # real (zero imaginary part), but only by sin^2 + cos^2 = 1, which is not used
    "I*(sin(x)^2 + cos(x)^2 - 1)",
    "exp(I*x)*exp(-I*x)^2*(cos(x)^2 + sin(x)^2) + exp(I*x)",
])
def test_unproven_is_not_rewritten(s):
    # soundness first: what is not shown to be real stays unchanged and flagged
    real = pg.real_form(s)
    assert not pg.is_real_form(real)
    assert _same_tree(real, s, ())


def test_dist_non_real_is_not_rewritten():
    d = pg.Dist("exp(I*l)*x", ["l"])
    assert not d.is_real_form()
    assert pg.expression_tree(d.real_form()) == pg.expression_tree(d)
    assert not pg.is_real_form(pg.real_form(d))


@pytest.mark.parametrize("s", ["p*x + 1 - p", "exp(l*(x-1))", "cos(2/5*Pi)*x", "sqrt(p)/(2-x)"])
def test_real_input_is_unchanged(s):
    assert pg.is_real_form(s, ["p", "l"])
    assert _same_tree(pg.real_form(s, ["p", "l"]), s, ["p", "l"])
    d = pg.Dist(s, ["p", "l"])
    assert pg.expression_tree(d.real_form()) == pg.expression_tree(d)


@pytest.mark.parametrize("n", [3, 5, 6])
def test_idempotent(n):
    part = _poisson_mod(n)[1]
    once = part.real_form()
    assert pg.expression_tree(once.real_form()) == pg.expression_tree(once)
    assert pg.expression_tree(pg.real_form(once)) == pg.expression_tree(once)
    mass = pg.real_form(part.mass(), ["l"])
    assert _same_tree(pg.real_form(mass, ["l"]), mass)


def test_dist_keeps_symbol_table():
    d = pg.Dist("exp(l*(x-1))*exp(2/3*I*Pi*y) + exp(l*(x-1))*exp(-2/3*I*Pi*y)", ["l"])
    real = d.real_form()
    assert real.is_real_form()
    assert real.is_known_as_param("l") and real.is_known_as_var("x") and real.is_known_as_var("y")
    assert sorted(real.get_symbols()) == sorted(d.get_symbols())
    assert pg.real_form(d) == real
    # == links the symbols of separately constructed distributions
    assert real == pg.Dist("2*exp(l*(x-1))*cos(2/3*Pi*y)", ["l"])


def test_constant_names_are_not_parameters():
    with pytest.raises(ValueError):
        pg.real_form("x", ["Pi"])
    with pytest.raises(ValueError):
        pg.is_real_form("x", ["Pi"])


# #32: the sign of an angle that is a sum: dropped in cos, moved out of sin; the angle is the one of b and -b with more
# terms written without a minus sign
@pytest.mark.parametrize("angle", [
    "-(Pi/3) - sqrt(3)/2", "Pi/3 + sqrt(3)/2", "-l - 1", "-2*l - 1/3*Pi - sqrt(2)", "-l*x - x/7", "-3/7*Pi - l",
    "-sqrt(5)*l - 1/4*l - 1/10*Pi",
])
def test_signs_of_sums_in_angles(angle):
    for s, function in [(f"exp(I*({angle})) + exp(-I*({angle}))", "cos"),
                        (f"I*(exp(-I*({angle})) - exp(I*({angle})))/2", "sin")]:
        real = pg.real_form(s, ["l"])
        assert pg.is_real_form(real, ["l"]), real
        assert f"{function}(-" not in real, real
        for l in POINTS_L:
            for x in POINTS_X:
                _assert_same_value(s, real, {"l": l, "x": x})


# #32: cos and sin at q*Pi where GiNaC evaluates only one of them (k*Pi/5, k*Pi/10, k*Pi/8, k*Pi/15, k*Pi/20): both in
# radicals
@pytest.mark.parametrize("denominator", [3, 4, 5, 6, 8, 10, 12, 15, 20])
def test_cos_and_sin_at_multiples_of_pi(denominator):
    for k in range(-2 * denominator, 2 * denominator + 1):
        angle = f"{k}/{denominator}*Pi"
        for s in [f"exp(I*{angle}) + exp(-I*{angle})", f"I*(exp(-I*{angle}) - exp(I*{angle}))"]:
            real = pg.real_form(s, [])
            assert pg.is_real_form(real, []), real
            # GiNaC evaluates cos at multiples of Pi/5, sin at odd multiples of Pi/10: so both are in radicals
            if denominator in (3, 4, 5, 6, 10, 12):
                assert "Pi" not in real, (s, real)
            _assert_same_value(s, real, {})
