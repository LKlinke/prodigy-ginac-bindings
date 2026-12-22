# prodigy-ppl-ginac: A library for manipulating discrete distributions through generating functions

GiNaC-based Python bindings used by [Prodigy](https://github.com/LKlinke/Prodigy) for its fast `ginac` engine.

The main features are
- python bindings
- a purely string-based interface, no need to mess around with data structures for algebraic expression and the like
- support for parameters (can also be used as meta symbols in second-order PGFs)

## Installation

```
pip install prodigy-ppl-ginac
```

Prebuilt wheels contain GiNaC, CLN and GMP, so they need neither a compiler nor a system GiNaC.
They exist for CPython 3.11 to 3.14 on
- Linux (manylinux_2_28) x86_64 and aarch64,
- macOS 11 or later, x86_64 and arm64.

Windows is not supported.

## Usage

The distribution is called `prodigy-ppl-ginac`, the module `prodigy_ginac`:

```
import prodigy_ginac
dist = prodigy_ginac.geometric("x", "1/2")
e = dist.E("x")  # e becomes 1, the expected value of the 1/2-geometric distribution
```

Expressions are read by GiNaC's parser; decimals are read exactly (`0.1` is `1/10`), and powers may be written `^` or
`**`. Evaluating a gf at 1 (mass, marginals, assignments) cancels removable singularities: rational ones with
`normal()`, others such as `(1-x)*log(1-x)` or `(log(2-n*x)-log(2-n))/(n*(1-x))` by the constant term of the series
at 1; a pole or a divergent logarithm raises `ValueError`.

### Expression trees

Results are strings, e.g. `dist.mass()`, `dist.E("x")` and `str(dist)`. To convert them into another representation
without parsing, `expression_tree` returns the GiNaC expression as nested tuples:

```
prodigy_ginac.expression_tree("p*x^2 + (1-p)", ["p"])  # a string, parsed as Dist(s, ["p"]) parses its gf
# ('add', [('mul', [('power', ('symbol', 'x'), ('integer', '2')), ('symbol', 'p')]),
#          ('mul', [('symbol', 'p'), ('integer', '-1')]), ('integer', '1')])
prodigy_ginac.expression_tree(dist)                    # the gf of a Dist, in the form str(dist) prints it
dist.mass_tree(), dist.E_tree("x"), dist.get_terms_tree({"x"})  # mass, E and get_terms as trees
```

| node | meaning |
|---|---|
| `("add", [t1, t2, ...])`, `("mul", [f1, f2, ...])` | sum, product |
| `("power", base, exponent)` | power; `sqrt(x)` is `("power", x, ("rational", "1", "2"))` |
| `("symbol", name)` | variable or parameter |
| `("integer", "123")` | integer of any size, as decimal text |
| `("rational", "p", "q")` | `p/q` with `q > 1`; the sign is in `p` |
| `("float", text)` | inexact real number (not produced by parsing, which reads decimals exactly) |
| `("complex", re, im)` | non-real number, `re` and `im` are number nodes; `I` is `("complex", ("integer", "0"), ("integer", "1"))` |
| `("constant", name)` | `Pi`, `Euler` or `Catalan` |
| `("function", name, [args])` | any GiNaC function by its GiNaC name, e.g. `exp`, `log`, `sin`, `abs`, `binomial` |
| `("unknown", class_name, text)` | anything else, e.g. a list; `expression_tree` never raises for an expression |

Children are in GiNaC's order, which depends on the order in which the symbols were created, not on their names.
GiNaC reads `Pi`, `Euler` and `Catalan` as constants, so they cannot be parameter names (`ValueError`, as for `Dist`).
`expression_tree(dist)` is the expression `str(dist)` prints, GiNaC's `normal()` of the gf, which is never expanded
further; `mass_tree`, `E_tree` and `get_terms_tree` are the expressions `mass`, `E` and `get_terms` print.

`canonical(dist)` (or `dist.canonical()`) and `canonical(s, params)` return the canonical form: one fraction whose
numerator and denominator are expanded and have no common factor (GiNaC's `normal()` with numerator and denominator
expanded), e.g. `(1-p)^2/4` and `1/4-1/2*p+1/4*p^2` have the same canonical form. It is unique up to the order of the
symbols, which decides the order of terms and factors and the sign of sums that are factors (GiNaC rewrites
`c*(a-b)^k` as `(-1)^k*c*(b-a)^k` when `a` comes first). `normal(dist)` (or `dist.normal()`) and `normal(s, params)`
return GiNaC's `normal()` itself, which keeps factors such as `(1-p)^2`; `numer_denom(dist)` and `numer_denom(s, params)`
its numerator and denominator.

### Real form

GiNaC writes some real values with complex numbers, e.g. the roots of unity in a Poisson distribution taken modulo 3:
`1/3+1/3*exp((-1+exp((2/3*I)*Pi))*l)+1/3*exp(l*(-1+exp((4/3*I)*Pi)))`. `real_form` rewrites such values without
complex numbers, with `exp`, `cos`, `sin` and exact constants:

```
prodigy_ginac.real_form("1/3+1/3*exp((-1+exp(2/3*I*Pi))*l)+1/3*exp(l*(-1+exp(4/3*I*Pi)))", ["l"])
# '1/3+2/3*exp(-3/2*l)*cos(1/2*sqrt(3)*l)'
prodigy_ginac.real_form(dist)          # or dist.real_form(): the gf of a Dist, same symbol table and assumptions
prodigy_ginac.real_form("exp(I*l)", ["l"])     # not real: 'exp(I*l)', unchanged
prodigy_ginac.is_real_form("exp(I*l)", ["l"])  # False; also is_real_form(dist) and dist.is_real_form()
```

The expression is split into real and imaginary part by identities (Euler's formula `exp(a+I*b) = exp(a)*(cos(b)+I*sin(b))`,
products, integer powers, `cos` and `sin` of complex arguments); the imaginary part is dropped only if it is zero
symbolically, exactly, never by numerical evaluation. Otherwise the expression is returned unchanged, so
`is_real_form` of the result tells whether it worked: it is true if and only if the expression contains no complex
number, i.e. its `expression_tree` has no `complex` node. Expressions that are real only by identities such as
`sin(x)^2 + cos(x)^2 = 1`, or that contain `log` or non-integer powers of complex numbers, are not rewritten.
In the result, the angle of `cos` and `sin` is written with the sign of the majority of its terms (`cos(Pi/3+sqrt(3)/2)`,
not `cos(-Pi/3-sqrt(3)/2)`; the sign of `sin` moves out), and `cos` and `sin` of rational multiples of `Pi` are in
radicals wherever GiNaC evaluates one of the two (e.g. `sin(2/5*Pi)` as `sqrt(5/8+1/8*sqrt(5))`, from
`cos(2/5*Pi) = (sqrt(5)-1)/4`).

### Coefficients

`dist.coefficient_iterator("x")` returns the coefficients of the gf in `x` one by one (as distributions in the other
variables); `it.rest()` is the gf without them. If `F'/F` is a rational function in `x` (rational gfs, `exp` of a
polynomial or rational function times a rational one, e.g. a compound Poisson distribution), the coefficients follow
from a linear recurrence, at a cost that does not grow with the length of a series; polynomials give theirs directly;
other gfs take them from the series of the rest. `scripts/bench_coefficients.cpp` measures them.

### Integration

`integral_from_zero` computes the integral from 0 in one variable or parameter, i.e. the `G` with `dG/dk = J` and
`G = 0` at `k = 0`:

```
prodigy_ginac.integral_from_zero("1/(2-n)", "n")         # '-log(2-n)+log(2)'
prodigy_ginac.integral_from_zero("ok*exp(k/2)", "k")     # '2*exp(1/2*k)*ok-2*ok'
prodigy_ginac.integral_from_zero("-log(1-r)", "r")       # '-(-1+r)*log(1-r)+r'
prodigy_ginac.integral_from_zero("1/(1-a*x*n)", "n")    # '-log(1-a*x*n)*x^(-1)*a^(-1)' (up to the order of factors)
prodigy_ginac.integral_from_zero("1/(x-n)", "n")        # IntegrationError: not analytic at the origin
prodigy_ginac.integral_from_zero(dist, "n")              # or dist.integral_from_zero("n"): same symbol table
```

The integrands it computes (all other symbols and functions free of `k`, such as `exp(x)` or `log(2)`, are coefficients):
rational functions in `k` whose denominator factors over the rationals into factors of degree at most 1 in `k`
(partial fractions; a simple pole gives `log(P) - log(P(0))` with `P(0) > 0`), sums of `p(k)*exp(c*k)` with `p`
polynomial in `k` and `c` a rational number, and sums of `q(k)*log(a + b*k)` with `q` polynomial in `k`.

**The guarantee.** Every result `G` is checked before it is returned: its derivative minus the integrand and its value
at 0 are zero exactly (after writing `exp(a + b)` as `exp(a)*exp(b)`), and the integrand is analytic at the origin of
the variables (every denominator and `log` argument is a non-zero number there, independent of the parameters). Then
the integral from 0 is analytic there too, for every value of the parameters (the power series integrated term by term),
and `G` is that function. Its closed form may be `0/0` on a smaller set, e.g. `-log(1-a*x*n)/(a*x)` at `a*x = 0` or
`-p/(1-p)*log(1-(1-p)*n)` at `p = 1`; these singularities are removable and the value there is the limit (evaluation
at 1 and `marginal` take it; substituting the point with `subs` divides by zero and raises). An integrand that is not
analytic at the origin, such as `1/(x-n)`, `1/n`, `log(x+n)` or `1/(p-n)`, is refused, even if its integral exists for
some values. Anything else raises `prodigy_ginac.IntegrationError`, a `NotImplementedError` whose message names the
integrand and the reason: never an approximate or unchecked result. Not computed, for example: `1/(4+k^2)`,
`exp(k)/(2-k)`, `exp(x*k)`, `log(1-k)^2` and `exp(k)*log(1-k)`.

Since 0.1.0 (the first version with this guarantee; 0.0.11 refused closed forms with such removable singularities):
the integration is an extension of GiNaC, which has no symbolic integration, so the version moved from 0.0.x to 0.1.

### Polynomial systems

`solve_system` solves a system of polynomial equations exactly (since 0.2.0); `solve_parameters` finds the values of
parameters that make a gf zero, e.g. the parameters of a candidate `I` with `I = Psi(I)`:

```
r = prodigy_ginac.solve_system(["a*b - 1", "a + b - 2"], ["a", "b"])
r.solutions, r.complete, r.reason                                 # [{'a': '1', 'b': '1'}], True, ''
prodigy_ginac.solve_system(["a^2 - 3"], ["a"]).solutions          # [{'a': 'sqrt(3)'}, {'a': '-sqrt(3)'}]
prodigy_ginac.solve_system(["a + b - 1", "a + b - 2"], ["a", "b"])  # solutions [], complete: there is no solution
prodigy_ginac.solve_system(["a^3 - 2"], ["a"])                    # solutions [], not complete: not solved
d = prodigy_ginac.Dist("a*x + b", ["a", "b"]) - prodigy_ginac.Dist("x/2 + 1/3")
d.solve_parameters(["a", "b"]).solutions   # [{'a': '1/2', 'b': '1/3'}]; also solve_parameters(d, [...])
```

Both return an object with three attributes:

| `solutions` | `complete` | meaning |
| --- | --- | --- |
| `[]` | `True` | there is no solution |
| `[{}]` | `True` | satisfied for all values of the unknowns |
| dicts unknown -> value | `True` | these are all solutions |
| any | `False` | there may be further solutions; `reason` says why they were not found |

**Solutions.** `solve_system(equations, unknowns)` takes expressions meaning `= 0`, every name parsed as a parameter,
and returns the real solutions. Values are expressions, never approximate. Free unknowns are not in the dict and may
occur in the values of the others (`a + b = 1` gives `a = 1-b` or `b = 1-a`); which of them to choose is up to the
caller. Names that are not unknowns are symbolic coefficients and treated as generic: a solution must hold for all their
values (`a = 1` and `a = p` have none), and a value may divide by an expression in them (`p*a = 1` gives `a = 1/p`) or
contain its square root, whatever its sign. A solution that makes a denominator of an equation identically zero (for
all values of the free unknowns and the other names) is none. Every solution is checked by substitution before it is
returned.

**What is solved.** The equations must be rational in the unknowns; an unknown in a root or a function raises
`NotImplementedError` naming the equation. The solver substitutes unknowns that occur linearly, factors, and splits into
cases. A solution may contain one square root that is not in the equations. A case that needs more, e.g. an
irreducible equation of degree 3, two different roots or a curve such as `a^2 + b^2 = 1`, is not solved: the solutions of
the other cases are returned and `complete` is `False`.

`dist.solve_parameters(unknowns)` (or `solve_parameters(dist, unknowns)`) solves the coefficient equations of the gf in
its variables, i.e. those of the numerator of its normal form; the unknowns are names of parameters (a variable raises
`ValueError`). Terms such as `sqrt(1-x^2)` or `exp(x)` count as further variables; if they may depend on each other, as
`exp(x)` and `exp(2*x)` do, solutions may be missing and `complete` is `False`. A solution that makes the denominator of
the normal form of the gf identically zero is none, e.g. for `((a-b)*x + a-1)/((b-1)*x + a-b)`, whose coefficient
equations give `a = b = 1`. It is kept if the denominator is zero only for some values of the free unknowns. The values
are proposals, not proofs: a caller checks them, e.g. by substituting them with `subs`.

**Stopping.** Both take `time_limit` (seconds): when it is reached, the solutions found so far are returned with
`complete` `False` and the reason `time limit reached`. Python's signal handlers run between two steps, so Ctrl-C or a
handler of `SIGALRM` that raises ends the computation. A single operation of GiNaC (a factorisation or a normal form)
is one step and is not interrupted.

**Changed in 0.2.0.** `solve_system` replaces `lsolve`, and `solve_parameters` returns the object above:

| 0.1.x | 0.2.0 |
| --- | --- |
| `lsolve(equations, unknowns)` | `solve_system(equations, unknowns)` |
| a dict | `solutions[0]`; there may be more than one solution |
| `{}` | `solutions == [{}]` |
| `None` | `solutions == []` and `complete` |
| `NotImplementedError`: not linear in the unknowns | solved, or `complete` is `False` |
| `NotImplementedError`: unknown in a function | the same |
| `NotImplementedError`: gf not rational in the variables | solved with such terms as further variables |

Before it was published on PyPI, the module was installed from Git as `pygin` (version 1.0); the package `pygin` on PyPI
is an unrelated project.

## Building from source

On other platforms pip builds the sdist, which needs a C++17 compiler, CMake and a system GiNaC with pkg-config,
e.g. `brew install ginac pkgconf` on macOS or `apt install libginac-dev pkg-config` on Debian and Ubuntu.
In a clone of this repository

```
pip install .
```

builds and installs the module.

`scripts/build-deps.sh PREFIX` builds the pinned versions of GMP, CLN and GiNaC as static libraries into `PREFIX`,
as for the wheels; with `CMAKE_PREFIX_PATH=PREFIX` the build uses them instead of the system GiNaC.

### Wheels and releases

[cibuildwheel](https://cibuildwheel.pypa.io) builds the wheels (configuration in `pyproject.toml`, workflow
`.github/workflows/wheels.yml`). Pushing a tag `v<version>` (e.g. `v0.0.1`, or `v0.1.0rc1` for a pre-release) publishes the wheels and the sdist with
this version on PyPI (`.github/workflows/release.yml`). The version is in no file; without a tag, builds get a
development version such as `0.1.devN`.

### C++ tests and demo

The C++ tests need the googletest submodule:

```
git submodule update --init
cmake -B build && cmake --build build
./build/test/prodigy_ginac_test
```

The CMake options `PRODIGY_GINAC_BUILD_TESTS` and `PRODIGY_GINAC_BUILD_DEMO` (both on by default, off for the wheels)
switch the tests and the demo executable.

## License

The source code in this repository is licensed under the Apache License 2.0 (`LICENSE`).

The wheels on PyPI also contain statically linked copies of
[GiNaC](https://www.ginac.de) and [CLN](https://www.ginac.de/CLN/) (GPL-2.0-or-later) and
[GMP](https://gmplib.org) (LGPL-3.0-or-later or GPL-2.0-or-later). A wheel as a whole is therefore distributed under
the terms of the GNU General Public License, version 3 or later, the GPL version compatible with the Apache License 2.0.
The license texts of these libraries are in the wheel's `.dist-info/licenses/third_party` directory; their source
code is available from the links above, in the versions pinned in `scripts/build-deps.sh`.
