# GiNaC recognises its types by dynamic_cast, which compares type infos; on macOS a type info that is hidden in the
# extension module is not GiNaC's own, and a GiNaC::lst made in python/bindings.cpp was taken for one expression
import prodigy_ginac as pg


def test_a_list_made_in_the_module_is_a_list_for_ginac():
    # taken for one expression, {a, b} does not occur in 1/(a*b), which is then "polynomial in it"
    assert not pg._is_polynomial_in("1/(a*b)", ["a", "b"])
    assert pg._is_polynomial_in("a*b + a^2/c", ["a", "b"])
