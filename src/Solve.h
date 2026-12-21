#ifndef PRODIGY_SOLVE_H
#define PRODIGY_SOLVE_H

#include <optional>
#include <vector>
#include <ginac/ginac.h>

namespace prodigy {

    /*
     * the solution of the system 'equations' = 0 (each an expression meaning = 0) in 'unknowns' (symbols), by GiNaC's
     * lsolve (Gaussian elimination with exact arithmetic):
     *   unique solution   the value of every unknown, in the other symbols only
     *   underdetermined   the values of the determined unknowns, which may contain the free unknowns; the free
     *                     unknowns are not in the map (they keep their names: values for them are arbitrary)
     *   no solution       std::nullopt
     * All other symbols are symbolic coefficients and treated as generic: a solution must hold for all their values
     * (e.g. a = 1, a = p has none), and a value may divide by an expression in them that vanishes for some values
     * (p*a = 1 gives a = 1/p). With no unknowns, the solution is the empty map if every equation is zero, else none.
     * Every solution is checked before it is returned: substituted into each equation, normal() gives 0.
     * A solution that makes one of 'denominators' or a denominator of an equation (after normal()) identically zero,
     * i.e. for all values of the free unknowns and the other symbols, is no solution: std::nullopt. (The equations'
     * own denominators are free of the unknowns, since the equations are linear; 'denominators' are those of an
     * expression the equations come from, e.g. the gf of solveParameters.)
     * Throws not_implemented_error (NotImplementedError in python) naming the equation if one is not linear in the
     * unknowns (a product or power of unknowns, an unknown in a denominator or in a function such as exp); this is
     * checked before lsolve is called. Nonlinear systems are open (prodigy-ginac-bindings#44).
     */
    std::optional<GiNaC::exmap> linearSolve(const std::vector<GiNaC::ex>& equations,
                                            const std::vector<GiNaC::ex>& unknowns,
                                            const std::vector<GiNaC::ex>& denominators = {});

    /*
     * the coefficient equations of 'e' in 'variables': e = 0 as a function of the variables iff every returned
     * expression (free of the variables) is 0. They are the coefficients of the monomials in the variables of the
     * numerator of e.normal(), which must be a polynomial in the variables (a denominator that vanishes for some
     * values of the other symbols may give spurious solutions there). No equations if e is 0.
     * Throws not_implemented_error if the numerator is not a polynomial in the variables (e.g. exp(x) or log(1-x)).
     */
    std::vector<GiNaC::ex> coefficientEquations(const GiNaC::ex& e, const GiNaC::exset& variables);

}

#endif //PRODIGY_SOLVE_H
