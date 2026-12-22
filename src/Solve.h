#ifndef PRODIGY_SOLVE_H
#define PRODIGY_SOLVE_H

#include <chrono>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include <ginac/ginac.h>

namespace prodigy {

    // thrown by SolveControl::step when the time limit is reached; solveSystem and Dist::solveParameters catch it
    class time_limit_reached : public std::runtime_error {
    public:
        time_limit_reached() : std::runtime_error("time limit reached") {}
    };

    /*
     * what may stop a long computation: 'onStep' is called between any two steps and may throw (the python bindings
     * let python handle signals there; its exception ends the computation), and a time limit in seconds, counted from
     * the construction. One operation of GiNaC (normal, factor, gcd) is one step and cannot be interrupted.
     * Throws std::invalid_argument if the time limit is negative or not a number.
     */
    class SolveControl {
    public:
        explicit SolveControl(std::optional<double> timeLimit = std::nullopt, std::function<void()> onStep = {});
        void step() const;
    private:
        std::optional<double> _timeLimit;
        std::function<void()> _onStep;
        std::chrono::steady_clock::time_point _start;
    };

    /*
     * the solutions of a system. Each maps the determined unknowns to their values, which may contain the free unknowns;
     * the free unknowns are not in the map (they keep their names: values for them are arbitrary, except where a
     * denominator vanishes).
     *   solutions empty,     complete   the system has no solution
     *   one empty map,       complete   every equation is satisfied already, all unknowns are free
     *   complete is false               there may be further solutions; 'reason' says why they were not found
     */
    struct SystemSolutions {
        std::vector<GiNaC::exmap> solutions;
        bool complete = true;
        std::string reason;  // empty if complete
    };

    /*
     * the real solutions of the system 'equations' = 0 (each an expression meaning = 0) in 'unknowns' (symbols), exact:
     * rational functions of the free unknowns and the other symbols, and at most one square root that is not in the
     * equations. The equations must be rational in the unknowns.
     * All other symbols are symbolic coefficients and treated as generic: a solution must hold for all their values
     * (e.g. a = 1, a = p has none), and a value may divide by an expression in them that vanishes for some values
     * (p*a = 1 gives a = 1/p); a square root of an expression in them is returned whatever its sign. With no unknowns,
     * the solution is the empty map if every equation is zero, else there is none.
     * Terms free of the unknowns that are not rational (exp(x), sqrt(p)) are coefficients, too. If they may depend on
     * each other (exp(x), exp(2*x)), solutions may be missing, and the result is not complete.
     * A solution that makes one of 'denominators' or a denominator of an equation identically zero, i.e. for all values
     * of the free unknowns and the other symbols, is no solution ('denominators' are those of an expression the
     * equations come from, e.g. the gf of solveParameters).
     * Every solution is checked before it is returned: substituted into each equation, it gives 0 exactly.
     *
     * Method: solve for unknowns that occur linearly, factor, and split into cases (see CaseSolver in Solve.cpp). It
     * terminates; what it cannot solve (e.g. an irreducible equation of degree 3) leaves the result incomplete.
     *
     * Throws not_implemented_error (NotImplementedError in python) naming the equation if one is not rational in the
     * unknowns (an unknown in a root or in a function such as exp) or contains an inexact number, std::invalid_argument
     * if an unknown is not a symbol, and what 'onStep' of 'control' throws.
     */
    SystemSolutions solveSystem(const std::vector<GiNaC::ex>& equations, const std::vector<GiNaC::ex>& unknowns,
                                const std::vector<GiNaC::ex>& denominators = {}, const SolveControl& control = SolveControl());

    // the equations of coefficientEquations; if 'dependent' is not empty (it names the terms), they may be too strong
    struct CoefficientEquations {
        std::vector<GiNaC::ex> equations;
        GiNaC::ex denominator;
        std::string dependent;
    };

    /*
     * the coefficient equations of 'e' in 'variables': e = 0 as a function of the variables if every returned
     * expression (free of the variables) is 0. They are the coefficients of the monomials in the variables of the
     * numerator of e.normal(); 'denominator' is its denominator (one that vanishes for some values of the other symbols
     * may give spurious solutions there). No equations if e is 0.
     * A term that is not rational, such as sqrt(1 - x^2) or exp(x), counts as a further variable (a square root s of r
     * with s^2 = r). 'Only if' holds, too, unless these terms may depend on each other ('dependent').
     * Throws not_implemented_error if such a term contains one of 'unknowns', e.g. exp(a*x).
     */
    CoefficientEquations coefficientEquations(const GiNaC::ex& e, const GiNaC::exset& variables,
                                              const std::vector<GiNaC::ex>& unknowns);

}

#endif //PRODIGY_SOLVE_H
