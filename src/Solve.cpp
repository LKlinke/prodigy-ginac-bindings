#include "Solve.h"

#include <sstream>
#include "Exceptions.h"

using namespace GiNaC;

namespace prodigy {

    namespace {

        std::string text(const ex& e) {
            std::ostringstream s;
            s << e;
            return s.str();
        }

        // the elements of 'l' as "{a, b}", element by element (see isPolynomialIn: printing a lst failed in the python
        // module with std::bad_cast in the same situation)
        std::string text(const lst& l) {
            std::string res = "{";
            for (auto it = l.begin(); it != l.end(); ++it) {
                res += (it == l.begin() ? "" : ", ") + text(*it);
            }
            return res + "}";
        }

        // whether 'e' is a polynomial in every symbol of 'symbols', one symbol at a time: GiNaC's is_polynomial(lst)
        // recognises the list by dynamic_cast, which failed in the python module on macOS while python/bindings.cpp
        // (compiled with hidden visibility) instantiated lst; the list was then taken for one expression
        bool isPolynomialIn(const ex& e, const lst& symbols) {
            for (const auto& s : symbols) {
                if (!e.is_polynomial(s)) {
                    return false;
                }
            }
            return true;
        }

        // whether the expanded 'e' is a polynomial of total degree at most 1 in 'unknowns': each unknown u is scaled
        // by a new symbol t (u -> t*u), the result must be a polynomial in t (and the unknowns) of degree <= 1
        bool isLinear(const ex& e, const lst& unknowns) {
            if (!isPolynomialIn(e, unknowns)) {
                return false;
            }
            symbol t("t");
            exmap scaled;
            for (const auto& u : unknowns) {
                scaled[u] = t * u;
            }
            return e.subs(scaled, subs_options::no_pattern).expand().degree(t) <= 1;
        }

        void collectCoefficients(const ex& p, const std::vector<ex>& variables, size_t i, std::vector<ex>& out) {
            if (p.is_zero()) {
                return;
            }
            if (i == variables.size()) {
                out.push_back(p);
                return;
            }
            const ex& x = variables[i];
            for (int d = p.ldegree(x); d <= p.degree(x); ++d) {
                collectCoefficients(p.coeff(x, d), variables, i + 1, out);
            }
        }

    }

    std::optional<exmap> linearSolve(const std::vector<ex>& equations, const std::vector<ex>& unknownSymbols,
                                     const std::vector<ex>& denominators) {
        lst unknowns;
        for (const auto& u : unknownSymbols) {
            if (!is_a<symbol>(u)) {
                throw std::invalid_argument("unknown " + text(u) + " is not a symbol");
            }
            unknowns.append(u);
        }
        lst system;
        for (const auto& equation : equations) {
            ex e = equation.expand();
            if (!isLinear(e, unknowns)) {
                throw not_implemented_error("the equation " + text(equation) + " = 0 is not linear in the unknowns " +
                                            text(unknowns) + "; nonlinear systems are not solved "
                                            "(prodigy-ginac-bindings#44)");
            }
            if (!e.normal().is_zero()) {
                system.append(e == 0);
            }
        }
        exmap solution;
        if (system.nops() == 0) {
            return solution;  // every equation is 0: all unknowns are free
        }
        if (unknowns.nops() == 0) {
            return std::nullopt;  // a non-zero equation without unknowns
        }
        // GiNaC returns an empty list if the system has no solution, u == u for every free unknown
        ex solved = lsolve(system, unknowns);
        if (solved.nops() == 0) {
            return std::nullopt;
        }
        exmap all;
        for (const auto& relation : solved) {
            all[relation.op(0)] = relation.op(1).normal();
            if (!relation.op(1).is_equal(relation.op(0))) {
                solution[relation.op(0)] = all[relation.op(0)];
            }
        }
        for (const auto& equation : system) {
            if (!equation.op(0).subs(all, subs_options::no_pattern).normal().is_zero()) {
                throw not_implemented_error("lsolve's solution " + text(ex_to<lst>(solved)) +
                                            " fails the check on the equation " + text(equation.op(0)) + " = 0");
            }
        }
        // no proposal that makes a denominator identically zero (for all values of the free unknowns and the other
        // symbols); the equations' own denominators are free of the unknowns (linearity), checked all the same
        std::vector<ex> allDenominators(denominators);
        for (const auto& equation : equations) {
            allDenominators.push_back(equation.normal().denom());
        }
        for (const auto& denominator : allDenominators) {
            if (denominator.subs(all, subs_options::no_pattern).normal().is_zero()) {
                return std::nullopt;
            }
        }
        return solution;
    }

    std::vector<ex> coefficientEquations(const ex& e, const exset& variables) {
        ex numerator = e.normal().numer().expand();
        lst variableList;
        std::vector<ex> variableVector;
        for (const auto& x : variables) {
            variableList.append(x);
            variableVector.push_back(x);
        }
        if (!isPolynomialIn(numerator, variableList)) {
            throw not_implemented_error("the coefficient equations of " + text(e) + " in the variables " +
                                        text(variableList) + " are not computed: the numerator " + text(numerator) +
                                        " is not a polynomial in the variables");
        }
        std::vector<ex> equations;
        collectCoefficients(numerator, variableVector, 0, equations);
        return equations;
    }

}
