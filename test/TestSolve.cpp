#include <algorithm>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "gtest/gtest.h"
#include "Dist.h"
#include "Solve.h"

using namespace prodigy;
using namespace GiNaC;

namespace {

    using Expected = std::map<std::string, ex>;

    // equal after normal(), or numerically for numbers: sqrt(3)*sqrt(6)/3 and sqrt(2) have no common normal form
    bool isEqual(const ex& a, const ex& b) {
        const ex difference = (a - b).normal();
        const ex value = difference.evalf();
        return difference.is_zero() || (is_a<numeric>(value) && abs(ex_to<numeric>(value)) < numeric(1e-12));
    }

    bool isSolution(const exmap& solution, const Expected& expected) {
        return solution.size() == expected.size() &&
               std::all_of(solution.begin(), solution.end(), [&expected](const auto& entry) {
                   auto it = expected.find(ex_to<symbol>(entry.first).get_name());
                   return it != expected.end() && isEqual(entry.second, it->second);
               });
    }

    template<typename Entries>
    std::string text(const Entries& entries) {
        std::ostringstream stream;
        for (const auto& [name, value] : entries) stream << name << " = " << value << "; ";
        return stream.str();
    }

    std::string text(const std::vector<exmap>& solutions) {
        std::string result;
        for (const exmap& solution : solutions) result += "{" + text<exmap>(solution) + "} ";
        return result;
    }

    // the solutions as names -> values in any order; the result must be complete
    void expectSolutions(const SystemSolutions& result, const std::vector<Expected>& expected) {
        EXPECT_TRUE(result.complete) << result.reason;
        EXPECT_EQ(result.reason, "");
        EXPECT_EQ(result.solutions.size(), expected.size());
        for (const auto& e : expected) {
            EXPECT_TRUE(std::any_of(result.solutions.begin(), result.solutions.end(),
                                    [&e](const exmap& solution) { return isSolution(solution, e); }))
                << "missing: " << text(e) << "\nreturned: " << text(result.solutions);
        }
    }

    void expectNone(const SystemSolutions& result) {
        expectSolutions(result, {});
    }

    void expectNotSolved(const SystemSolutions& result, const std::string& reason, size_t solutions = 0) {
        EXPECT_FALSE(result.complete);
        EXPECT_NE(result.reason.find(reason), std::string::npos) << result.reason;
        EXPECT_EQ(result.solutions.size(), solutions);
    }

}

TEST(Solve, unique) {
    symbol a("a"), b("b");
    expectSolutions(solveSystem({a + b - 1, a - b}, {a, b}), {{{"a", numeric(1, 2)}, {"b", numeric(1, 2)}}});
    // rational coefficients, more equations than unknowns but consistent
    expectSolutions(solveSystem({a / 3 - numeric(1, 6), 2 * a - 1, b + a / 2}, {a, b}),
                    {{{"a", numeric(1, 2)}, {"b", numeric(-1, 4)}}});
}

TEST(Solve, symbolicCoefficients) {
    symbol a("a"), b("b"), p("p"), x("x");
    // other symbols are generic coefficients: values may divide by them
    expectSolutions(solveSystem({p * a - 1, a + b - p}, {a, b}), {{{"a", 1 / p}, {"b", p - 1 / p}}});
    // a = 1 and a = p hold together only for p = 1: no solution for all p
    expectNone(solveSystem({a - 1, a - p}, {a}));
    // nonlinear and not rational in the other symbols
    expectSolutions(solveSystem({a * x * x - exp(x)}, {a}), {{{"a", exp(x) / (x * x)}}});
}

TEST(Solve, none) {
    symbol a("a"), b("b");
    expectNone(solveSystem({a + b - 1, a + b - 2}, {a, b}));
    expectNone(solveSystem({ex(1)}, {a}));
}

TEST(Solve, underdetermined) {
    symbol a("a"), b("b"), c("c");
    // the free unknowns are left out and occur in the values of the others
    SystemSolutions result = solveSystem({a + b - 1}, {a, b});
    EXPECT_TRUE(result.complete);
    ASSERT_EQ(result.solutions.size(), 1u);
    ASSERT_EQ(result.solutions[0].size(), 1u);
    auto [unknown, value] = *result.solutions[0].begin();
    ex free = unknown.is_equal(a) ? ex(b) : ex(a);
    EXPECT_TRUE((value + free - 1).normal().is_zero());
    // an unknown in no equation is free
    expectSolutions(solveSystem({a - 2}, {a, c}), {{{"a", 2}}});
    // no equation (or only zeros): everything free
    expectSolutions(solveSystem({}, {a, b}), {{}});
    expectSolutions(solveSystem({a - a}, {a, b}), {{}});
}

TEST(Solve, parameterFree) {
    symbol p("p");
    expectSolutions(solveSystem({ex(0), p - p}, {}), {{}});
    expectNone(solveSystem({p}, {}));
    expectNone(solveSystem({ex(numeric(1, 2))}, {}));
}

TEST(Solve, polynomialSystems) {
    symbol a("a"), b("b"), c("c");
    expectSolutions(solveSystem({a * b - 1}, {a, b}), {{{"a", 1 / b}}});
    expectSolutions(solveSystem({pow(a, 2) - 1}, {a}), {{{"a", 1}}, {{"a", -1}}});
    expectSolutions(solveSystem({1 / a - 2}, {a}), {{{"a", numeric(1, 2)}}});
    expectSolutions(solveSystem({a - 1, (a + 1) * (b - 1)}, {a, b}), {{{"a", 1}, {"b", 1}}});
    // a product that cancels after expansion
    expectSolutions(solveSystem({(a + 1) * (b + 1) - a * b - 3, a - b}, {a, b}), {{{"a", 1}, {"b", 1}}});
    // the case that a coefficient vanishes: b = 0 needs c = 0, otherwise a = c (a is free)
    expectSolutions(solveSystem({a * b - c, b * b - b}, {a, b, c}), {{{"b", 0}, {"c", 0}}, {{"b", 1}, {"c", a}}});
    // a common factor of equations in one unknown: a^4 - 1 and a^6 - 1 have a^2 - 1 in common
    expectSolutions(solveSystem({pow(a, 4) + pow(a, 3) + a * a + a, pow(a, 6) - 1}, {a}), {{{"a", -1}}});
    // two circles through the points (0, 1) and (1, 0)
    expectSolutions(solveSystem({a * a + b * b - 1, a * a + b * b - a - b}, {a, b}),
                    {{{"a", 0}, {"b", 1}}, {{"a", 1}, {"b", 0}}});
}

TEST(Solve, squareRoots) {
    symbol a("a"), b("b"), p("p");
    ex w = sqrt(ex(3));
    expectSolutions(solveSystem({a * a - 12, b * b - 3}, {a, b}),
                    {{{"a", 2 * w}, {"b", w}}, {{"a", 2 * w}, {"b", -w}}, {{"a", -2 * w}, {"b", w}}, {{"a", -2 * w}, {"b", -w}}});
    expectSolutions(solveSystem({a * a - 2 * a - 2}, {a}), {{{"a", 1 + w}}, {{"a", 1 - w}}});
    expectSolutions(solveSystem({a * a - numeric(3, 4)}, {a}), {{{"a", w / 2}}, {{"a", -w / 2}}});
    // no real solution
    expectNone(solveSystem({a * a + a + 1}, {a}));
    // roots of a symbolic coefficient, whatever its sign; the root of a square is rational
    expectSolutions(solveSystem({a * a - 4 * p}, {a}), {{{"a", 2 * sqrt(p)}}, {{"a", -2 * sqrt(p)}}});
    expectSolutions(solveSystem({a * a - pow(p + 1, 2)}, {a}), {{{"a", p + 1}}, {{"a", -p - 1}}});
    // roots in the equations: sqrt(3) and 1 are independent over the rational numbers
    expectSolutions(solveSystem({a * w - 3, b * sqrt(ex(12)) - a}, {a, b}), {{{"a", w}, {"b", numeric(1, 2)}}});
    expectNone(solveSystem({(a - 1) * w + b, a - 2, b - 1}, {a, b}));
    // a root of the equations and one of the solution
    expectSolutions(solveSystem({a * a - 2, b - a * w}, {a, b}),
                    {{{"a", sqrt(ex(2))}, {"b", sqrt(ex(2)) * w}}, {{"a", -sqrt(ex(2))}, {"b", -sqrt(ex(2)) * w}}});
}

TEST(Solve, notSolved) {
    symbol a("a"), b("b"), x("x");
    const std::string reason = "no unknown can be isolated";
    expectNotSolved(solveSystem({pow(a, 3) - 2}, {a}), reason);
    expectNotSolved(solveSystem({a * a - 2, b * b - 3}, {a, b}), reason);           // a second root
    expectNotSolved(solveSystem({a * a - 2 * a - 2, b * b - 1 + a}, {a, b}), reason);  // a root of a root
    expectNotSolved(solveSystem({a * a + b * b - 1}, {a, b}), reason);              // a curve
    // what the other cases give is kept
    expectNotSolved(solveSystem({(a - 1) * (pow(a, 3) - 2)}, {a}), reason, 1);
    // exp(2*x) = exp(x)^2 is not known, so solutions may be missing
    expectNotSolved(solveSystem({a * exp(x) - exp(2 * x)}, {a}), "may depend on each other", 1);
    // complex coefficients: linear equations only
    expectSolutions(solveSystem({a * I - 1}, {a}), {{{"a", -I}}});
    expectNotSolved(solveSystem({a * a * I - 1}, {a}), reason);
}

TEST(Solve, refused) {
    symbol a("a"), b("b"), p("p");
    for (const ex& e : {exp(a) - 2, sqrt(a) - 1, pow(p, a) - 1, pow(a, p) - 1}) {
        try {
            solveSystem({b - 1, e}, {a, b});
            FAIL() << e;
        } catch (const not_implemented_error& error) {
            EXPECT_NE(std::string(error.what()).find("not rational in the unknowns"), std::string::npos) << error.what();
        }
    }
    EXPECT_THROW(solveSystem({a - ex(numeric(0.1))}, {a}), not_implemented_error);  // not exact
    EXPECT_THROW(solveSystem({a}, {a + 1}), std::invalid_argument);
}

TEST(Solve, control) {
    symbol a("a");
    expectNotSolved(solveSystem({a - 1}, {a}, {}, SolveControl(0.0)), "time limit reached");
    expectSolutions(solveSystem({a - 1}, {a}, {}, SolveControl(60.0)), {{{"a", 1}}});
    EXPECT_THROW(SolveControl(-1.0), std::invalid_argument);
    // an exception of the callback ends the computation
    struct stopped {};
    EXPECT_THROW(solveSystem({a - 1}, {a}, {}, SolveControl(std::nullopt, [] { throw stopped(); })), stopped);
}

TEST(Solve, coefficientEquations) {
    // a*x + b = x/2 + 1/3: a = 1/2, b = 1/3
    symbol a("a"), b("b");
    possymbol x("x"), y("y");
    CoefficientEquations system = coefficientEquations(a * x + b - x / 2 - numeric(1, 3), {x}, {a, b});
    EXPECT_EQ(system.equations.size(), 2u);
    EXPECT_EQ(system.dependent, "");
    expectSolutions(solveSystem(system.equations, {a, b}), {{{"a", numeric(1, 2)}, {"b", numeric(1, 3)}}});
    // two variables, a rational function: the numerator's coefficients
    EXPECT_EQ(coefficientEquations((a * x * y + b * y - x * y) / (1 - x / 2), {x, y}, {a, b}).equations.size(), 2u);
    EXPECT_TRUE(coefficientEquations(ex(0), {x}, {}).equations.empty());
    // functions of the variables are further variables
    system = coefficientEquations(a * exp(x) - exp(x) + b * x, {x}, {a, b});
    EXPECT_EQ(system.equations.size(), 2u);
    EXPECT_EQ(system.dependent, "");
    system = coefficientEquations(a * sqrt(1 - x * x) * sqrt(1 - x * x) + b * sqrt(1 - x * x), {x}, {a, b});
    EXPECT_EQ(system.equations.size(), 3u);  // a, -a (of x^2) and b (of the root)
    EXPECT_NE(coefficientEquations(a * exp(x) - exp(2 * x), {x}, {a}).dependent, "");
    EXPECT_THROW(coefficientEquations(exp(a * x), {x}, {a}), not_implemented_error);
}

TEST(Solve, distSolveParameters) {
    Dist template_("a*x + b", {"a", "b"});
    Dist target("x/2 + 1/3");
    expectSolutions((template_ - target).solveParameters({"a", "b"}), {{{"a", numeric(1, 2)}, {"b", numeric(1, 3)}}});
    // a geometric template I = c/(1 - x/2) against Psi(I) = 1/2 + x/2*I: c = 1/2
    Dist geometric("c/(1-x/2)", {"c"});
    Dist psi = Dist("1/2") + Dist("x/2") * geometric;
    expectSolutions((geometric - psi).solveParameters({"c"}), {{{"c", numeric(1, 2)}}});
    // symbolic: a*x + b = p*x with the parameter p not an unknown
    SystemSolutions result = (Dist("a*x + b", {"a", "b", "p"}) - Dist("p*x", {"p"})).solveParameters({"a", "b"});
    ASSERT_EQ(result.solutions.size(), 1u);
    std::map<std::string, std::string> texts;
    for (const auto& entry : result.solutions[0]) {
        std::ostringstream value;
        value << entry.second;
        texts[ex_to<symbol>(entry.first).get_name()] = value.str();
    }
    EXPECT_EQ(texts, (std::map<std::string, std::string>{{"a", "p"}, {"b", "0"}}));
    // none: a*x = x + 1
    expectNone((Dist("a*x", {"a"}) - Dist("x + 1")).solveParameters({"a"}));
    // underdetermined: (a + b)*x = x leaves b free
    result = (Dist("(a + b)*x", {"a", "b"}) - Dist("x")).solveParameters({"a", "b"});
    ASSERT_EQ(result.solutions.size(), 1u);
    EXPECT_EQ(result.solutions[0].size(), 1u);
    // no parameters to solve for
    expectSolutions((Dist("x/2") - Dist("x/2")).solveParameters({}), {{}});
    expectNone((Dist("x/2") - Dist("x/3")).solveParameters({}));
    // nonlinear, not rational in the variables
    expectSolutions((Dist("a^2*x", {"a"}) - Dist("x/4")).solveParameters({"a"}),
                    {{{"a", numeric(1, 2)}}, {{"a", numeric(-1, 2)}}});
    expectSolutions((Dist("a*exp(x-1)", {"a"}) - Dist("exp(x-1)")).solveParameters({"a"}), {{{"a", 1}}});
    // an unknown in a function is refused, variables are no unknowns
    EXPECT_THROW(Dist("exp(a*x)", {"a"}).solveParameters({"a"}), not_implemented_error);
    EXPECT_THROW(Dist("a*x", {"a"}).solveParameters({"x"}), std::invalid_argument);
    EXPECT_THROW(Dist("a*x", {"a"}).solveParameters({"Pi"}), std::invalid_argument);
}

TEST(Solve, denominatorFilter) {
    // the coefficient equations of ((a-b)*x + a-1)/((b-1)*x + a-b) give a = b = 1, which makes the denominator
    // (no common factor with the numerator) identically zero: a spurious root, no solution
    expectNone(Dist("((a-b)*x + a-1)/((b-1)*x + a-b)", {"a", "b"}).solveParameters({"a", "b"}));
    symbol a("a"), b("b"), x("x");
    expectNone(solveSystem({a - b, a - 1}, {a, b}, {a - b}));
    // partial: (a+b-1)*x/(b-2) gives a = 1-b; the denominator b-2 is zero only for b = 2, so the solution is kept
    EXPECT_EQ(Dist("(a+b-1)*x/(b-2)", {"a", "b"}).solveParameters({"a", "b"}).solutions.size(), 1u);
    // the same as a denominator for solveSystem: zero for all b after a = 1-b, the solution is dropped
    expectNone(solveSystem({a + b - 1}, {a, b}, {a + b - 1}));
    EXPECT_EQ(solveSystem({a + b - 1}, {a, b}, {b - 2}).solutions.size(), 1u);
    // one of two solutions, also with a root in the denominator: a - 1 + (a^2 - 1)*sqrt(x) vanishes for a = 1
    expectSolutions(solveSystem({a * a - 1}, {a}, {a - 1}), {{{"a", -1}}});
    expectSolutions(solveSystem({a * a - 1}, {a}, {a - 1 + (a * a - 1) * sqrt(x)}), {{{"a", -1}}});
}
