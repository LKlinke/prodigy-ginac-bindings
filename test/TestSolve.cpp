#include <algorithm>
#include <map>
#include <string>
#include <vector>
#include "gtest/gtest.h"
#include "Dist.h"
#include "Solve.h"

using namespace prodigy;
using namespace GiNaC;

namespace {

    using Expected = std::map<std::string, ex>;

    bool isSolution(const exmap& solution, const Expected& expected) {
        return solution.size() == expected.size() &&
               std::all_of(solution.begin(), solution.end(), [&expected](const auto& entry) {
                   auto it = expected.find(ex_to<symbol>(entry.first).get_name());
                   return it != expected.end() && (entry.second - it->second).normal().is_zero();
               });
    }

    // the solutions as names -> values in any order; the result must be complete
    void expectSolutions(const SystemSolutions& result, const std::vector<Expected>& expected) {
        EXPECT_TRUE(result.complete) << result.reason;
        EXPECT_EQ(result.reason, "");
        EXPECT_EQ(result.solutions.size(), expected.size());
        for (const auto& e : expected) {
            EXPECT_TRUE(std::any_of(result.solutions.begin(), result.solutions.end(),
                                    [&e](const exmap& solution) { return isSolution(solution, e); }));
        }
    }

    void expectNone(const SystemSolutions& result) {
        expectSolutions(result, {});
    }

}

// Solving itself is tested in python/test_solve_system.py, which also runs for the wheels; these tests are for what
// python does not reach

TEST(Solve, inexactNumber) {
    symbol a("a");
    EXPECT_THROW(solveSystem({a - ex(numeric(0.1))}, {a}), not_implemented_error);
}

TEST(Solve, control) {
    symbol a("a");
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

TEST(Solve, denominators) {
    // those of the expression the equations come from: zero for all b after a = 1-b, or only for b = 2
    symbol a("a"), b("b"), x("x");
    expectNone(solveSystem({a + b - 1}, {a, b}, {a + b - 1}));
    EXPECT_EQ(solveSystem({a + b - 1}, {a, b}, {b - 2}).solutions.size(), 1u);
    // one of two solutions, also with a root in the denominator: a - 1 + (a^2 - 1)*sqrt(x) vanishes for a = 1
    expectSolutions(solveSystem({a * a - 1}, {a}, {a - 1 + (a * a - 1) * sqrt(x)}), {{{"a", -1}}});
}
