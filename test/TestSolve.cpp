#include "gtest/gtest.h"
#include "Dist.h"
#include "Solve.h"

using namespace prodigy;
using namespace GiNaC;

namespace {

    // the solution as names -> values, compared after normal()
    void expectSolution(const std::optional<exmap>& solution, const std::map<std::string, ex>& expected) {
        ASSERT_TRUE(solution.has_value());
        ASSERT_EQ(solution->size(), expected.size());
        for (const auto& entry : *solution) {
            std::string name = ex_to<symbol>(entry.first).get_name();
            ASSERT_TRUE(expected.count(name)) << name;
            EXPECT_TRUE((entry.second - expected.at(name)).normal().is_zero()) << name << " = " << entry.second;
        }
    }

}

TEST(Solve, unique) {
    symbol a("a"), b("b");
    expectSolution(linearSolve({a + b - 1, a - b}, std::vector<ex>{a, b}), {{"a", numeric(1, 2)}, {"b", numeric(1, 2)}});
    // rational coefficients, more equations than unknowns but consistent
    expectSolution(linearSolve({a / 3 - numeric(1, 6), 2 * a - 1, b + a / 2}, std::vector<ex>{a, b}),
                   {{"a", numeric(1, 2)}, {"b", numeric(-1, 4)}});
}

TEST(Solve, symbolicCoefficients) {
    symbol a("a"), b("b"), p("p");
    // other symbols are generic coefficients: values may divide by them
    expectSolution(linearSolve({p * a - 1, a + b - p}, std::vector<ex>{a, b}), {{"a", 1 / p}, {"b", p - 1 / p}});
    // a = 1 and a = p hold together only for p = 1: no solution for all p
    EXPECT_FALSE(linearSolve({a - 1, a - p}, std::vector<ex>{a}).has_value());
}

TEST(Solve, none) {
    symbol a("a"), b("b");
    EXPECT_FALSE(linearSolve({a + b - 1, a + b - 2}, std::vector<ex>{a, b}).has_value());
    EXPECT_FALSE(linearSolve({ex(1)}, std::vector<ex>{a}).has_value());
}

TEST(Solve, underdetermined) {
    symbol a("a"), b("b"), c("c");
    // the free unknowns are left out and occur in the values of the others
    std::optional<exmap> solution = linearSolve({a + b - 1}, std::vector<ex>{a, b});
    ASSERT_TRUE(solution.has_value());
    ASSERT_EQ(solution->size(), 1u);
    ex value = solution->begin()->second;
    ex free = solution->begin()->first.is_equal(a) ? ex(b) : ex(a);
    EXPECT_TRUE((solution->begin()->first + free - 1).subs(solution->begin()->first == value).normal().is_zero());
    // an unknown in no equation is free
    expectSolution(linearSolve({a - 2}, std::vector<ex>{a, c}), {{"a", 2}});
    // no equation (or only zeros): everything free
    expectSolution(linearSolve({}, std::vector<ex>{a, b}), {});
    expectSolution(linearSolve({a - a}, std::vector<ex>{a, b}), {});
}

TEST(Solve, parameterFree) {
    symbol p("p");
    expectSolution(linearSolve({ex(0), p - p}, std::vector<ex>{}), {});
    EXPECT_FALSE(linearSolve({p}, std::vector<ex>{}).has_value());
    EXPECT_FALSE(linearSolve({ex(numeric(1, 2))}, std::vector<ex>{}).has_value());
}

TEST(Solve, nonlinearRefused) {
    symbol a("a"), b("b"), x("x");
    EXPECT_THROW(linearSolve({a * b - 1}, std::vector<ex>{a, b}), not_implemented_error);
    EXPECT_THROW(linearSolve({pow(a, 2) - 1}, std::vector<ex>{a}), not_implemented_error);
    EXPECT_THROW(linearSolve({1 / a - 2}, std::vector<ex>{a}), not_implemented_error);
    EXPECT_THROW(linearSolve({exp(a) - 2}, std::vector<ex>{a}), not_implemented_error);
    EXPECT_THROW(linearSolve({a - 1, (a + 1) * (b - 1)}, std::vector<ex>{a, b}), not_implemented_error);
    // nonlinear in the other symbols is fine
    expectSolution(linearSolve({a * x * x - exp(x)}, std::vector<ex>{a}), {{"a", exp(x) / (x * x)}});
    // a product that cancels after expansion is linear
    expectSolution(linearSolve({(a + 1) * (b + 1) - a * b - 3, a - b}, std::vector<ex>{a, b}), {{"a", 1}, {"b", 1}});
    try {
        linearSolve({a * b}, std::vector<ex>{a, b});
        FAIL();
    } catch (const not_implemented_error& e) {
        EXPECT_NE(std::string(e.what()).find("not linear"), std::string::npos) << e.what();
        EXPECT_NE(std::string(e.what()).find("#44"), std::string::npos) << e.what();
    }
    EXPECT_THROW(linearSolve({a}, std::vector<ex>{a + 1}), std::invalid_argument);
}

TEST(Solve, coefficientEquations) {
    // a*x + b = x/2 + 1/3: a = 1/2, b = 1/3
    symbol a("a"), b("b");
    possymbol x("x"), y("y");
    std::vector<ex> equations = coefficientEquations(a * x + b - x / 2 - numeric(1, 3), {x});
    EXPECT_EQ(equations.size(), 2u);
    expectSolution(linearSolve(equations, std::vector<ex>{a, b}), {{"a", numeric(1, 2)}, {"b", numeric(1, 3)}});
    // two variables, a rational function: the numerator's coefficients
    EXPECT_EQ(coefficientEquations((a * x * y + b * y - x * y) / (1 - x / 2), {x, y}).size(), 2u);
    EXPECT_TRUE(coefficientEquations(ex(0), {x}).empty());
    EXPECT_THROW(coefficientEquations(exp(x) - a, {x}), not_implemented_error);
    EXPECT_THROW(coefficientEquations(log(1 - x) * a, {x}), not_implemented_error);
}

TEST(Solve, distSolveParameters) {
    Dist template_("a*x + b", {"a", "b"});
    Dist target("x/2 + 1/3");
    auto solution = (template_ - target).solveParameters({"a", "b"});
    ASSERT_TRUE(solution.has_value());
    EXPECT_EQ(solution->size(), 2u);
    EXPECT_TRUE((solution->at("a") - numeric(1, 2)).is_zero());
    EXPECT_TRUE((solution->at("b") - numeric(1, 3)).is_zero());
    // a geometric template I = c/(1 - x/2) against Psi(I) = 1/2 + x/2*I: c = 1/2
    Dist geometric("c/(1-x/2)", {"c"});
    Dist psi = Dist("1/2") + Dist("x/2") * geometric;
    solution = (geometric - psi).solveParameters({"c"});
    ASSERT_TRUE(solution.has_value());
    EXPECT_TRUE((solution->at("c") - numeric(1, 2)).is_zero());
    // symbolic: a*x + b = p*x with the parameter p not an unknown
    solution = (Dist("a*x + b", {"a", "b", "p"}) - Dist("p*x", {"p"})).solveParameters({"a", "b"});
    ASSERT_TRUE(solution.has_value());
    EXPECT_EQ(solution->size(), 2u);
    std::ostringstream a, b;
    a << solution->at("a");
    b << solution->at("b");
    EXPECT_EQ(a.str(), "p");
    EXPECT_EQ(b.str(), "0");
    // none: a*x = x + 1
    EXPECT_FALSE((Dist("a*x", {"a"}) - Dist("x + 1")).solveParameters({"a"}).has_value());
    // underdetermined: (a + b)*x = x leaves b free
    solution = (Dist("(a + b)*x", {"a", "b"}) - Dist("x")).solveParameters({"a", "b"});
    ASSERT_TRUE(solution.has_value());
    EXPECT_EQ(solution->size(), 1u);
    // no parameters to solve for
    solution = (Dist("x/2") - Dist("x/2")).solveParameters({});
    ASSERT_TRUE(solution.has_value());
    EXPECT_TRUE(solution->empty());
    EXPECT_FALSE((Dist("x/2") - Dist("x/3")).solveParameters({}).has_value());
    // nonlinear and non-rational refused, variables are no unknowns
    EXPECT_THROW((Dist("a^2*x", {"a"}) - Dist("x/4")).solveParameters({"a"}), not_implemented_error);
    EXPECT_THROW((Dist("a*exp(x-1)", {"a"}) - Dist("exp(x-1)")).solveParameters({"a"}), not_implemented_error);
    EXPECT_THROW(Dist("a*x", {"a"}).solveParameters({"x"}), std::invalid_argument);
    EXPECT_THROW(Dist("a*x", {"a"}).solveParameters({"Pi"}), std::invalid_argument);
}

TEST(Solve, denominatorFilter) {
    // the coefficient equations of ((a-b)*x + a-1)/((b-1)*x + a-b) give a = b = 1, which makes the denominator
    // (no common factor with the numerator) identically zero: a spurious root, no solution
    Dist spurious("((a-b)*x + a-1)/((b-1)*x + a-b)", {"a", "b"});
    EXPECT_FALSE(spurious.solveParameters({"a", "b"}).has_value());
    symbol a("a"), b("b");
    EXPECT_FALSE(linearSolve({a - b, a - 1}, std::vector<ex>{a, b}, {a - b}).has_value());
    // partial: (a+b-1)*x/(b-2) gives a = 1-b; the denominator b-2 is zero only for b = 2, so the solution is kept
    auto partial = Dist("(a+b-1)*x/(b-2)", {"a", "b"}).solveParameters({"a", "b"});
    ASSERT_TRUE(partial.has_value());
    ASSERT_EQ(partial->size(), 1u);
    // the same as a denominator for linearSolve: zero for all b after a = 1-b, the solution is dropped
    EXPECT_FALSE(linearSolve({a + b - 1}, std::vector<ex>{a, b}, {a + b - 1}).has_value());
    EXPECT_TRUE(linearSolve({a + b - 1}, std::vector<ex>{a, b}, {b - 2}).has_value());
}
