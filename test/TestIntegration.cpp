#include "gtest/gtest.h"
#include "Dist.h"
#include "Integration.h"

#include <vector>

using namespace GiNaC;
using namespace prodigy;

namespace {

    // k, x, y are variables (as in Dist: possymbols), p is a parameter
    possymbol k("k"), x("x"), y("y");
    symbol p("p");
    const exset variables{k, x, y};

    ex parsed(const std::string& s) {
        std::map<std::string, ex> table{{"k", k}, {"x", x}, {"y", y}, {"p", p}};
        return Dist::parse(s, table);
    }

    // a check independent of the one in the bindings: G(0) = 0 and dG/dk = J numerically at a few points near the
    // origin (40 digits), with exp and log evaluated by evalf instead of being rewritten
    void expectIntegral(const ex& G, const ex& J) {
        EXPECT_TRUE(G.subs(k == 0).normal().is_zero()) << G;
        ex difference = G.diff(k) - J;
        long previous = Digits;
        Digits = 40;
        for (const auto& point : std::vector<exmap>{
                {{k, numeric(1, 7)}, {x, numeric(1, 5)}, {y, numeric(1, 11)}, {p, numeric(1, 3)}},
                {{k, numeric(-1, 9)}, {x, numeric(1, 13)}, {y, numeric(2, 7)}, {p, numeric(3, 4)}},
                {{k, numeric(1, 4)}, {x, numeric(-1, 6)}, {y, numeric(1, 3)}, {p, numeric(-5, 2)}}}) {
            ex value = difference.subs(point).evalf();
            ASSERT_TRUE(is_a<numeric>(value)) << value;
            EXPECT_LT(abs(ex_to<numeric>(value)), numeric(1, 1000000000) * numeric(1, 1000000000) * numeric(1, 1000000000))
                    << "J = " << J << ", G = " << G;
        }
        Digits = previous;
    }

    ex integrated(const ex& J) {
        ex G = integralFromZero(J, k, variables);
        expectIntegral(G, J);
        return G;
    }

    void expectOutside(const ex& J, const std::string& reason) {
        try {
            ex G = integralFromZero(J, k, variables);
            ADD_FAILURE() << J << " was integrated to " << G;
        } catch (const integration_error& e) {
            std::string message = e.what();
            EXPECT_NE(message.find(reason), std::string::npos) << message << " (expected: " << reason << ")";
        }
    }

    void expectRejected(const ex& G, const ex& J, const std::string& reason) {
        try {
            checkIntegralFromZero(G, J, k, variables);
            ADD_FAILURE() << G << " was accepted for " << J;
        } catch (const integration_error& e) {
            std::string message = e.what();
            EXPECT_NE(message.find("check failed"), std::string::npos) << message;
            EXPECT_NE(message.find(reason), std::string::npos) << message << " (expected: " << reason << ")";
        }
    }
}

// R: every combination of up to two distinct linear factors with rational coefficients, multiplicities 1 to 3,
// numerators with variables and parameters and of degree up to above that of the denominator
TEST(Integration, rationalWithLinearFactors) {
    std::vector<ex> factors{1 - k, 2 - k, 3 + k, 1 + k / 2, numeric(-2, 3) + 2 * k};
    std::vector<ex> numerators{1, x + p, k * (1 + x), pow(k, 3) * p - y, pow(k, 4)};
    for (size_t i = 0; i < factors.size(); ++i) {
        for (size_t j = i; j < factors.size(); ++j) {
            for (int mi = 1; mi <= 3; ++mi) {
                for (int mj = 0; mj <= (i == j ? 0 : 2); ++mj) {
                    for (const auto& numerator : numerators) {
                        integrated(numerator / (pow(factors[i], mi) * pow(factors[j], mj)));
                    }
                }
            }
        }
    }
}

// R with the slope in other variables, as the ratio and uniform operators produce them
TEST(Integration, rationalWithVariablesInTheSlope) {
    for (int m = 1; m <= 4; ++m) {
        integrated(x / pow(1 - x * k, m));
        integrated(x * pow(y, 2) / ((1 - y * k) * pow(1 - x * y * k, m)));
    }
    integrated(parsed("4*x/(k*x + k - 4)^2"));
    integrated(parsed("-x/(k^3*x^2 - k^2*x^2 - 2*k^2*x + 2*k*x + k - 1)"));
    integrated(parsed("p*y^2*x/((1 - k*y)*(1 - k*p*y*x)^2)"));
}

TEST(Integration, polynomialsAndRemovableSingularities) {
    EXPECT_TRUE(integrated(0).is_zero());
    EXPECT_TRUE((integrated(3 * p) - 3 * p * k).is_zero());
    EXPECT_TRUE((integrated(parsed("k^3/(2*k - 2) - k/(2*k - 2)")) - parsed("k^3/6 + k^2/4")).expand().is_zero());
    integrated(parsed("k*(x*(exp(k) - 1)*exp(-1)/k + (k*exp(k) - exp(k) + 1)*exp(-1)/k)"));
}

TEST(Integration, logShape) {
    // log(P) - log(P(0)) with P primitive and P(0) > 0
    EXPECT_TRUE((integrated(1 / (2 - k)) - (log(ex(2)) - log(2 - k))).is_zero());
    EXPECT_TRUE((integrated(1 / (k - 2)) - (log(2 - k) - log(ex(2)))).is_zero());
    EXPECT_TRUE((integrated(1 / (4 - 2 * k)) - (log(ex(2)) - log(2 - k)) / 2).normal().is_zero());
    EXPECT_TRUE((integrated(1 / (1 - k)) + log(1 - k)).is_zero());
}

// E: k^m*exp(c*k) with rational rates, coefficients with variables, parameters and exp of other variables
TEST(Integration, exponentialPolynomials) {
    std::vector<numeric> rates{-2, numeric(-1, 2), numeric(1, 3), 1, 3};
    for (const auto& c : rates) {
        for (int m = 0; m <= 4; ++m) {
            integrated(pow(k, m) * exp(c * k) * (x + p));
            integrated(pow(k, m) * exp(c * k - 1 + x) / (2 - y));
        }
        integrated(exp(c * k) + k * exp(numeric(1, 2) * k) - pow(k, 2));
        integrated(exp(c * k) * exp(k / 5) * (1 + x * k));
        integrated(pow(exp(c * k), 2) * k);
    }
    EXPECT_TRUE((integrated(exp(k / 2)) - (2 * exp(k / 2) - 2)).is_zero());
}

// L: q(k)*log(a + b*k) with q polynomial, also together with R
TEST(Integration, logarithmsWithPolynomialCoefficients) {
    std::vector<ex> arguments{1 - k, 1 + k / 2, 2 - k, 3 + 2 * k};
    for (const auto& arg : arguments) {
        for (int m = 0; m <= 2; ++m) {
            integrated(pow(k, m) * log(arg) * (1 + x));
            integrated(pow(k, m) * log(arg) * p + 1 / (1 - k));
        }
    }
    // a variable or a parameter in the slope: the result has a removable singularity where the slope is 0
    for (int m = 0; m <= 2; ++m) {
        integrated(pow(k, m) * log(1 - x * k));
        integrated(pow(k, m) * (1 + y) * log(1 - p * x * k));
        integrated(pow(x, m + 1) * pow(k, m) * log(1 - x * k));
    }
    integrated(log(1 - k) + log(2 - k) * k);
    // Yule-Simon: -log(1 - red)
    EXPECT_TRUE((integrated(-log(1 - k)) - (-k * log(1 - k) + k + log(1 - k))).expand().is_zero());
}

TEST(Integration, outsideTheClasses) {
    expectOutside(1 / (4 + pow(k, 2)), "degree 2");
    expectOutside(parsed("p/(k^2*p + 1)"), "degree 2");
    expectOutside(1 / (1 - k - pow(k, 2)), "degree 2");
    expectOutside(exp(k) / (2 - k), "not polynomial");
    expectOutside(parsed("-exp(k - 1)/(x*k - 2)"), "not polynomial");
    expectOutside(exp(k * x), "rational number c");
    expectOutside(exp(pow(k, 2)), "rational number c");
    expectOutside(exp(p * k), "rational number c");
    expectOutside(log(1 - k) / (1 - k / 2), "not polynomial");
    expectOutside(pow(log(1 - k), 2), "power of a logarithm");
    expectOutside(log(1 - k) * log(2 - k), "product of logarithms");
    expectOutside(k * exp(k) * log(1 - k), "exponential and a logarithm");
    expectOutside(log(1 - pow(k, 2)), "not linear");
    expectOutside(sqrt(1 + k), "non-integer power");
    expectOutside(pow(2, k), "in an exponent");
    expectOutside(sin(k), "other than exp and log");
    expectOutside(1 / (1 + exp(k)), "exponential in k in a denominator");
    expectOutside(1 / log(1 - k), "logarithm in k in a denominator");
    expectOutside(numeric(0.5) * k, "inexact number");
    // integrands not analytic at the origin of the variables (for some parameter value): still refused
    expectOutside(1 / (x - k), "not analytic at the origin");
    expectOutside(1 / (x + y - k), "not analytic at the origin");
    expectOutside(1 / k, "not analytic at the origin");
    expectOutside(x / (1 - k / x), "not analytic at the origin");
    expectOutside(1 / (p - k), "not analytic at the origin");
    expectOutside(1 / (1 - k) + 1 / (x - k), "not analytic at the origin");
    expectOutside(log(x + k), "not analytic at the origin");
    expectOutside(k * log(x - k), "not analytic at the origin");
}

// the integrand is analytic at the origin, the closed form only after its terms cancel (a removable singularity
// where a slope or a difference of slopes is 0); accepted, the check is on the integrand (see Integration.h)
TEST(Integration, removableSingularitiesOfTheResult) {
    // Prodigy PR 9, gamblers_ruin: -log(1 - a*x*k)/(a*x), analytic (= k + a*x*k^2/2 + ...)
    possymbol av("a");
    ex G = integralFromZero(1 / (1 - av * x * k), k, exset{k, x, av});
    EXPECT_TRUE((G + log(1 - av * x * k) / (av * x)).normal().is_zero()) << G;
    // 1/(1 - c*m*k) with monomials m in the other variables and polynomial factors
    for (const ex& m : std::vector<ex>{x, x * y, pow(x, 2) * y, p * x, ex(numeric(1, 3)) * y}) {
        integrated(1 / (1 - m * k));
        integrated(1 / (1 - p * m * k));
        integrated((1 + x + pow(k, 2)) / (1 - m * k));
        integrated(pow(k, 2) * (y - p) / (2 - m * k));
        integrated(1 / pow(1 - m * k, 2));
    }
    // a parameter in the slope (removable at p = 1, p = 0), poles that coincide at the origin (at x = y)
    integrated(p / (1 - (1 - p) * k));
    integrated(parsed("(x + y*k)/(p*k + 1)"));
    integrated(1 / ((1 - x * k) * (1 - y * k)));
    integrated((1 + k) / ((1 - x * k) * (2 - p * k) * (3 + y * k)));
    integrated(log(1 - x * k) + k * log(1 + p * y * k) + 1 / (1 - x * y * k));
    // the series of -log(1 - x*k)/x - its value at x = 0 is the limit: k
    EXPECT_EQ(integralFromZero(1 / (1 - x * k), k, variables).series(x == 0, 2).coeff(x, 0), k);
}

TEST(Integration, checkRejectsWrongIntegrals) {
    ex J = 1 / (1 - k);
    checkIntegralFromZero(-log(1 - k), J, k, variables);
    expectRejected(-log(1 - k) + 1, J, "0 at k = 0");
    expectRejected(-2 * log(1 - k), J, "derivative");
    expectRejected(-log(1 - k) + numeric(1, 1000000) * k, J, "derivative");
    // right constant but exp(k - 1) written differently: accepted, the rewrite merges exp
    checkIntegralFromZero(exp(k - 1) - exp(ex(-1)), exp(ex(-1)) * exp(k), k, variables);
    expectRejected(2 * exp(k / 2) - 1, exp(k / 2), "0 at k = 0");
    // right derivative and value, with a removable singularity at p = 1: accepted, the integrand is analytic
    checkIntegralFromZero(-p / (1 - p) * log(1 - (1 - p) * k), p / (1 - (1 - p) * k), k, variables);
    // right derivative and value, but the integrand has a pole at the origin (x = k = 0)
    expectRejected(log(x) - log(x - k), 1 / (x - k), "integrand is not analytic");
}

TEST(Integration, dist) {
    Dist d("1/(2-n)");
    EXPECT_EQ(d.integralFromZero("n"), Dist("log(2)-log(2-n)"));
    Dist geometric("p/(1-(1-p)*n)", "p");
    EXPECT_EQ(geometric.integralFromZero("n"), Dist("-p/(1-p)*log(1-(1-p)*n)", "p"));
    EXPECT_EQ(Dist("1/(1-a*x*n)").integralFromZero("n"), Dist("-log(1-a*x*n)/(a*x)"));
    Dist pole("1/(x-n)");
    EXPECT_THROW(pole.integralFromZero("n"), integration_error);
    EXPECT_THROW(pole.integralFromZero("n"), not_implemented_error);
    // integrating in a parameter: the origin is that of the variables only
    Dist inParameter("n/(1-p*n)", "p");
    EXPECT_EQ(inParameter.integralFromZero("p"), Dist("-log(1-p*n)", "p"));
    // a name that does not occur is a new variable
    EXPECT_EQ(Dist("x").integralFromZero("k"), Dist("x*k"));
}
