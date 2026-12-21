#include "gtest/gtest.h"
#include "Dist.h"

#include <string>
#include <vector>

using namespace GiNaC;
using namespace prodigy;

// the coefficient iterator (#27): by the recurrence of the logarithmic derivative, directly for polynomials, by the
// series otherwise; compared with the coefficients of GiNaC's series of the gf, computed independently here
namespace {
    void expectSeriesCoefficients(const Dist& d, const std::string& var, int n) {
        Dist::CoefficientIterator it = d.coefficientIterator(var);
        ex gf = d.gf();
        ex xs;
        for (const auto& s : d.getSymbols()) {
            if (ex_to<symbol>(s).get_name() == var) {
                xs = s;
            }
        }
        ASSERT_TRUE(is_a<symbol>(xs)) << d;
        ex series = series_to_poly(gf.series(xs == 0, n + 1)).expand();
        Dist taken("0");
        for (int k = 0; k < n; ++k) {
            Dist coefficient = it.next();
            EXPECT_TRUE((coefficient.gf() - series.coeff(xs, k)).normal().is_zero())
                    << d << ": coefficient " << k << " is " << coefficient << ", the series has " << series.coeff(xs, k);
            taken = taken + coefficient * (var + "^" + std::to_string(k));
        }
        // the rest is the gf without the coefficients so far
        EXPECT_TRUE((it.rest() + taken - d).isZero() == troolean::TRUE) << d;
    }
}

TEST(Coefficients, rationalGfs) {
    for (const std::string gf : {"1/(2-x)", "1/(2-x)^3", "(1+x^2)/((2-x)*(3-x)*(5-2*x))", "x^3/(2-x)", "x^2*(1+x)/(3-x)^2",
                                 "1/(1-(x+x^2+x^3+x^4+x^5+x^6)/7)", "(7-x)/(2-x)/(3-x^2)/5", "1/((2-x)*(1+x/3))"}) {
        expectSeriesCoefficients(Dist(gf), "x", 25);
    }
    expectSeriesCoefficients(Dist("p/(1-(1-p)*x)", "p"), "x", 15);
    expectSeriesCoefficients(Dist("(p*x+q)^2/(2-x)/(1+p*q)", std::vector<std::string>{"p", "q"}), "x", 15);
}

TEST(Coefficients, exponentialTimesRational) {
    for (const std::string gf : {"exp(x-1)", "exp(x-1)/(2-x)", "exp(2*((1/2+x/2)^3-1))", "x^2*exp(3*(x-1))*(1+x)/2",
                                 "exp(x/(2-x)-1)", "exp(x-1)^2*exp(1/2*x^2-1/2)", "exp(x-1)*(1/2+x/2)^4"}) {
        expectSeriesCoefficients(Dist(gf), "x", 20);
    }
    expectSeriesCoefficients(Dist("exp(p*(x-1))", "p"), "x", 15);
}

TEST(Coefficients, multivariate) {
    expectSeriesCoefficients(Dist("1/(4-x-x*y-y)"), "x", 15);
    expectSeriesCoefficients(Dist("1/(4-x-x*y-y)"), "y", 15);
    expectSeriesCoefficients(Dist("exp(x-1)/(2-y)"), "x", 15);
    expectSeriesCoefficients(Dist("exp(x*y-1)*x/(3-x-y)"), "x", 12);
}

TEST(Coefficients, polynomialsAndOtherGfs) {
    expectSeriesCoefficients(Dist("(1/2+x/2)^30*(1/3+2/3*y)"), "x", 35);
    expectSeriesCoefficients(Dist("1/(2-x)").filterLess("x", "40"), "x", 45);
    expectSeriesCoefficients(Dist("1/(2-x)").filterGreater("x", "10"), "x", 30);
    // outside the class of the recurrence: the series
    expectSeriesCoefficients(Dist("(1 - (1-x^2)^(1/2))/x"), "x", 12);
    expectSeriesCoefficients(Dist("-log(1-x/2)/log(2)"), "x", 12);
}
