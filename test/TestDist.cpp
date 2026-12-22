//
// Created by Tobias Winkler on 22.10.21.
//

#include <DistributionFactory.h>
#include "gtest/gtest.h"
#include <sstream>

using namespace std;
using namespace prodigy;
using Fac = DistributionFactory;

TEST(Dist, mass) {
    Dist dist = Fac::geometric("x", "1/2");
    ASSERT_EQ(dist.mass(), 1);
    dist = Fac::geometric("x", "p");
    ASSERT_EQ(dist.mass(), 1);
}

TEST(Dist, marginal) {
    Dist dist1 = Fac::geometric("x", "1/2");
    Dist dist2 = Fac::geometric("y", "1/2");
    Dist dist = dist1 * dist2;
    dist = dist.marginal("x");
    ASSERT_EQ(dist, Fac::geometric("x", "1/2"));
}

TEST(Dist, E) {
    Dist dist = Fac::geometric("x", "1/2");
    ASSERT_EQ(dist.E("x"), 1);
}

TEST(Dist, update) {
    Dist dist = Fac::geometric("x", "1/2");
    dist = dist.updateSum("x", "x", "5");
    ASSERT_EQ(dist.E("x"), 6);
}

TEST(Dist, updateVar) {

    Dist dist = Fac::uniform("x", "0", "4");
    

    EXPECT_ANY_THROW(dist.updateVar("x", "x+123"));

    dist = dist.updateVar("y", "x");
    ASSERT_EQ(dist, Dist {"1/5 * (1+y*x+(y*x)^2+(y*x)^3+(y*x)^4)"});

    // w does not occur in the gf, so it is 0 (issue #22)
    dist = dist.updateVar("y", "w");
    ASSERT_EQ(dist, Fac::uniform("x", "0", "4"));
}

TEST(Dist, updateMonus) {
    Dist dist {"1/2 + 1/2 * x^2"};
    EXPECT_ANY_THROW(dist.updateSubtraction("x", "x", "1"));
    //ASSERT_EQ(dist.updateSubtraction("x", "x", "1"), Dist {"1/2 + 1/2 * x"});
}

TEST(Dist, equality) {
    Dist dist {"(x^2)^(9/2)"}, dist2 {"x^9"};
    ASSERT_EQ(dist, dist2);
}

TEST(Dist, iid) {
    Dist  dist = Dist {"1/2*x + 1/2*x^2"} * Dist {"y^2"};
    dist = dist.updateIid("res", Fac::geometric("T","1/3"), "y");
    ASSERT_EQ(dist, Dist {"(1/2 * x + 1/2 * x^2) * y^2"} * Fac::geometric("res", "1/3") * Fac::geometric("res", "1/3"));

    dist = Dist {"x"};
    dist = dist.updateIid("x", Fac::geometric("T", "p"), "x");
    ASSERT_EQ(dist, Fac::geometric("x", "p"));
}

TEST(Dist, filter) {
    Dist dist = Fac::geometric("x", "1/2");
    ASSERT_EQ(dist.filterLess("x", "3").mass(), GiNaC::numeric(7,8));
    ASSERT_EQ(dist.filterLeq("x", "2").mass(), GiNaC::numeric(7,8));
}

TEST(Dist, filterUnknownVar) {
    Dist dist {"1"};
    ASSERT_TRUE(dist.isTrivial() == troolean::TRUE);
    ASSERT_EQ(dist.filterLess("x", "1").mass(), GiNaC::numeric(1));
}

TEST(Dist, gfSize) {
    ASSERT_EQ(Dist("(x+1)^2").gfSize(), Dist("(x+1)^100").gfSize());
    ASSERT_EQ(Dist("x").gfSize(), 1);
    ASSERT_EQ(Dist("x+y").gfSize(), 3);
}

TEST(Dist, coefficientIterator) {
    Dist dist = Fac::geometric("x", "q");
    Dist::CoefficientIterator it = dist.coefficientIterator("x");
    Dist dist2 = it.next() + it.next() + it.next();
    Dist dist3("q + (1-q)*q + (1-q)^2 * q", "q");
    EXPECT_ANY_THROW(dist.coefficientIterator("y"));
    ASSERT_EQ(dist2, dist3);
}
// r - Dist(str(r)) is zero only if the gf of r uses the registered symbols (issue #3)
static void expectLinked(const Dist& r) {
    std::stringstream s;
    s << r;
    std::vector<std::string> params;
    for (const auto& sym : r.getSymbols()) {
        const auto& name = GiNaC::ex_to<GiNaC::symbol>(sym).get_name();
        if (r.isKnownAsParam(name)) params.push_back(name);
    }
    EXPECT_TRUE((r - Dist(s.str(), params)).isZero() == troolean::TRUE) << s.str();
}

TEST(Dist, registeredSymbols) {
    for (const auto& part : Dist("1/(2-x)").arithmeticProgression("x", "2")) {
        expectLinked(part);
    }
    expectLinked(Dist("1/2*x^3+1/2*x^4").updateModulo("x", "x", "2", {"x"}, true, std::nullopt));
    expectLinked(Dist("1/2*x+1/2", "p").updateIid("y", Dist("p*n+(1-p)", "p"), "x"));
    expectLinked(Fac::dirac("x", "3"));
    expectLinked(Dist("x^2").setAssumptions({}));
    Dist::CoefficientIterator it = Fac::geometric("x", "1/2").coefficientIterator("x");
    it.next();
    expectLinked(it.rest());
}

// variables are possymbols, parameters are plain symbols (issue #5), also in results
static void expectPossymbols(const Dist& r) {
    for (auto it = r.gf().preorder_begin(); it != r.gf().preorder_end(); ++it) {
        if (GiNaC::is_a<GiNaC::symbol>(*it)) {
            const auto& name = GiNaC::ex_to<GiNaC::symbol>(*it).get_name();
            EXPECT_EQ(GiNaC::is_a<GiNaC::possymbol>(*it), r.isKnownAsVar(name)) << *it << " in " << r;
        }
    }
    for (const auto& sym : r.getSymbols()) {
        const auto& name = GiNaC::ex_to<GiNaC::symbol>(sym).get_name();
        EXPECT_EQ(GiNaC::is_a<GiNaC::possymbol>(sym), r.isKnownAsVar(name)) << sym;
    }
}

TEST(Dist, possymbols) {
    expectPossymbols(Dist("x*y^2"));
    expectPossymbols(Dist("p*x + (1-p)", "p"));
    expectPossymbols(Fac::geometric("x", "p"));
    expectPossymbols(Fac::uniform("x", "a", "b"));
    expectPossymbols(Fac::dirac("x", "n"));
    expectPossymbols(Fac::catalan("x", "p"));
    Dist dist = Fac::geometric("x", "p");
    expectPossymbols(dist.updateSum("y", "x", "z"));
    expectPossymbols(dist.updateIid("y", Dist("q*n + (1-q)", "q"), "x"));
    expectPossymbols(dist.coefficientIterator("x").next());
    expectPossymbols(dist * "r");
    expectPossymbols(dist.substituteParam("p", "s"));
    Dist fresh = dist;
    expectPossymbols(dist.updateVar(fresh.getFreshVariable(), "x"));
    expectPossymbols(dist.updateRoot("r", "4", "2", std::nullopt));
}

// simplifications that hold for positive variables are applied eagerly, before any substitution (issue #5)
TEST(Dist, positiveVariables) {
    Dist dist("sqrt(x^2)");
    GiNaC::ex x = dist.getSymbols().at(0);
    ASSERT_TRUE(dist.gf().is_equal(x));
    EXPECT_TRUE(dist.gf().subs(x == -x).is_equal(-x));
    EXPECT_TRUE(dist.gf().subs(x == GiNaC::I * x).is_equal(GiNaC::I * x));
    // parameters may be negative
    EXPECT_FALSE(Dist("sqrt(a^2)", "a") == Dist("a", "a"));
}

// canonical: numerator and denominator of normal() expanded; same function, same symbol table and assumptions
TEST(Dist, canonical) {
    Dist factored("(1-p)^2/4*x", "p");
    Dist expanded("(1/4-1/2*p+1/4*p^2)*x", "p");
    // separately constructed distributions have different symbols; == links them
    EXPECT_EQ(factored.canonical(), expanded.canonical());
    EXPECT_TRUE(factored.canonical().gf().is_equal(factored.canonical().gf().expand()));
    EXPECT_TRUE(factored.canonical().gf().is_equal(factored.canonical().canonical().gf()));
    EXPECT_TRUE(factored.canonical().isKnownAsParam("p"));
    EXPECT_EQ(factored.canonical(), factored);
    Dist rational("1/(2-x) - 1/(2-x)^2");
    GiNaC::ex x = rational.getSymbols().at(0);
    GiNaC::ex c = rational.canonical().gf();
    EXPECT_TRUE(c.numer().is_polynomial(x) && c.denom().is_polynomial(x));
    EXPECT_EQ(c.denom().degree(x), 2);
    EXPECT_EQ(c.numer().degree(x), 1);
}

// printedGf: the gf as operator<< prints it (normal(), not expanded); the expression tree of the bindings walks it
TEST(Dist, printedGf) {
    Dist factored("(1-p)^25*(1-q)^25*x", std::vector<std::string>{"p", "q"});
    EXPECT_TRUE(GiNaC::is_a<GiNaC::mul>(factored.printedGf()));
    EXPECT_EQ(factored.printedGf().nops(), 3);
    // the analysis of Prodigy's example poor_scale: x = geometric(1/2); if (x > 1000) { skip; } else { x = 0; }
    Dist geometric = DistributionFactory::geometric("x", "1/2");
    Dist poorScale = geometric.filterGreater("x", "1000") + geometric.filterLeq("x", "1000").updateVar("x", "0");
    std::stringstream printed;
    printed << poorScale;
    std::stringstream tree;
    tree << poorScale.printedGf();
    EXPECT_EQ(printed.str(), tree.str());
    EXPECT_LT(printed.str().size(), 1000);
    EXPECT_TRUE((poorScale.printedGf() - poorScale.gf()).normal().is_zero());
}

// realForm: complex-written real values without complex numbers, and unchanged if the imaginary part is not zero
TEST(Dist, realForm) {
    GiNaC::symbol l("l");
    GiNaC::ex w = GiNaC::exp(GiNaC::numeric(2, 3) * GiNaC::I * GiNaC::Pi);
    GiNaC::ex mass = GiNaC::numeric(1, 3) + GiNaC::numeric(1, 3) * GiNaC::exp(l * (w - 1))
                     + GiNaC::numeric(1, 3) * GiNaC::exp(l * (GiNaC::pow(w, 2) - 1));
    EXPECT_TRUE(Dist::hasComplexNumbers(mass));
    GiNaC::ex real = Dist::realForm(mass);
    EXPECT_FALSE(Dist::hasComplexNumbers(real));
    GiNaC::ex expected = GiNaC::numeric(1, 3)
                         + GiNaC::numeric(2, 3) * GiNaC::exp(-GiNaC::numeric(3, 2) * l)
                           * GiNaC::cos(GiNaC::sqrt(GiNaC::ex(3)) / 2 * l);
    EXPECT_TRUE((real - expected).expand().is_zero());
    EXPECT_TRUE(Dist::realForm(real).is_equal(real));

    GiNaC::ex notReal = GiNaC::exp(GiNaC::I * l);
    EXPECT_TRUE(Dist::realForm(notReal).is_equal(notReal));
    GiNaC::ex unsplittable = GiNaC::log(GiNaC::I * l);
    EXPECT_TRUE(Dist::realForm(unsplittable).is_equal(unsplittable));

    Dist dist("exp(l*(x-1))*(exp(2/3*I*Pi*y) + exp(-2/3*I*Pi*y))", "l");
    Dist realDist = dist.realForm();
    EXPECT_FALSE(Dist::hasComplexNumbers(realDist.gf()));
    EXPECT_TRUE(realDist.isKnownAsParam("l"));
    EXPECT_EQ(realDist, Dist("2*exp(l*(x-1))*cos(2/3*Pi*y)", "l"));
}

// #39: isFiniteSupport and isPolynomial (in all variables) answer from the same form: as stored, else after normal()
TEST(Dist, finiteSupportAndPolynomialAgree) {
    for (const auto& [gf, finite] : std::vector<std::pair<std::string, bool>>{
            {"(1 - x^3)/(1 - x)", true}, {"(1 - x^4*y^4)/(1 - x*y)", true}, {"(x^2 - y^2)/(x - y)/2", true},
            {"p*(1 - x^5)/((1 - x)*(1 + p))", true}, {"x^2 + y", true}, {"(1 - x^3*y^2)/(1 - x*y)", false},
            {"1/(2 - x)", false}, {"(1 - x^3)/(1 - x) + 1/(2 - y)", false}}) {
        Dist d(gf, "p");
        std::set<std::string> vars{"x"};
        if (gf.find('y') != std::string::npos) {
            vars.insert("y");
        }
        EXPECT_EQ(d.isFiniteSupport() == troolean::TRUE, finite) << gf;
        EXPECT_EQ(d.isPolynomial(vars) == troolean::TRUE, finite) << gf;
        EXPECT_EQ(d.isFiniteSupport(), d.isPolynomial(vars)) << gf;
    }
}
