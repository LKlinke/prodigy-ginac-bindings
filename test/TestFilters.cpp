#include "gtest/gtest.h"
#include "Dist.h"

#include <string>
#include <vector>

using namespace prodigy;

namespace {
    struct Case {
        Dist d;
        std::string var;
    };

    std::vector<Case> cases() {
        return {
            {Dist("1/(2-x)"), "x"},
            {Dist("p/(1-(1-p)*x)", "p"), "x"},
            {Dist("2/((2-x)*(3-y))"), "x"},
            {Dist("1/(4-x-x*y-y)"), "x"},
            {Dist("1/(4-x-x*y-y)"), "y"},
            {Dist("1/(2-x)^3"), "x"},
            {Dist("(1+x^5)*(1+x*a)/(2-x)/4"), "x"},
            {Dist("(p*x+q)^2/(2-x)/(1+p*q)", std::vector<std::string>{"p", "q"}), "x"},
            {Dist("exp(x-1)"), "x"},
            {Dist("exp(x-1)/(2-y)"), "x"},
            {Dist("(x+x^2+x^3+x^4+x^5+x^6)/6"), "x"},
        };
    }
}

// the filters split the gf exactly: less + eq + greater = leq + greater = less + geq = eq + neq = gf
TEST(Filters, partitionTheGf) {
    for (const auto& c : cases()) {
        for (const std::string bound : {"0", "1", "3", "7", "40"}) {
            const Dist& d = c.d;
            Dist less = d.filterLess(c.var, bound), leq = d.filterLeq(c.var, bound), eq = d.filterEq(c.var, bound),
                 greater = d.filterGreater(c.var, bound), geq = d.filterGeq(c.var, bound),
                 neq = d.filterNeq(c.var, bound);
            EXPECT_EQ(less + eq + greater, d) << d << " " << c.var << " " << bound;
            EXPECT_EQ(leq + greater, d) << d << " " << c.var << " " << bound;
            EXPECT_EQ(less + geq, d) << d << " " << c.var << " " << bound;
            EXPECT_EQ(eq + neq, d) << d << " " << c.var << " " << bound;
            // filtering a filter result again
            EXPECT_EQ(greater.filterGreater(c.var, bound), greater) << d << " " << bound;
            EXPECT_TRUE(greater.filterLeq(c.var, bound).isZero() == troolean::TRUE) << d << " " << bound;
            EXPECT_EQ(geq.filterGeq(c.var, "50") + geq.filterLess(c.var, "50"), geq) << d << " " << bound;
        }
    }
}

// #34: the complements of a rational gf stay small, the truncations grow with the bound
TEST(Filters, complementsOfRationalGfsAreCompact) {
    Dist poorScale("1/(2-x)");
    Dist greater = poorScale.filterGreater("x", "1000");
    EXPECT_LT(greater.gfSize(), 20);
    EXPECT_EQ(greater, Dist("x^1001/(2^1001*(2-x))"));
    EXPECT_EQ(greater.mass(), GiNaC::pow(GiNaC::numeric(1, 2), 1001));
    EXPECT_GT(poorScale.filterLeq("x", "1000").gfSize(), 1000);
    for (const auto& c : cases()) {
        if (c.d.gf().has(GiNaC::exp(GiNaC::wild())) || c.d.isFiniteSupport() == troolean::TRUE) {
            continue;
        }
        EXPECT_LT(c.d.filterGeq(c.var, "200").gfSize(), 200) << c.d;
    }
    // the truncation keeps its polynomial form: a finite support is visible as it is stored
    EXPECT_EQ(poorScale.filterLeq("x", "10").isFiniteSupport(), troolean::TRUE);
    EXPECT_EQ(poorScale.filterEq("x", "10").gfSize(), 5);
}
