#include "gtest/gtest.h"
#include "Dist.h"

using namespace prodigy;

TEST(DiffSubs, diff) {
    Dist d("p/(1-(1-p)*n*x)", "p");
    EXPECT_EQ(d.diff("x"), Dist("p*(1-p)*n/(1-(1-p)*n*x)^2", "p"));
    EXPECT_EQ(d.diff("p"), Dist("(1-n*x)/(1-(1-p)*n*x)^2", "p"));
    EXPECT_EQ(d.diff("y"), Dist("0"));
    EXPECT_EQ(Dist("exp(k-1)*log(1-k)").diff("k"), Dist("exp(k-1)*log(1-k)-exp(k-1)/(1-k)"));
    EXPECT_THROW(d.diff("2*x"), std::invalid_argument);
    EXPECT_THROW(d.diff("Pi"), std::invalid_argument);
}

TEST(DiffSubs, subs) {
    Dist d("log(2)-log(2-n)");
    EXPECT_EQ(d.subs("n", "n*x"), Dist("log(2)-log(2-n*x)"));
    EXPECT_EQ(d.subs("n", "0"), Dist("0"));
    EXPECT_EQ(d.subs("y", "x"), d);
    Dist parametric("p/(1-(1-p)*n)", "p");
    EXPECT_EQ(parametric.subs("p", "1/2"), Dist("1/(2-n)"));
    // a new name in 'by' is a variable, known parameters stay parameters
    Dist substituted = parametric.subs("n", "n*z*p");
    EXPECT_TRUE(substituted.isKnownAsVar("z"));
    EXPECT_TRUE(substituted.isKnownAsParam("p"));
}
