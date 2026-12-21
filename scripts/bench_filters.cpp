// Benchmark of the filters (issue #34): time of filterLeq, filterGreater and filterEq, stored size of the results
// (Dist::gfSize) and time of mass() on the complement, on rational gfs in one and two variables, with parameters,
// and on gfs with exp. Not part of the build; from the repository root, after building the library with CMake:
//   c++ -std=c++17 -O2 -Isrc scripts/bench_filters.cpp build/<dir>/src/libprodigy_ginac_lib.a $(pkg-config --cflags --libs ginac) -o bench_filters
// It also checks that the filters split the gf exactly.
#include "Dist.h"
#include <chrono>
#include <iostream>
using namespace prodigy;
template <class F> double ms(F f, int reps = 3) {
    double best = 1e18;
    for (int i = 0; i < reps; ++i) {
        auto t0 = std::chrono::steady_clock::now(); f();
        best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    }
    return best;
}
int main() {
    struct Case { const char* name; Dist d; const char* var; const char* bound; };
    std::vector<Case> cases = {
        {"poor_scale geometric(1/2), x>1000", Dist("1/(2-x)"), "x", "1000"},
        {"geometric(1/2), x>10", Dist("1/(2-x)"), "x", "10"},
        {"geometric(p), x>100", Dist("p/(1-(1-p)*x)", "p"), "x", "100"},
        {"two vars, x>200", Dist("1/((2-x)*(3-y))*2"), "x", "200"},
        {"two vars coupled, x>100", Dist("1/(4-x-x*y-y)"), "x", "100"},
        {"neg binomial, x>300", Dist("1/(2-x)^3"), "x", "300"},
        {"poisson, x>30", Dist("exp(x-1)"), "x", "30"},
        {"poisson*geometric, x>30", Dist("exp(x-1)/(2-y)"), "x", "30"},
        {"dice-like finite, x>3", Dist("(x+x^2+x^3+x^4+x^5+x^6)/6"), "x", "3"},
    };
    for (auto& c : cases) {
        Dist leq, gt, eq; 
        double tLeq = ms([&]{ leq = c.d.filterLeq(c.var, c.bound); });
        double tGt = ms([&]{ gt = c.d.filterGreater(c.var, c.bound); });
        double tEq = ms([&]{ eq = c.d.filterEq(c.var, c.bound); });
        Dist sub; double tSub = ms([&]{ sub = c.d - leq; });
        double tMassGt = ms([&]{ gt.mass(); });
        double tMassSub = ms([&]{ sub.mass(); });
        std::cout << c.name << "\n  leq " << tLeq << " ms size " << leq.gfSize()
                  << " | gt " << tGt << " ms size " << gt.gfSize() << " mass " << tMassGt << " ms"
                  << " | d-leq size " << sub.gfSize() << " mass " << tMassSub << " ms"
                  << " | eq " << tEq << " ms size " << eq.gfSize() << "\n";
        if (!((gt + leq) == c.d)) std::cout << "  !! gt + leq != d\n";
        if (!((c.d.filterLess(c.var, c.bound) + eq + gt) == c.d)) std::cout << "  !! less + eq + gt != d\n";
    }
}
