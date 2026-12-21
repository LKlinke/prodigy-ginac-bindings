// Benchmark of the coefficient iterator (issue #27): time of the first N coefficients of Dist::coefficientIterator
// on rational gfs, exp(polynomial) times rational ones, multivariate gfs and a gf outside both classes. Not part of
// the build; from the repository root, after building the library with CMake:
//   c++ -std=c++17 -O2 -Isrc scripts/bench_coefficients.cpp build/<dir>/src/libprodigy_ginac_lib.a $(pkg-config --cflags --libs ginac) -o bench_coefficients
// With an argument, it prints the coefficients instead (to compare two builds).
#include "Dist.h"
#include <chrono>
#include <iostream>
using namespace prodigy;

int main(int argc, char** argv) {
    struct Case { const char* name; Dist d; const char* var; int n; };
    std::string deg15 = "1/(1 - (x + x^2 + x^3 + x^4 + x^5 + x^6 + x^7 + x^8 + x^9 + x^10 + x^11 + x^12 + x^13 + x^14 + x^15)/16)";
    std::vector<Case> cases = {
        {"rational, denominator of degree 15, 100 coefficients", Dist(deg15), "x", 100},
        {"geometric(1/2), 300 coefficients", Dist("1/(2-x)"), "x", 300},
        {"negative binomial (pole of order 3), 100", Dist("1/(2-x)^3"), "x", 100},
        {"compound Poisson-binomial exp(2*((1/2+y/2)^3-1)), 30", Dist("exp(2*((1/2+y/2)^3-1))"), "y", 30},
        {"compound Poisson-binomial exp(2*((1/2+y/2)^3-1)), 100", Dist("exp(2*((1/2+y/2)^3-1))"), "y", 100},
        {"Poisson times geometric exp(x-1)/(2-x), 100", Dist("exp(x-1)/(2-x)"), "x", 100},
        {"two variables 1/(4-x-x*y-y) in x, 40", Dist("1/(4-x-x*y-y)"), "x", 40},
        {"parameter p/(1-(1-p)*x), 60", Dist("p/(1-(1-p)*x)", "p"), "x", 60},
        {"x^3/(2-x) (zero at 0), 100", Dist("x^3/(2-x)"), "x", 100},
        {"polynomial: the truncation of 1/(2-x) to 300 terms, 300", Dist("1/(2-x)").filterLess("x", "300"), "x", 300},
        {"polynomial: (1/2+x/2)^60*(1/3+2/3*y), 61", Dist("(1/2+x/2)^60*(1/3+2/3*y)"), "x", 61},
        {"outside: (1 - (1-x^2)^(1/2))/x, 20", Dist("(1 - (1-x^2)^(1/2))/x"), "x", 20},
    };
    for (auto& c : cases) {
        auto t0 = std::chrono::steady_clock::now();
        auto it = c.d.coefficientIterator(c.var);
        std::vector<Dist> coefficients;
        for (int i = 0; i < c.n; ++i) {
            coefficients.push_back(it.next());
        }
        double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (argc > 1) {
            std::cout << c.name << "\n";
            for (auto& co : coefficients) std::cout << "  " << co << "\n";
        } else {
            std::cout << ms << " ms\t" << c.name << "\n";
        }
    }
}
