#ifndef PRODIGY_INTEGRATION_H
#define PRODIGY_INTEGRATION_H

#include <ginac/ginac.h>

namespace prodigy {

    /*
     * the integral of 'integrand' in 'k' from 0 to k, i.e. the G with dG/dk = integrand and G = 0 at k = 0, for the
     * integrands of these classes (all other symbols, parameters and k-free functions such as exp(x) or log(2) are
     * coefficients):
     *   R  rational in k, the denominator a product of factors of degree <= 1 in k over the rationals (GiNaC's
     *      multivariate factor); integrated by partial fractions, simple poles give log(P) - log(P(0)) with P the
     *      linear factor and P(0) > 0 at the origin of the variables
     *   E  sums of p(k)*exp(c*k) with p polynomial in k and c a non-zero rational number; integrated by parts
     *   L  sums of q(k)*log(a + b*k) with q polynomial in k, plus R; integrated by parts, the rest is R
     * Products of exp and log in k, powers or products of logs in k, other functions of k, non-integer powers of k,
     * exp with a non-rational rate and inexact numbers are outside.
     *
     * Every result is checked before it is returned, independently of how it was found (see checkIntegralFromZero):
     * dG/dk - integrand and G(k = 0) are zero exactly, and the integrand f is analytic at the origin of 'variables'
     * (which should contain k if k is a variable): f as written or f.normal() contains no function but exp and log,
     * no inexact number and no symbolic exponent, and every base of a negative or non-integer power and every argument
     * of a log is, with all variables 0, a non-zero rational number (non-integer power and log: positive). Then f is
     * analytic in a neighbourhood of the origin of the variables, for every value of the parameters, and so is its
     * integral from 0 in k (its power series integrated term by term). G equals that integral wherever G is defined
     * near the origin (both have the derivative f in k and the value 0 at k = 0), so G is that analytic function,
     * also where its closed form is 0/0: a removable singularity, e.g. -log(1 - a*x*k)/(a*x) at a*x = 0 or
     * -p/(1 - p)*log(1 - (1 - p)*k) at p = 1. There its value is the limit (substituting the point into the closed
     * form divides by zero; Dist's evaluation at 1 and marginal take the series). G itself is therefore not checked
     * for analyticity: its closed form may have such factors (1/x, 1/(x - y), 1/(1 - p)) by design.
     * An integrand not analytic at the origin (a pole or a log at 0 there, e.g. 1/(x - k), 1/k, log(x + k), or a
     * base that depends on a parameter there, e.g. 1/(p - k)) is refused, even where the integral exists for some
     * values: the rule is for the class, the result must hold for every value of the parameters.
     * Outside the classes or failing the check: throws integration_error naming the integrand and the reason; never
     * an approximate or unchecked result.
     */
    GiNaC::ex integralFromZero(const GiNaC::ex& integrand, const GiNaC::symbol& k, const GiNaC::exset& variables);

    /*
     * the check of integralFromZero for a proposed 'G'; throws integration_error ("check failed: ...") if
     * dG/dk - integrand or G(k = 0) is not shown to be zero, or the integrand is not analytic at the origin of
     * 'variables' (see integralFromZero: then G is analytic there, removable singularities of its closed form aside)
     * The zero test rewrites exp and log in k exactly (exp(a + b) = exp(a)*exp(b), exp(c*k) = z^(c*L) for one new
     * symbol z = exp(k/L), equal logs in k as one new symbol each) and then needs normal() to give 0; it may fail on
     * equal but differently written logs (a refusal, never a wrong acceptance).
     */
    void checkIntegralFromZero(const GiNaC::ex& G, const GiNaC::ex& integrand, const GiNaC::symbol& k,
                               const GiNaC::exset& variables);

}

#endif //PRODIGY_INTEGRATION_H
