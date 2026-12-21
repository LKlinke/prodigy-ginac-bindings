#include "Integration.h"
#include "Exceptions.h"

#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <vector>

using namespace GiNaC;

namespace prodigy {

    namespace {

        std::string text(const ex& e) {
            std::ostringstream s;
            s << e;
            return s.str();
        }

        // thrown inside this file; integralFromZero adds the integrand to the message
        struct outside : std::runtime_error {
            using std::runtime_error::runtime_error;
        };

        struct checkFailed : std::runtime_error {
            using std::runtime_error::runtime_error;
        };

        bool isRationalNumber(const ex& e) {
            return is_a<numeric>(e) && ex_to<numeric>(e).is_rational();
        }

        bool hasInexactNumber(const ex& e) {
            for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
                if (is_a<numeric>(*it) && !ex_to<numeric>(*it).is_rational()) {
                    return true;
                }
            }
            return false;
        }

        // the value of e at the origin of the variables, or nothing if it is not defined (e.g. a division by zero)
        std::optional<ex> atOrigin(const ex& e, const exmap& origin) {
            try {
                return e.subs(origin, subs_options::no_pattern).normal();
            } catch (const std::exception&) {
                return std::nullopt;
            }
        }

        /*
         * the exact rewrite of exp and log in k into new symbols (an identity: only exp(a + b) = exp(a)*exp(b),
         * exp(c*k) = z^(c*L) with z = exp(k/L), and the same symbol for syntactically equal logs in k)
         */
        class Atoms {
        public:
            Atoms(const ex& e, const symbol& k) : _k(k) {
                // L is the least common multiple of the denominators of the rates
                for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
                    if (is_ex_the_function(*it, exp) && it->has(k)) {
                        _L = lcm(_L, rate(it->op(0)).denom());
                    }
                }
            }

            ex rewrite(const ex& e) {
                if (!e.has(_k)) {
                    return is_ex_the_function(e, exp) ? splitExp(e.op(0)) : e.map(*this->mapper());
                }
                if (is_ex_the_function(e, exp)) {
                    ex arg = e.op(0).expand();
                    numeric c = rate(arg);
                    return pow(_z, c * _L) * splitExp(arg - c * _k);
                }
                if (is_ex_the_function(e, log)) {
                    ex arg = e.op(0).expand();
                    if (!arg.is_polynomial(_k) || arg.degree(_k) != 1) {
                        throw outside(text(e) + ": logarithm of an argument that is not linear in " + text(_k));
                    }
                    for (const auto& entry : _logs) {
                        if (entry.second.is_equal(arg)) {
                            return entry.first;
                        }
                    }
                    symbol lambda("lambda" + std::to_string(_logs.size()));
                    _logs.emplace_back(lambda, arg);
                    return lambda;
                }
                if (is_a<function>(e)) {
                    throw outside(text(e) + ": function of " + text(_k) + " other than exp and log");
                }
                if (is_a<power>(e)) {
                    const ex& exponent = e.op(1);
                    if (exponent.has(_k)) {
                        throw outside(text(e) + ": " + text(_k) + " in an exponent");
                    }
                    if (!is_a<numeric>(exponent) || !ex_to<numeric>(exponent).is_integer()) {
                        throw outside(text(e) + ": non-integer power of an expression in " + text(_k));
                    }
                    return pow(rewrite(e.op(0)), exponent);
                }
                if (is_a<add>(e) || is_a<mul>(e)) {
                    return e.map(*this->mapper());
                }
                if (is_a<symbol>(e)) {
                    return e;
                }
                throw outside(text(e) + ": not an expression in " + text(_k) + " of the classes");
            }

            const symbol& z() const { return _z; }

            const numeric& L() const { return _L; }

            // the new log symbols with the (expanded) arguments they stand for
            const std::vector<std::pair<symbol, ex>>& logs() const { return _logs; }

        private:
            struct Mapper : map_function {
                Atoms& atoms;

                explicit Mapper(Atoms& a) : atoms(a) {}

                ex operator()(const ex& e) override { return atoms.rewrite(e); }
            };

            std::unique_ptr<Mapper> mapper() { return std::make_unique<Mapper>(*this); }

            numeric rate(const ex& exponent) const {
                ex arg = exponent.expand();
                if (!arg.is_polynomial(_k) || arg.degree(_k) != 1 || !isRationalNumber(arg.coeff(_k, 1))) {
                    throw outside("exp(" + text(exponent) + "): exponent not c*" + text(_k) +
                                  " + (free of " + text(_k) + ") with a rational number c");
                }
                return ex_to<numeric>(arg.coeff(_k, 1));
            }

            // exp(a1 + a2 + ...) = exp(a1)*exp(a2)*..., for k-free a
            static ex splitExp(const ex& arg) {
                ex a = arg.expand();
                if (!is_a<add>(a)) {
                    return exp(a);
                }
                ex res = 1;
                for (size_t i = 0; i < a.nops(); ++i) {
                    res *= exp(a.op(i));
                }
                return res;
            }

            const symbol& _k;
            symbol _z{"z"};
            numeric _L{1};
            std::vector<std::pair<symbol, ex>> _logs;
        };

        // the integral from 0 of a polynomial in k (coefficients free of k)
        ex integratePolynomial(const ex& p, const symbol& k) {
            ex e = p.expand();
            if (!e.is_polynomial(k)) {
                throw checkFailed("not a polynomial in " + text(k) + ": " + text(p));
            }
            ex res = 0;
            for (int m = e.ldegree(k); m <= e.degree(k); ++m) {
                res += e.coeff(k, m).normal() * pow(k, m + 1) / (m + 1);
            }
            return res;
        }

        // accumulates c*atom with atom 1, exp(c*k) or a log; the result collects the coefficient of every atom
        class Sum {
        public:
            void add(const ex& coefficient, const ex& atom) {
                auto it = _terms.find(atom);
                if (it == _terms.end()) {
                    _terms.emplace(atom, coefficient);
                } else {
                    it->second += coefficient;
                }
            }

            ex result() const {
                ex res = 0;
                for (const auto& term : _terms) {
                    res += term.second.normal() * term.first;
                }
                return res;
            }

        private:
            std::map<ex, ex, ex_is_less> _terms;
        };

        class Integrator {
        public:
            Integrator(const symbol& k, const exset& variables) : _k(k) {
                for (const auto& v : variables) {
                    _origin[v] = 0;
                }
                _origin[k] = 0;
            }

            // R: adds the integral from 0 of the rational function f in k
            void rational(const ex& f, Sum& sum) const {
                ex g = f.normal();
                ex nd = g.numer_denom();
                ex den = nd.op(1);
                if (!den.has(_k)) {
                    sum.add(integratePolynomial(g, _k), 1);
                    return;
                }
                // factor the denominator over the rationals; functions free of k are replaced by symbols for it
                exmap functions;
                ex factored = factor(den.to_polynomial(functions)).subs(functions, subs_options::no_pattern);
                struct Pole {
                    ex a, b;
                    int multiplicity;
                };
                std::vector<Pole> poles;
                ex kFree = 1;
                std::vector<ex> factors;
                if (is_a<mul>(factored)) {
                    for (size_t i = 0; i < factored.nops(); ++i) {
                        factors.push_back(factored.op(i));
                    }
                } else {
                    factors.push_back(factored);
                }
                for (const auto& factor : factors) {
                    ex base = factor;
                    int multiplicity = 1;
                    if (is_a<power>(factor) && is_a<numeric>(factor.op(1)) && ex_to<numeric>(factor.op(1)).is_pos_integer()) {
                        base = factor.op(0);
                        multiplicity = ex_to<numeric>(factor.op(1)).to_int();
                    }
                    if (!base.has(_k)) {
                        kFree *= factor;
                        continue;
                    }
                    ex b = base.expand();
                    if (!b.is_polynomial(_k) || b.degree(_k) != 1) {
                        throw outside("factor " + text(base) + " of the denominator has degree " +
                                      (b.is_polynomial(_k) ? std::to_string(b.degree(_k)) : "?") + " in " + text(_k));
                    }
                    poles.push_back({b.coeff(_k, 0), b.coeff(_k, 1), multiplicity});
                }
                // principal parts: g = f*l^mu = sum_r c_r*l^r around the zero of l = a + b*k, c_r = g^(r)(k0)/(r!*b^r)
                ex principal = 0;
                for (const auto& pole : poles) {
                    ex l = pole.a + pole.b * _k;
                    ex k0 = (-pole.a / pole.b).normal();
                    ex h = (g * pow(l, pole.multiplicity)).normal();
                    for (int r = 0; r < pole.multiplicity; ++r) {
                        ex c = (h.subs(_k == k0, subs_options::no_pattern) /
                                (factorial(numeric(r)) * pow(pole.b, r))).normal();
                        int j = pole.multiplicity - r;  // c/l^j
                        principal += c * pow(l, -j);
                        if (j == 1) {
                            logarithm(c / pole.b, pole.a, pole.b, sum);
                        } else {
                            sum.add(c / (pole.b * (1 - j)) * pow(l, 1 - j), 1);
                            sum.add(-c / (pole.b * (1 - j)) * pow(pole.a, 1 - j), 1);
                        }
                        h = h.diff(_k);
                    }
                }
                ex polynomialPart = (g - principal).normal();
                if (polynomialPart.numer_denom().op(1).has(_k)) {
                    throw checkFailed("partial fractions of " + text(g) + " leave " + text(polynomialPart));
                }
                sum.add(integratePolynomial(polynomialPart, _k), 1);
            }

            // E: adds the integral from 0 of p(k)*exp(c*k), p polynomial in k
            void exponential(const ex& p, const numeric& c, Sum& sum) const {
                ex e = p.expand();
                ex atom = exp(c * _k);
                for (int m = e.ldegree(_k); m <= e.degree(_k); ++m) {
                    ex cm = e.coeff(_k, m);
                    // int_0^k t^m e^(ct) dt = e^(ck) sum_j (-1)^j m!/(m-j)! k^(m-j)/c^(j+1) - (-1)^m m!/c^(m+1)
                    for (int j = 0; j <= m; ++j) {
                        numeric f = numeric(j % 2 ? -1 : 1) * factorial(numeric(m)) / factorial(numeric(m - j)) /
                                    c.power(numeric(j + 1));
                        sum.add(cm * f * pow(_k, m - j), atom);
                    }
                    sum.add(-cm * numeric(m % 2 ? -1 : 1) * factorial(numeric(m)) / c.power(numeric(m + 1)), 1);
                }
            }

            // L: adds the integral from 0 of q(k)*log(arg), q polynomial in k, arg = a + b*k
            void logarithmic(const ex& q, const ex& arg, Sum& sum) const {
                ex qIntegral = integratePolynomial(q, _k);
                sum.add(qIntegral, log(arg));
                rational(-qIntegral * arg.coeff(_k, 1) / arg, sum);
            }

        private:
            // adds coefficient*(log(P) - log(P(0))) with P = +-(a + b*k), the sign such that P(0) > 0 at the origin
            void logarithm(const ex& coefficient, const ex& a, const ex& b, Sum& sum) const {
                // the primitive part (e.g. 2 - k for 4 - 2*k) only changes the constant log(P(0)) cancels
                ex primitive = (a + b * _k).expand().primpart(_k);
                auto a0 = atOrigin(primitive.coeff(_k, 0), _origin);
                if (!a0 || !isRationalNumber(*a0) || ex_to<numeric>(*a0).is_zero()) {
                    throw outside("log(" + text(a + b * _k) + ") is not analytic at the origin");
                }
                ex sign = ex_to<numeric>(*a0).is_positive() ? 1 : -1;
                ex P = (sign * primitive).expand();
                sum.add(coefficient, log(P));
                sum.add(-coefficient, log(P.subs(_k == 0, subs_options::no_pattern)));
            }

            const symbol& _k;
            exmap _origin;
        };

        ex propose(const ex& integrand, const symbol& k, const exset& variables) {
            Atoms atoms(integrand, k);
            ex rewritten = atoms.rewrite(integrand);
            ex nd = rewritten.numer_denom();
            ex num = nd.op(0).expand();
            ex den = nd.op(1).expand();
            const symbol& z = atoms.z();
            for (const auto& entry : atoms.logs()) {
                if (den.has(entry.first)) {
                    throw outside("a logarithm in " + text(k) + " in a denominator");
                }
            }
            // the denominator is z^shift*(free of z)
            if (den.degree(z) != den.ldegree(z)) {
                throw outside("an exponential in " + text(k) + " in a denominator");
            }
            int shift = den.degree(z);
            ex rest = (den / pow(z, shift)).expand();

            Integrator integrator(k, variables);
            Sum sum;
            for (int e = num.ldegree(z); e <= num.degree(z); ++e) {
                ex c = num.coeff(z, e);
                if (c.is_zero()) {
                    continue;
                }
                int exponent = e - shift;
                // split c = c0 + sum_j cj*lambda_j
                ex c0 = c;
                std::vector<std::pair<ex, ex>> logTerms;  // (coefficient, argument)
                for (const auto& entry : atoms.logs()) {
                    const symbol& lambda = entry.first;
                    if (!c.has(lambda)) {
                        continue;
                    }
                    if (c.degree(lambda) > 1) {
                        throw outside("a power of a logarithm in " + text(k));
                    }
                    ex cj = c.coeff(lambda, 1);
                    for (const auto& other : atoms.logs()) {
                        if (cj.has(other.first)) {
                            throw outside("a product of logarithms in " + text(k));
                        }
                    }
                    logTerms.emplace_back(cj, entry.second);
                    c0 = c0.coeff(lambda, 0);
                }
                if (exponent != 0 && !logTerms.empty()) {
                    throw outside("a product of an exponential and a logarithm in " + text(k));
                }
                if (exponent == 0) {
                    if (!c0.is_zero()) {
                        integrator.rational(c0 / rest, sum);
                    }
                    for (const auto& term : logTerms) {
                        ex q = (term.first / rest).normal();
                        if (q.numer_denom().op(1).has(k)) {
                            throw outside("log(" + text(term.second) + ") times " + text(q) +
                                          ", which is not polynomial in " + text(k));
                        }
                        integrator.logarithmic(q, term.second, sum);
                    }
                } else {
                    numeric rate = numeric(exponent) / atoms.L();
                    ex p = (c0 / rest).normal();
                    if (p.numer_denom().op(1).has(k)) {
                        throw outside("exp(" + text(rate * k) + ") times " + text(p) + ", which is not polynomial in " +
                                      text(k));
                    }
                    integrator.exponential(p, rate, sum);
                }
            }
            return sum.result();
        }

        bool isZero(const ex& e, const symbol& k) {
            Atoms atoms(e, k);
            return atoms.rewrite(e).normal().is_zero();
        }

        // why G is not analytic at the origin of the variables, or nothing if it is
        std::optional<std::string> notAnalytic(const ex& G, const exmap& origin) {
            for (auto it = G.preorder_begin(); it != G.preorder_end(); ++it) {
                const ex& e = *it;
                if (is_a<numeric>(e) && !ex_to<numeric>(e).is_rational()) {
                    return "inexact number " + text(e);
                }
                if (is_a<power>(e)) {
                    const ex& exponent = e.op(1);
                    if (!is_a<numeric>(exponent)) {
                        return "power " + text(e) + " with a symbolic exponent";
                    }
                    const numeric& n = ex_to<numeric>(exponent);
                    if (n.is_pos_integer()) {
                        continue;
                    }
                    auto value = atOrigin(e.op(0), origin);
                    bool ok = value && isRationalNumber(*value) && !ex_to<numeric>(*value).is_zero() &&
                              (n.is_integer() || ex_to<numeric>(*value).is_positive());
                    if (!ok) {
                        return text(e.op(0)) + " in " + text(e) + " is not a non-zero number at the origin";
                    }
                } else if (is_ex_the_function(e, log)) {
                    auto value = atOrigin(e.op(0), origin);
                    if (!value || !isRationalNumber(*value) || !ex_to<numeric>(*value).is_positive()) {
                        return "the argument of " + text(e) + " is not a positive number at the origin";
                    }
                } else if (is_a<function>(e) && !is_ex_the_function(e, exp)) {
                    return "function " + text(e);
                }
            }
            return std::nullopt;
        }

        // why the integrand J is not analytic at the origin, or nothing if it is: J as written or J.normal() (equal to
        // J as a function, e.g. without the k^(-1) of k*(exp(k) - 1)/k) passes notAnalytic
        std::optional<std::string> integrandNotAnalytic(const ex& J, const exmap& origin) {
            auto reason = notAnalytic(J, origin);
            if (!reason) {
                return std::nullopt;
            }
            try {
                if (!notAnalytic(J.normal(), origin)) {
                    return std::nullopt;
                }
            } catch (const std::exception&) {
                // e.g. a division by zero in normal(): the reason of the written form stands
            }
            return reason;
        }

        void check(const ex& G, const ex& integrand, const symbol& k, const exset& variables) {
            exmap origin;
            for (const auto& v : variables) {
                origin[v] = 0;
            }
            origin[k] = 0;
            if (!isZero(G.diff(k) - integrand, k)) {
                throw checkFailed("the derivative of " + text(G) + " is not shown to be the integrand");
            }
            if (!isZero(G.subs(k == 0, subs_options::no_pattern), k)) {
                throw checkFailed(text(G) + " is not shown to be 0 at " + text(k) + " = 0");
            }
            // G need not be checked itself: see integralFromZero in Integration.h
            if (auto reason = integrandNotAnalytic(integrand, origin)) {
                throw checkFailed("the integrand is not analytic at the origin: " + *reason);
            }
        }

        std::string prefix(const ex& integrand, const symbol& k) {
            return "integral from 0 in " + text(k) + " of " + text(integrand) + ": ";
        }
    }

    ex integralFromZero(const ex& integrand, const symbol& k, const exset& variables) {
        if (hasInexactNumber(integrand)) {
            throw integration_error(prefix(integrand, k) + "outside the classes: inexact number");
        }
        ex G;
        try {
            exmap origin;
            for (const auto& v : variables) {
                origin[v] = 0;
            }
            origin[k] = 0;
            G = propose(integrand, k, variables);
            // e.g. a pole at the origin: 1/(x - k), where the log of the pole is fine for x > 0 only
            if (auto reason = integrandNotAnalytic(integrand, origin)) {
                throw outside("the integrand is not analytic at the origin: " + *reason);
            }
        } catch (const outside& e) {
            throw integration_error(prefix(integrand, k) + "outside the classes: " + e.what());
        } catch (const checkFailed& e) {
            throw integration_error(prefix(integrand, k) + "check failed: " + e.what());
        } catch (const std::exception& e) {
            // e.g. a division by zero inside GiNaC
            throw integration_error(prefix(integrand, k) + "failed: " + e.what());
        }
        checkIntegralFromZero(G, integrand, k, variables);
        return G;
    }

    void checkIntegralFromZero(const ex& G, const ex& integrand, const symbol& k, const exset& variables) {
        try {
            check(G, integrand, k, variables);
        } catch (const checkFailed& e) {
            throw integration_error(prefix(integrand, k) + "check failed: " + e.what());
        } catch (const outside& e) {
            throw integration_error(prefix(integrand, k) + "check failed: " + e.what());
        } catch (const std::exception& e) {
            throw integration_error(prefix(integrand, k) + "check failed: " + e.what());
        }
    }

}
