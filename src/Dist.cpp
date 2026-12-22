//
// Created by Tobias Winkler on 22.10.21.
//

#include <algorithm>
#include <numeric>
#include "Dist.h"
#include "Integration.h"
#include "Solve.h"
#include "macros.h"
#include <cassert>
#include <cctype>

using namespace GiNaC;

namespace prodigy {

    /*
     * the constant term of the series of e at var = value, if that series has no negative powers and its constant
     * term no longer contains var; then it is the limit of e at var = value (a removable singularity), e.g. 1 for
     * 1 + (1-x)/x*log(1-x) at x = 1, since GiNaC keeps log(1-x) as a coefficient and (x-1)^m*log(1-x) -> 0 for m >= 1
     * nothing for a pole, a divergent log, a Puiseux series (e.g. sqrt(1-x)) or any failure of GiNaC's series
     */
    static std::optional<ex> removableValue(const ex &e, const ex &var, const ex &value) {
        try {
            ex s = e.series(var == value, 1);
            if (!is_a<pseries>(s) || s.ldegree(var) < 0) {
                return std::nullopt;
            }
            ex c = s.coeff(var, 0);
            if (c.has(var)) {
                return std::nullopt;
            }
            return c;
        } catch (const std::exception &) {
            return std::nullopt;
        }
    }

    /*
     * substitutes value for var in e
     * a gf may have a removable singularity there, e.g. x*(x^3-1)/(3*(x-1)) at x = 1, which makes GiNaC divide by zero;
     * in that case the gf is cancelled first (normal()) and substituted again; if that still divides by zero (e.g. a
     * logarithm: (log(2-n*x)-log(2-n))/(n*(1-x)), or (1-x)*log(1-x)), the limit is the constant term of the series
     * (removableValue); a genuine pole or a divergent logarithm still throws
     */
    static ex subsCancelled(const ex &e, const ex &var, const ex &value) {
        try {
            return e.subs(var == value);
        } catch (const std::domain_error &) {
        }
        try {
            return e.normal().subs(var == value);
        } catch (const std::domain_error &) {
            if (auto limit = removableValue(e, var, value)) {
                return *limit;
            }
            throw;
        }
    }

    /*
     * substitutes the values for the symbols in e, all at once, else cancelled (normal()); if that still divides by
     * zero, one symbol after the other with subsCancelled(e, var, value), i.e. as the iterated limit, which for a gf
     * with non-negative coefficients is its value there (Abel's theorem)
     */
    static ex subsCancelled(const ex &e, const lst &symbols, const lst &values) {
        try {
            return e.subs(symbols, values);
        } catch (const std::domain_error &) {
        }
        try {
            return e.normal().subs(symbols, values);
        } catch (const std::domain_error &) {
            ex res = e;
            for (size_t i = 0; i < symbols.nops(); ++i) {
                res = subsCancelled(res, symbols.op(i), values.op(i));
            }
            return res;
        }
    }

    static ex atOne(const ex &e, const ex &var) {
        return subsCancelled(e, var, 1);
    }

    /*
     * returns the sum of all terms of e of degree < order in x, where e is a gf (a power series in x)
     * GiNaC's series does not truncate products of polynomials, e.g. the series of (1+x)*(1+x^5) to order 3
     * is the whole product, so we drop the terms of degree >= order ourselves
     */
    static ex truncatedSeries(const ex &e, const ex &x, int order) {
        ex poly = series_to_poly(e.series(x == 0, order));
        // for a non-expanded polynomial, degree() is an upper bound of the degree
        if (poly.degree(x) < order) {
            return poly;
        }
        poly = poly.expand();
        ex res = 0;
        for (int k = 0; k < order; k++) {
            res += poly.coeff(x, k) * GiNaC::pow(x, k);
        }
        return res;
    }

    /*
     * multisection of a gf that is a rational function in x: computes the sections f_r = sum_{k = r mod q} [x^k]f x^k,
     * r = 0..q-1, exactly, without roots of unity (issue #10)
     *
     * Let f = P/Q with polynomials P, Q in x, and let w be a primitive q-th root of unity. Then
     * N(x) = prod_{m=0}^{q-1} Q(w^m x) is, up to sign, the resultant Res_y(Q(y), y^q - x^q), so a polynomial in x^q
     * whose coefficients lie in the coefficient domain of Q. N/Q = prod_{m=1}^{q-1} Q(w^m x) is a polynomial, hence so
     * is M = P*N/Q, and f = M/N. Since N(w x) = N(x),
     *     f_r(x) = 1/q sum_m w^(-m r) f(w^m x) = (1/q sum_m w^(-m r) M(w^m x)) / N(x) = section_r(M)/N,
     * where section_r(M) collects the terms of M whose degree in x is r modulo q. This is an identity of rational
     * functions, so the sections are equal to the sections of f as power series.
     *
     * Subexpressions that are not rational (e.g. exp(-l) or sqrt(p)) are replaced by temporary symbols first; if one of
     * them contains x, f is not rational in x and false is returned. false is also returned if the exact division
     * fails, which cannot happen mathematically; the caller then falls back to the roots of unity.
     */
    static bool rationalMultisection(const ex &f, const symbol &x, int q, std::vector<ex> &sections) {
        exmap repl;
        const ex rational = f.to_rational(repl);
        for (const auto &r : repl) {
            if (r.first.has(x) || r.second.has(x)) {
                return false;
            }
        }
        const ex nd = rational.normal().numer_denom();
        const ex P = nd.op(0).expand();
        const ex Q = nd.op(1).expand();
        if (!P.is_polynomial(x) || !Q.is_polynomial(x)) {
            return false;
        }

        ex N, M;
        if (!Q.has(x)) {
            N = Q;
            M = P;
        } else {
            const symbol y;
            N = resultant(Q.subs(x == y), GiNaC::pow(y, q) - GiNaC::pow(x, q), y).expand();
            if (!divide((P * N).expand(), Q, M)) {
                return false;
            }
            M = M.expand();
        }

        const int deg = M.degree(x);
        std::vector<ex> numerators(q, 0);
        for (int k = M.ldegree(x); k <= deg; k++) {
            numerators[k % q] += M.coeff(x, k) * GiNaC::pow(x, k);
        }
        sections.clear();
        sections.reserve(q);
        for (const ex &numerator : numerators) {
            sections.push_back((numerator / N).normal().subs(repl));
        }
        return true;
    }

/* static (global) portion of Dist */

    std::string Dist::exactDecimals(const std::string &s) {
        // mirrors the tokenizer of GiNaC's parser (ginac/parser/lexer.cpp):
        // identifiers are a letter followed by letters, digits and '_', numbers are [0-9.]+ with an optional
        // exponent [eE][+-]?[0-9]+, and '#' starts a comment until the end of the line
        const auto isDigit = [](char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; };
        const auto isAlpha = [](char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; };
        const auto isAlnum = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) != 0; };
        const long maxExponent = 100000;

        std::string res;
        res.reserve(s.size());
        std::size_t i = 0;
        const std::size_t n = s.size();
        while (i < n) {
            const char c = s[i];
            std::size_t j = i + 1;
            if (isAlpha(c)) {
                while (j < n && (isAlnum(s[j]) || s[j] == '_')) j++;
                res.append(s, i, j - i);
            } else if (c == '#') {
                j = s.find_first_of("\n\r", i);
                if (j == std::string::npos) j = n;
                res.append(s, i, j - i);
            } else if (isDigit(c) || c == '.') {
                std::string digits; // all digits of the mantissa, without the dot
                std::size_t fracDigits = 0;
                bool dot = false;
                for (j = i; j < n && (isDigit(s[j]) || s[j] == '.'); j++) {
                    if (s[j] == '.') {
                        if (dot) throw std::invalid_argument("malformed number in '" + s + "'");
                        dot = true;
                    } else {
                        digits += s[j];
                        if (dot) fracDigits++;
                    }
                }
                if (digits.empty()) throw std::invalid_argument("malformed number in '" + s + "'");
                bool hasExponent = false;
                bool negativeExponent = false;
                std::string expDigits;
                if (j < n && (s[j] == 'e' || s[j] == 'E')) {
                    hasExponent = true;
                    j++;
                    if (j < n && (s[j] == '+' || s[j] == '-')) {
                        negativeExponent = s[j] == '-';
                        j++;
                    }
                    while (j < n && isDigit(s[j])) expDigits += s[j++];
                    if (expDigits.empty()) throw std::invalid_argument("malformed exponent in '" + s + "'");
                }
                if (!dot && !hasExponent) {
                    // integer literals are exact in GiNaC
                    res.append(s, i, j - i);
                } else {
                    expDigits.erase(0, std::min(expDigits.find_first_not_of('0'), expDigits.size()));
                    if (expDigits.size() > 6 || (!expDigits.empty() && std::stol(expDigits) > maxExponent)) {
                        throw std::invalid_argument("decimal exponent too large in '" + s + "'");
                    }
                    long exponent = expDigits.empty() ? 0 : std::stol(expDigits);
                    if (negativeExponent) exponent = -exponent;
                    exponent -= static_cast<long>(fracDigits);
                    numeric value = numeric(digits.c_str()) * GiNaC::pow(numeric(10), numeric(exponent));
                    std::ostringstream str;
                    str << '(' << value << ')';
                    res += str.str();
                }
            } else if (c == '*' && j < n && s[j] == '*') {
                res += '^';
                j++;
            } else {
                res += c;
            }
            i = j;
        }
        return res;
    }

    bool Dist::hasInexactNumbers(const ex &e) {
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            if (is_a<numeric>(*it) && !ex_to<numeric>(*it).is_crational()) {
                return true;
            }
        }
        return false;
    }

// initialize static variables of class Dist

    std::vector<std::string> Dist::find_symbols(const std::string &s) {
        // this function does not use the symbol registry, as opposed to Dist::getSymbols()
        // to use the modulo operator %, we need to replace it with something GiNaC can parse
        std::string str = s;
        std::replace(str.begin(), str.end(), '%', '/');

        GiNaC::parser p;
        ex parsed = p(exactDecimals(str));
        std::vector<std::string> res;
        for(auto i : p.get_syms()) {
            res.push_back(i.first);
        }
        return res;
    }

    ex Dist::parse(const std::string &s, str2sym &table, bool unknownAreVariables) {
        parser pars(table);
        ex e = pars(exactDecimals(s)); // might throw parse error
        exmap renaming;
        for (const auto &name : pars.get_syms()) {
            if (table.find(name.first) == table.end()) {
                // GiNaC's parser creates plain symbols for unknown names, variables are possymbols
                ex sym = name.second;
                if (unknownAreVariables) {
                    sym = possymbol(name.first);
                    renaming[name.second] = sym;
                }
                table[name.first] = sym;
            }
        }
        return renaming.empty() ? e : e.subs(renaming, subs_options::no_pattern);
    }

    Dist::str2sym Dist::paramsAndVars() const {
        str2sym res = _params;
        res.insert(_vars.begin(), _vars.end());
        return res;
    }

    const bool Dist::isSymbKnown(const symbol &s) const {
        return _params.find(s.get_name()) != _params.end() || _vars.find(s.get_name()) != _vars.end();
    }

    const bool Dist::isSymbKnown(const std::string &s) const {
        return _params.find(s) != _params.end() || _vars.find(s) != _vars.end();
    }

    const bool Dist::isKnownAsVar(const symbol &s) const {
        return _vars.find(s.get_name()) != _vars.end();
    }

    const bool Dist::isKnownAsVar(const std::string &s) const {
        return _vars.find(s) != _vars.end();
    }

    const bool Dist::isKnownAsParam(const symbol &s) const {
        return _params.find(s.get_name()) != _params.end();
    }

    const bool Dist::isKnownAsParam(const std::string &s) const {
        return _params.find(s) != _params.end();
    }

    ex Dist::parseWithKnownSymbs(const std::string &s, bool unknownAreVariables) const {
        str2sym syms = this->paramsAndVars();
        return parse(s, syms, unknownAreVariables); // might throw parse error
    }

    void Dist::registerAllUnknownSymbsAsVars(const ex &e) {
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            if (is_a<symbol>(*it)) {
                const auto &s = ex_to<symbol>(*it);
                if (!isSymbKnown(s)) {
                    _vars[s.get_name()] = s;
                }
            }
        }
    }

    void Dist::registerAllUnknownSymbsAsParams(const ex &e) {
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            if (is_a<symbol>(*it)) {
                const auto &s = ex_to<symbol>(*it);
                if (!isSymbKnown(s)) {
                    _params[s.get_name()] = s;
                }
            }
        }
    }

    void Dist::registerAsVar(const symbol &p) {
        EXPECTS(!isKnownAsParam(p), "'variable' " + p.get_name() + " is already known as a parameter.");
        _vars[p.get_name()] = p;
    }

    void Dist::registerAsParam(const symbol &p) {
        EXPECTS(!isKnownAsVar(p), "'parameter' " + p.get_name() + " is already known as a variable.");
        _params[p.get_name()] = p;
    }

    void Dist::deregister(const std::string &s) {
        if (isKnownAsParam(s)) {
            _params.erase(s);
        }
        if (isKnownAsVar(s)) {
            _vars.erase(s);
        }
    }

    ex Dist::linkSymbs(const ex &e) {
        exmap renaming;
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            if (is_a<symbol>(*it)) {
                const auto &s = ex_to<symbol>(*it);
                if (!isSymbKnown(s)) {
                    // variables are possymbols
                    if (is_a<possymbol>(s)) {
                        _vars[s.get_name()] = s;
                        continue;
                    }
                    _vars[s.get_name()] = possymbol(s.get_name());
                }
                const ex &known = isKnownAsParam(s) ? _params.at(s.get_name()) : _vars.at(s.get_name());
                if (!known.is_equal(s)) {
                    // same name, but a different GiNaC symbol
                    renaming[s] = known;
                }
            }
        }
        return renaming.empty() ? e : e.subs(renaming, subs_options::no_pattern);
    }

    void Dist::setGf(const ex &gf) {
        _gf = linkSymbs(gf);
    }

    ex Dist::registeredVariable(const std::string &x) {
        if (isKnownAsVar(x)) {
            return _vars.at(x);
        }
        ex xExp = parseWithKnownSymbs(x);
        EXPECTS(is_a<symbol>(xExp), x + " is not a variable name");
        registerAsVar(ex_to<symbol>(xExp));
        return xExp;
    }

    Dist Dist::withGf(const ex &gf) const {
        Dist res;
        res._params = _params;
        res._vars = _vars;
        res.setGf(gf);
        return res;
    }

    std::string Dist::getFreshVariable() {
        uint i = 0;
        do {
            std::stringstream s;
            s << "sym_" << i;
            std::string str = s.str();
            if(!isKnownAsParam(str) && !isKnownAsVar(str)) {
                registerAsVar(possymbol(str));
                return str;
            }
            i++;
        } while (i > 0);

        throw std::overflow_error("cannot generate more fresh symbols");
    }

    int Dist::evaluate(const std::string &expr, const std::map<std::string, int> &valuations) {
        
        parser pars;

        ex res = pars(exactDecimals(expr));
        auto syms = pars.get_syms();

        lst names;
        lst values;
        for(const auto& var_val : syms) {
            EXPECTS(valuations.find(var_val.first) != valuations.end(), "Missing valuation for variable " + var_val.first);
            names.append(pars.get_syms().at(var_val.first));
            values.append(valuations.at(var_val.first));
        }
        res = res.subs(names, values);
        EXPECTS(res.info(info_flags::integer), "result of valuation is not an integer");
        return ex_to<numeric>(res).to_int();
    }

    uint64_t Dist::nthRoot(const uint64_t number, const uint64_t root) {
        ex power = pow(number, 1/ex(root));
        if (is_a<numeric>(power)) {
            numeric res = ex_to<numeric>(power);
            if (res.is_integer())
                return res.to_int();
        }
        throw std::invalid_argument("result is not an integer");
    }


/* public interface of dist */

    Dist::Dist(const std::string &gfStr) {
        str2sym table;
        ex e = parse(gfStr, table);
        registerAllUnknownSymbsAsVars(e);
        setGf(e);
        
        assumptions = {};
    }

    Dist::Dist(const std::string &gfStr, const std::vector<std::string> &paramsStr) {
        str2sym table;
        for(const auto& pStr : paramsStr) {
            ex param = parse(pStr, table, false); // might throw parse error
            EXPECTS(is_a<symbol>(param), "parameter " + pStr + " is not a symbol");
            registerAsParam(ex_to<symbol>(param));
        }
        ex gf = parse(gfStr, table); // might throw parse error
        registerAllUnknownSymbsAsVars(gf);
        setGf(gf);
        assumptions = {};
    }

    const ex &Dist::gf() const {
        return _gf;
    }

    ex Dist::printedGf() const {
        return _gf.normal();
    }

    const std::vector<std::shared_ptr<Assumption>> Dist::getAssumptions() const {
        return assumptions;
    }

    const Dist Dist::setAssumptions(const std::vector<std::shared_ptr<Assumption>>& assumptions) const {
        Dist res(*this);
        res.assumptions = assumptions;
        return res;
    }

    const bool Dist::assumptionsHold(const std::vector<std::shared_ptr<Assumption>>& assumptions) const {
        for (auto assumption : assumptions) {
            bool isImplied = false;
            for (auto holds : this->assumptions) {
                if(holds->implies(assumption)) {
                    isImplied = true;
                    break;
                }
            }
            if(!isImplied)
                return false;
        }
        return true;
    }

    ex Dist::mass(const std::optional<std::set<std::string>> vars) const {
        ex res{_gf};
        /* TODO
         * normal() cancels common factors, this is needed since we are going to substitute stuff to avoid div by 0
         * encapsulate this somehow because substitution occurs elsewhere too
         */
        res = res.normal();
        lst names;
        lst values;
        if(!vars.has_value()) {
            for (const auto &v : _vars) {
                names.append(v.second);
                values.append(1);
            } 
        } else {
            for (auto v : vars.value()) {
                names.append(_vars.at(v));
                values.append(1);
            }
        }
        res = subsCancelled(res, names, values);
        return res;
    }

    int Dist::gfSize() const {
        int result = 0;
        for(auto it = _gf.preorder_begin(); it != _gf.preorder_end(); ++it) {
            result += 1;
        }
        return result;
    }

    Dist Dist::normalize() const {
        Dist result(*this);
        result.setGf(result._gf / result.mass());
        return result;
    }

    ex Dist::canonical(const ex &e) {
        ex numDen = e.normal().numer_denom();
        return numDen.op(0).expand() / numDen.op(1).expand();
    }

    Dist Dist::canonical() const {
        Dist result(*this);
        result.setGf(canonical(result._gf));
        return result;
    }

    bool Dist::hasComplexNumbers(const ex &e) {
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            if (is_a<numeric>(*it) && !ex_to<numeric>(*it).is_real()) {
                return true;
            }
        }
        return false;
    }

    namespace {
        /*
         * e = re + I*im, where re and im contain no complex numbers
         * every rewrite is an identity that holds for complex values of the symbols too (ring operations,
         * 1/(a + I*c) = (a - I*c)/(a^2 + c^2), exp(z)^k = exp(k*z), Euler's formula, cos and sin of a + I*b, shifts of
         * angles by multiples of Pi), wherever both sides are defined; so re + I*im equals e whether or not re and im
         * are real, and only dropping im needs a proof, which realForm gets from im being zero symbolically
         */
        struct Cartesian {
            ex re;
            ex im;
        };

        // thrown for a part with complex numbers that cannot be split, e.g. log(I*x) or (1+I)^(1/2)
        struct NotSplittable {};

        Cartesian times(const Cartesian &a, const Cartesian &b) {
            if (a.im.is_zero()) {
                return {a.re * b.re, a.re * b.im};
            }
            if (b.im.is_zero()) {
                return {a.re * b.re, a.im * b.re};
            }
            return {(a.re * b.re - a.im * b.im).expand(), (a.re * b.im + a.im * b.re).expand()};
        }

        // whether e is written with a negative sign: a negative number or a product with a negative coefficient
        bool hasMinusSign(const ex &e) {
            if (is_a<numeric>(e)) {
                return ex_to<numeric>(e).is_negative();
            }
            // GiNaC keeps the numeric coefficient of a product as its last operand
            return is_a<mul>(e) && is_a<numeric>(e.op(e.nops() - 1))
                   && ex_to<numeric>(e.op(e.nops() - 1)).is_negative();
        }

        /*
         * how e is written: -1 with a minus sign, 1 without, 0 undecided; a sum by the majority of its terms (so
         * -(Pi/3) - sqrt(3)/2 has one and its negative not, #32), undecided if as many terms have one as have not
         */
        int writtenSign(const ex &e) {
            if (is_a<add>(e)) {
                int minus = 0;
                for (size_t i = 0; i < e.nops(); ++i) {
                    minus += hasMinusSign(e.op(i)) ? 1 : 0;
                }
                int plus = static_cast<int>(e.nops()) - minus;
                return minus > plus ? -1 : (minus < plus ? 1 : 0);
            }
            return hasMinusSign(e) ? -1 : 1;
        }

        /*
         * an angle r with cos(b) = cosSign*cos(r) and sin(b) = sinSign*sin(r)
         */
        struct Angle {
            ex r;
            int cosSign;
            int sinSign;
        };

        /*
         * b with the rational multiple q*Pi among its terms (GiNaC collects them into one) reduced to q in (-1/2, 1/2]
         * by subtracting k*Pi, which multiplies cos and sin by (-1)^k
         */
        Angle reduceModPi(const ex &arg) {
            ex b = arg.expand();
            exvector terms;
            if (is_a<add>(b)) {
                terms.assign(b.begin(), b.end());
            } else {
                terms.push_back(b);
            }
            int sign = 1;
            for (auto &term : terms) {
                ex quotient = (term / Pi).expand();
                if (is_a<numeric>(quotient) && ex_to<numeric>(quotient).is_rational()) {
                    const numeric &q0 = ex_to<numeric>(quotient);
                    // k = ceil(q0 - 1/2) = -floor(1/2 - q0), so that q0 - k is in (-1/2, 1/2]
                    numeric t = numeric(1, 2) - q0;
                    numeric k = iquo(t.numer(), t.denom());  // truncates towards zero
                    if (t.is_negative() && !t.is_integer()) {
                        k = k - 1;
                    }
                    k = -k;
                    if (k.is_odd()) {
                        sign = -sign;
                    }
                    term = (q0 - k) * Pi;
                }
            }
            return {add(terms), sign, sign};
        }

        /*
         * a representative r of the angles +-b + k*Pi, so that complex conjugate terms come out the same and cancel,
         * also when one of them carries its sign as a factor -1 = exp(I*Pi)
         * b' = reduceModPi(b) and m = reduceModPi(-b') stand for the same orbit; m = -b' unless the multiple of Pi is
         * Pi/2 (then m = Pi/2 - c for b' = Pi/2 + c). The set {b', m} is the same for every angle +-b + k*Pi, so r is
         * chosen from it by a rule that does not depend on which one came: the one written without a minus sign (see
         * writtenSign; for sums the majority of their terms), if they differ in it, otherwise the smaller one in
         * GiNaC's order. So the sign of the argument of cos is dropped and that of sin moves out, for sums too (#32)
         */
        Angle angle(const ex &arg) {
            Angle b = reduceModPi(arg);
            // cos(-b') = s*cos(m), sin(-b') = s*sin(m), so cos(b') = s*cos(m), sin(b') = -s*sin(m)
            Angle m = reduceModPi(-b.r);
            int bSign = writtenSign(b.r);
            int mSign = writtenSign(m.r);
            bool useM = bSign != mSign ? mSign > bSign : m.r.compare(b.r) < 0;
            if (useM) {
                return {m.r, b.cosSign * m.cosSign, -b.sinSign * m.sinSign};
            }
            return b;
        }

        /*
         * cos(r) and sin(r) for r = q*Pi with q rational in (-1/2, 1/2] (as angle returns it), in radicals where GiNaC
         * evaluates only one of them: it evaluates cos(k*Pi/5) but not sin(k*Pi/5), sin at odd multiples of Pi/10 but
         * not cos (#32). There cos(r) >= 0 and sin(r) has the sign of q, so the other one is sqrt(1 - c^2) with that sign
         */
        ex otherByPythagoras(const ex &evaluated, int sign) {
            return sign * sqrt((1 - evaluated * evaluated).expand());
        }

        std::optional<numeric> rationalMultipleOfPi(const ex &r) {
            ex q = (r / Pi).expand();
            if (is_a<numeric>(q) && ex_to<numeric>(q).is_rational()) {
                return ex_to<numeric>(q);
            }
            return std::nullopt;
        }

        ex cosOf(const ex &arg) {
            Angle a = angle(arg);
            ex c = cos(a.r);
            if (is_a<function>(c)) {
                auto q = rationalMultipleOfPi(a.r);
                ex s = sin(a.r);
                if (q && !is_a<function>(s)) {
                    c = otherByPythagoras(s, 1);
                }
            }
            return a.cosSign * c;
        }

        ex sinOf(const ex &arg) {
            Angle a = angle(arg);
            ex s = sin(a.r);
            if (is_a<function>(s)) {
                auto q = rationalMultipleOfPi(a.r);
                ex c = cos(a.r);
                if (q && !is_a<function>(c)) {
                    s = otherByPythagoras(c, q->is_negative() ? -1 : 1);
                }
            }
            return a.sinSign * s;
        }

        // cosh and sinh are not in Prodigy's language, exp is
        ex coshOf(const ex &b) {
            return (exp(b) + exp(-b)) / 2;
        }

        ex sinhOf(const ex &b) {
            return (exp(b) - exp(-b)) / 2;
        }

        bool isExp(const ex &e) {
            return is_exactly_a<function>(e) && ex_to<function>(e).get_name() == "exp";
        }

        Cartesian split(const ex &e) {
            if (!Dist::hasComplexNumbers(e)) {
                return {e, 0};
            }
            if (is_a<numeric>(e)) {
                const numeric &n = ex_to<numeric>(e);
                return {n.real(), n.imag()};
            }
            if (is_a<add>(e)) {
                exvector re, im;
                for (size_t i = 0; i < e.nops(); ++i) {
                    Cartesian c = split(e.op(i));
                    re.push_back(c.re);
                    im.push_back(c.im);
                }
                return {add(re), add(im)};
            }
            if (is_a<mul>(e)) {
                // exp(a)*exp(b)^k = exp(a + k*b) for integers k, so that the angles add up instead of needing the
                // addition theorems of cos and sin
                exvector exponents;
                Cartesian res{1, 0};
                for (size_t i = 0; i < e.nops(); ++i) {
                    const ex &factor = e.op(i);
                    if (isExp(factor)) {
                        exponents.push_back(factor.op(0));
                    } else if (is_a<power>(factor) && isExp(factor.op(0)) && factor.op(1).info(info_flags::integer)) {
                        exponents.push_back(factor.op(1) * factor.op(0).op(0));
                    } else {
                        res = times(res, split(factor));
                    }
                }
                if (!exponents.empty()) {
                    res = times(res, split(exp(add(exponents))));
                }
                return res;
            }
            if (is_a<power>(e)) {
                const ex &base = e.op(0);
                const ex &exponent = e.op(1);
                if (exponent.info(info_flags::integer) && isExp(base)) {
                    // exp(z)^k = exp(k*z) for integers k; avoids 1/exp(I*b) = (cos(b) - I*sin(b))/(cos(b)^2 + sin(b)^2)
                    return split(exp(exponent * base.op(0)));
                }
                if (exponent.info(info_flags::integer)) {
                    Cartesian b = split(base);
                    numeric k = ex_to<numeric>(exponent);
                    if (b.im.is_zero()) {
                        return {pow(b.re, k), 0};
                    }
                    if (k.is_negative()) {
                        // 1/(a + I*c) = (a - I*c)/(a^2 + c^2), as (a + I*c)*(a - I*c) = a^2 + c^2
                        ex norm = (b.re * b.re + b.im * b.im).expand();
                        if (norm.is_zero()) {
                            throw NotSplittable();
                        }
                        b = {b.re / norm, (-b.im / norm)};
                        k = -k;
                    }
                    Cartesian res{1, 0};
                    // binary exponentiation
                    for (; k > 0; k = iquo(k, numeric(2))) {
                        if (k.is_odd()) {
                            res = times(res, b);
                        }
                        b = times(b, b);
                    }
                    return res;
                }
                if (!Dist::hasComplexNumbers(base)) {
                    // the principal value: base^exponent = exp(exponent*log(base))
                    return split(exp(exponent * log(base)));
                }
                throw NotSplittable();
            }
            if (is_exactly_a<function>(e) && e.nops() == 1) {
                const std::string name = ex_to<function>(e).get_name();
                Cartesian arg = split(e.op(0));
                if (name == "exp") {
                    // Euler's formula: exp(a + I*b) = exp(a)*(cos(b) + I*sin(b))
                    ex a = arg.re.expand();
                    ex factor = a.is_zero() ? ex(1) : exp(a);
                    return {factor * cosOf(arg.im), factor * sinOf(arg.im)};
                }
                if (name == "cos") {
                    // cos(a + I*b) = cos(a)*cosh(b) - I*sin(a)*sinh(b)
                    return {cosOf(arg.re) * coshOf(arg.im.expand()), -sinOf(arg.re) * sinhOf(arg.im.expand())};
                }
                if (name == "sin") {
                    // sin(a + I*b) = sin(a)*cosh(b) + I*cos(a)*sinh(b)
                    return {sinOf(arg.re) * coshOf(arg.im.expand()), cosOf(arg.re) * sinhOf(arg.im.expand())};
                }
            }
            throw NotSplittable();
        }
    }

    ex Dist::realForm(const ex &e) {
        if (!hasComplexNumbers(e)) {
            return e;
        }
        Cartesian c;
        try {
            // expanded, a factor exp(I*b) of a sum multiplies each term, where it merges with the other exp factors
            c = split(e.expand());
        } catch (const NotSplittable &) {
            return e;
        } catch (const std::domain_error &) {
            // a division by zero while splitting
            return e;
        }
        if (hasComplexNumbers(c.re) || hasComplexNumbers(c.im)) {
            return e;
        }
        // exact only: an inexact imaginary part is not shown to be zero
        if (hasInexactNumbers(c.im)) {
            return e;
        }
        if (!c.im.expand().is_zero()) {
            try {
                if (!c.im.normal().is_zero()) {
                    return e;
                }
            } catch (const std::domain_error &) {
                return e;
            }
        }
        return c.re.expand();
    }

    Dist Dist::realForm() const {
        Dist result(*this);
        result.setGf(realForm(result._gf));
        return result;
    }

    ex Dist::symbolNamed(const std::string &name) const {
        if (isKnownAsParam(name)) {
            return _params.at(name);
        }
        if (isKnownAsVar(name)) {
            return _vars.at(name);
        }
        str2sym table;
        ex sym = parse(name, table);
        if (!is_a<symbol>(sym)) {
            throw std::invalid_argument(name + " is not the name of a variable or parameter");
        }
        return sym;
    }

    Dist Dist::integralFromZero(const std::string &var) const {
        ex k = symbolNamed(var);
        exset variables;
        for (const auto &entry : _vars) {
            variables.insert(entry.second);
        }
        if (!isKnownAsParam(var)) {
            variables.insert(k);
        }
        return withGf(prodigy::integralFromZero(_gf, ex_to<symbol>(k), variables));
    }

    Dist Dist::normalForm() const {
        return withGf(_gf.normal());
    }

    std::pair<Dist, Dist> Dist::numerDenom() const {
        ex nd = _gf.numer_denom();
        return {withGf(nd.op(0)), withGf(nd.op(1))};
    }

    Dist Dist::diff(const std::string &var) const {
        return withGf(_gf.diff(ex_to<symbol>(symbolNamed(var))));
    }

    Dist Dist::subs(const std::string &var, const std::string &by) const {
        return withGf(_gf.subs(symbolNamed(var) == parseWithKnownSymbs(by), subs_options::no_pattern));
    }

    SystemSolutions Dist::solveParameters(const std::vector<std::string> &unknowns, const SolveControl &control) const {
        std::vector<ex> unknownSymbols;
        for (const auto &name : unknowns) {
            if (isKnownAsVar(name)) {
                throw std::invalid_argument(name + " is a variable, not a parameter");
            }
            unknownSymbols.push_back(symbolNamed(name));
        }
        exset variables;
        for (const auto &entry : _vars) {
            variables.insert(entry.second);
        }
        CoefficientEquations system = coefficientEquations(_gf, variables, unknownSymbols);
        // a solution that makes the denominator of the normalised gf identically zero is none
        SystemSolutions result = solveSystem(system.equations, unknownSymbols, {system.denominator}, control);
        if (!system.dependent.empty()) {
            result.complete = false;
            result.reason += (result.reason.empty() ? "" : "; ") + ("the terms " + system.dependent) +
                             " may depend on each other";
        }
        return result;
    }

    Dist Dist::marginal(const std::string &x) const {
        EXPECTS(!this->isKnownAsParam(x), "given symbol is considered a parameter");
        Dist result(*this);
        ex res{_gf.expand().normal()};
        lst names, values;
        for (const auto &v : _vars) {
            if (v.first != x) {
                names.append(v.second);
                values.append(1);
                result._vars.erase(v.first);
            }
        }
        res = subsCancelled(res, names, values);
        result.setGf(res);
        return result;
    }

    Dist Dist::marginal(const std::vector<std::string>& vars) const {
        for (const auto &v : vars) {
            EXPECTS(!isKnownAsParam(v), "given symbol is considered a parameter");
        }
        Dist result(*this);
        ex res{_gf.normal()};
        // go over all variables v we currently know
        lst names, values;
        for (const auto &v : _vars) {
            // if v is not in the given list vars then project it away
            if (std::find(vars.begin(), vars.end(), v.first) == vars.end()) {
                names.append(v.second);
                values.append(1);
            }
        }
        res = subsCancelled(res, names, values);
        result.setGf(res);
        return result;
    }

    troolean Dist::isZero() const {
        // todo look deeper into what is the best way in ginac for testing whether expression is zero
        // floating-point numbers are rounded, so neither zero nor non-zero is certain
        if (hasInexactNumbers(_gf)) {
            return troolean::UNKNOWN;
        }
        bool ginacThinksIsZero = _gf.normal().expand().is_zero();
        return makeTroolean(ginacThinksIsZero);
    }

    troolean Dist::isTrivial() const {
        ex gfNormal = _gf.normal();
        if(gfNormal.info(info_flags::numeric) && 0 <= ex_to<numeric>(gfNormal) && ex_to<numeric>(gfNormal) <= 1) {
            return troolean::TRUE;
        }
        return troolean::UNKNOWN;
    }

    troolean Dist::isUnivariate(std::string& res) const {
        ex gfNormal = _gf.normal();
        str2sym found;
        for(auto it = gfNormal.preorder_begin(); it != gfNormal.preorder_end(); ++it) {
            if(is_a<symbol>(*it)) {
                const auto& s = ex_to<symbol>(*it);
                if(isKnownAsParam(s)) continue;
                assert(isKnownAsVar(s));
                found[s.get_name()] = s;
                res = s.get_name();
            }
        }
        if(found.size() > 1) {
            return troolean::UNKNOWN;
        } else {
            return troolean::TRUE;
        }
    }

    troolean Dist::isUnivariate() const {
        std::string trash;
        return isUnivariate(trash);
    }

    troolean Dist::areIndependent(const std::string &x, const std::string &y) const {
        EXPECTS(!isKnownAsParam(x) && !isKnownAsParam(y), "given symbol is considered a parameter");
        // todo think about normalization
        Dist mx = marginal(x).normalize();
        Dist my = marginal(y).normalize();
        Dist mxy = marginal({x, y}).normalize();
        if (mx * my == mxy) {
            return troolean::TRUE;
        } else {
            return troolean::UNKNOWN;
        }
    }

    /*
     * whether gf is a polynomial in vars: as stored (fast, e.g. the truncations of the filters) or after normal(),
     * which cancels fractions that are polynomials, e.g. (1 - x^3)/(1 - x) (#39). isPolynomial and isFiniteSupport
     * both answer from it, so they agree on every gf
     */
    static bool polynomialIn(const ex& gf, const lst& vars) {
        return gf.is_polynomial(vars) || gf.normal().is_polynomial(vars);
    }

    troolean Dist::isPolynomial(const std::set<std::string>& vars) const {
        lst varEx;
        for (const auto &var : vars){
            EXPECTS(!isKnownAsParam(var), "given symbol is considered a parameter");
            if (isKnownAsVar(var)) {
                varEx.append(_vars.at(var));
            } else {
                varEx.append(symbol(var));
            }
        }
        if(polynomialIn(_gf, varEx)) {
            return troolean::TRUE;
        }
        return troolean::FALSE;
    }

    troolean Dist::isFiniteSupport() const {
        lst vars;
        for(const auto& var : _vars) {
            vars.append(var.second);
        }
        if(polynomialIn(_gf, vars)) {
            return troolean::TRUE;
        }
        return troolean::FALSE;
    }

    std::vector<Dist::State> Dist::getTerms(const std::set<std::string>& vars) const {
        lst varEx;
        for(const auto &var : vars) {
            EXPECTS(!isKnownAsParam(var), "given symbol is considered a parameter");
            if(isKnownAsVar(var)) {
                varEx.append(_vars.at(var));
            } else {
                varEx.append(symbol(var));
            }
        }
        return getTerms(varEx);
    }

    std::vector<Dist::State> Dist::getTerms() const {
        std::set<std::string> vars;
        for(auto var : _vars)
            vars.insert(var.first);
        return getTerms(vars);
    }

    std::vector<Dist::State> Dist::getTerms(const lst &vars) const {
        auto normal = _gf.normal();
        EXPECTS(normal.is_polynomial(vars), "can only iterate over terms of a finite polynomial");
        auto handleProduct = [&](ex &term) {
            Dist::State state;
            for(ex var : vars) {
                state.vals[ex_to<symbol>(var).get_name()] = ex_to<numeric>(term.degree(var)).to_int();
                term = atOne(term, var);
            }
            state.prob = term;
            return state;
        };

        ex poly = normal.expand().collect(vars, true);
        auto nops = poly.nops();
        std::vector<Dist::State> terms;
        terms.reserve(nops);
        if(!is_a<add>(poly)) {
            terms.push_back(handleProduct(poly));
        } else {
            for(auto i = 0; i < nops; i++) {
                ex term = poly.op(i);
                terms.push_back(handleProduct(term));
            }
        }
        // collect() leaves the terms without variables uncollected if the coefficients contain parameters
        // (p*x + 1 - p gives 1 and -p for x = 0): one state per monomial, with the sum of its coefficients
        std::vector<Dist::State> res;
        res.reserve(terms.size());
        std::map<std::map<std::string, int>, size_t> index;
        for(auto &state : terms) {
            auto found = index.find(state.vals);
            if(found == index.end()) {
                index.emplace(state.vals, res.size());
                res.push_back(state);
            } else {
                res[found->second].prob += state.prob;
            }
        }
        std::vector<Dist::State> nonzero;
        nonzero.reserve(res.size());
        for(auto &state : res) {
            state.prob = state.prob.expand();
            if(!state.prob.is_zero()) {
                nonzero.push_back(state);
            }
        }
        return nonzero;
    }

    std::vector<Dist> Dist::arithmeticProgression(const std::string &var, const std::string &modulus) const {
        ex exMod = parseWithKnownSymbs(modulus);
        EXPECTS(is_a<numeric>(exMod), "given modulus is not a number");
        EXPECTS(ex_to<numeric>(exMod).is_pos_integer(), "given modulus is not a positive integer");
        ex exVar = parseWithKnownSymbs(var);
        EXPECTS(is_a<symbol>(exVar), "given variable is not a symbol");
        EXPECTS(!isKnownAsParam(var), "given variable is known as a parameter");

        const int q = ex_to<numeric>(exMod).to_int();
        std::vector<Dist> res;
        res.reserve(q);

        std::vector<ex> sections;
        if (rationalMultisection(_gf, ex_to<symbol>(exVar), q, sections)) {
            for (const ex &section : sections) {
                res.push_back(withGf(section));
            }
            return res;
        }

        // the gf is not rational in var: use the roots of unity
        ex root = exp(2 * Pi * I / exMod);
        for(int rem = 0; rem < exMod; rem++) {
            ex psum = 0;
            for(int m = 0; m < exMod; m++) {
                psum += GiNaC::pow(root, -m * rem) * 
                    _gf.subs(exVar == GiNaC::pow(root, m) * exVar);
            }
            res.push_back(withGf(psum/exMod));
        }
        return res;
    }

    std::vector<ex> Dist::getSymbols() const {
        
        std::vector<ex> res;

        for(const auto& item : this->paramsAndVars() ) {
            res.push_back(item.second);
        }
        return res;
    }


    ex Dist::E(const std::string &x) const {
        EXPECTS(!isKnownAsParam(x), "given symbol is considered a parameter");
        ex parsed = parseWithKnownSymbs(x); // might throw parser error
        exset symbols;
        for (auto it = parsed.preorder_begin(); it != parsed.preorder_end(); ++it) {
            if (is_a<symbol>(*it)) {
                symbols.insert(*it);
            }
        }
        lst vars;
        for (const auto &sym : symbols) {
            const std::string &name = ex_to<symbol>(sym).get_name();
            if (isKnownAsVar(name)) {
                vars.append(sym);
            } else {
                // a symbol that is neither a variable nor a parameter has no known value: a result would be wrong
                EXPECTS(isKnownAsParam(name), "given symbol " + name + " is neither a variable nor a parameter");
            }
        }
        if (!parsed.is_polynomial(vars) || hasInexactNumbers(parsed)) {
            throw not_implemented_error("expected value only computable for polynomial expressions in the variables "
                                        "with exact coefficients, got " + x);
        }
        ex poly = parsed.expand();
        if (vars.nops() == 0) {
            return poly;
        }

        // E[c * x1^k1 * ... * xn^kn] = c * ((x1 d/dx1)^k1 ... (xn d/dxn)^kn G)(1, ..., 1) for the marginal gf G
        std::vector<std::string> varNames;
        for (const auto &v : vars) {
            varNames.push_back(ex_to<symbol>(v).get_name());
        }
        const ex gf = marginal(varNames)._gf;
        lst ones;
        for (size_t i = 0; i < vars.nops(); i++) {
            ones.append(1);
        }
        std::vector<ex> terms;
        if (is_a<add>(poly)) {
            terms.assign(poly.begin(), poly.end());
        } else {
            terms.push_back(poly);
        }
        ex res = 0;
        for (const ex &term : terms) {
            ex coeff = term;
            ex moment = gf;
            for (const auto &v : vars) {
                const symbol &sym = ex_to<symbol>(v);
                const int k = coeff.degree(sym);
                coeff = coeff.coeff(sym, k);
                for (int i = 0; i < k; i++) {
                    moment = (sym * moment.diff(sym)).normal();
                }
            }
            res += coeff * moment.subs(vars, ones);
        }
        return res.normal();
    }

    // A variable that is neither registered nor a parameter does not occur in the gf, so it is 0 in every state.
    // The updates read such an operand as its value 0 instead of a new symbol (issue #22: `y = x` renamed y to x).
    std::string Dist::absentAsZero(const std::string &operand) const {
        if (is_a<symbol>(parseWithKnownSymbs(operand)) && !isSymbKnown(operand)) {
            return "0";
        }
        return operand;
    }

    Dist Dist::updateVar(const std::string &updatedVar, const std::string &assignVarIn) const {
        const std::string assignVar = absentAsZero(assignVarIn);
        // basically encoding a skip statement.
        if(updatedVar == assignVar) {
            return *this;
        }
        
        // validate input
        Dist result = Dist(*this);
        ex exUpdatedVar = parseWithKnownSymbs(updatedVar);
        ex exAssignVar = parseWithKnownSymbs(assignVar);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        EXPECTS(!isKnownAsParam(assignVar), "'variable' " + assignVar + " is a parameter");
        EXPECTS(is_a<symbol>(exAssignVar) || exAssignVar.info(info_flags::nonnegint), "The rhs mus be a variable or a non-negative integer, but was " + assignVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        if (!result.isKnownAsVar(ex_to<symbol>(exUpdatedVar))){
            result.registerAsVar(ex_to<symbol>(exUpdatedVar));
        }

        if(is_a<symbol>(exAssignVar)) {
            //EXPECTS(isKnownAsVar(assignVar), "cannot substitute " + updatedVar + " := " + assignVar + " -- " + assignVar + " is unknown.");
            if(!result.isKnownAsVar(ex_to<symbol>(exAssignVar))){
                result.registerAsVar(ex_to<symbol>(exAssignVar));
                result.setGf(result._gf.subs(exUpdatedVar == exAssignVar));
            } else {
                result.setGf(atOne(result._gf, exUpdatedVar).subs(exAssignVar == exAssignVar * exUpdatedVar));
            }
        } else {
            result.setGf(atOne(exAssignVar != 0 ? result._gf : result._gf.normal(), exUpdatedVar) * GiNaC::pow(exUpdatedVar, exAssignVar));
        }
        return result;
    }

    Dist Dist::updateSum(const std::string &updatedVar, const std::string &firstSummandIn, const std::string secondSummandIn) const {
        const std::string firstSummand = absentAsZero(firstSummandIn);
        const std::string secondSummand = absentAsZero(secondSummandIn);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");

        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        auto exFirstSummand = parseWithKnownSymbs(firstSummand);
        auto exSecondSummand = parseWithKnownSymbs(secondSummand);

        
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        
        Dist res(*this);
        res.registerAllUnknownSymbsAsVars(exUpdatedVar);

        // we add two variables
        if(res.isKnownAsVar(firstSummand) && res.isKnownAsVar(secondSummand)) {
            if(exSecondSummand == exUpdatedVar) {
                ex tmp = exFirstSummand;
                exFirstSummand = exSecondSummand;
                exSecondSummand = tmp;
            }
            if(exFirstSummand == exUpdatedVar) {
                if(exSecondSummand == exUpdatedVar) {
                    res.setGf(res._gf.subs(exUpdatedVar == GiNaC::pow(exUpdatedVar, 2)));
                } else {
                    res.setGf(res._gf.subs(exSecondSummand == exSecondSummand * exUpdatedVar));
                }
            } else {
                res.setGf(atOne(res._gf, exUpdatedVar).subs(exFirstSummand == exFirstSummand * exUpdatedVar).subs(exSecondSummand == exSecondSummand * exUpdatedVar));
            }
            return res;
        }
        // we add a variable and a literal / parameter
        else if(res.isKnownAsVar(firstSummand) || res.isKnownAsVar(secondSummand)) {
            ex var = exFirstSummand;
            ex lit = exSecondSummand;
            if(res.isKnownAsVar(secondSummand)) {
                var = exSecondSummand;
                lit = exFirstSummand;
            }
            if(var != exUpdatedVar) {
                res.setGf(atOne(res._gf, exUpdatedVar).subs(var == exUpdatedVar * var));
            }
            res.setGf(res._gf * GiNaC::pow(exUpdatedVar, lit));
            return res;
        }
        // we add two literals / parameters
        else {
            res.setGf(atOne(res._gf, exUpdatedVar) * GiNaC::pow(exUpdatedVar, exFirstSummand + exSecondSummand));
            return res;
        }
    }

    Dist Dist::updateProduct(const std::string &updatedVar, const std::string &firstFactorIn, const std::string &secondFactorIn,
            const std::set<std::string> &variables, const bool &finite, const std::optional<std::string> &approx) const {
        const std::string firstFactor = absentAsZero(firstFactorIn);
        const std::string secondFactor = absentAsZero(secondFactorIn);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        EXPECTS(!isKnownAsParam(firstFactor) && !isKnownAsParam(secondFactor), "cannot perform multiplication of parameters");
       
        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        Dist res(*this);
        res.registerAllUnknownSymbsAsVars(exUpdatedVar);
        ex lhs = res.parseWithKnownSymbs(updatedVar);
        ex fac1 = res.parseWithKnownSymbs(firstFactor);
        ex fac2 = res.parseWithKnownSymbs(secondFactor);

        // we multiply two variables
        if(res.isKnownAsVar(firstFactor) && res.isKnownAsVar(secondFactor)) {
            // infinite distribution
            if(!finite) {
                auto marginal_l = res.marginal(firstFactor);
                auto finite_left = marginal_l.isPolynomial({firstFactor}) == troolean::TRUE;
                auto marginal_r = res.marginal(secondFactor);
                auto finite_right = marginal_r.isPolynomial({secondFactor}) == troolean::TRUE;

                if(!finite_left && !finite_right) {
                    if(!approx.has_value()) {
                        throw std::invalid_argument("cannot perform multiplication of two variables with infinite range");
                    }
                    marginal_l = marginal_l.approximateUnilaterally(firstFactor, approx.value());
                    finite_left = true;
                }

                Dist finite;
                std::string finite_var, infinite_var;
                bool other_finite;
                if(finite_left) {
                    finite = marginal_l;
                    finite_var = firstFactor;
                    infinite_var = secondFactor;
                    other_finite = finite_right;
                } else {
                    finite = marginal_r;
                    finite_var = secondFactor;
                    infinite_var = firstFactor;
                    other_finite = finite_left; // == false
                }
                ex result = 0;
                for(auto state : finite.getTerms({finite_var})) {
                    // state.vals contains only one item
                    auto val = std::to_string(state.vals[finite_var]);
                    result += res.filterEq(finite_var, val)
                        .updateProduct(updatedVar, val, infinite_var, variables, other_finite, approx)._gf;
                }
                res.setGf(result);
                return res;
            }
            // finite distribution
            else {
                ex result = res._gf;
                for(auto state : res.getTerms(variables)) {
                    ex term = res.parseWithKnownSymbs(state.toString());
                    result -= term;
                    term = atOne(term, lhs) * GiNaC::pow(lhs, state.vals.at(firstFactor) * state.vals.at(secondFactor));
                    result += term;
                }
                res.setGf(result);
                return res;
            }
        }
        // we multiply a variable with a literal
        else if(res.isKnownAsVar(firstFactor) || res.isKnownAsVar(secondFactor)) {
            ex var, lit;
            if(res.isKnownAsVar(firstFactor)) {
                var = fac1;
                lit = fac2;
            } else {
                var = fac2;
                lit = fac1;
            }
            if(var == lhs) {
                res.setGf(res._gf.subs(lhs == GiNaC::pow(lhs, lit)));
                return res;
            } else {
                res.setGf(atOne(res._gf, lhs).subs(var == var * GiNaC::pow(lhs, lit)));
                return res;
            }
        }
        // we multiply two literals
        else {
            res.setGf(atOne(res._gf, lhs) * GiNaC::pow(lhs, fac1 * fac2));
            return res;
        }
    }

    Dist Dist::updateSubtraction(const std::string updatedVar, const std::string subFromIn, const std::string subIn) const {
        const std::string subFrom = absentAsZero(subFromIn);
        const std::string sub = absentAsZero(subIn);
        EXPECTS(!isKnownAsParam(subFrom), "cannot subtract from parameter " + subFrom);
        EXPECTS(!isKnownAsParam(sub), "cannot subtract a parameter " + sub);

        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        Dist res(*this);
        res.registerAllUnknownSymbsAsVars(exUpdatedVar);
        ex lhs = res.parseWithKnownSymbs(updatedVar);
        ex sub1 = res.parseWithKnownSymbs(subFrom);
        ex sub2 = res.parseWithKnownSymbs(sub);

        ex result = res._gf;
        // we subtract a variable from another variable
        if(res.isKnownAsVar(sub) && res.isKnownAsVar(subFrom)) {
            if(res.isFiniteSupport() == troolean::TRUE) {
                for(auto state: res.getTerms()) {
                    EXPECTS(state.vals[subFrom] >= state.vals[sub], "result can be negative");
                }
            }
            else {
                // TODO how to check for this case? We probably need limits
                // ex testFun = dist.marginal(updatedVar)._gf.normal().subs(lhs == 0);
            }

            if(sub2 == lhs) {
                if(sub1 == lhs) {
                    result = atOne(res._gf, lhs);
                } else {
                    result = res._gf.subs(lhs == GiNaC::pow(lhs, -1)).subs(sub1 == sub1 * lhs);
                }
            } else {
                if(sub1 != lhs) {
                    result = atOne(result, lhs).subs(sub1 == sub1 * lhs);
                }
                result = result.subs(sub2 == sub2 * GiNaC::pow(lhs, -1));
            }
        }
        //we subtract a literal from a variable
        else if(res.isKnownAsVar(subFrom)) {
            EXPECTS(res.filterLess(subFrom, sub) == Dist("0"), "result can be negative");
            if(lhs != sub1) {
                result = atOne(result, lhs).subs(sub1 == sub1 * lhs);
            }
            result = result * GiNaC::pow(lhs, -sub2);
        }
        // we subtract a variable from a literal
        else if(res.isKnownAsVar(sub)) {
            EXPECTS(res.filterGreater(sub, subFrom) == Dist("0"), "result can be negative");
            if(sub2 == lhs) {
                result = res._gf.subs(lhs == GiNaC::pow(lhs, -1)) * GiNaC::pow(lhs, sub1);
            } else {
                result = (atOne(res._gf, lhs) * GiNaC::pow(lhs, sub1)).subs(sub2 == sub2 * GiNaC::pow(lhs, -1));
            }
        }
        // we subtract two literals from each other
        else {
            EXPECTS(sub1 >= sub2, "result can be negative");
            result = atOne(res._gf, lhs) * GiNaC::pow(lhs, sub1 - sub2);
        }
        res.setGf(result);
        return res;
            
    }

    Dist Dist::updateModulo(const std::string &updatedVar, const std::string &leftIn, const std::string &rightIn,
            const std::set<std::string> &variables, const std::optional<bool> &finite, const std::optional<std::string> &approx) const {
        const std::string left = absentAsZero(leftIn);
        const std::string right = absentAsZero(rightIn);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        EXPECTS(!isKnownAsParam(left) && !isKnownAsParam(right), "cannot perform modulo of parameters " + left + " " + right);
        
        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        Dist res(*this);
        res.registerAllUnknownSymbsAsVars(exUpdatedVar);
        ex lhs = res.parseWithKnownSymbs(updatedVar);

        // this is not the same as finite.value_or, which will always evaluate isFiniteSupport()
        bool is_finite = finite.has_value() ? finite.value() : res.isFiniteSupport() == troolean::TRUE;

        // on finite distributions, iterate over all states
        if(is_finite) {
            ex result = 0;
            for(auto state : res.getTerms(variables)) {
                numeric leftVar, rightVar;
                if(res.isKnownAsVar(left)) {
                    leftVar = state.vals.at(left);
                } else {
                    leftVar = ex_to<numeric>(res.parseWithKnownSymbs(left));
                }
                if(res.isKnownAsVar(right)) {
                    rightVar = state.vals.at(right);
                } else {
                    rightVar = ex_to<numeric>(res.parseWithKnownSymbs(right));
                }
                result += atOne(res.parseWithKnownSymbs(state.toString()), lhs) * GiNaC::pow(lhs, mod(leftVar, rightVar));
            }
            return res.withGf(result);
        }
        // if the distribution is infinite and right is a variable, it needs to have finite range
        else if(res.isKnownAsVar(right)) {
            auto marginal_r = res.marginal(right);
            if(marginal_r.isPolynomial({right}) == troolean::FALSE) {
                if(!approx.has_value()) {
                    throw std::invalid_argument("rhs needs to have a finite marginal");
                }
                marginal_r = marginal_r.approximateUnilaterally(right, approx.value());
            }
            ex result = 0;
            for(auto state : marginal_r.getTerms({right})) {
                auto right_val = std::to_string(state.vals.at(right));
                result += res.filterEq(right, right_val)
                    .updateModulo(updatedVar, left, right_val, variables, is_finite ? true : std::optional<bool>(), approx)._gf;
            }
            res.setGf(result);
            return res;
        }
        // if left is a variable, it doesn't have to have finite range
        else if(res.isKnownAsVar(left)) {
            auto marginal_l = res.marginal(left);
            ex result = 0;
            if(marginal_l.isPolynomial({left}) == troolean::TRUE) {
                for(auto state : marginal_l.getTerms({left})) {
                    auto left_val = std::to_string(state.vals.at(left));
                    result += res.filterEq(left, left_val)
                        .updateModulo(updatedVar, left_val, right, variables, is_finite ? true : std::optional<bool>(), approx)._gf;
                }
            } else {
                auto prog = res.arithmeticProgression(left, right);
                for(int i = 0; i < prog.size(); i++) {
                    result += atOne(prog.at(i)._gf, lhs) * GiNaC::pow(lhs, i);
                }
            }
            res.setGf(result);
            return res;
        }
        // if both are not variables, simply compute the result
        else {
            numeric mod1 = ex_to<numeric>(parseWithKnownSymbs(left));
            numeric mod2 = ex_to<numeric>(parseWithKnownSymbs(right));
            return res.updateVar(updatedVar, std::to_string(GiNaC::to_int(mod(mod1, mod2))));
        }
    }

    Dist Dist::updateDivision(const std::string &updatedVar, const std::string &numeratorIn, const std::string &denominatorIn, const std::optional<std::string> &approx) const {
        const std::string numerator = absentAsZero(numeratorIn);
        const std::string denominator = absentAsZero(denominatorIn);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        EXPECTS(!isKnownAsParam(numerator) && !isKnownAsParam(denominator), "cannot perform division of parameters " + numerator + " " + denominator);
        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable'" + updatedVar + " is not a symbol");
        
        Dist result(*this);
        result.registerAllUnknownSymbsAsVars(exUpdatedVar);
        ex lhs = result.parseWithKnownSymbs(updatedVar);
        ex div1 = result.parseWithKnownSymbs(numerator);
        ex div2 = result.parseWithKnownSymbs(denominator);

        ex res;
        // the values of numerator and denominator in a state with positive probability that are not divisible
        const auto notDivisible = [&](const ex& n, const ex& d) {
            std::ostringstream msg;
            msg << updatedVar << " := " << numeratorIn << " / " << denominatorIn << ": " << n
                << " is not divisible by " << d << " (" << numeratorIn << " = " << n << ", " << denominatorIn
                << " = " << d << " with positive probability); integer division needs divisibility";
            return msg.str();
        };

        if(result.isKnownAsVar(numerator) && is_a<numeric>(div2)) {
            if(result.assumptionsHold({std::make_shared<Divisible>(numerator, ex_to<numeric>(div2).to_int())})){
                if(lhs == div1) {
                    res = result._gf.subs(div1 == pow(div1, 1/div2));
                } else {
                    res = atOne(result._gf, lhs).subs(div1 == div1*pow(lhs, 1/div2));
                }
                result.setGf(res);
                return result;
            }
        }

        Dist marginal_l, marginal_r;
        if(result.isKnownAsVar(numerator)) {
            marginal_l = result.marginal(numerator);
            if(marginal_l.isPolynomial({numerator}) == troolean::FALSE) {
                if(!approx.has_value()) {
                    throw std::invalid_argument("numerator must have a finite marginal");
                }
                marginal_l = marginal_l.approximateUnilaterally(numerator, approx.value());
            }
        } else {
            marginal_l = result.withGf(div1);
        }
        if(result.isKnownAsVar(denominator)) {
            marginal_r = result.marginal(denominator);
            if(marginal_r.isPolynomial({denominator}) == troolean::FALSE) {
                if(!approx.has_value()) {
                    throw std::invalid_argument("denominator must have a finite marginal");
                }
                marginal_r = marginal_r.approximateUnilaterally(denominator, approx.value());
            }
        } else {
            marginal_r = result.withGf(div2);
        }

        if(result.isKnownAsVar(numerator)) {
            for(auto state_l : marginal_l.getTerms({numerator})) {
                if(result.isKnownAsVar(denominator)) {
                    for(auto state_r : marginal_r.getTerms({denominator})) {
                        int val_l = state_l.vals.at(numerator);
                        int val_r = state_r.vals.at(denominator);
                        ex x = result.filterEq(numerator, std::to_string(val_l))
                            .filterEq(denominator, std::to_string(val_r))._gf;
                        EXPECTS(mod(val_l, val_r) == 0 || x == 0, notDivisible(val_l, val_r));
                        res += atOne(x, lhs) * GiNaC::pow(lhs, val_l / val_r);
                    }
                } else {
                    int val_l = state_l.vals.at(numerator);
                    ex x = result.filterEq(numerator, std::to_string(val_l))._gf;
                    EXPECTS(mod(val_l, ex_to<numeric>(div2)) == 0 || x == 0, notDivisible(val_l, div2));
                    res += atOne(x, lhs) * GiNaC::pow(lhs, val_l / div2);
                }
            }
        } else {
            if(result.isKnownAsVar(denominator)) {
                for(auto state_r : marginal_r.getTerms({denominator})) {
                    int val_r = state_r.vals.at(denominator);
                    ex x = result.filterEq(denominator, std::to_string(val_r))._gf;
                    EXPECTS(mod(ex_to<numeric>(div1), val_r) == 0 || x == 0, notDivisible(div1, val_r));
                    res += atOne(x, lhs) * GiNaC::pow(lhs, div1 / val_r);
                } 
            } else {
                EXPECTS(mod(ex_to<numeric>(div1), ex_to<numeric>(div2)) == 0, notDivisible(div1, div2));
                res = atOne(result._gf, lhs) * GiNaC::pow(lhs, div1 / div2);
            }
        }
        result.setGf(res);
        return result;
    }

    Dist Dist::updatePower(const std::string &updatedVar, const std::string &baseIn, const std::string &expIn, const std::optional<std::string> &approx) const {
        const std::string base = absentAsZero(baseIn);
        const std::string exp = absentAsZero(expIn);
        EXPECTS(!isKnownAsParam(updatedVar), "'variable' " + updatedVar + " is known as a parameter");
        EXPECTS(!isKnownAsParam(base) && !isKnownAsParam(exp), "cannot perform exponentiation of parameters " + base + " " + exp);
        auto exUpdatedVar = parseWithKnownSymbs(updatedVar);
        EXPECTS(is_a<symbol>(exUpdatedVar), "'variable' " + updatedVar + " is not a symbol");
        
        Dist result(*this);
        result.registerAllUnknownSymbsAsVars(exUpdatedVar);
        ex lhs = result.parseWithKnownSymbs(updatedVar);
        ex pow1 = result.parseWithKnownSymbs(base);
        ex pow2 = result.parseWithKnownSymbs(exp);
        ex res = result._gf;

        // variable to the power of a variable
        if(result.isKnownAsVar(base) && result.isKnownAsVar(exp)) {
            auto marginal_l = result.marginal(base);
            auto marginal_r = result.marginal(exp);
            if(marginal_l.isPolynomial({base}) == troolean::FALSE) {
                if(!approx.has_value()) {
                    throw std::invalid_argument("base does not have a finite marginal");
                }
                marginal_l = marginal_l.approximateUnilaterally(base, approx.value());
            }
            if(marginal_l.isPolynomial({exp}) == troolean::FALSE) {
                if(!approx.has_value()) {
                    throw std::invalid_argument("exponent does not have a finite marginal");
                }
                marginal_r = marginal_r.approximateUnilaterally(exp, approx.value());
            }

            for(auto state_l : marginal_l.getTerms({base})) {
                for(auto state_r : marginal_r.getTerms({exp})) {
                    int b = state_l.vals.at(base);
                    int e = state_r.vals.at(exp);
                    ex x = result.filterEq(base, std::to_string(b)).filterEq(exp, std::to_string(e))._gf;
                    res -= x;
                    res += atOne(x, lhs) * GiNaC::pow(lhs, GiNaC::pow(b, e));
                }
            }
        }
        // variable to the power of a literal
        else if(result.isKnownAsVar(base)) {
            auto marginal = result.marginal(base);
            EXPECTS(marginal.isPolynomial({base}) == troolean::TRUE, 
                    "Can only perform exponentiation if the base has a finite marginal");

            for(auto state : marginal.getTerms({base})) {
                int b = state.vals.at(base);
                ex x = result.filterEq(base, std::to_string(b))._gf;
                res -= x;
                res += atOne(x, lhs) * GiNaC::pow(lhs, GiNaC::pow(b, pow2));
            }
        }
        // literal to the power of a variable
        else if(result.isKnownAsVar(exp)) {
            auto marginal = result.marginal(exp);
            EXPECTS(marginal.isPolynomial({exp}) == troolean::TRUE, 
                    "Can only perform exponentiation if the base has a finite marginal");

            for(auto state : marginal.getTerms({exp})) {
                int e = state.vals.at(exp);
                ex x = result.filterEq(exp, std::to_string(e))._gf;
                res -= x;
                res += atOne(x, lhs) * GiNaC::pow(lhs, GiNaC::pow(pow1, e));
            }
        }
        // literal to the power of a literal
        else {
            res = atOne(res, lhs) * GiNaC::pow(lhs, GiNaC::pow(pow1, pow2));
        }
        result.setGf(res);
        return result;
    }

    Dist Dist::updateRoot(const std::string &updatedVar, const std::string &radicandIn, const std::string &indexIn, const std::optional<std::string> &approx) const {
        const std::string radicand = absentAsZero(radicandIn);
        const std::string index = absentAsZero(indexIn);
        EXPECTS(!isKnownAsParam(updatedVar), "lhs is known as a parameter");
        EXPECTS(is_a<symbol>(parseWithKnownSymbs(updatedVar)), "lhs is not a symbol");
        EXPECTS(!isKnownAsParam(radicand) && !isKnownAsParam(index), "cannot perform exponentiation of parameters");
        Dist result(*this);
        result.registerAllUnknownSymbsAsVars(possymbol(updatedVar));
        ex lhs = result.parseWithKnownSymbs(updatedVar);
        ex number = result.parseWithKnownSymbs(radicand);
        ex root = result.parseWithKnownSymbs(index);
        ex res;

        if(result.isKnownAsVar(radicand) || result.isKnownAsVar(index)) {
            std::vector<std::string> variables(2);
            if(result.isKnownAsVar(radicand))
                variables.push_back(radicand);
            else
                EXPECTS(is_a<numeric>(number), "radicand is neither a known symbol nor a numeric");
            if(result.isKnownAsVar(index))
                variables.push_back(index);
            else
                EXPECTS(is_a<numeric>(root), "index is neither a known symbol nor a numeric");
            auto marginal = result.marginal(variables);
            if(result.isKnownAsVar(radicand) && marginal.isPolynomial({radicand}) != troolean::TRUE) {
                EXPECTS(approx.has_value(), "radicand has infinite range");
                marginal = marginal.approximateUnilaterally(radicand, approx.value());
            }
            if(result.isKnownAsVar(index) && marginal.isPolynomial({index}) != troolean::TRUE) {
                EXPECTS(approx.has_value(), "index has infinite range");
                marginal = marginal.approximateUnilaterally(index, approx.value());
            }
            res = 0;
            for(auto state: marginal.getTerms()) {
                auto filtered = *this;
                int a, b;
                if(result.isKnownAsVar(radicand)) {
                    std::stringstream s;
                    s << state.vals[radicand];
                    filtered = filtered.filterEq(radicand, s.str());
                    a = state.vals[radicand];
                } else
                    a = ex_to<numeric>(number).to_int();
                if(result.isKnownAsVar(index)) {
                    std::stringstream s;
                    s << state.vals[index];
                    filtered = filtered.filterEq(index, s.str());
                    b = state.vals[index];
                } else
                    b = ex_to<numeric>(root).to_int();
                res += atOne(filtered._gf, lhs) * pow(lhs, nthRoot(a, b));
            }
        }
        else {
            EXPECTS(is_a<numeric>(number) && is_a<numeric>(root), "radicand or index is neither a known symbol nor a numeric");
            res = atOne(result._gf, lhs) * pow(lhs, nthRoot(ex_to<numeric>(number).to_int(), ex_to<numeric>(root).to_int()));
        }
        result.setGf(res);
        return result;
    }

    Dist Dist::approximateUnilaterally(const std::string &variable, const std::string &prob_mass) const {
        ex mass = parseWithKnownSymbs(prob_mass).evalf();
        EXPECTS(is_a<numeric>(mass), "given probability mass is not a number");
        if(mass == 0) {
            return Dist(*this) * "0";
        }
        EXPECTS(mass < this->mass(), "given probability mass is too large");
        EXPECTS(mass > 0, "given probability mass must be non-negative");
        EXPECTS(isKnownAsVar(variable), "given variable is not known as variable");
        ex res = 0;
        ex mass_res = 0;

        int i = 0;
        while(mass_res.evalf() < mass) {
            auto next = this->filterEq(variable, std::to_string(i));
            i++;
            res += next._gf;
            mass_res += next.mass();
        }
        Dist result(*this);
        result.setGf(res);
        return result;
    }

    Dist Dist::updateIid(const std::string &x, const Dist &d, const std::string &y) const {
        // models assignments like x := iid(d, y).
        EXPECTS(!isKnownAsParam(x) && !isKnownAsParam(y), "given symbol is considered a parameter, not a variable");
        // only a mass that is a number different from 1 is refused: a mass with parameters (e.g. p + q) is no proof
        // that it differs from 1, and the composition holds for the parameter values with mass 1 (#29)
        const ex dMass = d.mass().normal();
        if (is_a<numeric>(dMass) && !dMass.is_equal(1)) {
            std::ostringstream msg;
            msg << "the distribution wrapped into iid must have mass 1, but its mass is " << dMass << ", which is "
                << (!ex_to<numeric>(dMass).is_real() ? "not 1"
                    : ex_to<numeric>(dMass) > 1 ? "above 1" : "below 1 (a sub distribution)");
            throw std::invalid_argument(msg.str());
        }
        auto exX = parseWithKnownSymbs(x);
        auto exY = parseWithKnownSymbs(y);
        EXPECTS(is_a<symbol>(exX), "Cannot assign a value to " + x);
        EXPECTS(is_a<symbol>(exY) || exY.info(info_flags::nonnegint), "in " + x + ":= iid(D, " + y + "), " + y + " must be a symbol or a non-negative integer");

        Dist result(*this);

        // the sample variable of d: its variable named x, else its only variable that is not a variable of *this
        // (a placeholder such as T in geometric("T", "1/2")); its other variables are variables of *this, the state,
        // and keep that meaning, e.g. c in x := iid(1/2 + c*y/2, n) (#29); setGf links them by name
        std::optional<ex> sampleVar;
        if (d._vars.count(x)) {
            sampleVar = d._vars.at(x);
        } else {
            std::vector<std::string> placeholders;
            for (const auto& var : d._vars) {
                if (!isKnownAsVar(var.first)) {
                    placeholders.push_back(var.first);
                }
            }
            EXPECTS(placeholders.size() <= 1, "in " + x + " := iid(D, " + y + "), D has the variables " +
                    placeholders.at(0) + " and " + placeholders.at(1) + ", which are neither " + x +
                    " nor variables of the distribution; the sample variable must be " + x + " or the only such one");
            if (placeholders.size() == 1) {
                sampleVar = d._vars.at(placeholders.front());
            }
        }
        for (const auto& var : d._vars) {
            if (sampleVar && var.second.is_equal(*sampleVar)) {
                continue;
            }
            EXPECTS(isKnownAsVar(var.first), "in " + x + " := iid(D, " + y + "), D has the variable " + var.first +
                    ", which is neither the sample variable nor a variable of the distribution");
        }
        auto substitute = sampleVar ? d._gf.subs(*sampleVar == exX, subs_options::no_pattern) : d._gf;

        // the parameters of d are parameters of the result; setGf replaces d's parameter symbols by the result's
        for(const auto& param : d._params) {
            EXPECTS(!result.isKnownAsVar(param.first), "parameter " + param.first + " is known as variable.");
            if(!result.isKnownAsParam(param.first)) {
                result.registerAsParam(ex_to<symbol>(param.second));
            }
        }

        // x is not known
        if(!result.isKnownAsVar(ex_to<symbol>(exX))){
            // x is a fresh variable.
            result.registerAsVar(ex_to<symbol>(exX));
            if(!result.isKnownAsVar(y)){
                if(exY.info(info_flags::nonnegint)){
                    // y is just a number
                    result.setGf(result._gf * pow(substitute, exY));
                }
                // y is a fresh variable (nothing to do in this case).
            } else {
                // y is a known variable
                result.setGf(result._gf.subs(exY == (exY * substitute)));
            }
        } else {
            // x is a known variable thus we might need to marginalize.
            if(!result.isKnownAsVar(y)){
                if(exY.info(info_flags::nonnegint)){
                    // y is just a number -> marginalize
                    result.setGf(atOne(result._gf, exX) * pow(substitute, exY));
                }
                // y is a fresh variable (nothing to do in this case).
            } else {
                // y is a known variable
                if (x == y){
                    // in this case we do not have to marginalize!
                    result.setGf(result._gf.subs(exY == substitute));
                } else {
                    // z and y are different so we need to marginalize.
                    result.setGf(atOne(result._gf, exX).subs(exY == (exY * substitute)));
                }
                
            }
        }
        return result;
    }

    /*
     * the number of nodes of e, as gfSize counts them
     */
    static size_t exSize(const ex &e) {
        size_t res = 0;
        for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
            res += 1;
        }
        return res;
    }

    /*
     * the coefficient of x^k in p, a polynomial in x that is a sum of terms c*x^j with c free of x (as
     * truncatedSeries returns it); other forms are expanded first
     */
    static ex coefficientOf(const ex &p, const ex &x, int k) {
        ex res = 0;
        for (size_t i = 0; i < (is_a<add>(p) ? p.nops() : 1); ++i) {
            const ex term = is_a<add>(p) ? p.op(i) : p;
            if (!term.is_polynomial(x) || term.degree(x) != term.ldegree(x)) {
                return p.expand().coeff(x, k);
            }
            if (term.degree(x) == k) {
                res += term.coeff(x, k);
            }
        }
        return res;
    }

    /*
     * gf - truncation, where truncation is the series of gf in x truncated to the terms of degree < order
     * For gf = N/D with D depending on x this is x^order*Q/D: N - D*truncation = D*(gf - truncation) has no terms of
     * degree < order, so only its coefficients of degree order .. max(deg N, order + deg D - 1) are computed (from
     * the deg D highest terms of the truncation), without expanding the whole product. That form is used when it is
     * smaller than the sum gf - truncation, e.g. x^1001*(1/2)^1001/(2-x) instead of 1002 terms for 1/(2-x) (#34).
     */
    static ex remainder(const ex &gf, const ex &x, const ex &truncation, int order) {
        ex sum = gf - truncation;
        ex nd = gf.numer_denom();
        ex N = nd.op(0).expand();
        ex D = nd.op(1).expand();
        if (!D.has(x) || !N.is_polynomial(x) || !D.is_polynomial(x)) {
            return sum;
        }
        int degD = D.degree(x);
        int top = std::max(N.degree(x), order + degD - 1);
        ex Q = 0;
        for (int k = order; k <= top; ++k) {
            ex c = N.coeff(x, k);
            for (int i = k - order + 1; i <= degD; ++i) {
                c -= D.coeff(x, i) * coefficientOf(truncation, x, k - i);
            }
            Q += c.normal() * GiNaC::pow(x, k - order);
        }
        ex fraction = GiNaC::pow(x, order) * Q / D;
        return exSize(fraction) < exSize(sum) ? fraction : sum;
    }

    Dist Dist::filterLess(const std::string &x, const std::string &e) const {
        EXPECTS(!isKnownAsParam(x), "given symbol " + x + " is a parameter");
        ex eExp = parseWithKnownSymbs(e);
        EXPECTS(eExp.info(info_flags::nonnegint), "given expression must be non-neg int");

        int order = ex_to<numeric>(eExp).to_int();
        if(order == 0) {
            // nothing can be less than 0
            return Dist("0");
        }
        Dist result(*this);
        ex xExp = result.registeredVariable(x);
        result.setGf(truncatedSeries(result._gf, xExp, order));
        return result;
    }

    Dist Dist::filterGeq(const std::string &x, const std::string &e) const {
        EXPECTS(!isKnownAsParam(x), "given symbol " + x + " is a parameter");
        ex eExp = parseWithKnownSymbs(e);
        EXPECTS(eExp.info(info_flags::nonnegint), "given expression must be non-neg int");

        int order = ex_to<numeric>(eExp).to_int();
        Dist result(*this);
        ex xExp = result.registeredVariable(x);
        if (order == 0) {
            // every value is at least 0
            return result;
        }
        result.setGf(remainder(result._gf, xExp, truncatedSeries(result._gf, xExp, order), order));
        return result;
    }

    Dist Dist::filterEq(const std::string &x, const std::string &e) const {
        EXPECTS(!isKnownAsParam(x), "given symbol " + x + " is a parameter");
        ex eExp = parseWithKnownSymbs(e);
        EXPECTS(eExp.info(info_flags::nonnegint), "given expression must be non-neg int");

        int order = ex_to<numeric>(eExp).to_int();
        Dist result(*this);
        ex xExp = result.registeredVariable(x);
        ex truncation = truncatedSeries(result._gf, xExp, order + 1);
        result.setGf(coefficientOf(truncation, xExp, order) * GiNaC::pow(xExp, order));
        return result;
    }

    void Dist::CoefficientIterator::setUpRecurrence() {
        _triedRecurrence = true;
        const ex& x = _var;
        try {
            if (!_gf.has(x)) {
                return;
            }
            if (_gf.is_polynomial(x)) {
                // e.g. a truncation of a filter: its coefficients directly (A = 1, B = 0 would not hold; _h holds them)
                ex p = _gf.expand();
                _h.clear();
                for (int k = 0; k <= p.degree(x); ++k) {
                    _h.push_back(p.coeff(x, k).normal());
                }
                _polynomial = true;
                _recurrence = true;
                return;
            }
            // the logarithmic derivative B/A, rational in x with coefficients free of x
            ex L = (_gf.diff(ex_to<symbol>(x)) / _gf).normal();
            ex nd = L.numer_denom();
            ex B = nd.op(0).expand(), A = nd.op(1).expand();
            if (!A.is_polynomial(x) || !B.is_polynomial(x)) {
                return;
            }
            int m = 0;
            if (A.coeff(x, 0).normal().is_zero()) {
                // a simple pole of B/A at 0 with residue m: F = x^m*H; else (a pole of higher order, a residue that
                // is no natural number) F has no such form
                if (A.ldegree(x) != 1) {
                    return;
                }
                ex residue = (B.coeff(x, 0) / A.coeff(x, 1)).normal();
                if (!residue.info(info_flags::nonnegint)) {
                    return;
                }
                m = ex_to<numeric>(residue).to_int();
                nd = (L - m / x).normal().numer_denom();
                B = nd.op(0).expand();
                A = nd.op(1).expand();
                if (!A.is_polynomial(x) || !B.is_polynomial(x) || A.coeff(x, 0).normal().is_zero()) {
                    return;
                }
            }
            ex h0 = (_gf * pow(x, -m)).normal().subs(x == 0, subs_options::no_pattern).normal();
            if (h0.is_zero() || h0.has(x)) {
                return;
            }
            std::vector<ex> a, b;
            for (int i = 0; i <= A.degree(x); ++i) {
                a.push_back(A.coeff(x, i));
            }
            for (int j = 0; j <= B.degree(x); ++j) {
                b.push_back(B.coeff(x, j));
            }
            _a = std::move(a);
            _b = std::move(b);
            _h = {h0};
            _m = m;
            _recurrence = true;
        } catch (const std::exception&) {
            // e.g. a division by zero (F = 0, or H undefined at 0 as written): the series
        }
    }

    ex Dist::CoefficientIterator::nextByRecurrence() {
        // the coefficient of x^(_n - 1): 0 below x^m, then the coefficients of H
        int k = _n - 1 - _m;
        if (k < 0 || (_polynomial && k >= static_cast<int>(_h.size()))) {
            return 0;
        }
        while (static_cast<int>(_h.size()) <= k) {
            // coefficient of x^n in A*H' = B*H: sum_i a_i (n-i+1) h_(n-i+1) = sum_j b_j h_(n-j), solved for h_(n+1)
            int n = static_cast<int>(_h.size()) - 1;
            ex sum = 0;
            for (int j = 0; j < static_cast<int>(_b.size()) && n - j >= 0; ++j) {
                sum += _b[j] * _h[n - j];
            }
            for (int i = 1; i < static_cast<int>(_a.size()) && n - i + 1 >= 0; ++i) {
                sum -= _a[i] * (n - i + 1) * _h[n - i + 1];
            }
            _h.push_back((sum / (_a[0] * (n + 1))).normal());
        }
        return _h[k];
    }

    Dist Dist::CoefficientIterator::next() {
        if (!_triedRecurrence) {
            setUpRecurrence();
        }
        if (_recurrence) {
            ex coefficient = nextByRecurrence();
            _taken += coefficient * pow(_var, _n - 1);
            _n++;
            return withSymbols(coefficient);
        }
        ex nextTerm = truncatedSeries(_rest, _var, _n);
        _n++;
        _rest = (_rest - nextTerm).normal();
        ex nextCoeff = atOne(nextTerm, _var);
        return withSymbols(nextCoeff);
    }

    Dist Dist::CoefficientIterator::rest() const {
        if (_recurrence) {
            return withSymbols((_gf - _taken).normal());
        }
        return withSymbols(_rest);
    }

    Dist Dist::CoefficientIterator::withSymbols(const ex &gf) const {
        Dist result;
        result._vars = _vars;
        result._params = _params;
        result.setGf(gf);
        return result;
    }

    Dist::CoefficientIterator Dist::coefficientIterator(const std::string &var) const {
        EXPECTS(isKnownAsVar(var), "can only expand series in known variables -- not in " + var);
        return CoefficientIterator(*this, _vars.at(var));
    }

    Dist Dist::substituteParam(const std::string &p, const std::string &val) const {
        EXPECTS(!isKnownAsVar(p), "symbol " + p + " is considered a variable");
        if (!isKnownAsParam(p)) {
            return *this;
        }
        Dist result(*this);
        ex pSym = result._params[p];
        ex parsed = result.parseWithKnownSymbs(val, false);
        result.registerAllUnknownSymbsAsParams(parsed);
        // todo error if parsed contains known variables
        result.setGf(result._gf.subs(pSym == parsed));
        return result;
    }


    /* operators */

    std::ostream &operator<<(std::ostream &os, const Dist &dist) {
        os << dist.printedGf();
        return os;
    }

    bool operator==(const Dist &lhs, const Dist &rhs) {
        return (lhs - rhs).isZero() == troolean::TRUE;

    }

    Dist operator*(const Dist &lhs, const std::string &rhs) {
        Dist result(lhs);
        auto ex_rhs = result.parseWithKnownSymbs(rhs, false);

        result.registerAllUnknownSymbsAsParams(ex_rhs);
        // todo error if parsed contained known variables
        // parsed contains just unknown symbs and known params
        // no error from now on
        result.setGf(result._gf * ex_rhs);
        return result;
    }

} // namespace prodigy
