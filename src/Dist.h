//
// Created by Tobias Winkler on 22.10.21.
//

#ifndef PRODIGY_DIST_H
#define PRODIGY_DIST_H


#include <ginac/ginac.h>

#include <utility>
#include <sstream>
#include "Exceptions.h"
#include "macros.h"
#include "troolean.h"
#include <optional>
#include "Assumptions.h"


namespace prodigy {

    /*
     * represents a (possibly parametric) distribution over non-negative integer variable valuations using gfs
     * 'distribution' does not necessarily refer to probability distribution
     *
     * Notes:
     * - Variables and parameters are managed globally.
     * - Variables that are non-zero with positive probability are called non-trivial. There may be at most a finite number
     *   of non-trivial variables.
     * - The distribution knows its exact set of parameters. Everything that is no parameter is considered a variable.
     *   Variables and parameters are strictly separated.
     */
    class Dist {

        using ex = GiNaC::ex;
        using symbol = GiNaC::symbol;
        using possymbol = GiNaC::possymbol;
        using str2sym = std::map<std::string, ex>;

        friend class DistributionFactory;

    private:

        /* private member variables */

        ex _gf;

        std::vector<std::shared_ptr<Assumption>> assumptions;
        
        str2sym _params;
        str2sym _vars;

    public:

        /* static parts */

        static std::vector<std::string> find_symbols(const std::string &exp);

        /*
         * parses 's', linking symbol names to the symbols in 'table'
         * unknown names are added to 'table', as possymbols if 'unknownAreVariables', otherwise as plain symbols
         *
         * Variables are possymbols, i.e. GiNaC regards them as positive reals; parameters are plain symbols, since
         * they may be negative. This is sound for variables: a gf is a power series in its variables, and GiNaC only
         * applies simplifications that hold for all positive values of the variables, eagerly, e.g.
         * (x^2)^(9/2) -> x^9 or sqrt(x^2) -> x. If both sides of such a simplification are analytic at 0, they agree
         * on an interval (0, r) and therefore, by the identity theorem, have the same power series. Later
         * substitutions such as x -> -x or x -> exp(2*Pi*I/k)*x then apply to the simplified gf.
         */
        static ex parse(const std::string& s, str2sym& table, bool unknownAreVariables = true);

        /*
         * rewrites every decimal literal in 's' into an exact rational, e.g. "0.1" -> "(1/10)", "2.5e-3" -> "(1/400)",
         * "1e20" -> "(100000000000000000000)"; integer literals, identifiers (e.g. "x1", "e", "exp") and comments
         * are left unchanged; Python's power operator "**" becomes GiNaC's "^" (both bind tighter than a unary minus)
         * GiNaC's parser reads decimal literals as floating-point numbers with about 17 digits, so equal-looking
         * but different numbers would compare equal; every string that is handed to GiNaC's parser goes through
         * this function first
         * throws std::invalid_argument for malformed literals (e.g. "1.2.3", "1e", ".") and decimal exponents of
         * absolute value above 100000
         */
        static std::string exactDecimals(const std::string& s);

        /*
         * true iff 'e' contains an inexact (floating-point) number
         */
        static bool hasInexactNumbers(const ex& e);

        /* constructors */

        Dist() = default;

        /*
         * constructs a distribution with gf 'gfStr'
         * all symbols in 'gfStr' are registered as variables
         */
        explicit Dist(const std::string& gfStr);

        /*
         * constructs a distribution with gf 'gfStr' containing the symbols in 'paramsStr'
         * the symbols in 'paramsStr' are registered as parameters
         * all other symbols in 'gfStr' are registered as variables
         */
        Dist(const std::string& gfStr, const std::vector<std::string>& paramsStr);
        Dist(const std::string& gfStr, std::initializer_list<std::string> paramsStr)
            : Dist(gfStr, std::vector<std::string>{paramsStr}) {}

        /*
         * constructs a distribution with gf 'gfStr' containing a symbol 'pStr'
         * the symbol 'pStr' is registered as a parameter
         * all other symbols in 'gfStr' are registered as variables
         */
        Dist(const std::string& gfStr, const std::string& pStr)
            : Dist(gfStr, std::vector<std::string>{pStr}) {}
        

        void printKnownVars() const {
            std::for_each(_vars.begin(), _vars.end(), [](const auto& entry) {std::cout << entry.first << " ";} );
            std::cout << std::endl;
        }

        void printKnownParams() const {
            std::for_each(_params.begin(), _params.end(),[](const auto& entry) {std::cout <<  entry.first << " ";} );
            std::cout << std::endl;
        }

        void resetSymbolCache() {
            _params.clear();
            _vars.clear();
        }
        
        const bool isSymbKnown(const std::string& s) const;
        const bool isKnownAsVar(const std::string& s) const;
        const bool isKnownAsParam(const std::string& s) const;
        
        /**
         * returns a symbol name that is registered as neither a parameter nor a variable
         * also registers the symbol as a variable
         */
        std::string getFreshVariable();
        
        /**
         * evaluates the expression in a given state
         * does not read from or write to the symbol table, the only requirement is that valuations to all symbols in the expression are given
        */
        static int evaluate(const std::string &expr, const std::map<std::string, int> &valuations);



        static uint64_t nthRoot(const uint64_t number, const uint64_t root);
        
        typedef struct State {
            ex prob;
            std::map<std::string, int> vals;

            std::string toString() const {
                std::stringstream res;
                // a coefficient with parameters is a sum, e.g. 1/2-1/2*p: it is one factor of the term
                res << '(' << prob << ')';
                for(auto item : vals) {
                    res << '*' << item.first << '^' << item.second;
                }
                return res.str();
            }
        } State;

    private:

        str2sym paramsAndVars() const;
        std::vector<State> getTerms(const GiNaC::lst& vars) const;

        const bool isSymbKnown(const symbol& s) const;
        const bool isKnownAsVar(const symbol& s) const;
        const bool isKnownAsParam(const symbol& s) const;

        /*
         * attempts to convert the given string to an expression
         * links all syntactic symbol names (e.g. "x") to the symbol objects registered in the tables _vars and _params
         * new symbols are created for unknown names, but they are not registered
         * the new symbols are variables (possymbols) if 'unknownAreVariables', otherwise parameters (plain symbols)
         */
        ex parseWithKnownSymbs(const std::string& s, bool unknownAreVariables = true) const;

        // "0" if 'operand' is a variable that is not registered (it does not occur in the gf), else 'operand'
        std::string absentAsZero(const std::string &operand) const;

        void registerAllUnknownSymbsAsVars(const ex& e);
        void registerAllUnknownSymbsAsParams(const ex& e);
        void registerAsVar(const symbol& p);
        void registerAsParam(const symbol& p);
        void deregister(const std::string& s);

        /*
         * returns e with every symbol replaced by the registered symbol of the same name
         * unknown symbols are registered as variables
         */
        ex linkSymbs(const ex& e);

        /*
         * sets the gf to gf, linked to the symbol table (see linkSymbs)
         * every assignment to _gf goes through this function, so that the gf contains only registered symbols
         * and variables or parameters of the same name are the same GiNaC symbol
         */
        void setGf(const ex& gf);

        /*
         * returns a distribution with gf 'gf', the symbol table of *this and no assumptions
         */
        Dist withGf(const ex& gf) const;

        /*
         * the variable x, registered as a variable if it is not known yet (as the filters do)
         */
        ex registeredVariable(const std::string& x);

        /*
         * the registered variable or parameter 'name', or a new variable (possymbol) of that name if it is not known
         * throws std::invalid_argument if 'name' is not a symbol name (e.g. "2*x" or "Pi")
         */
        ex symbolNamed(const std::string& name) const;

    public:

        /* public member functions */

        const ex& gf() const;

        /*
         * the gf in the form operator<< prints it: GiNaC's normal() of gf(), never expanded further
         */
        ex printedGf() const;

        const std::vector<std::shared_ptr<Assumption>> getAssumptions() const;

        const Dist setAssumptions(const std::vector<std::shared_ptr<Assumption>>& assumptions) const;

        const bool assumptionsHold(const std::vector<std::shared_ptr<Assumption>>& assumptions) const;

        /*
         * returns the specified raw moment (possibly non-numeric due to presence of parameters)
         * if *this is a distribution, then the raw moment is the expected value of the given monomial
         * this function does not modify the global state (//todo why?)
         */
        ex moment(const std::map<std::string, int>& monomial) const;

        /*
         * returns total probability mass, possibly non-numeric due to params
         * // todo implement in terms of moment
         */
        ex mass(const std::optional<std::set<std::string>> vars = std::optional<std::set<std::string>>()) const;

        /*
         * returns the expected value of a polynomial expression in the variables (e.g. "x + y", "2*x - y/3 + 1",
         * "x*y^2"), possibly non-numeric due to params; the coefficients may contain params
         * throws not_implemented_error for expressions that are not polynomial in the variables
         * and std::invalid_argument if the expression is a single param or contains a symbol that is neither a
         * variable nor a param
         */
        ex E(const std::string& expr) const;

        /*
         * approximate size of underlying gf representation
         */
        int gfSize() const;

        /*
         * turns subdistribution into proper distribution by multiplying with 1/mass()
         */
        Dist normalize() const;

        /*
         * returns *this with its gf in canonical form (see canonical(const ex&)); same assumptions and symbol table
         */
        Dist canonical() const;

        /*
         * the canonical form of e: n / d with expanded n and d without common factor, i.e. GiNaC's normal() with
         * numerator and denominator expanded (normal() keeps factors such as (1-p)^2); e.g. (1-p)^2/4 and
         * 1/4-1/2*p+1/4*p^2 have the same canonical form
         * it is unique up to GiNaC's order of the symbols, which is their creation order: that order decides the
         * order of terms and factors and also the sign of a sum that is a factor, since GiNaC rewrites c*(a-b)^k
         * as (-1)^k*c*(b-a)^k when a comes first; e.g. (1-x)/(2-x) may be (-1+x)*(-2+x)^(-1) or
         * -(2-x)^(-1)*(-1+x) after the symbols were created anew (e.g. by parsing the printed form)
         */
        static ex canonical(const ex& e);

        /*
         * whether e contains a non-real number, e.g. I in exp(2/3*I*Pi)
         */
        static bool hasComplexNumbers(const ex& e);

        /*
         * e without complex numbers, if its imaginary part is zero symbolically, otherwise e unchanged
         * e is expanded and split into re + I*im: Euler's formula exp(a + I*b) = exp(a)*(cos(b) + I*sin(b)) after
         * merging the exp factors of each product, products, integer powers, base^z = exp(z*log(base)) for bases
         * without complex numbers, and cos and sin of complex arguments, with cosh and sinh written with exp. Every
         * step is an identity that also holds for complex values of the symbols, so the result equals e whenever im
         * is zero after expand() or normal(); symbols need not be real for this. Exact only: an im with inexact
         * numbers, parts that cannot be split (e.g. log(I*x) or (1+I)^(1/2)) and an im that is not shown to be zero
         * leave e unchanged, so hasComplexNumbers(realForm(e)) tells whether it worked.
         * Angles in cos and sin are normalised so that complex conjugate terms cancel: the rational multiple of Pi
         * among their terms is reduced into (-Pi/2, Pi/2] (cos(b + k*Pi) = (-1)^k*cos(b), sin likewise), and of b and
         * -b one is chosen by a rule that is the same for both. GiNaC evaluates e.g. cos(2/3*Pi) to -1/2 itself.
         */
        static ex realForm(const ex& e);

        /*
         * returns *this with its gf in real form (see realForm(const ex&)); same assumptions and symbol table
         */
        Dist realForm() const;

        /*
         * the distribution whose gf is the integral of the gf in 'var' from 0 to 'var' (see integralFromZero in
         * Integration.h), checked to be analytic at the origin of the variables; same symbol table, no assumptions
         * 'var' is the variable or parameter of that name; an unknown name is a new variable
         * throws integration_error (NotImplementedError in python) outside the classes or if the check fails
         */
        Dist integralFromZero(const std::string& var) const;

        /*
         * the distribution with its gf in GiNaC's rational normal form (normal(): one fraction, numerator and
         * denominator without common factor, factors such as (1-p)^2 kept); same symbol table, no assumptions
         */
        Dist normalForm() const;

        /*
         * numerator and denominator of normalForm() as two distributions with the symbol table of *this
         */
        std::pair<Dist, Dist> numerDenom() const;

        /*
         * the distribution whose gf is the derivative of the gf in 'var'; same symbol table, no assumptions
         * 'var' is the variable or parameter of that name; for a name that does not occur the gf is 0
         */
        Dist diff(const std::string& var) const;

        /*
         * the distribution whose gf is the gf with 'var' replaced by the expression 'by' (e.g. n by n*x); same symbol
         * table, names in 'by' that are not known are new variables; no assumptions
         * 'var' is the variable or parameter of that name; for a name that does not occur the gf is unchanged
         */
        Dist subs(const std::string& var, const std::string& by) const;

        /*
         * values of the parameters 'unknowns' that make the gf zero as a function of the variables: the solution of
         * the coefficient equations of the gf in the variables (see coefficientEquations in Solve.h; the gf must be
         * rational in the variables) by GiNaC's lsolve (see linearSolve in Solve.h): unique -> every unknown's value,
         * underdetermined -> the values of the determined unknowns (the free ones are left out and may occur in the
         * values), no solution -> std::nullopt. Values are in the parameters only; other parameters are generic.
         * 'unknowns' are names of parameters; a name that does not occur is free. A solution that makes the
         * denominator of the normalised gf identically zero (for all values of the free unknowns and the other
         * parameters) is none (std::nullopt). Proposals, not proofs: a value may still make the denominator zero for
         * some values of the free unknowns or other parameters.
         * throws std::invalid_argument if a name is a variable or not a symbol, not_implemented_error
         * (NotImplementedError in python) if the gf is not rational in the variables or the equations are not linear
         * in the unknowns
         */
        std::optional<std::map<std::string, ex>> solveParameters(const std::vector<std::string>& unknowns) const;

        /*
         * returns marginal distribution in given variable(s)
         */
        Dist marginal(const std::string& x) const;
        Dist marginal(const std::vector<std::string>& vars) const;
        Dist marginal(std::initializer_list<std::string> vars) const {
            return this->marginal(std::vector<std::string>{vars});
        }

        /*
         * attempts to prove that *this is the zero distribution (mass 0)
         */
        troolean isZero() const;

        /*
         * attempts to prove that *this is a trivial distribution
         * (i.e. all vars trivial meaning that no state except (0,...,0) has positive mass)
         */
        troolean isTrivial() const;

        /*
         * attempts to prove that *this is univariate (at most one non-trivial var)
         * if *this is non-trivial and univariate, then optional res is the variable, otherwise res is undefined
         */
        troolean isUnivariate(std::string& res) const;
        troolean isUnivariate() const;

        /*
         * attempts to prove that x and y are independent variables in *this
         */
        troolean areIndependent(const std::string& x, const std::string& y) const;

        /*
         * attempts to prove that *this is finite-support, i.e., just finitely many coefficients are non-zero
         * TRUE iff the gf is a polynomial in all variables, as stored or after normal() (the same test as isPolynomial
         * with all variables), e.g. also (1 - x^3)/(1 - x); FALSE otherwise
         */
        troolean isFiniteSupport() const;

        /**
         * determines whether *this is a polynomial in the given variables, as stored or after normal()
         * TRUE for all variables iff isFiniteSupport is TRUE
         */
        troolean isPolynomial(const std::set<std::string>& vars) const;

        /**
         * returns a list of all terms if *this is a polynomial in the provided variables
         */
        std::vector<State> getTerms(const std::set<std::string>& vars) const;

        /**
         * returns a list of all terms if *this is a polynomial
         */
        std::vector<State> getTerms() const;

        /**
         * creates a vector where at index i, the given variable is congruent
         * i modulo the given modulus
         * if the gf is rational in var, the parts are computed exactly as rational functions without roots of unity
         * (via a resultant, see rationalMultisection in Dist.cpp); otherwise var is substituted by exp(2*Pi*I*m/modulus)*var
         */
        std::vector<Dist> arithmeticProgression(const std::string &var, const std::string &modulus) const;

        /**
         * returns all symbols that occur in this distribution (variables and parameters)
         * as ex: copying a possymbol into a symbol would slice it into a different symbol
         */
        std::vector<ex> getSymbols() const;

        /**
         * performs the update updatedVar := assignVar
         * assignVar may be a variable or an integer (not a parameter)
         */
        Dist updateVar(const std::string &updatedVar, const std::string &assignVar) const;

        /**
         * applies the update updatedVar := firstSummand + secondSummand to *this
         */
        Dist updateSum(const std::string &updatedVar, const std::string &firstSummand, const std::string secondSummand) const;

        /**
         * applies the update updatedVar := firstFactor * secondFactor to *this
         */
        Dist updateProduct(const std::string &updatedVar, const std::string &firstFactor, const std::string &secondFactor, 
            const std::set<std::string> &variables, const bool &finite, const std::optional<std::string> &approx) const;

        /**
         * applies the update updatedVar := subFrom - sub to *this
         * throws an exception if this might result in negative values
         */
        Dist updateSubtraction(const std::string updatedVar, const std::string subFrom, const std::string sub) const;

        /**
         * applies the update updatedVar := left % right to *this
         */
        Dist updateModulo(const std::string &updatedVar, const std::string &left, const std::string &right, 
            const std::set<std::string> &variables, const std::optional<bool> &finite, const std::optional<std::string> &approx) const;

        /**
         * applies the update updatedVar := numerator / denominator to *this
         * throws an exception if this might result in a non-integer value
         */
        Dist updateDivision(const std::string &updatedVar, const std::string &numerator, const std::string &denominator, const std::optional<std::string> &approx) const;

        /**
         * applies the update updatedVar := base^exp to *this
        */
        Dist updatePower(const std::string &updatedVar, const std::string &base, const std::string &exp, const std::optional<std::string> &approx) const;

        /**
         * applies the update updatedVar := radicand^(1/index) to *this
        */
        Dist updateRoot(const std::string &updatedVar, const std::string &radicand, const std::string &index, const std::optional<std::string> &approx) const;

        /**
         * approximates the distribution in one variable via its series expansion
        */
        Dist approximateUnilaterally(const std::string &variable, const std::string &prob_mass) const;

    public:
        
        
        /**
         * this iterator regards a k-dimensional distribution as 1-dimensional in the given variable with coefficients
         * that are k-1 dimensional, and it iterates of these coefficients
         *
         * in other words, the iterator ranges over the coefficients in the series expansion wrt. the given of the gf
         * underlying the given distribution
         *
         * If the logarithmic derivative F'/F of the gf F in the variable is a rational function B/A in it (rational
         * gfs, exp(polynomial) or exp(rational) times rational ones, products and integer powers of these) and F is
         * x^m*H with H(0) != 0 (A(0) != 0 after taking x^m out), the coefficients follow from the linear recurrence
         * of A*H' = B*H with H(0) as start, each in normal(), in time linear in the number of coefficients so far for
         * each new one at most (#27); a gf polynomial in the variable gives its coefficients directly; otherwise from the
         * series of the rest, as before. All give the same coefficients.
         */
        class CoefficientIterator {
        private:
            str2sym _params;
            str2sym _vars;
            ex _gf;
            ex _rest;
            ex _var;
            int _n;
            // the recurrence (set up at the first next()): H = F/x^m, A*H' = B*H, _h the coefficients of H so far
            bool _triedRecurrence = false;
            bool _recurrence = false;
            bool _polynomial = false;  // _h holds all coefficients of the polynomial gf
            int _m = 0;
            std::vector<ex> _a, _b, _h;
            ex _taken = 0;
        public:
            CoefficientIterator(Dist dist, ex var) : _params(std::move(dist._params)), _vars(std::move(dist._vars)), _gf(dist._gf), _rest(std::move(dist._gf)), _var(std::move(var)), _n(1) {}
            Dist next();
            Dist rest() const;
        private:
            Dist withSymbols(const ex& gf) const;
            void setUpRecurrence();
            ex nextByRecurrence();
        };
        
        
        /*
         * update distribution according to assignment x := iid(D,y) where x and y are variables
         * D is the gf of one sample in its sample variable: its variable named x, else its only variable that is not
         * a variable of *this (a placeholder, e.g. T in geometric("T", "1/2")); D may also contain variables of *this
         * (the state), which keep their meaning: the result is the gf with y replaced by y*D (y a variable) or
         * multiplied by D^y (y a number), x marginalized first if it is known and not y, as SymPy composes it
         * (Prodigy's invariants, e.g. x := iid(1/2 + c*y/2, n) with c a state variable; #29). Any other variable in D
         * (two placeholders, or one besides x) is refused with std::invalid_argument
         * D has mass 1; a mass that is a number different from 1 is refused (std::invalid_argument
         * saying whether it is above or below 1), a mass with parameters is not checked: the result holds for the
         * parameter values for which the mass is 1
         * the function iid(D,y) returns the sum of y independent D-distributed samples
         */
        Dist updateIid(const std::string& x, const Dist& d, const std::string& y) const;

        /*
         * less: x < e
         * leq: x <= e
         * greater: x > e
         * geq: x >= e
         * eq: x = e
         * neq: x != e
         * e must be a non-negative integer
         *
         * less and leq return the truncated series: the expanded polynomial of the terms with x < e, because that is
         * the form in which a finite support is visible without further work (isFiniteSupport and isPolynomial try
         * the gf as it is stored first and need normal() otherwise, which for a closed form of a truncation means a
         * gcd of a polynomial of degree e); its size grows with e
         * greater and geq return the remainder gf - (truncated series), which for a gf N/D with D depending on x is
         * written as one fraction (N - D*truncation)/D when that is smaller than the sum: the terms of degree < e
         * cancel in N - D*truncation, e.g. x^1001*2^(-1001)/(2-x) for 1/(2-x) and x > 1000 instead of a sum of 1002
         * terms (#34); otherwise (e.g. exp in x) the sum as before
         * eq returns the single term of degree e of one truncated series, neq gf minus that term
         */
        Dist filterLess(const std::string& x, const std::string& e) const;
        Dist filterLeq(const std::string& x, const std::string& e) const { return filterLess(x, e + "+1"); }
        Dist filterGeq(const std::string& x, const std::string& e) const;
        Dist filterGreater(const std::string& x, const std::string& e) const { return filterGeq(x, e + "+1"); }
        Dist filterEq(const std::string& x, const std::string& e) const;
        Dist filterNeq(const std::string& x, const std::string& e) const { return *this - filterEq(x, e); }

        /*
         * returns a coefficient iterator for the dimension specified by var
         * throws an exception if var is not registered as a variable
         */
        CoefficientIterator coefficientIterator(const std::string& var) const;

        /*
         * replaces given parameter with given value or parametric expression
         */
        Dist substituteParam(const std::string& p, const std::string& val) const;

        /* operators */

        friend std::ostream& operator<<(std::ostream& os, const Dist& dist);

        friend bool operator==(const Dist& lhs, const Dist& rhs);
        friend bool operator!=(const Dist& lhs, const Dist& rhs) { return !(lhs == rhs); }

        /*
         * scale a distribution by a constant (possibly containing params)
         * TODO we don't want this in the python anymore as the semantics regarding what is var/param is not consistent
         */
        friend Dist operator*(const Dist& lhs, const std::string& rhs);
        friend Dist operator*(const std::string& lhs, const Dist& rhs) { return rhs * lhs; }

        /*
         * convolution
         */
        friend Dist operator*(const Dist& lhs, const Dist& rhs) {
            Dist result(lhs);
            for (const auto& var : rhs._vars){
                EXPECTS(!result.isKnownAsParam(var.first), "variable " + var.first + " is known as parameter.");
                if(!result.isKnownAsVar(var.first)){
                    result.registerAsVar(GiNaC::ex_to<symbol>(var.second));
                }
            }
            for (const auto& param: rhs._params){
                EXPECTS(!result.isKnownAsVar(param.first), "parameter " + param.first + " is known as variable.");
                if(!result.isKnownAsParam(param.first)){
                    result.registerAsParam(GiNaC::ex_to<symbol>(param.second));
                }
            }

            // links the symbols of rhs to the symbols of the same name in result
            result.setGf(result._gf * rhs._gf);
            return result; 
        }

        /*
         * point-wise sum/difference
         */
        friend Dist operator+(const Dist& lhs, const Dist& rhs) {
            Dist result(lhs);
            for (const auto& var : rhs._vars){
                EXPECTS(!result.isKnownAsParam(var.first), "variable is known as parameter.");
                if(!result.isKnownAsVar(var.first)){
                    result.registerAsVar(GiNaC::ex_to<symbol>(var.second));
                }
            }
            for (const auto& param: rhs._params){
                EXPECTS(!result.isKnownAsVar(param.first), "parameter is known as variable.");
                if(!result.isKnownAsParam(param.first)){
                    result.registerAsParam(GiNaC::ex_to<symbol>(param.second));
                }
            }

            // links the symbols of rhs to the symbols of the same name in result
            result.setGf(result._gf + rhs._gf);
            return result; 
        }

        friend Dist operator-(const Dist& lhs, const Dist& rhs) { return lhs + ("(-1)" * rhs); }

    };

} // namespace prodigy

#endif //PRODIGY_DIST_H
