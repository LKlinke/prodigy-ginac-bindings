// First of all includes: pybind11 compiles this module with hidden visibility. GiNaC recognises its types by
// dynamic_cast, so the type infos of its templates (e.g. GiNaC::lst) must stay visible here to be the same ones as in
// GiNaC; on macOS hidden ones are different, and a lst made here would not be recognised (python/test_type_info.py).
#pragma GCC visibility push(default)
#include <ginac/ginac.h>
#pragma GCC visibility pop

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h> // for STL containers
#include <algorithm>
#include <sstream>

#include "DistributionFactory.h"
#include "Integration.h"
#include "Solve.h"

#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)

using std::string;
using GiNaC::ex;
using namespace prodigy;

// converts GiNaC::ex to string
string toString(const ex& e) {
    std::stringstream s;
    s << e;
    return s.str();
}

string toString(const Dist& dist){
    std::stringstream s;
    s << dist;
    return s.str();
}

namespace py = pybind11;

/*
 * expression trees (for Prodigy, which converts results into its own AST without a computer algebra system)
 *
 * every node is a tuple whose first entry names its kind; children are in the order GiNaC stores them:
 *   ("add", [t1, t2, ...])             sum
 *   ("mul", [f1, f2, ...])             product
 *   ("power", base, exponent)          also for square roots: sqrt(x) is ("power", x, ("rational", "1", "2"))
 *   ("symbol", name)                   variable or parameter
 *   ("integer", "123")                 integer of any size, as decimal text
 *   ("rational", "p", "q")             p/q, q > 1, the sign is in p
 *   ("float", "text")                  inexact real number, as GiNaC prints it
 *   ("complex", re, im)                non-real number; re and im are number nodes
 *   ("constant", "Pi" | "Euler" | "Catalan")
 *   ("function", name, [args])         every GiNaC function (exp, log, sin, abs, ...) by its GiNaC name
 *   ("unknown", class_name, text)      anything else, e.g. a relation or a series; never raises
 */
py::object numberTree(const GiNaC::numeric& n) {
    if (!n.is_real()) {
        return py::make_tuple("complex", numberTree(n.real()), numberTree(n.imag()));
    }
    if (n.is_integer()) {
        return py::make_tuple("integer", toString(n));
    }
    if (n.is_rational()) {
        return py::make_tuple("rational", toString(n.numer()), toString(n.denom()));
    }
    return py::make_tuple("float", toString(n));
}

py::object expressionTree(const ex& e) {
    auto children = [&e]() {
        py::list res;
        for (size_t i = 0; i < e.nops(); ++i) {
            res.append(expressionTree(e.op(i)));
        }
        return res;
    };
    if (GiNaC::is_a<GiNaC::numeric>(e)) {
        return numberTree(GiNaC::ex_to<GiNaC::numeric>(e));
    }
    if (GiNaC::is_a<GiNaC::symbol>(e)) {
        return py::make_tuple("symbol", GiNaC::ex_to<GiNaC::symbol>(e).get_name());
    }
    if (GiNaC::is_a<GiNaC::constant>(e)) {
        return py::make_tuple("constant", toString(e));
    }
    if (GiNaC::is_a<GiNaC::add>(e)) {
        return py::make_tuple("add", children());
    }
    if (GiNaC::is_a<GiNaC::mul>(e)) {
        return py::make_tuple("mul", children());
    }
    if (GiNaC::is_a<GiNaC::power>(e)) {
        return py::make_tuple("power", expressionTree(e.op(0)), expressionTree(e.op(1)));
    }
    // exactly a function: derivatives of functions (fderivative) are functions too, but their name is not theirs
    if (GiNaC::is_exactly_a<GiNaC::function>(e)) {
        return py::make_tuple("function", GiNaC::ex_to<GiNaC::function>(e).get_name(), children());
    }
    return py::make_tuple("unknown", GiNaC::ex_to<GiNaC::basic>(e).class_name(), toString(e));
}

// parses 's' as Dist(s, params) does: names in 'params' are parameters, all other names variables
ex parseExpression(const string& s, const std::vector<string>& params) {
    std::map<string, ex> table;
    for (const auto& p : params) {
        // as in Dist(s, params): a name GiNaC reads as a constant (Pi, Euler, Catalan) cannot be a parameter
        if (!GiNaC::is_a<GiNaC::symbol>(Dist::parse(p, table, false))) {
            throw std::invalid_argument("parameter " + p + " is not a symbol");
        }
    }
    return Dist::parse(s, table);
}

// the integral of 's' in 'var' from 0 (see integralFromZero), parsed as Dist(s, params) parses its gf; the origin
// for the analyticity check is that of all names that are not in 'params' (and of 'var' if it is not a parameter)
ex integralOfExpression(const string& s, const string& var, const std::vector<string>& params) {
    std::map<string, ex> table;
    for (const auto& p : params) {
        if (!GiNaC::is_a<GiNaC::symbol>(Dist::parse(p, table, false))) {
            throw std::invalid_argument("parameter " + p + " is not a symbol");
        }
    }
    ex e = Dist::parse(s, table);
    ex k = Dist::parse(var, table);
    if (!GiNaC::is_a<GiNaC::symbol>(k)) {
        throw std::invalid_argument("variable " + var + " is not a symbol");
    }
    GiNaC::exset variables;
    for (const auto& entry : table) {
        if (std::find(params.begin(), params.end(), entry.first) == params.end() &&
            GiNaC::is_a<GiNaC::symbol>(entry.second)) {
            variables.insert(entry.second);
        }
    }
    return integralFromZero(e, GiNaC::ex_to<GiNaC::symbol>(k), variables);
}

// SystemSolutions with the solutions as names -> values (GiNaC's text)
struct Solutions {
    std::vector<std::map<string, string>> solutions;
    bool complete;
    string reason;
};

Solutions solutionTexts(const SystemSolutions& result) {
    Solutions texts{{}, result.complete, result.reason};
    for (const auto& solution : result.solutions) {
        std::map<string, string> values;
        for (const auto& entry : solution) {
            values[GiNaC::ex_to<GiNaC::symbol>(entry.first).get_name()] = toString(entry.second);
        }
        texts.solutions.push_back(values);
    }
    return texts;
}

// stops at the time limit and lets python handle signals between two steps, so that its handlers (Ctrl-C, SIGALRM) can
// end the computation with an exception; python runs them in the main thread only
SolveControl solveControl(std::optional<double> timeLimit) {
    return SolveControl(timeLimit, [] {
        if (PyErr_CheckSignals() != 0) {
            throw py::error_already_set();
        }
    });
}

// the solutions of 'equations' = 0 in 'unknowns' by solveSystem; every name is parsed as a parameter (a plain symbol)
Solutions solveEquations(const std::vector<string>& equations, const std::vector<string>& unknowns,
                         std::optional<double> timeLimit) {
    SolveControl control = solveControl(timeLimit);
    std::map<string, ex> table;
    std::vector<ex> unknownSymbols;
    for (const auto& u : unknowns) {
        unknownSymbols.push_back(Dist::parse(u, table, false));  // solveSystem refuses it if it is not a symbol
    }
    std::vector<ex> parsed;
    for (const auto& e : equations) {
        parsed.push_back(Dist::parse(e, table, false));
    }
    return solutionTexts(solveSystem(parsed, unknownSymbols, {}, control));
}

Solutions solveParameters(const Dist& dist, const std::vector<string>& unknowns, std::optional<double> timeLimit) {
    return solutionTexts(dist.solveParameters(unknowns, solveControl(timeLimit)));
}

PYBIND11_MODULE(prodigy_ginac, m) {
    m.doc() = "python bindings of prodigy_ginac - a library for manipulating distributions through generating functions";

    py::register_exception_translator([](std::exception_ptr p) {
        try {
            if (p) std::rethrow_exception(p);
        } catch (const not_implemented_error &e) {
            PyErr_SetString(PyExc_NotImplementedError, e.what());
        }
    });
    // registered after the translator above, so it is tried first
    py::register_exception<integration_error>(m, "IntegrationError", PyExc_NotImplementedError);

    py::class_<Solutions>(m, "SystemSolutions",
                          "the result of solve_system and solve_parameters. No solution: solutions == [] and complete; "
                          "satisfied for all values of the unknowns: solutions == [{}] and complete; not complete: there "
                          "may be further solutions, reason says why they were not found")
            .def_readonly("solutions", &Solutions::solutions, "a list of dicts: unknown -> exact value")
            .def_readonly("complete", &Solutions::complete, "whether these are all solutions")
            .def_readonly("reason", &Solutions::reason, "why the result is not complete, else empty")
            .def("__repr__", [](const Solutions& s) {
                return "SystemSolutions(solutions=" + string(py::repr(py::cast(s.solutions))) + ", complete=" +
                       (s.complete ? "True" : "False") + ", reason=" + string(py::repr(py::cast(s.reason))) + ")";
            });

    py::class_<Dist>(m, "Dist")
            .def(py::init())
            .def(py::init<const string&>())
            .def(py::init<const string&, const string&>())
            .def(py::init<const string&, const std::vector<string>&>())
            .def("E", [](const Dist& dist, const string& x) { return toString(dist.E(x)); })
            .def("mass", [](const Dist& dist, const std::optional<std::set<std::string>> vars) { 
                return toString(dist.mass(vars)); }, py::arg("vars") = std::optional<std::set<std::string>>())
            .def("E_tree", [](const Dist& dist, const string& x) { return expressionTree(dist.E(x)); },
                 "E as an expression tree (see expression_tree)")
            .def("mass_tree", [](const Dist& dist, const std::optional<std::set<std::string>> vars) {
                return expressionTree(dist.mass(vars)); }, py::arg("vars") = std::optional<std::set<std::string>>(),
                 "mass as an expression tree (see expression_tree)")
            .def("normalize", &Dist::normalize)
            .def("canonical", [](const Dist& dist) { return dist.canonical(); },
                 "the distribution with its gf as one fraction, numerator and denominator expanded and without common factor")
            .def("real_form", [](const Dist& dist) { return dist.realForm(); },
                 "the distribution with its gf without complex numbers if its imaginary part is zero symbolically, "
                 "otherwise unchanged (see real_form)")
            .def("is_real_form", [](const Dist& dist) { return !Dist::hasComplexNumbers(dist.gf()); },
                 "whether the gf contains no complex numbers")
            .def("integral_from_zero", [](const Dist& dist, const string& var) { return dist.integralFromZero(var); },
                 py::arg("var"),
                 "the distribution whose gf is the integral of the gf in 'var' from 0 to 'var', checked by "
                 "differentiation, its value at 0 and analyticity at the origin; raises IntegrationError (a "
                 "NotImplementedError) for integrands outside the classes (see integral_from_zero)")
            .def("normal", [](const Dist& dist) { return dist.normalForm(); },
                 "the distribution with its gf in GiNaC's rational normal form (normal()): one fraction, numerator and "
                 "denominator without common factor; unlike canonical, factors such as (1-p)^2 are kept")
            .def("numer_denom", [](const Dist& dist) { return dist.numerDenom(); },
                 "numerator and denominator of the gf's normal form, as two distributions")
            .def("diff", [](const Dist& dist, const string& var) { return dist.diff(var); }, py::arg("var"),
                 "the distribution whose gf is the derivative of the gf in the variable or parameter 'var'")
            .def("subs", [](const Dist& dist, const string& var, const string& by) { return dist.subs(var, by); },
                 py::arg("var"), py::arg("by"),
                 "the distribution whose gf is the gf with the variable or parameter 'var' replaced by the expression "
                 "'by' (e.g. subs(\"n\", \"n*x\")); names in 'by' that are not known are new variables")
            .def("solve_parameters", &solveParameters, py::arg("unknowns"), py::arg("time_limit") = py::none(),
                 "values of the parameters 'unknowns' that make the gf zero as a function of the variables (see the "
                 "function solve_parameters): SystemSolutions")
            .def("marginal", [](const Dist& dist, const string& x) {return dist.marginal(x);})
            .def("marginal", [](const Dist& dist, const std::vector<string>& vars) {return dist.marginal(vars);})
            .def("is_zero", &Dist::isZero)
            .def("is_trivial", &Dist::isTrivial)
            .def("updateIid", &Dist::updateIid)
            .def("filterLess", &Dist::filterLess)
            .def("filterEq", &Dist::filterEq)
            .def("filterNeq", &Dist::filterNeq)
            .def("filterLeq", &Dist::filterLeq)
            .def("filterGreater", &Dist::filterGreater)
            .def("filterGeq", &Dist::filterGeq)
            .def("get_fresh_variable", [](Dist& dist) {return dist.getFreshVariable();})
            .def("coefficient_iterator", &Dist::coefficientIterator)
            .def("is_known_as_var", [](const Dist& dist, const string& x) {return dist.isKnownAsVar(x);})
            .def("is_known_as_param", [](const Dist& dist, const string& x) {return dist.isKnownAsParam(x);})
            .def("reset_symbol_cache", [](Dist& dist) {return dist.resetSymbolCache();})
            .def(py::self == py::self)
            .def(py::self != py::self)
            //.def(string() * py::self)
            //.def(py::self * string())
            .def(py::self * py::self)
            .def(py::self + py::self)
            .def(py::self - py::self)
            .def("__repr__", [](const Dist& dist) { return toString(dist); })
            .def("is_polynomial", &Dist::isPolynomial)
            .def("get_terms", [](const Dist& dist, const std::set<string>& vars) {
                std::vector<std::pair<std::string, std::map<std::string, int>>> res;
                for(auto state : dist.getTerms(vars)) {
                    auto prob = toString(state.prob);
                    res.push_back(std::pair<std::string, std::map<std::string, int>>(prob, state.vals));
                }
                return res;
            })
            .def("get_terms_tree", [](const Dist& dist, const std::set<string>& vars) {
                std::vector<std::pair<py::object, std::map<std::string, int>>> res;
                for(auto state : dist.getTerms(vars)) {
                    res.emplace_back(expressionTree(state.prob), state.vals);
                }
                return res;
            }, "get_terms with the coefficients as expression trees (see expression_tree)")
            .def("arithmetic_progression", &Dist::arithmeticProgression)
            .def("get_symbols", [](const Dist &dist) {
                std::vector<string> res;
                for(auto sym : dist.getSymbols()) {
                    res.push_back(toString(sym));
                }
                return res;
            })
            .def("update_var", &Dist::updateVar)
            .def("update_sum", &Dist::updateSum)
            .def("update_product", &Dist::updateProduct)
            .def("update_subtraction", &Dist::updateSubtraction)
            .def("update_modulo", &Dist::updateModulo)
            .def("update_division", &Dist::updateDivision)
            .def("update_power", &Dist::updatePower)
            .def("update_root", &Dist::updateRoot)
            .def("approximate_unilaterally", &Dist::approximateUnilaterally)
            .def("set_assumptions", &Dist::setAssumptions)
            .def("get_assumptions", &Dist::getAssumptions)
            .def("assumptions_hold", &Dist::assumptionsHold);

    // global functions in python
    m.def("geometric", &DistributionFactory::geometric, "creates a geometric distribution")
    .def("uniform", &DistributionFactory::uniform, "creates a uniform distribution")
    .def("dirac", &DistributionFactory::dirac, "creates a Dirac distribution (point mass)")
    .def("catalan", &DistributionFactory::catalan, "creates a Catalan distribution (runtime distribution of 1D random walk)")
    .def("find_symbols", &Dist::find_symbols)
    .def("evaluate", &Dist::evaluate)
    .def("nth_root", &Dist::nthRoot)
    .def("expression_tree", [](const Dist& dist) { return expressionTree(dist.printedGf()); }, py::arg("dist"),
         "the gf of 'dist' as nested tuples, in the form str(dist) prints it (GiNaC's normal(), not expanded)")
    .def("expression_tree", [](const string& s, const std::vector<string>& params) {
            return expressionTree(parseExpression(s, params)); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "the expression 's' as nested tuples, parsed as Dist(s, params) parses its gf")
    .def("canonical", [](const Dist& dist) { return dist.canonical(); }, py::arg("dist"),
         "'dist' with its gf as one fraction, numerator and denominator expanded and without common factor")
    .def("canonical", [](const string& s, const std::vector<string>& params) {
            return toString(Dist::canonical(parseExpression(s, params))); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "the expression 's' as one fraction, numerator and denominator expanded and without common factor")
    .def("real_form", [](const Dist& dist) { return dist.realForm(); }, py::arg("dist"),
         "'dist' with its gf rewritten without complex numbers (Euler's formula, cos and sin) if its imaginary part is "
         "zero symbolically, otherwise 'dist' unchanged; is_real_form tells which")
    .def("real_form", [](const string& s, const std::vector<string>& params) {
            return toString(Dist::realForm(parseExpression(s, params))); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "the expression 's' rewritten without complex numbers if its imaginary part is zero symbolically, otherwise "
         "'s' unchanged (as GiNaC prints it); is_real_form tells which")
    .def("normal", [](const Dist& dist) { return dist.normalForm(); }, py::arg("dist"),
         "'dist' with its gf in GiNaC's rational normal form (see Dist.normal)")
    .def("normal", [](const string& s, const std::vector<string>& params) {
            return toString(parseExpression(s, params).normal()); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "the expression 's' in GiNaC's rational normal form (normal()): one fraction, numerator and denominator "
         "without common factor, factors such as (1-p)^2 kept; parsed as Dist(s, params) parses its gf")
    .def("numer_denom", [](const Dist& dist) { return dist.numerDenom(); }, py::arg("dist"),
         "numerator and denominator of the normal form of the gf of 'dist', as two distributions")
    .def("numer_denom", [](const string& s, const std::vector<string>& params) {
            ex nd = parseExpression(s, params).numer_denom();
            return std::make_pair(toString(nd.op(0)), toString(nd.op(1))); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "numerator and denominator of the normal form of the expression 's', as two strings")
    .def("integral_from_zero", [](const Dist& dist, const string& var) { return dist.integralFromZero(var); },
         py::arg("dist"), py::arg("var"),
         "'dist' with its gf integrated in 'var' from 0 to 'var' (see Dist.integral_from_zero)")
    .def("integral_from_zero", [](const string& s, const string& var, const std::vector<string>& params) {
            return toString(integralOfExpression(s, var, params)); }, py::arg("expression"), py::arg("var"),
         py::arg("params") = std::vector<string>(),
         "the integral of 's' in 'var' from 0 to 'var', 's' parsed as Dist(s, params) parses its gf. Classes: rational "
         "functions whose denominator factors into factors of degree <= 1 in 'var' (partial fractions; simple poles "
         "give log(P) - log(P(0)) with P(0) > 0), p*exp(c*var) with p polynomial in 'var' and c a rational number, and "
         "q*log(a + b*var) with q polynomial in 'var'. Every result is checked: its derivative is 's' and its value at "
         "0 is 0 exactly, and it is analytic at the origin of the variables (all names not in 'params'), so it holds "
         "for every value of the parameters. Raises IntegrationError (a NotImplementedError) naming the integrand "
         "otherwise; never an approximate result")
    .def("solve_system", &solveEquations, py::arg("equations"), py::arg("unknowns"), py::arg("time_limit") = py::none(),
         "the real solutions of the polynomial system 'equations' (expressions meaning = 0, rational in the unknowns) in "
         "'unknowns', every name parsed as a parameter: SystemSolutions. Exact: rational functions and at most one "
         "square root that is not in the equations. Free unknowns are left out of a solution and may occur in the "
         "values of the others. Other names are generic symbolic coefficients (a solution must hold for all their "
         "values). A solution that makes a denominator of an equation identically zero is none. Every solution is "
         "checked by substitution. 'time_limit' (seconds) ends the search with the solutions found so far; signals are "
         "handled between two steps, so a handler's exception ends it, too; a single step is not interrupted. Raises "
         "NotImplementedError naming the equation if an unknown is in a root or a function, ValueError if an unknown "
         "is not a symbol")
    .def("solve_parameters", &solveParameters, py::arg("dist"), py::arg("unknowns"), py::arg("time_limit") = py::none(),
         "values of the parameters 'unknowns' of 'dist' that make its gf zero as a function of the variables: the "
         "solutions (see solve_system) of the coefficient equations of the numerator of its normal form in the "
         "variables; terms such as sqrt(1-x^2) or exp(x) count as further variables. Values are in the parameters "
         "only. A solution that makes the denominator of the normal form identically zero is none. Proposals, not "
         "proofs: a value may make the denominator zero for some values. Raises NotImplementedError if the gf is not "
         "rational in the unknowns, ValueError if a name is a variable")
    .def("is_real_form", [](const Dist& dist) { return !Dist::hasComplexNumbers(dist.gf()); }, py::arg("dist"),
         "whether the gf of 'dist' contains no complex numbers")
    .def("is_real_form", [](const string& s, const std::vector<string>& params) {
            return !Dist::hasComplexNumbers(parseExpression(s, params)); }, py::arg("expression"),
         py::arg("params") = std::vector<string>(),
         "whether the expression 's' contains no complex numbers")
    // for tests only: 's' with the names in 'values' as parameters, substituted by the exact values; returns the
    // exact result as GiNaC prints it and the real and imaginary part of its numerical value with 'digits' digits
    .def("_evaluate", [](const string& s, const std::map<string, string>& values, int digits) {
            std::vector<string> names;
            for (const auto& entry : values) {
                names.push_back(entry.first);
            }
            ex e = parseExpression(s, names);
            GiNaC::exmap substitution;
            std::map<string, ex> table;
            for (auto it = e.preorder_begin(); it != e.preorder_end(); ++it) {
                if (GiNaC::is_a<GiNaC::symbol>(*it) && values.count(GiNaC::ex_to<GiNaC::symbol>(*it).get_name())) {
                    substitution[*it] = Dist::parse(values.at(GiNaC::ex_to<GiNaC::symbol>(*it).get_name()), table);
                }
            }
            ex exact = e.subs(substitution);
            struct DigitsGuard {
                long previous = GiNaC::Digits;
                ~DigitsGuard() { GiNaC::Digits = previous; }
            } guard;
            GiNaC::Digits = digits;
            ex value = exact.evalf();
            return py::make_tuple(toString(exact), toString(value.real_part()), toString(value.imag_part()));
         })
    // for tests only: a GiNaC::lst made in this module must be recognised as a list inside GiNaC (see the includes)
    .def("_is_polynomial_in", [](const string& s, const std::vector<string>& names) {
            std::map<string, ex> table;
            GiNaC::lst symbols;
            for (const auto& name : names) {
                symbols.append(Dist::parse(name, table));
            }
            return Dist::parse(s, table).is_polynomial(symbols);
         })
    // for tests only: floats do not come out of the parser, since it reads decimals exactly
    .def("_expression_tree_evalf", [](const string& s) { return expressionTree(parseExpression(s, {}).evalf()); });

    py::enum_<troolean>(m, "troolean")
            .value("false", troolean::FALSE)
            .value("true", troolean::TRUE)
            .value("unknown", troolean::UNKNOWN);

    py::class_<Dist::CoefficientIterator>(m, "CoefficientIterator")
            .def("next", &Dist::CoefficientIterator::next)
            .def("rest", &Dist::CoefficientIterator::rest);


    // explicitly define that we use shared pointers to reference Assumptions instead of the default unique pointers
    // this means that if an instance goes out of scope in Python, it will keep existing in C++
    py::class_<Assumption, std::shared_ptr<Assumption>>(m, "Assumption")
            .def("implies", &Assumption::implies);

    // explicitly define that Divisible inherits from Assumption
    py::class_<Divisible, std::shared_ptr<Divisible>, Assumption>(m, "Divisible")
            .def("implies", &Divisible::implies)
            .def("get_lhs", &Divisible::getLhs)
            .def("get_rhs", &Divisible::getRhs)
            .def(py::init<const std::string&, const int&>());


    #ifdef VERSION_INFO
    m.attr("__version__") = MACRO_STRINGIFY(VERSION_INFO);
    #else
    m.attr("__version__") = "dev";
    #endif
}
