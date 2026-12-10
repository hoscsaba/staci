// Adapted from hoscsaba/PSToolbox, commit
// cfdadb9435580bfc165de97d5f435cae1394e103. Local reaction parser and SDIRK2
// only; STACI owns network transport.
#include "quality_reaction_model.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
bool identifier(const std::string &s) {
  if (s.empty() ||
      !(std::isalpha(static_cast<unsigned char>(s[0])) || s[0] == '_'))
    return false;
  for (unsigned char c : s)
    if (!std::isalnum(c) && c != '_')
      return false;
  return true;
}
struct Node {
  std::string op;
  double number = 0;
  size_t slot = 0;
  std::vector<std::shared_ptr<Node>> children;
  double Eval(const std::vector<double> &v) const {
    if (op == "number")
      return number;
    if (op == "variable")
      return v.at(slot);
    const double a = children[0]->Eval(v);
    if (op == "?:")
      return children[a != 0 ? 1 : 2]->Eval(v);
    if (op == "&&")
      return a != 0 && children[1]->Eval(v) != 0;
    if (op == "||")
      return a != 0 || children[1]->Eval(v) != 0;
    double z = 0;
    if (children.size() == 1) {
      if (op == "neg")
        z = -a;
      else if (op == "pos")
        z = a;
      else if (op == "!")
        z = a == 0;
      else if (op == "exp")
        z = std::exp(a);
      else if (op == "log")
        z = std::log(a);
      else if (op == "log10")
        z = std::log10(a);
      else if (op == "sqrt")
        z = std::sqrt(a);
      else if (op == "abs" || op == "fabs")
        z = std::abs(a);
      else if (op == "sin")
        z = std::sin(a);
      else if (op == "cos")
        z = std::cos(a);
      else if (op == "tan")
        z = std::tan(a);
      else if (op == "tanh")
        z = std::tanh(a);
      else if (op == "floor")
        z = std::floor(a);
      else if (op == "ceil")
        z = std::ceil(a);
    } else {
      const double b = children[1]->Eval(v);
      if (op == "+")
        z = a + b;
      else if (op == "-")
        z = a - b;
      else if (op == "*")
        z = a * b;
      else if (op == "/")
        z = a / b;
      else if (op == "pow")
        z = std::pow(a, b);
      else if (op == "min")
        z = std::min(a, b);
      else if (op == "max")
        z = std::max(a, b);
      else if (op == "atan2")
        z = std::atan2(a, b);
      else if (op == "<")
        z = a < b;
      else if (op == ">")
        z = a > b;
      else if (op == "<=")
        z = a <= b;
      else if (op == ">=")
        z = a >= b;
      else if (op == "==")
        z = a == b;
      else if (op == "!=")
        z = a != b;
      else if (op == "clamp") {
        const double c = children[2]->Eval(v);
        if (b > c)
          throw std::runtime_error("clamp lower bound exceeds upper bound");
        z = std::clamp(a, b, c);
      }
    }
    if (!std::isfinite(z))
      throw std::runtime_error("Non-finite expression result in '" + op + "'");
    return z;
  }
};
class Parser {
  const std::string &s;
  const std::map<std::string, size_t> &symbols;
  size_t pos = 0, count = 0, depth = 0;
  void Space() {
    while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos])))
      ++pos;
  }
  bool Take(const std::string &token) {
    Space();
    if (s.compare(pos, token.size(), token) != 0)
      return false;
    pos += token.size();
    return true;
  }
  [[noreturn]] void Fail(const std::string &message) const {
    throw std::invalid_argument("Expression at column " +
                                std::to_string(pos + 1) + ": " + message +
                                " [" + s + "]");
  }
  std::shared_ptr<Node> Make(std::string op,
                             std::vector<std::shared_ptr<Node>> children = {}) {
    if (++count > 4096)
      Fail("expression too large");
    auto n = std::make_shared<Node>();
    n->op = std::move(op);
    n->children = std::move(children);
    return n;
  }
  std::shared_ptr<Node> Primary() {
    if (++depth > 128)
      Fail("expression nested too deeply");
    std::shared_ptr<Node> result;
    if (Take("+"))
      result = Make("pos", {Primary()});
    else if (Take("-"))
      result = Make("neg", {Primary()});
    else if (Take("!"))
      result = Make("!", {Primary()});
    else if (Take("(")) {
      result = Expression(0);
      if (!Take(")"))
        Fail("expected ')'");
    } else {
      Space();
      if (pos == s.size())
        Fail("expected a value");
      if (std::isdigit(static_cast<unsigned char>(s[pos])) || s[pos] == '.') {
        char *end = nullptr;
        double value = std::strtod(s.c_str() + pos, &end);
        if (end == s.c_str() + pos || !std::isfinite(value))
          Fail("invalid finite number");
        pos = static_cast<size_t>(end - s.c_str());
        result = Make("number");
        result->number = value;
      } else {
        const size_t start = pos;
        while (
            pos < s.size() &&
            (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_'))
          ++pos;
        if (pos == start)
          Fail("expected identifier or number");
        std::string name = s.substr(start, pos - start);
        if (name == "std" && Take("::")) {
          size_t begin = pos;
          while (pos < s.size() &&
                 (std::isalnum(static_cast<unsigned char>(s[pos])) ||
                  s[pos] == '_'))
            ++pos;
          name = s.substr(begin, pos - begin);
        }
        if (Take("(")) {
          static const std::map<std::string, size_t> functions = {
              {"exp", 1},   {"log", 1},  {"log10", 1}, {"sqrt", 1}, {"abs", 1},
              {"fabs", 1},  {"sin", 1},  {"cos", 1},   {"tan", 1},  {"tanh", 1},
              {"floor", 1}, {"ceil", 1}, {"pow", 2},   {"min", 2},  {"max", 2},
              {"atan2", 2}, {"clamp", 3}};
          auto f = functions.find(name);
          if (f == functions.end())
            Fail("unknown function " + name);
          std::vector<std::shared_ptr<Node>> arguments;
          if (!Take(")")) {
            do {
              arguments.push_back(Expression(0));
            } while (Take(","));
            if (!Take(")"))
              Fail("expected ')'");
          }
          if (arguments.size() != f->second)
            Fail("wrong number of arguments to " + name);
          result = Make(name, std::move(arguments));
        } else {
          auto symbol = symbols.find(name);
          if (symbol == symbols.end())
            Fail("unknown symbol " + name);
          result = Make("variable");
          result->slot = symbol->second;
          dependencies.insert(symbol->second);
        }
      }
    }
    --depth;
    return result;
  }
  std::shared_ptr<Node> Expression(int minimum) {
    if (++depth > 128)
      Fail("expression nested too deeply");
    auto left = Primary();
    static const std::vector<std::pair<std::string, int>> ops = {
        {"||", 1}, {"&&", 2}, {"==", 3}, {"!=", 3}, {"<=", 4}, {">=", 4},
        {"<", 4},  {">", 4},  {"+", 5},  {"-", 5},  {"*", 6},  {"/", 6}};
    for (;;) {
      Space();
      std::string op;
      int precedence = 0;
      for (const auto &item : ops)
        if (s.compare(pos, item.first.size(), item.first) == 0) {
          op = item.first;
          precedence = item.second;
          break;
        }
      if (op.empty() || precedence < minimum)
        break;
      pos += op.size();
      left = Make(op, {left, Expression(precedence + 1)});
    }
    if (minimum == 0 && Take("?")) {
      auto yes = Expression(0);
      if (!Take(":"))
        Fail("expected ':'");
      left = Make("?:", {left, yes, Expression(0)});
    }
    --depth;
    return left;
  }

public:
  std::set<size_t> dependencies;
  Parser(const std::string &text, const std::map<std::string, size_t> &names)
      : s(text), symbols(names) {}
  std::shared_ptr<Node> Parse() {
    if (s.empty() || s.size() > 16384)
      Fail("empty or oversized expression");
    auto node = Expression(0);
    Space();
    if (pos != s.size())
      Fail("unexpected token (use pow for exponentiation)");
    return node;
  }
};
double scaled_norm(const Eigen::VectorXd &v, const Eigen::VectorXd &a,
                   const Eigen::VectorXd &b, const QualityReactionNumerics &n) {
  double result=0;
  for(Eigen::Index i=0;i<v.size();++i)
    result=std::max(result,std::abs(v[i])/(n.Absolute(i)+n.relative_tolerance*std::max(std::abs(a[i]),std::abs(b[i]))));
  return result;
}
} // namespace

struct QualityReactionModel::Impl {
  std::vector<QualityReactionSpecies> species;
  std::map<std::string, double> parameters;
  std::map<std::string, std::string> rates;
  std::map<std::string, size_t> symbols;
  std::vector<double> values;
  std::vector<std::shared_ptr<Node>> rate_nodes;
  std::vector<std::vector<std::shared_ptr<Node>>> sources;
  std::vector<size_t> order;
  size_t context_start = 0, rate_start = 0;
  bool scalar_affine = false;
  double affine_a = 0, affine_b = 0;
};
void QualityReactionNumerics::Validate() const {
  for(double value:species_absolute_tolerances)
    if(!std::isfinite(value) || value<=0) throw std::invalid_argument("Invalid species absolute tolerance");
  if (!std::isfinite(relative_tolerance) || relative_tolerance < 0 ||
      relative_tolerance > 0.1 || !std::isfinite(absolute_tolerance) ||
      absolute_tolerance <= 0 || max_substeps < 1)
    throw std::invalid_argument(
        "Invalid reaction integration tolerances/step limit");
}
QualityReactionModel::QualityReactionModel(
    std::vector<QualityReactionSpecies> species,
    std::map<std::string, double> parameters,
    std::map<std::string, std::string> rates) {
  auto p = std::make_shared<Impl>();
  p->species = std::move(species);
  p->parameters = std::move(parameters);
  p->rates = std::move(rates);
  if (p->species.empty())
    throw std::invalid_argument(
        "QualityReactionModel needs at least one species");
  const std::set<std::string> reserved = {
      "t",         "x",  "diameter", "length", "velocity", "area",
      "perimeter", "pi", "e",        "true",   "false"};
  const auto add = [&](const std::string &name, double value,
                       bool context = false) {
    if (!identifier(name) || (!context && reserved.count(name)) ||
        p->symbols.count(name))
      throw std::invalid_argument(
          "Invalid, reserved or duplicate model symbol: " + name);
    if (!std::isfinite(value))
      throw std::invalid_argument("Non-finite parameter/initial value: " +
                                  name);
    p->symbols[name] = p->values.size();
    p->values.push_back(value);
  };
  for (const auto &s : p->species) {
    if (s.unit.empty() || !std::isfinite(s.diffusion) || s.diffusion < 0 ||
        s.initial < 0 ||
        (s.basis == QualityReactionSpecies::Basis::Film &&
         (s.advected || s.junction_coupled)) ||
        (s.advected && !s.junction_coupled))
      throw std::invalid_argument(
          "Invalid transport/storage definition for species " + s.name);
    add(s.name, s.initial);
  }
  for (const auto &parameter : p->parameters)
    add(parameter.first, parameter.second);
  p->context_start = p->values.size();
  for (const auto *name : {"t", "x", "diameter", "length", "velocity", "area",
                           "perimeter", "pi", "e", "true", "false"})
    add(name, 0, true);
  p->rate_start = p->values.size();
  for (const auto &rate : p->rates)
    add(rate.first, 0);
  std::vector<std::set<size_t>> dependencies;
  for (const auto &rate : p->rates) {
    Parser parser(rate.second, p->symbols);
    p->rate_nodes.push_back(parser.Parse());
    dependencies.push_back(parser.dependencies);
  }
  std::vector<int> visited(p->rates.size(), 0);
  std::function<void(size_t)> visit = [&](size_t i) {
    if (visited[i] == 2)
      return;
    if (visited[i] == 1)
      throw std::invalid_argument("Cyclic reaction-rate dependency");
    visited[i] = 1;
    for (size_t slot : dependencies[i])
      if (slot >= p->rate_start)
        visit(slot - p->rate_start);
    visited[i] = 2;
    p->order.push_back(i);
  };
  for (size_t i = 0; i < p->rates.size(); ++i)
    visit(i);
  for (const auto &s : p->species) {
    std::vector<std::shared_ptr<Node>> terms;
    for (const auto &term : s.reaction_terms) {
      Parser parser(term, p->symbols);
      terms.push_back(parser.Parse());
    }
    p->sources.push_back(std::move(terms));
  }
  // Structural recognition, not sampling: exact scalar affine kinetics only.
  // Context-dependent/nonlinear expressions retain the adaptive SDIRK2 path.
  if (p->species.size() == 1) {
    struct A {
      double a = 0, b = 0;
      bool ok = true;
    };
    std::vector<A> symbols(p->values.size());
    symbols[0] = {1, 0, true};
    for (size_t k = 1; k < p->context_start; ++k)
      symbols[k] = {0, p->values[k], true};
    for (size_t k = p->context_start; k < symbols.size(); ++k)
      symbols[k].ok = false;
    std::function<A(const std::shared_ptr<Node> &)> linear =
        [&](const std::shared_ptr<Node> &n) -> A {
      if (n->op == "number")
        return {0, n->number, true};
      if (n->op == "variable")
        return symbols[n->slot];
      A a = linear(n->children[0]);
      if (!a.ok)
        return a;
      if (n->op == "pos")
        return a;
      if (n->op == "neg")
        return {-a.a, -a.b, true};
      if (n->children.size() != 2)
        return {0, 0, false};
      A b = linear(n->children[1]);
      if (!b.ok)
        return b;
      if (n->op == "+")
        return {a.a + b.a, a.b + b.b, true};
      if (n->op == "-")
        return {a.a - b.a, a.b - b.b, true};
      if (n->op == "*" && (a.a == 0 || b.a == 0))
        return {a.a * b.b + b.a * a.b, a.b * b.b, true};
      if (n->op == "/" && b.a == 0 && b.b != 0)
        return {a.a / b.b, a.b / b.b, true};
      return {0, 0, false};
    };
    for (size_t k : p->order)
      symbols[p->rate_start + k] = linear(p->rate_nodes[k]);
    A sum;
    for (const auto &term : p->sources[0]) {
      auto v = linear(term);
      sum.ok &= v.ok;
      sum.a += v.a;
      sum.b += v.b;
    }
    p->scalar_affine = sum.ok && std::isfinite(sum.a) && std::isfinite(sum.b);
    p->affine_a = sum.a;
    p->affine_b = sum.b;
  }
  impl = std::move(p);
}
const std::vector<QualityReactionSpecies> &
QualityReactionModel::Species() const {
  return impl->species;
}
const std::map<std::string, double> &QualityReactionModel::Parameters() const {
  return impl->parameters;
}
size_t QualityReactionModel::Index(const std::string &name) const {
  const auto it = impl->symbols.find(name);
  if (it == impl->symbols.end() || it->second >= impl->species.size())
    throw std::invalid_argument("Unknown species: " + name);
  return it->second;
}
Eigen::VectorXd QualityReactionModel::Initial() const {
  Eigen::VectorXd result(impl->species.size());
  for (size_t i = 0; i < impl->species.size(); ++i)
    result[i] = impl->species[i].initial;
  return result;
}
std::string QualityReactionModel::Signature() const {
  std::ostringstream out;
  out << std::setprecision(17) << "QualityReactionModel-v1\n";
  for (const auto &s : impl->species) {
    out << std::quoted(s.name) << ' ' << std::quoted(s.unit) << ' '
        << static_cast<int>(s.basis) << ' ' << s.advected << ' '
        << s.junction_coupled << ' ' << s.diffusion << ' ' << s.initial << ' '
        << s.reaction_terms.size() << '\n';
    for (const auto &term : s.reaction_terms)
      out << std::quoted(term) << '\n';
  }
  for (const auto &p : impl->parameters)
    out << "parameter " << p.first << ' ' << p.second << '\n';
  for (const auto &r : impl->rates)
    out << "rate " << r.first << ' ' << std::quoted(r.second) << '\n';
  return out.str();
}
Eigen::VectorXd QualityReactionModel::Source(
    const Eigen::VectorXd &state, double time, double x, double diameter,
    double length, double velocity,
    const std::map<std::string, double> &overrides) const {
  if (state.size() != static_cast<Eigen::Index>(impl->species.size()) ||
      !state.allFinite() || !std::isfinite(time) || !std::isfinite(x) ||
      !std::isfinite(diameter) || diameter <= 0 || !std::isfinite(length) ||
      length <= 0 || !std::isfinite(velocity))
    throw std::invalid_argument("Invalid local reaction state/geometry");
  auto v = impl->values;
  for (Eigen::Index i = 0; i < state.size(); ++i)
    v[i] = state[i];
  for (const auto &p : overrides) {
    if (!impl->parameters.count(p.first) || !std::isfinite(p.second))
      throw std::invalid_argument("Unknown/non-finite parameter override: " +
                                  p.first);
    v[impl->symbols.at(p.first)] = p.second;
  }
  const double pi = std::acos(-1.0);
  const std::vector<double> context = {time,
                                       x,
                                       diameter,
                                       length,
                                       velocity,
                                       pi * diameter * diameter / 4,
                                       pi * diameter,
                                       pi,
                                       std::exp(1.0),
                                       1,
                                       0};
  std::copy(context.begin(), context.end(), v.begin() + impl->context_start);
  try {
    for (size_t i : impl->order) {
      try {
        v[impl->rate_start + i] = impl->rate_nodes[i]->Eval(v);
      } catch (const std::exception &e) {
        auto rate = impl->rates.begin();
        std::advance(rate, i);
        throw std::runtime_error("rate " + rate->first + ": " + e.what());
      }
    }
    Eigen::VectorXd result = Eigen::VectorXd::Zero(state.size());
    for (Eigen::Index i = 0; i < state.size(); ++i) {
      try {
        for (const auto &term : impl->sources[i])
          result[i] += term->Eval(v);
        if (!std::isfinite(result[i]))
          throw std::runtime_error("non-finite source sum");
      } catch (const std::exception &e) {
        throw std::runtime_error("species " + impl->species[i].name + ": " +
                                 e.what());
      }
    }
    return result;
  } catch (const std::exception &e) {
    throw std::runtime_error("Reaction at t=" + std::to_string(time) +
                             " s, x=" + std::to_string(x) + " m: " + e.what());
  }
}
Eigen::VectorXd QualityReactionModel::React(
    const Eigen::VectorXd &initial, double time, double duration, double x,
    double diameter, double length, double velocity,
    const QualityReactionNumerics &n,
    const std::map<std::string, double> &overrides) const {
  n.Validate();
  if(!n.species_absolute_tolerances.empty() && n.species_absolute_tolerances.size()!=Species().size()) throw std::invalid_argument("Reaction tolerance count differs from species count");
  if (!std::isfinite(duration) || duration < 0 || !initial.allFinite() ||
      (initial.array() < 0).any() ||
      initial.size() != static_cast<Eigen::Index>(Species().size()))
    throw std::invalid_argument("Invalid reaction step/state");
  if (impl->scalar_affine && overrides.empty()) {
    const double a = impl->affine_a, b = impl->affine_b;
    const double value = a == 0 ? initial[0] + b * duration
                                : initial[0] * std::exp(a * duration) +
                                      b * std::expm1(a * duration) / a;
    if (!std::isfinite(value) || value < 0)
      throw std::runtime_error(
          "Scalar affine reaction left nonnegative finite range");
    Eigen::VectorXd result(1);
    result[0] = value;
    return result;
  }
  const auto source = [&](const Eigen::VectorXd &y, double t) {
    return Source(y, t, x, diameter, length, velocity, overrides);
  };
  const auto implicit = [&](const Eigen::VectorXd &base,
                            const Eigen::VectorXd &guess, double t, double h) {
    Eigen::VectorXd y = guess;
    for (int iteration = 0; iteration < 30; ++iteration) {
      const Eigen::VectorXd f = source(y, t), residual = y - base - h * f;
      const double norm = scaled_norm(residual, y, base, n);
      // A tolerance-sized initial residual is not a solved stage: on
      // short steps this would discard every reaction increment. Require
      // one Newton correction unless the residual is only roundoff.
      const auto roundoff =
          (8 * std::numeric_limits<double>::epsilon() *
           (y.cwiseAbs() + base.cwiseAbs() + std::abs(h) * f.cwiseAbs()))
              .eval();
      if ((iteration > 0 && norm < 0.02) ||
          (residual.cwiseAbs().array() <= roundoff.array()).all())
        return y;
      Eigen::MatrixXd jac = Eigen::MatrixXd::Identity(y.size(), y.size());
      for (Eigen::Index k = 0; k < y.size(); ++k) {
        Eigen::VectorXd perturbed = y;
        const double eps = std::sqrt(std::numeric_limits<double>::epsilon()) *
                           std::max(1.0, std::abs(y[k]));
        perturbed[k] += eps;
        Eigen::VectorXd derivative;
        try {
          derivative = (source(perturbed, t) - f) / (perturbed[k] - y[k]);
        } catch (const std::runtime_error &) {
          // A valid state can lie on an expression's upper domain
          // boundary. Probe from below without admitting negative
          // concentrations; do not modify the accepted state.
          if (y[k] <= 0)
            throw;
          perturbed = y;
          perturbed[k] -= std::min(eps, y[k]);
          derivative = (source(perturbed, t) - f) / (perturbed[k] - y[k]);
        }
        if (!derivative.allFinite())
          throw std::runtime_error("Non-finite reaction Jacobian column");
        jac.col(k) -= h * derivative;
      }
      Eigen::FullPivLU<Eigen::MatrixXd> lu(jac);
      if (!lu.isInvertible())
        throw std::runtime_error("Singular reaction Jacobian");
      const Eigen::VectorXd delta = lu.solve(-residual);
      bool accepted = false;
      for (double alpha = 1; alpha >= 1.0 / 65536; alpha *= 0.5) {
        Eigen::VectorXd candidate = y + alpha * delta;
        bool positive=candidate.allFinite();
        for(Eigen::Index k=0;k<candidate.size();++k) positive &= candidate[k]>=-n.Absolute(k)*.1;
        if(!positive) continue;
        candidate = candidate.cwiseMax(0.0);
        try {
          const auto r = (candidate - base - h * source(candidate, t)).eval();
          if (scaled_norm(r, candidate, base, n) < norm) {
            y = std::move(candidate);
            accepted = true;
            break;
          }
        } catch (const std::runtime_error &) { /* try a shorter Newton step */
        }
      }
      if (!accepted)
        throw std::runtime_error(
            "Reaction Newton step failed positivity/residual check");
    }
    throw std::runtime_error("Reaction Newton iteration did not converge");
  };
  const double gamma = 1 - 1 / std::sqrt(2.0);
  const auto step = [&](const Eigen::VectorXd &y, double t, double h) {
    auto first = implicit(y, y, t + gamma * h, gamma * h);
    const Eigen::VectorXd base =
        y + (1 - gamma) * h * source(first, t + gamma * h);
    return implicit(base, first, t + h, gamma * h);
  };
  Eigen::VectorXd state = initial;
  double elapsed = 0, h = duration;
  int steps = 0;
  while (elapsed < duration) {
    if (++steps > n.max_substeps)
      throw std::runtime_error("Reaction substep limit reached at t=" +
                               std::to_string(time + elapsed));
    h = std::min(h, duration - elapsed);
    std::string reason;
    double error = std::numeric_limits<double>::infinity();
    Eigen::VectorXd fine;
    // An invalid equation at the accepted state is not a timestep problem.
    const auto derivative = source(state, time + elapsed);
    for (Eigen::Index i = 0; i < state.size(); ++i)
      if (state[i] == 0 && derivative[i] < 0)
        throw std::invalid_argument("Reaction consumes absent species " +
                                    Species()[i].name +
                                    " at t=" + std::to_string(time + elapsed));
    try {
      const auto full = step(state, time + elapsed, h);
      const auto half = step(state, time + elapsed, h / 2);
      fine = step(half, time + elapsed + h / 2, h / 2);
      error = scaled_norm(((fine - full) / 3).eval(), state, fine, n);
    } catch (const std::runtime_error &e) {
      reason = e.what();
    }
    if (error <= 1) {
      state = std::move(fine);
      elapsed += h;
      h *= error > 0 ? std::clamp(0.85 / std::cbrt(error), 0.5, 3.0) : 3.0;
    } else {
      h *= std::isfinite(error) ? std::clamp(0.8 / std::cbrt(error), 0.1, 0.5)
                                : 0.5;
      if (h <= 1e-12 || time + elapsed + h == time + elapsed)
        throw std::runtime_error(
            "Reaction step failed at t=" + std::to_string(time + elapsed) +
            ", x=" + std::to_string(x) + ": " + reason);
    }
  }
  return state;
}

void QualityReactionModel::ValidateDimensions(
    const std::map<std::string, std::array<double, 4>> &units) const {
  struct D {
    std::array<double, 4> v{};
    bool zero = false;
  };
  std::vector<D> dims(impl->values.size());
  for (const auto &symbol : impl->symbols) {
    auto u = units.find(symbol.first);
    if (u != units.end())
      dims[symbol.second].v = u->second;
  }
  auto context = [&](const std::string &name, std::array<double, 4> d) {
    dims[impl->symbols.at(name)].v = d;
  };
  for (auto name : {"x", "diameter", "length", "perimeter"})
    context(name, {1, 0, 0, 0});
  context("area", {2, 0, 0, 0});
  context("t", {0, 1, 0, 0});
  context("velocity", {1, -1, 0, 0});
  auto same = [](const D &a, const D &b) {
    if (a.zero || b.zero)
      return true;
    for (int k = 0; k < 4; ++k)
      if (std::abs(a.v[k] - b.v[k]) > 1e-10)
        return false;
    return true;
  };
  auto compatible = [&](const D &a, const D &b, const std::string &op) {
    if (!same(a, b))
      throw std::invalid_argument("Dimension mismatch in '" + op + "'");
    return a.zero ? b : a;
  };
  std::function<bool(const std::shared_ptr<Node> &)> constant =
      [&](const std::shared_ptr<Node> &n) {
        if (n->op == "variable")
          return n->slot >= impl->species.size() &&
                 n->slot < impl->context_start;
        for (const auto &ch : n->children)
          if (!constant(ch))
            return false;
        return true;
      };
  std::function<D(const std::shared_ptr<Node> &)> infer =
      [&](const std::shared_ptr<Node> &n) -> D {
    if (n->op == "number")
      return D{{}, n->number == 0};
    if (n->op == "variable")
      return dims[n->slot];
    D a = infer(n->children[0]);
    const auto &op = n->op;
    if (op == "neg" || op == "pos" || op == "abs" || op == "fabs")
      return a;
    if (op == "sqrt") {
      for (double &v : a.v)
        v *= .5;
      return a;
    }
    if (op == "?:") {
      compatible(a, D{}, "condition");
      return compatible(infer(n->children[1]), infer(n->children[2]), op);
    }
    if (n->children.size() == 1) {
      compatible(a, D{}, op);
      return D{};
    }
    D b = infer(n->children[1]);
    if (op == "+" || op == "-" || op == "min" || op == "max" || op == "clamp") {
      auto d = compatible(a, b, op);
      if (op == "clamp")
        d = compatible(d, infer(n->children[2]), op);
      return d;
    }
    if (op == "*" || op == "/") {
      for (int k = 0; k < 4; ++k)
        a.v[k] += (op == "*" ? 1 : -1) * b.v[k];
      a.zero = a.zero || (op == "*" && b.zero);
      return a;
    }
    if (op == "pow") {
      compatible(b, D{}, op);
      if (!same(a, D{})) {
        if (!constant(n->children[1]))
          throw std::invalid_argument(
              "Dimensional pow needs constant exponent");
        double exponent = n->children[1]->Eval(impl->values);
        for (double &v : a.v)
          v *= exponent;
      }
      return a;
    }
    if (op == "&&" || op == "||") {
      compatible(a, D{}, op);
      compatible(b, D{}, op);
      return D{};
    }
    compatible(a, b, op);
    return D{}; // comparisons and atan2
  };
  for (auto i : impl->order) {
    try {
      dims[impl->rate_start + i] = infer(impl->rate_nodes[i]);
    } catch (const std::exception &e) {
      auto it = impl->rates.begin();
      std::advance(it, i);
      throw std::invalid_argument("Rate " + it->first + ": " + e.what());
    }
  }
  for (size_t s = 0; s < impl->species.size(); ++s) {
    D expected = dims[s];
    expected.v[1] -= 1;
    try {
      for (const auto &term : impl->sources[s])
        compatible(infer(term), expected, "RHS must have species-unit/second");
    } catch (const std::exception &e) {
      throw std::invalid_argument("Species " + impl->species[s].name + ": " +
                                  e.what());
    }
  }
}

bool QualityReactionModel::ScalarAffine(double &a, double &b) const {
  a = impl->affine_a;
  b = impl->affine_b;
  return impl->scalar_affine;
}
