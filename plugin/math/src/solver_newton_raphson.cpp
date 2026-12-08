#include <cmath>
#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/serialize.h"
#include "math/include/solver_newton_raphson.h"
#include "math/include/formula.h"
#include "math/include/constants.h"

namespace feasst {

FEASST_MAPPER(SolverNewtonRaphson, argtype({{"guess", "0"}, {"tolerance", "0"}}));

SolverNewtonRaphson::SolverNewtonRaphson(argtype args) : Solver(args) {
  class_name_ = "SolverNewtonRaphson";
}

std::shared_ptr<Solver> SolverNewtonRaphson::create(std::istream& istr) const {
  return std::make_shared<SolverNewtonRaphson>(istr);
}

SolverNewtonRaphson::SolverNewtonRaphson(std::istream& istr)
  : Solver(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 6937, "version mismatch: " << version);
}

void SolverNewtonRaphson::serialize(std::ostream& ostr) const {
  serialize_solver_(ostr);
  feasst_serialize_version(6937, ostr);
}

double SolverNewtonRaphson::root(Formula * formula) {
  double x = guess();
  double f = formula->evaluate(x);
  if (f == 0.) return x;
  double h = f/formula->derivative(x);
  const int max_iterations = 1e5;
  int iteration = 0;
  // Note that this also continues if h is nan, which is then found below.
  while (!(std::abs(h) < tolerance())) {
    f = formula->evaluate(x);
    // check for the root because the derivative may also be zero.
    if (f == 0.) return x;
    h = f/formula->derivative(x);
    DEBUG("x " << x << " f " << f << " h " << h);
    // stop if the tolerance is smaller than double precision.
    if (x - h == x) return x;
    x -= h;
    ASSERT(std::isfinite(x), "SolverNewtonRaphson did not converge, because x: "
      << x << " is not finite. Try a different guess than " << guess());
    ++iteration;
    ASSERT(iteration < max_iterations, "SolverNewtonRaphson did not converge "
      << "after " << max_iterations << " iterations. x: " << x << " h: " << h
      << ". Try a different guess than " << guess());
  }
  return x;
}

}  // namespace feasst
