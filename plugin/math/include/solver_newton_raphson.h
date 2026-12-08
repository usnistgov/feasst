
#ifndef FEASST_MATH_SOLVER_NEWTON_RAPHSON_H_
#define FEASST_MATH_SOLVER_NEWTON_RAPHSON_H_

#include <map>
#include <string>
#include <memory>
#include <vector>
#include "math/include/solver.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/**
  Find a root of the differentiable function f(x) by beginning with
  Solver::guess and repeating \f$x \rightarrow x - f(x)/f'(x)\f$ until
  \f$|f(x)/f'(x)|\f$ is less than Solver::tolerance.
  This requires Formula::derivative.
  There is no bound on x, so convergence depends on the guess.
  If not converged (e.g., x is not finite, or too many iterations), then error.
 */
class SolverNewtonRaphson : public Solver {
 public:
  explicit SolverNewtonRaphson(argtype args = argtype());
  double root(Formula * formula) override;
  std::shared_ptr<Solver> create(std::istream& istr) const override;
  void serialize(std::ostream& ostr) const override;
  explicit SolverNewtonRaphson(std::istream& istr);
  virtual ~SolverNewtonRaphson() {}

 private:
};

inline std::shared_ptr<SolverNewtonRaphson> MakeSolverNewtonRaphson(
    const argtype &args = argtype()) {
  return std::make_shared<SolverNewtonRaphson>(args);
}

}  // namespace feasst

#endif  // FEASST_MATH_SOLVER_NEWTON_RAPHSON_H_
