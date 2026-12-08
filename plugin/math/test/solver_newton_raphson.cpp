#include "utils/test/utils.h"
#include "math/include/solver_newton_raphson.h"
#include "math/include/formula_polynomial.h"

namespace feasst {

TEST(SolverNewtonRaphson, root) {
  auto poly = MakeFormulaPolynomial();
  poly->set_A(0, 2);
  poly->set_A(2, -1.);
  poly->set_A(3, 1.);
  const double res = SolverNewtonRaphson({
    {"guess", "10"},
    {"tolerance", "0.0025"}}).root(poly.get());
  EXPECT_NEAR(-1, res, 0.0025);
  // a tolerance smaller than double precision
  EXPECT_NEAR(-1, SolverNewtonRaphson({{"guess", "-3"}, {"tolerance", "0"}}).
    root(poly.get()), 1e-14);
}

TEST(SolverNewtonRaphson, not_converged) {
  // x^3 - 2x + 2 alternates between 0 and 1.
  auto cycle = MakeFormulaPolynomial();
  cycle->set_A(0, 2).set_A(1, -2).set_A(3, 1);
  TRY(
    SolverNewtonRaphson({{"guess", "0"}, {"tolerance", "1e-8"}}).root(cycle.get());
    CATCH_PHRASE("iterations");
  );
  // the derivative of x^2 + 1 is zero at the guess.
  auto flat = MakeFormulaPolynomial();
  flat->set_A(0, 1).set_A(2, 1);
  TRY(
    SolverNewtonRaphson({{"guess", "0"}, {"tolerance", "1e-8"}}).root(flat.get());
    CATCH_PHRASE("not finite");
  );
  // the derivative of x^2 is zero at the root.
  auto root = MakeFormulaPolynomial();
  root->set_A(2, 1);
  EXPECT_EQ(0., SolverNewtonRaphson({{"guess", "0"}, {"tolerance", "1e-8"}}).root(root.get()));
}

}  // namespace feasst
