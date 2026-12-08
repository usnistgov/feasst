#include "utils/test/utils.h"
#include "math/include/solver_bisection.h"
#include "math/include/formula_polynomial.h"

namespace feasst {

TEST(SolverBisection, root) {
  auto poly = MakeFormulaPolynomial();
  poly->set_A(0, 2);
  poly->set_A(2, -1.);
  poly->set_A(3, 1.);
  const double res = SolverBisection({
    {"lower", "-200"},
    {"upper", "300"},
    {"tolerance", "0.0025"}}).root(poly.get());
  EXPECT_NEAR(-1, res, 0.0025);
  // the order of the bounds does not change the result
  EXPECT_EQ(res, SolverBisection({
    {"lower", "300"},
    {"upper", "-200"},
    {"tolerance", "0.0025"}}).root(poly.get()));
  // a tolerance smaller than double precision
  EXPECT_NEAR(-1, SolverBisection({{"lower", "-200"}, {"upper", "300"},
    {"tolerance", "0"}}).root(poly.get()), 1e-14);
  TRY(
    SolverBisection({{"tolerance", "0.1"}, {"uper", "1"}});
    CATCH_PHRASE("uper");
  );
}

}  // namespace feasst
