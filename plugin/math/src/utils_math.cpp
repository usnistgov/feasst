#include <cmath>
//#include <math.h>       /* tgamma */
#include "math/include/utils_math.h"
#include "utils/include/io.h"
#include "utils/include/debug.h"
#include "math/include/constants.h"

namespace feasst {

int round(double x) { return floor(x + 0.5); }

std::vector<double> cumulative_probability(
    const std::vector<double>& weights) {
  std::vector<double> prob(weights.size());
  double total_weight = 0;
  for (const double weight : weights) {
    total_weight += weight;
  }
  double accumulator = 0.;
  for (int index = 0; index < static_cast<int>(weights.size()); ++index) {
    accumulator += weights[index]/total_weight;
    prob[index] = accumulator;
  }
  TRACE("prob " << feasst_str(prob));
  // round off error increases with the number of weights.
  const double last = prob.back();
  ASSERT(std::abs(last - 1.) < 1e-10,
    "cumulative probability must end in 1. " << MAX_PRECISION << last);
  // End in exactly 1. If the last weights are zero, they share the same value as
  // the last nonzero weight, and must continue to do so to never be selected.
  for (double& value : prob) {
    if (value >= last || value > 1.) value = 1.;
  }
  return prob;
}

double radians_to_degrees(const double radians) {
  return radians/PI*180.;
}

double degrees_to_radians(const double degrees) {
  return degrees/180.*PI;
}

double spherical_shell_volume(const double lower,
    const double upper,
    const int dimension) {
  ASSERT(upper > lower, "upper: " << upper << " must be > lower: " << lower);
  ASSERT(dimension == 2 || dimension == 3, "dimension: " << dimension <<
    " must be 2 or 3.");
  double volume = std::pow(upper, dimension) - std::pow(lower, dimension);
  volume *= PI;
  if (dimension == 3) volume *= 4./3.;
  return volume;
}

bool is_in_interval(const double value,
                    double bound1,
                    double bound2) {
  bool is_inside = false;
  feasst_sort(&bound1, &bound2);
  if (value >= bound1 && value <= bound2) is_inside = true;
  return is_inside;
}

double factorial(const double value) {
  ASSERT(value >= 0, "factorials of negative numbers are not implemented");
  return std::tgamma(value + 1);
}

bool is_equal_within_decimal_places(const double u1, const double u2,
                                    const int decimal_places) {
  const double max_abs = std::max(std::abs(u1), std::abs(u2));
  const double tol = std::pow(10, -decimal_places);
  if (std::abs(u1 - u2)/max_abs > tol && max_abs > tol) {
    return false;
  }
  return true;
}

std::vector<double> range(const double lower, const double upper, const int num) {
  std::vector<double> xs(num);
  xs[0] = lower;
  const double dx = (upper - lower) / static_cast<double>(num - 1);
  for (int i = 1; i < num; ++i) {
    xs[i] = xs[i - 1] + dx;
  }
  return xs;
}

double minimum_cubic(const double a0, const double a1, const double a2,
    const double a3) {
  auto poly = [&](const double x) { return a0 + x*(a1 + x*(a2 + x*a3)); };
  double min = std::min(poly(-1.), poly(1.));
  auto check = [&](const double x) {
    if (x > -1. && x < 1.) min = std::min(min, poly(x));
  };
  // roots of the derivative, a1 + 2*a2*x + 3*a3*x^2, without cancellation.
  const double discriminant = a2*a2 - 3.*a1*a3;
  if (discriminant >= 0.) {
    const double q = -(a2 + std::copysign(std::sqrt(discriminant), a2));
    if (a3 != 0.) check(q/(3.*a3));
    if (q != 0.) check(a1/q);
  }
  return min;
}

}  // namespace feasst
