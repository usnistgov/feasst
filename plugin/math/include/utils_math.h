
#ifndef FEASST_MATH_UTILS_MATH_H_
#define FEASST_MATH_UTILS_MATH_H_

#include <cmath>
#include <vector>
#include <deque>
#include <numeric>  // accumulate
#include <algorithm>  // set_difference, set_union, max_element

namespace feasst {

// HWH rename utils_math -> utils

/** Return rounded double to nearest integer. This rounding is implemented
 *  as floor(x+0.5), such that feasstRound(-0.5) == 0. The cplusplus library
 *  round(-0.5) from math.h results in round(-0.5) == -1, such that rounding
 *  at the halfway point is away from zero. This breaks the first bin on
 *  histograms. */
int round(double x);

/// Return the average of a vector.
template<class T>
double average(const std::vector<T> &x) {
  return std::accumulate(x.begin(), x.end(), 0.)/static_cast<double>(x.size());
}

/// Return product of all elements of a vector.
template<class T>
T product(const std::vector<T> &vec) {
  if (static_cast<int>(vec.size()) == 0) {
    return static_cast<T>(0);
  }
  T prod = 1;
  for (int i = 0; i < static_cast<int>(vec.size()); ++i) {
    prod *= vec[i];
  }
  return prod;
}

/// Return the minimum element.
template<class T>
T minimum(const T& val1, const T& val2) {
  if (val1 < val2) {
    return val1;
  }
  return val2;
}

/// Return the minimum element of a vector.
template<class T>
T minimum(const std::vector<T> &vec) {
  // ASSERT(vec.size() > 0, "vector has no elements");
  return *std::min_element(vec.begin(), vec.end());
}

/// Return the minimum element of a 2D vector.
template<class T>
T minimum(const std::vector<std::vector<T> > &vec) {
  std::vector<T> mins;
  for (const std::vector<T>& vec1 : vec) {
    mins.push_back(minimum(vec1));
  }
  return *std::min_element(mins.begin(), mins.end());
}

/// Return the minimum element of a 3D vector.
template<class T>
T minimum(const std::vector<std::vector<std::vector<T> > > &vec) {
  std::vector<T> mins;
  for (const std::vector<std::vector<T> >& vec1 : vec) {
    mins.push_back(minimum(vec1));
  }
  return *std::min_element(mins.begin(), mins.end());
}

/// Return the minimum element of a 4D vector.
template<class T>
T minimum(const std::vector<std::vector<std::vector<std::vector<T> > > > &vec) {
  std::vector<T> mins;
  for (const std::vector<std::vector<std::vector<T> > >& vec1 : vec) {
    mins.push_back(minimum(vec1));
  }
  return *std::min_element(mins.begin(), mins.end());
}

/// Return the minimum element of a 5D vector.
template<class T>
T minimum(const std::vector<std::vector<std::vector<std::vector<std::vector<T>
    > > > > &vec) {
  std::vector<T> mins;
  for (const std::vector<std::vector<std::vector<std::vector<T> > > >& vec1 :
      vec) {
    mins.push_back(minimum(vec1));
  }
  return *std::min_element(mins.begin(), mins.end());
}

/// Return the minimum element of a 6D vector.
template<class T>
T minimum(const std::vector<std::vector<std::vector<std::vector<std::vector<
    std::vector<T> > > > > > &vec) {
  std::vector<T> mins;
  for (const std::vector<std::vector<std::vector<std::vector<std::vector<T> > >
      > >& vec1 : vec) {
    mins.push_back(minimum(vec1));
  }
  return *std::min_element(mins.begin(), mins.end());
}

/// Return the maximum element of a vector.
template<class T>
T maximum(const std::vector<T> &vec) {
  return *std::max_element(vec.begin(), vec.end());
}

/// Return the maximum element of a 2D vector.
template<class T>
T maximum(const std::vector<std::vector<T> > &vec) {
  std::vector<T> maxs;
  for (const std::vector<T>& vec1 : vec) {
    maxs.push_back(maximum(vec1));
  }
  return *std::max_element(maxs.begin(), maxs.end());
}

/// Return the maximum element of a 3D vector.
template<class T>
T maximum(const std::vector<std::vector<std::vector<T> > > &vec) {
  std::vector<T> maxs;
  for (const std::vector<std::vector<T> >& vec1 : vec) {
    maxs.push_back(maximum(vec1));
  }
  return *std::max_element(maxs.begin(), maxs.end());
}

/// Return the maximum element of a 4D vector.
template<class T>
T maximum(const std::vector<std::vector<std::vector<std::vector<T> > > > &vec) {
  std::vector<T> maxs;
  for (const std::vector<std::vector<std::vector<T> > >& vec1 : vec) {
    maxs.push_back(maximum(vec1));
  }
  return *std::max_element(maxs.begin(), maxs.end());
}

/// Return the maximum element of a 5D vector.
template<class T>
T maximum(const std::vector<std::vector<std::vector<std::vector<std::vector<T>
    > > > > &vec) {
  std::vector<T> maxs;
  for (const std::vector<std::vector<std::vector<std::vector<T> > > >& vec1 :
      vec) {
    maxs.push_back(maximum(vec1));
  }
  return *std::max_element(maxs.begin(), maxs.end());
}

/// Return the maximum element of a 6D vector.
template<class T>
T maximum(const std::vector<std::vector<std::vector<std::vector<std::vector<
    std::vector<T> > > > > > &vec) {
  std::vector<T> maxs;
  for (const std::vector<std::vector<std::vector<std::vector<std::vector<T> > >
      > >& vec1 : vec) {
    maxs.push_back(maximum(vec1));
  }
  return *std::max_element(maxs.begin(), maxs.end());
}

/// Return the sum of all elements in a vector.
template<class T>
T sum(const std::vector<T>& vec) {
  T sm = 0;
  for (const T& element : vec) {
    sm += sum(element);
  }
  return sm;
}

/// Terminate recursive template for multidimensional sums.
template<class T>
T sum(const T& data) { return data; }

/// Return the sum of all elements in a deque.
template<class T>
T sum(const std::deque<T>& vec) {
  T sm = 0;
  for (const T& element : vec) {
    sm += sum(element);
  }
  return sm;
}

/** Return the indices of the local minima of a vector with smoothing.
    The returned indices must be global minimum between +/- num_smooth.
    The first and last elements are never returned as minima.
    If the vector is empty, return a single index of 0. */
template<class T>
std::vector<int> local_minimum_indices(const std::vector<T> &vec,
                                       const int num_smooth) {
  std::vector<int> mins;
  if (vec.size() == 0) {
    mins.push_back(0);
    return mins;
  }
  const int size = static_cast<int>(vec.size());
  for (int index = 1; index < size - 1; ++index) {
    int lower = index - num_smooth;
    if (lower < 0) lower = 0;
    int upper = index + num_smooth;
    if (upper > size - 1) upper = size - 1;
    auto min_iter = std::min_element(vec.begin() + lower,
                                     vec.begin() + upper + 1);
    const int minimum = std::distance(vec.begin(), min_iter);
    if (minimum == index) {
      mins.push_back(index);
    }
  }
  return mins;
}

/// Compute the union of two vectors, which must both be sorted.
template<typename T>
std::vector<T> feasst_union(const std::vector<T>& vec1,
    const std::vector<T>& vec2) {
  std::vector<T> both(vec1.size() + vec2.size());
  typename std::vector<T>::iterator iter;
  iter = std::set_union(vec1.begin(), vec1.end(),
                        vec2.begin(), vec2.end(),
                        both.begin());
  both.resize(iter - both.begin());
  return both;
}

/// Return the elements of vec1 that are not in vec2.
/// Both vectors must be sorted.
template<typename T>
std::vector<T> feasst_difference(const std::vector<T>& vec1,
    const std::vector<T>& vec2) {
  std::vector<T> both(vec1.size() + vec2.size());
  typename std::vector<T>::iterator iter;
  iter = std::set_difference(vec1.begin(), vec1.end(),
                             vec2.begin(), vec2.end(),
                             both.begin());
  both.resize(iter - both.begin());
  return both;
}

/// Return the sign of the value.
/// Thanks to https://stackoverflow.com/questions/1903954/
/// is-there-a-standard-sign-function-signum-sgn-in-c-c
template <typename T>
int sgn(T val) {
  return (T(0) < val) - (val < T(0));
}

/// Convert radians to degrees.
double radians_to_degrees(const double radians);

/// Convert degrees to radians.
double degrees_to_radians(const double degrees);

/// Swap the values.
template <typename T>
inline void feasst_swap(T * val1, T * val2) {
  const T temp = *val1;
  *val1 = *val2;
  *val2 = temp;
}

/// Sort the values in order of increasing size.
template <typename T>
inline void feasst_sort(T * min, T * max) {
  if (*min > *max) {
    feasst_swap(min, max);
  }
}

/// Return true if value is between bounds 1 and 2, inclusive.
bool is_in_interval(const double value,
                    double bound1,
                    double bound2);

/// Return the cumulative probability from a weighted series.
std::vector<double> cumulative_probability(const std::vector<double>& weights);

/// Return the volume in a spherical shell.
double spherical_shell_volume(const double lower,
  const double upper,
  const int dimension);

/// Add vec1 to vec2
template <typename T>
inline void add(const std::vector<T>& vec1, std::vector<T> * vec2) {
  for (int i = 0; i < static_cast<int>(vec1.size()); ++i) {
    (*vec2)[i] += vec1[i];
  }
}

/// Add vec1 to vec2
template <typename T>
inline void add(const std::vector<std::vector<T> >& vec1,
    std::vector<std::vector<T> > * vec2) {
  for (int i = 0; i < static_cast<int>(vec1.size()); ++i) {
    add(vec1[i], &(*vec2)[i]);
  }
}

/// Add vec1 to vec2
template <typename T>
inline void add(const std::vector<std::vector<std::vector<T> > >& vec1,
    std::vector<std::vector<std::vector<T> > > * vec2) {
  for (int i = 0; i < static_cast<int>(vec1.size()); ++i) {
    add(vec1[i], &(*vec2)[i]);
  }
}

/// Add vec1 to vec2
template <typename T>
inline void add(const std::vector<std::vector<std::vector<std::vector<T> > > >&
    vec1, std::vector<std::vector<std::vector<std::vector<T> > > > * vec2) {
  for (int i = 0; i < static_cast<int>(vec1.size()); ++i) {
    add(vec1[i], &(*vec2)[i]);
  }
}

/// Return the factorial using double precision and the gamma function
/// because integers overflow beyond 12!
double factorial(const double value);

/// Return if the value is bad (i.e., nan or inf).
template<class T>
bool has_bad_value(const T& value) {
  if (std::isnan(value) || std::isinf(value)) {
    return true;
  }
  return false;
}

/// Return if the vector has a bad value (i.e., nan or inf).
template<class T>
int has_bad_value(const std::vector<T>& vec) {
  for (const T& element : vec) {
    if (has_bad_value(element)) {
      return true;
    }
  }
  return false;
}

/// Return true if the difference between u1 and u2, relative to the largest
/// magnitude of the two, is within 10^-decimal_places.
/// Also return true if both magnitudes are within 10^-decimal_places.
bool is_equal_within_decimal_places(const double u1, const double u2,
                                    const int decimal_places);

/// Return an iterator to the median.
/// If there is an even number of elements, use the larger of the middle two.
/// If there are no elements, return the end iterator.
/// See https://stackoverflow.com/a/35325265/31990915
template<class C>
auto median(C const& c) {
  using std::begin; using std::end;
  auto start = begin(c);
  auto finish = end(c);
  using iterator = decltype(start);
  std::vector<iterator> working;
  for (auto it = start; it != finish; ++it)
    working.push_back(it);
  if (working.empty())
    return start;
  std::nth_element(
    begin(working), begin(working) + working.size() / 2, end(working),
    [](iterator lhs, iterator rhs){
      return *lhs < *rhs;
    }
  );
  return *(begin(working) + working.size() / 2);
}

/// Return a vector of num equally-spaced values from lower to upper.
std::vector<double> range(const double lower, const double upper, const int num);

// Return the minimum of a0 + a1*x + a2*x^2 + a3*x^3 for x in [-1, 1].
// Use this for minimum_energy if the energy is a polynomial of x=cos(angle).
double minimum_cubic(const double a0, const double a1, const double a2,
  const double a3);

}  // namespace feasst

#endif  // FEASST_MATH_UTILS_MATH_H_
