
#ifndef FEASST_UTILS_UTILS_H_
#define FEASST_UTILS_UTILS_H_

#include <cmath>
#include <vector>
#include <utility>
#include <memory>
//#include "utils/include/debug.h"  // temporarily added for debugging templates

namespace feasst {

/// Return true if value is found in list, and the index of that value in list.
template<class T>
bool find_in_list(const T& value,  /// search for this value
  const std::vector<T>& list,  /// list to search for value
  /// Return the first index in list where value was found.
  /// If not found, return -1, except index is not changed if list is empty.
  int * index
  ) {
  const int size = static_cast<int>(list.size());
  if (size == 0) return false;
  *index = -1;
  for (int i = 0; i < size; ++i) {
    if (list[i] == value) {
      *index = i;
      return true;
    }
  }
  return false;
}

/// Same as above, but do not return the index.
template<class T>
bool find_in_list(const T& value, const std::vector<T>& list) {
  int index;
  return find_in_list(value, list, &index);
}

/// Return true if value is found in list, and the index of that value in list.
/// Use only the first element of pair in list.
template<class T1, class T2>
bool find_in_list(const T1& value,
    const std::vector<std::pair<T1, T2> >& list,
    int * index) {
  const int size = static_cast<int>(list.size());
  if (size == 0) return false;
  *index = -1;
  for (int i = 0; i < size; ++i) {
    if (list[i].first == value) {
      *index = i;
      return true;
    }
  }
  return false;
}

/// Same as above, but do not return the index.
template<class T1, class T2>
bool find_in_list(const T1& value,
    const std::vector<std::pair<T1, T2> >& list) {
  int index;
  return find_in_list(value, list, &index);
}

/// Resize two dimensional vector to size xs, ys.
/// Note to HWH: rewrite using variadic templates for arbitrary dimensions
template<class T>
void resize(const int xs, const int ys, std::vector<std::vector<T> > *vec) {
  vec->resize(xs);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    (*vec)[i].resize(ys);
  }
}

/// Resize three dimensional vector.
/// Note to HWH: rewrite using variadic templates for arbitrary dimensions
template<class T>
void resize(const int xs, const int ys, const int zs,
  std::vector<std::vector<std::vector<T> > > *vec) {
  vec->resize(xs);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    resize(ys, zs, &(*vec)[i]);
  }
}

/// Resize four dimensional vector.
template<class T>
void resize(const int dim0, const int dim1, const int dim2, const int dim3,
  std::vector<std::vector<std::vector<std::vector<T> > > > *vec) {
  vec->resize(dim0);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    resize(dim1, dim2, dim3, &(*vec)[i]);
  }
}

/// Resize five dimensional vector.
template<class T>
void resize(const int dim0, const int dim1, const int dim2, const int dim3,
  const int dim4,
  std::vector<std::vector<std::vector<std::vector<std::vector<T> > > > > *vec) {
  vec->resize(dim0);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    resize(dim1, dim2, dim3, dim4, &(*vec)[i]);
  }
}

/// Resize six dimensional vector.
template<class T>
void resize(const int dim0, const int dim1, const int dim2, const int dim3,
    const int dim4, const int dim5,
  std::vector<std::vector<std::vector<std::vector<std::vector<std::vector<T> >
    > > > > *vec) {
  vec->resize(dim0);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    resize(dim1, dim2, dim3, dim4, dim5, &(*vec)[i]);
  }
}

/// Resize seven dimensional vector.
template<class T>
void resize(const int dim0, const int dim1, const int dim2, const int dim3,
    const int dim4, const int dim5, const int dim6,
  std::vector<std::vector<std::vector<std::vector<std::vector<std::vector<std::vector<T> > >
    > > > > *vec) {
  vec->resize(dim0);
  for (int i = 0; i < static_cast<int>(vec->size()); ++i) {
    resize(dim1, dim2, dim3, dim4, dim5, dim6, &(*vec)[i]);
  }
}

/// Fill vector with a constant.
template<typename T>
void fill(const T value, std::vector<T> *vec) {
  std::fill(vec->begin(), vec->end(), value);
}

/// Fill multi-dimensional vector with a constant.
template<typename T1, typename T2>
void fill(const T1 value, std::vector<T2> *vec) {
  for (auto& inner : *vec) {
    fill(value, &inner);
  }
}

/// Return the total number of elements in a vector.
template<class T>
int num_elements(const std::vector<T>& vec) {
  return static_cast<int>(vec.size());
}

/// Return the total number of elements in a multidimensional vector.
template<class T>
int num_elements(const std::vector<std::vector<T> >& vec) {
  int num = 0;
  for (const std::vector<T>& element : vec) {
    num += num_elements(element);
  }
  return num;
}

/// Return true if the sorted vector contains a duplicate value.
template<class T>
bool has_duplicate(const std::vector<T>& vec) {
  std::vector<T> vec2 = vec;
  // HWH assume sorted, std::sort(vec2.begin(), vec2.end());
  for (int i = 1; i < static_cast<int>(vec2.size()); ++i) {
    if (vec2[i] == vec2[i - 1]) {
      return true;
    }
  }
  return false;
}

/// Return true if the values are the same within tolerance.
/// Two nan are considered equal, but nan is not equal to any other value.
bool is_equal(double val1, double val2, const double tolerance = 1e-15);

template<typename T1, typename T2>
bool is_equal(const std::pair<T1, std::vector<T2> >& pr1,
              const std::pair<T1, std::vector<T2> >& pr2,
              const double tolerance = 1e-15) {
  if (!is_equal(pr1.first, pr2.first, tolerance)) {
    return false;
  }
  if (pr1.second.size() != pr2.second.size()) {
    return false;
  }
  for (int index = 0; index < static_cast<int>(pr1.second.size()); ++index) {
    if (!is_equal(pr1.second[index], pr2.second[index], tolerance)) {
      return false;
    }
  }
  return true;
}

template<typename T1, typename T2>
bool is_equal(const std::pair<T1, T2>& pr1,
              const std::pair<T1, T2>& pr2,
              const double tolerance = 1e-15) {
  if (!is_equal(pr1.first, pr2.first, tolerance)) {
    return false;
  }
  if (!is_equal(pr1.second, pr2.second, tolerance)) {
    return false;
  }
  return true;
}

template <typename T>
bool is_equal(const std::vector<T>& vec1,
              const std::vector<T>& vec2,
              const double tolerance = 1e-15) {
  if (vec1.size() != vec2.size()) {
    return false;
  }
  for (int index = 0; index < static_cast<int>(vec1.size()); ++index) {
    if (!is_equal(vec1[index], vec2[index], tolerance)) {
//      TRACE(MAX_PRECISION << "vec1[" << index << "]:" << vec1[index] << " != "
//        << "vec2[" << index << "]:" << vec2[index]);
      return false;
    }
  }
  return true;
}

bool is_equal_fixed_tolerance(const float val1, const float val2);

template<typename T>
bool is_equal_fixed_tolerance(const std::vector<T>& vec1,
              const std::vector<T>& vec2) {
  if (vec1.size() != vec2.size()) {
    return false;
  }
  for (int index = 0; index < static_cast<int>(vec1.size()); ++index) {
    if (!is_equal_fixed_tolerance(vec1[index], vec2[index])) {
//      TRACE(MAX_PRECISION << "vec1[" << index << "]:" << vec1[index] << " != "
//        << "vec2[" << index << "]:" << vec2[index]);
      return false;
    }
  }
  return true;
}

template<typename T>
bool is_equal_fstobj(std::shared_ptr<T> ptr1, std::shared_ptr<T> ptr2) {
  if (ptr1 && ptr2) {
    if (ptr1->is_equal(*ptr2)) {
      return true;
    }
    return false;
  } else if (!ptr1 && !ptr2) {
    return true;
  } else {
    return false;
  }
}

template<typename T>
bool is_equal_fstobj(const T& obj1, const T& obj2) {
  if (obj1.is_equal(obj2)) {
    return true;
  }
  return false;
}

template<typename T>
bool is_equal_fstobj(const std::vector<T>& vec1,
              const std::vector<T>& vec2) {
  if (vec1.size() != vec2.size()) {
    return false;
  }
  for (int index = 0; index < static_cast<int>(vec1.size()); ++index) {
    if (!is_equal_fstobj(vec1[index], vec2[index])) {
//      TRACE(MAX_PRECISION << "vec1[" << index << "]:" << vec1[index] << " != "
//        << "vec2[" << index << "]:" << vec2[index]);
      return false;
    }
  }
  return true;
}


template<typename T>
bool is_in_bounds(const int index, const std::vector<T>& vec) {
  if (index < 0 || index >= static_cast<int>(vec.size())) {
    return false;
  }
  return true;
}

// Throw an exception for an index that is not in bounds.
// This is not inline to keep assert_in_bounds small enough to be inlined.
void bounds_error_(const int index, const int size);

/// Throw an exception if index is not in [0, size).
inline void assert_in_bounds(const int index, const int size) {
  if (index < 0 || index >= size) bounds_error_(index, size);
}

/// Same as above, but for the size of a vector.
template<typename T>
inline void assert_in_bounds(const int index, const std::vector<T>& vec) {
  assert_in_bounds(index, static_cast<int>(vec.size()));
}

}  // namespace feasst

#endif  // FEASST_UTILS_UTILS_H_
