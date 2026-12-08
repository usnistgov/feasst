
#ifndef FEASST_UTILS_IO_H_
#define FEASST_UTILS_IO_H_

#include <string>
#include <sstream>
#include <vector>
#include <deque>
#include <map>
#include <cstdint>
#include "utils/include/max_precision.h"
#include "utils/include/definitions.h"

namespace feasst {

/// Used to print recursively below, such as with a pair or vector
std::string feasst_str(const double& value,
  const bool max_precision = false);

std::string feasst_str(const int& value,
  const bool max_precision = false);

std::string feasst_str(const std::string& value,
  const bool max_precision = false);

//template<class T>
//std::string feasst_str(const std::vector<std::vector<T> >& vec,
//  const bool max_precision = false) {
//  std::stringstream ss;
//  for (unsigned int i = 0; i < vec.size(); ++i) {
//    ss << feasst_str(vec[i], max_precision) << std::endl;
//  }
//  return ss.str();
//}
template<class T>
std::string feasst_str(const std::deque<T>& deq,
  const bool max_precision = false) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  for (unsigned int i = 0; i < deq.size(); ++i) {
    ss << feasst_str(deq[i], max_precision) << ",";
  }
  return ss.str();
}

/// Return string representation of vector
std::string feasst_str(const std::vector<int>& vec,
  const bool max_precision = false);

template<class T1, class T2>
std::string feasst_str(const std::pair<T1, T2>& pair,
  const bool max_precision = false) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  ss << "<" << feasst_str(pair.first, max_precision) << ","
     << feasst_str(pair.second, max_precision) << ">";
  return ss.str();
}

/// Return string representation of vector
template<class T>
std::string feasst_str(const std::vector<T>& vec,
  const bool max_precision = false) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  for (int i = 0; i < static_cast<int>(vec.size()); ++i) {
    ss << feasst_str(vec[i], max_precision);
    if (i != static_cast<int>(vec.size()-1)) ss << ",";
  }
  return ss.str();
}

/// Print a std::map of a pair of strings in human readable format.
std::string str(const std::map<std::string, std::string>& mp);

/// Split a string into a vector of strings via given delimitor.
std::vector<std::string> split(const std::string& str_to_split,
  const char delimitor = ' ');

/// Return phrase with all characters up to the last specialchr removed.
std::string trim(const char* specialchr, const char* phrase,
  /** If 1, remove characters from the left. Otherwise, remove characters
   *  from the right.*/
  int from_left = 1);

/// Same as above except for string phrase.
std::string trim(const char* specialchr, std::string phrase, int from_left = 1);

/// Convert to string with maximum precision
template <typename T>
std::string str(const T a_value) {
  std::ostringstream out;
  out << MAX_PRECISION << a_value;
  return out.str();
}

/// Return the number of spaces in string
int num_spaces(const std::string str);

/// Return true if substring is found inside of string.
bool is_found_in(const std::string& str, const std::string& substr);

/// Replace the first substring "from" in "str" to "to". Return true if replaced.
/// https://stackoverflow.com/questions/3418231/replace-part-of-a-string-with-another-string
bool replace(const std::string& from, const std::string& to, std::string * str);

/// Same as above, but replace every occurrence of "from".
bool replace_all(const std::string& from, const std::string& to,
  std::string * str);

/// Convert a string to an integer.
/// The entire string must be an integer (e.g., 12abc or 1,000 are errors), but
/// surrounding whitespace is ignored.
int str_to_int(const std::string& str,
  /// Return a FATAL error if impossible. Otherwise, return -1.
  const bool fatal = true);

/// Same as above, but for a 64-bit integer.
int64_t str_to_int64(const std::string& str,
  /// Return a FATAL error if impossible. Otherwise, return -1.
  const bool fatal = true);

/// Convert a string to a double.
/// The entire string must be a number (e.g., 1.5abc or 1,000 are errors), but
/// surrounding whitespace is ignored.
double str_to_double(const std::string& str);

/// Convert a string to a boolean.
bool str_to_bool(const std::string& str);

/// Print an integer with the maximum number of digits as given largest integer.
std::string sized_int_to_str(const int num, const int largest_num);

}  // namespace feasst

#endif  // FEASST_UTILS_IO_H_
