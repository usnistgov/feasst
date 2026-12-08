#include <cmath>
#include <iterator>
#include <algorithm>
#include <limits>
#include "utils/include/io.h"
#include "utils/include/debug.h"
#include "utils/include/definitions.h"

namespace feasst {

std::string feasst_str(const double& value, const bool max_precision) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  ss << value;
  return ss.str();
}

std::string feasst_str(const int& value, const bool max_precision) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  ss << value;
  return ss.str();
}

std::string feasst_str(const std::string& value, const bool max_precision) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  ss << value;
  return ss.str();
}

std::string feasst_str(const std::vector<int>& vec,
  const bool max_precision) {
  std::stringstream ss;
  if (max_precision) ss << MAX_PRECISION;
  for (int i = 0; i < static_cast<int>(vec.size()); ++i) {
    ss << feasst_str(vec[i], max_precision);
    if (i != static_cast<int>(vec.size()-1)) ss << ",";
  }
  return ss.str();
}

std::vector<std::string> split(const std::string& str_to_split,
    const char delimitor) {
  std::vector<std::string> values;
  std::stringstream ss(str_to_split);
  while (ss.good()) {
    std::string substr;
    std::getline(ss, substr, delimitor);
    if (!substr.empty()) values.push_back(substr);
  }
  return values;
}

std::string trim(const char* specialchr, const char* phrase, int from_left) {
  std::string fs(phrase);

  // find position of last spchr
  std::string spchr(specialchr);
  std::size_t found = fs.find(spchr);
  std::size_t foundprev = 0;
  while (found != std::string::npos) {
    foundprev = found;
    found = fs.find(spchr, found + 1);
  }

  // erase all characters up to spchr
  if (static_cast<int>(foundprev) != 0) {
    if (from_left == 1) {
      fs.erase(fs.begin(), fs.begin() + foundprev + spchr.size());
    } else {
      fs.erase(fs.begin() + foundprev + spchr.size(), fs.end());
    }
  }

  return fs;
}
std::string trim(const char* specialchr, std::string phrase, int from_left) {
  return trim(specialchr, phrase.c_str(), from_left);
}

int num_spaces(const std::string str) {
  return std::count(str.begin(), str.end(), ' ');
}

std::string str(const std::map<std::string, std::string>& mp) {
  std::stringstream ss;
  //for (int index = 0; index < static_cast<int>(mp.size()); ++index) {
  //  const std::pair<std::string, std::string>& pair = mp[index];
  //for (auto const& pair : mp) {
  for (auto it = mp.begin(); it != mp.end(); ++it) {
    ss << it->first << "=" << it->second;
    auto next_it = it;
    ++next_it;
    if (next_it != mp.end()) {
      ss << " ";
    }
  }
  return ss.str();
}

bool is_found_in(const std::string& str, const std::string& substr) {
  if (str.find(substr) != std::string::npos) return true;
  return false;
}

int str_to_int(const std::string& str, const bool fatal) {
  const int64_t val64 = str_to_int64(str, fatal);
  if (val64 > std::numeric_limits<int>::max() ||
      val64 < std::numeric_limits<int>::min()) {
    if (fatal) {
      FATAL(str << " was expected to be within int range.");
    } else {
      return -1;
    }
  }
  return static_cast<int>(val64);
}

// Return true if the entire string is a number, ignoring surrounding whitespace.
static bool parse_double_(const std::string& str, double * value) {
  std::stringstream ss(str);
  ss >> *value;
  if (ss.fail()) return false;
  ss >> std::ws;
  return ss.eof();
}

// Return true if the entire string is an integer, ignoring surrounding
// whitespace. Integers may also be given as, for example, 1e6 or 5.0.
static bool parse_int64_(const std::string& str, int64_t * value) {
  double dble;
  if (!parse_double_(str, &dble)) return false;
  if (str.find_first_of(".eE") == std::string::npos) {
    try {
      *value = std::stoll(str);
    } catch (...) {
      return false;
    }
    return true;
  }
  const double max = std::pow(2., 63);
  if (dble < -max || dble >= max) return false;
  *value = static_cast<int64_t>(dble);
  return std::abs(dble - static_cast<double>(*value)) < 1e-14;
}

int64_t str_to_int64(const std::string& str, const bool fatal) {
  int64_t value;
  if (!parse_int64_(str, &value)) {
    if (fatal) {
      FATAL(str << " was expected to be an integer.");
    }
    return -1;
  }
  return value;
}

bool str_to_bool(const std::string& str) {
  std::stringstream errmsg;
  errmsg << str << " was expected to be a boolean";
  if (str == "true" || str == "True") {
    return true;
  } else if (str == "false" || str == "False") {
    return false;
  } else if (str == "1") {
    return true;
  } else if (str == "0") {
    return false;
  } else {
    ASSERT(0, errmsg.str());
  }
  return -1;
}

double str_to_double(const std::string& str) {
  DEBUG("str " << str);
  double double_value = -1;
  const bool is_number = parse_double_(str, &double_value);
  DEBUG("double_value " << MAX_PRECISION << double_value);
  if (!is_number) {
    FATAL("given(" << str <<
          ") but was expected to be a double precision number.");
  }
  return double_value;
}

bool replace(const std::string& from, const std::string& to,
    std::string * str) {
  size_t start_pos = str->find(from);
  if (start_pos == std::string::npos) {
    return false;
  }
  str->replace(start_pos, from.length(), to);
  return true;
}

bool replace_all(const std::string& from, const std::string& to,
    std::string * str) {
  if (from.empty()) return false;
  bool replaced = false;
  size_t pos = str->find(from);
  while (pos != std::string::npos) {
    str->replace(pos, from.length(), to);
    replaced = true;
    // skip the replacement, in case "to" contains "from".
    pos = str->find(from, pos + to.length());
  }
  return replaced;
}

std::string sized_int_to_str(const int num, const int largest_num) {
  const int num_digits = static_cast<int>(std::log10(largest_num) + 1);
  std::ostringstream os;
  os << std::setfill('0') << std::setw(num_digits) << num;
  return os.str();
}

}  // namespace feasst
