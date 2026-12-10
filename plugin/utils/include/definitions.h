
#ifndef FEASST_UTILS_DEFINITIONS_H_
#define FEASST_UTILS_DEFINITIONS_H_

#include <string>

namespace feasst {

/**
  Return the feasst install directory, which replaces a leading "/feasst" in
  arguments (e.g., particle files). In order:
  the FEASST_DIR environment variable, if set;
  for a pip install, the data directory of the installed python package, found
  next to the binary that holds this function;
  otherwise the directory given to the compiler (source or site-packages).
  The result is found once and then reused.
 */
const std::string& install_dir();

/// Return the feasst install directory as in install_dir(), without reuse.
std::string find_install_dir();

/// Return the feasst version as a string literal.
constexpr const char * FEASST_VERSION = FEASST_VERSION_;

constexpr int VERBOSE_LEVEL = FEASST_VERBOSE_LEVEL_;

}  // namespace feasst

#endif  // FEASST_UTILS_DEFINITIONS_H_
