#include <cstdlib>
#include <string>
#include <sys/stat.h>
#ifdef FEASST_PIP_
  #include <dlfcn.h>
  #include <glob.h>
  #include <climits>
  #include <unistd.h>
  #ifdef __APPLE__
    #include <mach-o/dyld.h>
  #endif
#endif  // FEASST_PIP_
#include "utils/include/definitions.h"

namespace feasst {

#ifdef FEASST_PIP_
namespace {

bool is_dir_(const std::string& path) {
  struct stat info;
  return stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
}

std::string parent_(const std::string& path) {
  return path.substr(0, path.find_last_of('/'));
}

// Return the path of the running executable, or empty.
std::string executable_() {
  #ifdef __APPLE__
    char buf[PATH_MAX];
    uint32_t size = sizeof(buf);
    if (_NSGetExecutablePath(buf, &size) == 0) return std::string(buf);
  #else
    char buf[PATH_MAX];
    const ssize_t len = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (len > 0) return std::string(buf, len);
  #endif
  return std::string();
}

// The package data next to a binary in site-packages/feasst (e.g., _core),
// or under the prefix of a binary in bin (e.g., the feasst executable).
// Only absolute paths, so that a data directory in the working directory
// is never used by mistake.
std::string package_data_(const std::string& binary) {
  if (binary.empty() || binary[0] != '/') return std::string();
  const std::string dir = parent_(binary);
  if (is_dir_(dir + "/data/particle")) return dir + "/data";
  for (const char * packages : {"site-packages", "dist-packages"}) {
    const std::string pattern = dir + "/../lib/python*/" + packages + "/feasst/data";
    glob_t found;
    std::string match;
    if (glob(pattern.c_str(), 0, NULL, &found) == 0 && found.gl_pathc > 0) {
      match = found.gl_pathv[0];
    }
    globfree(&found);
    if (!match.empty()) return match;
  }
  return std::string();
}

}  // namespace
#endif  // FEASST_PIP_

std::string find_install_dir() {
  const char * env = std::getenv("FEASST_DIR");
  if (env && *env) return std::string(env);
  #ifdef FEASST_PIP_
    // dladdr gives the shared object (e.g., _core) that holds this function.
    // For the executable, it may give argv[0], so also ask the system.
    Dl_info info;
    if (dladdr(reinterpret_cast<void *>(&find_install_dir), &info) != 0 &&
        info.dli_fname) {
      const std::string data = package_data_(info.dli_fname);
      if (!data.empty()) return data;
    }
    const std::string data = package_data_(executable_());
    if (!data.empty()) return data;
  #endif  // FEASST_PIP_
  // only this file gets FEASST_DIR_, so that the other objects are the same
  // for each python version (ccache)
  return std::string(FEASST_DIR_);
}

const std::string& install_dir() {
  static const std::string dir = find_install_dir();
  return dir;
}

}  // namespace feasst
