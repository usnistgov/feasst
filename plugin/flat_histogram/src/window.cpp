#include <vector>
#include <cmath>
#include "utils/include/io.h"
#include "utils/include/debug.h"
#include "utils/include/arguments.h"
#include "math/include/utils_math.h"
#include "flat_histogram/include/window.h"
#include "threads/include/thread_omp.h"

namespace feasst {

Window::Window(argtype args) : Window(&args) {
  feasst_check_all_used(args);
}
Window::Window(argtype * args) {
  rename_deprecated("Window", "minimum", "min", args);
  rename_deprecated("Window", "maximum", "max", args);
  minimum_ = integer("min", args, 0);
  max_value__ = dble("max", args, -1);
  maximum_ = feasst::round(max_value__);
  num_ = integer("num", args, -1);
  DEBUG(num_ << " " << maximum_ << " " << minimum_);
  ASSERT(num_ <= maximum_ - minimum_ + 1,
    "The number of windows: " << num_ << " is more than the macrostate range. "
    << "max: " << maximum_ << " min: " << minimum_);
  min_size_ = integer("min_size", args, 1);
  if (boolean("num_from_omp", args, false)) {
    ASSERT(num_ == -1, "cannot use both num and num_from_omp args");
    num_ = ThreadOMP().num();
  }
  overlap_ = integer("overlap", args, 1);
  ASSERT(overlap_ >= 0, "overlap: " << overlap_ << " must be >= 0");
}

//int Window::num() const {
//  ASSERT(num_ > 0, "num: " << num_ << " must be > 0");
//  return num_;
//}

std::vector<std::vector<int> > Window::boundaries() const {
  ASSERT(maximum() > minimum(),
    "maximum " << maximum() << " > minimum: " << minimum());
  std::vector<double> seg = segment();
  std::vector<std::vector<int> > windows(num(), std::vector<int>(2, 0.));
  for (int index = 0; index < num(); ++index) {
    if (index == 0) {
      windows[index][0] = minimum();
    } else {
      windows[index][0] = round(seg[index] - overlap() + 1);
    }
    windows[index][1] = round(seg[index + 1]);
  }

  // check that windows are large enough.
  for (const std::vector<int>& win : windows) {
    const int size = win[1] - win[0] + 1;
    ASSERT(size >= min_size_, "size: " << size << " < min: " << min_size_);
  }
  if (overlap() > 0) {
    for (const std::vector<int>& win : windows) {
      int max_overlap = overlap() - 1;
      if (win[0] != minimum()) {
        max_overlap *= 2;
      }
      ASSERT(win[1] - win[0] > max_overlap,
        "Windows are assumed to only overlap with the nearest neighbor, " <<
        "but the chosen settings have windows from two or more away " <<
        "overlapping as well. " <<
        "Try changing the input arguments, such as decreasing num, " <<
        "increasing maximum, decreasing minimum, or decreasing overlap. " <<
        "First window of issue: " << feasst_str(win));
    }
  }
  return windows;
}

std::vector<double> Window::parse_mins_(const std::string& class_name,
                                        argtype * args) {
  std::vector<double> mins;
  if (used("mins", *args)) {
    for (const std::string& value : split(str("mins", args), ',')) {
      mins.push_back(str_to_double(value));
    }
  }
  int index = 0;
  std::string key = "min0";
  if (used(key, *args)) {
    ASSERT(mins.empty(), class_name << ": use mins or min[i], not both");
    WARN("Deprecated " << class_name << "::min[i]->mins (comma-separated)");
  }
  while (used(key, *args)) {
    mins.push_back(dble(key, args));
    ++index;
    key = "min" + feasst::str(index);
  }
  return mins;
}

}  // namespace feasst
