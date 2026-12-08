
#ifndef FEASST_UTILS_PROGRESS_REPORT_H_
#define FEASST_UTILS_PROGRESS_REPORT_H_

#include <map>
#include <memory>
#include <string>

namespace feasst {

typedef std::map<std::string, std::string> argtype;

/**
  Periodically report on the progress of long tasks and estimate remaining
  time to completion.
 */
class ProgressReport {
 public:
  /**
    args:
    - num: number of iterations (default: 1).
    - percent_per_write: report every time this much progress is made, given as
      a fraction from 0 to 1 (default: 1e-5, e.g., 0.001%).
    - double_percent_per_write: if 1, double the percent per write each write.
      Else if not 1, do not double, and percent_per_write must be >= 0.0001
      (default: 1).
    - max_percent_per_write: set a maximum to the percent per write, given as a
      fraction from 0 to 1 (default: 0.1, e.g., 10%).
    - file_name: append report to this file. If empty, cout (default: empty).
    - task: description of task to output to user (default: empty).
   */
  explicit ProgressReport(argtype args = argtype());

  /// Set the number of iterations to completion.
  void set_num(const int num) { num_ = num; }

  /// Reset the progress report.
  void reset(const std::string task = "");

  /// Return the current progress as a fraction from 0 to 1.
  double percent() const;

  /// Check on progress every iteration.
  void check();

  /// Write the report.
  void write();

  /// Serialize object.
  void serialize(std::ostream& ostr) const;

  /// Deserialize object.
  explicit ProgressReport(std::istream& istr);

 private:
  int num_;
  int current_;
  double percent_per_write_;
  double last_percent_ = 0.;
  std::string file_name_;
  double starting_hours_;
  double factor_ = 1.;
  int double_percent_per_write_;
  double max_percent_per_write_;
  std::string task_;
};

inline std::shared_ptr<ProgressReport> MakeProgressReport(
    argtype args = argtype()) {
  return std::make_shared<ProgressReport>(args);
}

}  // namespace feasst

#endif  // FEASST_UTILS_PROGRESS_REPORT_H_
