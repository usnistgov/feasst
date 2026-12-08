#ifndef FEASST_MATH_RECURSIVE_TABLE_H_
#define FEASST_MATH_RECURSIVE_TABLE_H_

#include <map>
#include <memory>
#include <string>
#include <vector>
#include "math/include/table.h"

namespace feasst {

typedef std::map<std::string, std::string> argtype;

class RTable : virtual public Table {
 public:
  RTable() {}
  virtual void insert(const std::vector<int>& bins, const RTable& nested) = 0;
  virtual void serialize(std::ostream& ostr) const = 0;
  virtual ~RTable() {}
};

/**
  One-dimensional nested table.

  The bounds within a nested table are repeated, so it is inefficient if nested
  tables are small.
 */
class RecursiveTable1D : public Table1D, public RTable {
 public:
  /**
    args:
    - Table1D arguments.
   */
  explicit RecursiveTable1D(argtype args = argtype());
  explicit RecursiveTable1D(argtype *args);

  /// Insert a nested table.
  void insert(const int bin, const RTable& nested);

  /// Insert a nested table.
  void insert(const std::vector<int>& bins, const RTable& nested) override;

  /// Return the fraction (0 to 1) of table that is nested.
  double percent_nested() const;

  double linear_interpolation(const double value0) const override;
  double linear_interpolation(const std::vector<double>& values) const override;
  double forward_difference_interpolation(const double value0) const override;
  void forward_difference_interpolation(const double * values,
    const int num_values, double * results) const override;

  /// Combine independently-generated tables into one (from parallel build).
  RecursiveTable1D combine(const std::vector<const RecursiveTable1D *>& tables) const;

  /// Add the index-th parallel table (base and recursive elements).
  void add_rparallel(const RecursiveTable1D& table, const int proc,
    const int num_procs);

  /// Return true if equal to the given table.
  bool is_equal(const RecursiveTable1D& table) const;

  void serialize(std::ostream& ostr) const override;
  explicit RecursiveTable1D(std::istream& istr);
  virtual ~RecursiveTable1D();

 private:
  std::vector<std::shared_ptr<RecursiveTable1D> > nested_;
  //std::vector<std::unique_ptr<RecursiveTable1D> > nested_;
};

/**
  Two-dimensional nested table.
 */
class RecursiveTable2D : public Table2D, public RTable {
 public:
  /**
    args:
    - Table2D arguments.
   */
  explicit RecursiveTable2D(argtype args = argtype());
  explicit RecursiveTable2D(argtype *args);

  // Insert a nested table.
  void insert(const int bin0, const int bin1, const RTable& nested);

  /// Insert a nested table.
  void insert(const std::vector<int>& bins, const RTable& nested) override;

  double linear_interpolation(const double value0,
                              const double value1) const override;
  double linear_interpolation(const std::vector<double>& values) const override;

  /// Combine independently-generated tables into one (from parallel build).
  RecursiveTable2D combine(const std::vector<const RecursiveTable2D *>& tables) const;

  /// Add the index-th parallel table (base and recursive elements).
  void add_rparallel(const RecursiveTable2D& table, const int proc,
    const int num_procs);

  /// Return the total number of data points.
  int num_data() const;

  /// Return the fraction (0 to 1) of table that is nested.
  double percent_nested() const;

  /// Return true if equal to the given table.
  bool is_equal(const RecursiveTable2D& table) const;

  void serialize(std::ostream& ostr) const override;
  explicit RecursiveTable2D(std::istream& istr);
  virtual ~RecursiveTable2D();

 private:
  std::vector<std::vector<std::shared_ptr<RecursiveTable2D> > > nested_;
};

/**
  Three-dimensional nested table.
 */
class RecursiveTable3D : public Table3D, public RTable {
 public:
  /**
    args:
    - Table3D arguments.
   */
  explicit RecursiveTable3D(argtype args = argtype());
  explicit RecursiveTable3D(argtype *args);

  // Insert a nested table.
  void insert(const int bin0, const int bin1, const int bin2,
    const RTable& nested);

  /// Insert a nested table.
  void insert(const std::vector<int>& bins, const RTable& nested) override;

  /// Return the fraction (0 to 1) of table that is nested.
  double percent_nested() const;

  double linear_interpolation(const double value0, const double value1,
    const double value2) const override;
  double linear_interpolation(const std::vector<double>& values) const override;

  /// Combine independently-generated tables into one (from parallel build).
  RecursiveTable3D combine(const std::vector<const RecursiveTable3D *>& tables) const;

  /// Add the index-th parallel table (base and recursive elements).
  void add_rparallel(const RecursiveTable3D& table, const int proc,
    const int num_procs);

  /// Return true if equal to the given table.
  bool is_equal(const RecursiveTable3D& table) const;

  void serialize(std::ostream& ostr) const override;
  explicit RecursiveTable3D(std::istream& istr);
  virtual ~RecursiveTable3D();

 private:
  std::vector<std::vector<std::vector<std::shared_ptr<RecursiveTable3D> > > > nested_;
};

/**
  Five-dimensional nested table.
 */
class RecursiveTable5D : public Table5D, public RTable {
 public:
  /**
    args:
    - Table5D arguments.
   */
  explicit RecursiveTable5D(argtype args = argtype());
  explicit RecursiveTable5D(argtype *args);

  // Insert a nested table.
  void insert(const int bin0, const int bin1, const int bin2, const int bin3,
    const int bin4, const RTable& nested);

  /// Insert a nested table.
  void insert(const std::vector<int>& bins, const RTable& nested) override;

  /// Return the fraction (0 to 1) of table that is nested.
  double percent_nested() const;

  double linear_interpolation(const double value0, const double value1,
    const double value2, const double value3,
    const double value4) const override;
  double linear_interpolation(const std::vector<double>& values) const override;

  /// Combine independently-generated tables into one (from parallel build).
  RecursiveTable5D combine(const std::vector<const RecursiveTable5D *>& tables) const;

  /// Add the index-th parallel table (base and recursive elements).
  void add_rparallel(const RecursiveTable5D& table, const int proc,
    const int num_procs);

  /// Read-only access to nested tables.
  const RecursiveTable5D& nested(const std::vector<int>& bins);

  /// Return true if equal to the given table.
  bool is_equal(const RecursiveTable5D& table) const;

  void serialize(std::ostream& ostr) const override;
  explicit RecursiveTable5D(std::istream& istr);
  virtual ~RecursiveTable5D();

 private:
  std::vector<std::vector<std::vector<std::vector<std::vector<std::shared_ptr<RecursiveTable5D> > > > > > nested_;
};

/**
  Six-dimensional nested table.
 */
class RecursiveTable6D : public Table6D, public RTable {
 public:
  /**
    args:
    - Table6D arguments.
   */
  explicit RecursiveTable6D(argtype args = argtype());
  explicit RecursiveTable6D(argtype *args);

  // Insert a nested table.
  void insert(const int bin0, const int bin1, const int bin2, const int bin3,
    const int bin4, const int bin5, const RTable& nested);

  /// Insert a nested table.
  void insert(const std::vector<int>& bins, const RTable& nested) override;

  /// Return the fraction (0 to 1) of table that is nested.
  double percent_nested() const;

  double linear_interpolation(const double value0, const double value1,
    const double value2, const double value3,
    const double value4, const double value5) const override;
  double linear_interpolation(const std::vector<double>& values) const override;

  /// Combine independently-generated tables into one (from parallel build).
  RecursiveTable6D combine(const std::vector<const RecursiveTable6D *>& tables) const;

  /// Add the index-th parallel table (base and recursive elements).
  void add_rparallel(const RecursiveTable6D& table, const int proc,
    const int num_procs);

  /// Return true if equal to the given table.
  bool is_equal(const RecursiveTable6D& table) const;

  void serialize(std::ostream& ostr) const override;
  explicit RecursiveTable6D(std::istream& istr);
  virtual ~RecursiveTable6D();

 private:
  std::vector<std::vector<std::vector<std::vector<std::vector<std::vector<std::shared_ptr<RecursiveTable6D> > > > > > > nested_;
};

}  // namespace feasst

#endif  // FEASST_MATH_RECURSIVE_TABLE_H_
