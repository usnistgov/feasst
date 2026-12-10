#include <cmath>
#include <cstdint>
#include <fstream>
#include "utils/include/arguments.h"
#include "utils/include/debug.h"
#include "utils/include/utils.h"
#include "utils/include/serialize.h"
#include "utils/include/io.h"
#include "math/include/constants.h"
#include "math/include/formula.h"
#include "math/include/accumulator.h"

namespace feasst {

Accumulator::Accumulator(argtype * args) {
  max_block_operations_ = integer("max_block_operations", args, 6);
  set_moments_(integer("num_moments", args, 5));
  block_file_ = feasst::str("block_file", args, "");
  reset();
}

Accumulator::Accumulator(argtype args) : Accumulator(&args) {
  feasst_check_all_used(args);
}
Accumulator::~Accumulator() {}

void Accumulator::accumulate(double value) {
  last_value_ = value;
  long double valmo = 1.;
  for (int mo = 0; mo < static_cast<int>(val_moment_.size()); ++mo) {
    val_moment_[mo] += valmo;
    valmo *= value;
  }
  if (max_ < value) max_ = value;
  if (min_ > value) min_ = value;

  // check if its time to make a new block size
  if (max_block_operations_ > 0) {
    // num_values and block sizes are exact integers.
    const int64_t num = static_cast<int64_t>(num_values());
    const double new_block_size = block_power_*block_size_.back();
    DEBUG("new_block_size " << new_block_size);
    if (num % static_cast<int64_t>(new_block_size) == 0) {
      long double previous_sum;
      if (num_moments() > 1) {
        previous_sum = sum() - value;
      } else {
        // without the sum, use the only complete and incomplete largest blocks.
        previous_sum = blocks_.back()[0]*block_size_.back() + sum_block_.back();
      }
      block_size_.erase(block_size_.begin());
      block_size_.push_back(new_block_size);
      sum_block_.erase(sum_block_.begin());
      // exclude the current value, which is added to all blocks below.
      sum_block_.push_back(previous_sum);
      block_averages_.erase(block_averages_.begin());
      block_averages_.push_back(MakeAccumulator({{"max_block_operations", "0"},
        {"num_moments", feasst::str(num_moments())}}));
      blocks_.erase(blocks_.begin());
      blocks_.push_back(std::vector<double>());
    }

    // accumulate block averages
    for (int bop = 0; bop < max_block_operations_; ++bop) {
      DEBUG("bop " << bop << " size " << block_size_[bop]);
      sum_block_[bop] += value;
      if (num % static_cast<int64_t>(block_size_[bop]) == 0) {
        ASSERT(block_averages_[bop], "er");
        const double new_av = sum_block_[bop]/block_size_[bop];
        block_averages_[bop]->accumulate(new_av);
        blocks_[bop].push_back(new_av);
        sum_block_[bop] = 0.0L;
      }
    }
    if (!block_file_.empty()) {
      std::ofstream file(block_file_, std::ofstream::app);
      file << "op,size,std,stdofstd" << std::endl;
      for (int op = 0; op < max_block_operations(); ++op) {
        file << op << "," << block_size()[op] << "," << block_stdev(op, 10) << "," << block_std_of_std(op) << std::endl;
      }
    }
  }
}

void Accumulator::reset() {
  max_ = -NEAR_INFINITY;
  min_ = NEAR_INFINITY;
  for (long double& mom : val_moment_) {
    mom = 0.0L;
  }
  if (static_cast<int>(block_averages_.size()) > 0) {
    block_averages_.clear();
    block_size_.clear();
    blocks_.clear();
  }
  block_averages_.resize(max_block_operations_);
  block_size_.resize(max_block_operations_);
  blocks_.resize(max_block_operations_);
  sum_block_.assign(max_block_operations_, 0.0L);
  for (int bop = 0; bop < max_block_operations_; ++bop) {
    block_size_[bop] = std::pow(block_power_, bop);
    block_averages_[bop] = MakeAccumulator({{"max_block_operations", "0"},
      {"num_moments", feasst::str(num_moments())}});
    blocks_[bop].clear();
  }
}

double Accumulator::average() const {
  ASSERT(num_moments() > 1, "num_moments:" << num_moments() <<
    " should be greater than 1 to obtain an average value.");
  double av = 0;
  if (num_values() > 0) {
    av = static_cast<double>(sum()/num_values());
  }
  return av;
}

double Accumulator::stdev() const {
  ASSERT(num_moments() > 2, "num_moments:" << num_moments() <<
    " should be greater than 2 to obtain a standard deviation.");
  double stdev = 0;
  if (num_values() > 1) {
    // avoid loss of precision when the average is much larger than the stdev.
    const long double av = sum()/num_values();
    const long double fluct = sum_of_squared()/num_values() - av*av;
    if (fluct > 0.) {
      stdev = std::sqrt(fluct*num_values()/(num_values() - 1));
    }
  }
  return stdev;
}

double Accumulator::block_stdev(const int num_op, const int min_blocks) const {
  double std = 0.;
  if (num_op == -1) {
    for (std::shared_ptr<Accumulator> acc : block_averages()) {
      if (acc->num_values() > min_blocks) {
        const double acc_std = acc->stdev_of_av();
        if (acc_std > std) {
          std = acc_std;
        }
      }
    }
  } else {
    if (block_averages_[num_op] != NULL) {
      if (block_averages_[num_op]->num_values() > 1) {
        std =  block_averages_[num_op]->std()/
               std::sqrt(block_averages_[num_op]->num_values());
      }
    }
  }
  return std;
}

double Accumulator::stdev_of_av() const {
  return std()/std::sqrt(num_values());
}

void Accumulator::set_moments_(const int num_moments) {
  ASSERT(num_moments > 0, "num_moments: " << num_moments << " >0");
  val_moment_.resize(num_moments);
}

std::string Accumulator::status_header() const {
  std::stringstream ss;
  ss << "average,stdev,block_stdev,min,max,";
  for (int i = 0; i < static_cast<int>(val_moment_.size()); ++i) {
    ss << "moment" << i << ",";
  }
  for (int i = 0; i < static_cast<int>(block_averages_.size()); ++i) {
    ss << "block" << i << ",";
  }
  return ss.str();
}

std::string Accumulator::status() const {
  std::stringstream ss;
  ss << MAX_PRECISION << average() << ",";
  ss << stdev() << ",";
  ss << block_stdev() << ",";
  ss << min() << ",";
  ss << max() << ",";
  for (const long double moment : val_moment_) {
    ss << moment << ",";
  }
  for (auto block : block_averages_) {
    ss << block->average() << ",";
  }
  return ss.str();
}

std::string Accumulator::str() const {
  std::stringstream ss;
  ss << status_header() << std::endl << status();
  return ss.str();
}

void Accumulator::serialize(std::ostream& ostr) const {
  feasst_serialize_version(8774, ostr);
  feasst_serialize(max_, ostr);
  feasst_serialize(min_, ostr);
  feasst_serialize(val_moment_, ostr);
  feasst_serialize(max_block_operations_, ostr);
  feasst_serialize(block_size_, ostr);
  feasst_serialize(sum_block_, ostr);
  feasst_serialize(blocks_, ostr);
  feasst_serialize(block_averages_, ostr);
  feasst_serialize(last_value_, ostr);
  feasst_serialize(block_file_, ostr);
}

Accumulator::Accumulator(std::istream& istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 8773 && version <= 8774, "unrecognized version: " << version);
  feasst_deserialize(&max_, istr);
  feasst_deserialize(&min_, istr);
  feasst_deserialize(&val_moment_, istr);
  feasst_deserialize(&max_block_operations_, istr);
  feasst_deserialize(&block_size_, istr);
  feasst_deserialize(&sum_block_, istr);
  feasst_deserialize(&blocks_, istr);
  feasst_deserialize(&block_averages_, istr);
  if (version >= 8774) {
    feasst_deserialize(&last_value_, istr);
    feasst_deserialize(&block_file_, istr);
  } else {
    // the last value is unknown.
    last_value_ = std::nan("");
  }
}

double Accumulator::last_value() const {
  ASSERT(num_values() > 0, "no values accumulated");
  return last_value_;
}

bool Accumulator::is_equivalent(const Accumulator& accum,
                                const double t_factor,
                                const int num_op,
                                const bool verbose) const {
  const double diff = accum.average() - average();
  // block_stdev is already the standard deviation of the average.
  const double stdev = std::sqrt(std::pow(accum.block_stdev(num_op), 2) +
                                 std::pow(block_stdev(num_op), 2));
  if (std::abs(diff) > t_factor*stdev) {
    if (verbose) {
      INFO(str() << " " << accum.str() << std::endl <<
        "diff: " << diff << std::endl <<
        "stdev: " << stdev << std::endl <<
        "t_factor: " << t_factor << std::endl);
    }
    return false;
  }
  return true;
}

double Accumulator::central_moment(const int n) {
  DEBUG(val_moment_.size());
  ASSERT(num_moments() > n, "number of moments: " << num_moments()
    << " must be > n: " << n);
  const double v = num_values();
  if (n == 2) {
    return moment(2)/v - std::pow(moment(1)/v, 2);
    // return std();
  } else if (n == 3) {
    return moment(3)/v - 3.*moment(1)*moment(2)/v/v +
           2.*std::pow(moment(1)/v, 3);
  } else if (n == 4) {
    return moment(4)/v-4*moment(1)*moment(3)/v/v +
           6*moment(1)*moment(1)*moment(2)/v/v/v - 3*std::pow(moment(1)/v, 4);
  } else {
    FATAL("moment: " << n << " not recognized");
  }
}

double Accumulator::block_std_of_std(const int op) const {
  if (block_averages_[op]) {
    const double num_val = block_averages_[op]->num_values();
    if (num_val > 2) {
      return block_stdev(op)/std::sqrt(2.*(num_val - 1.));
    }
  }
  return 0.;
}

bool Accumulator::is_equal(const Accumulator& acc,
                           const double tolerance) const {
  if (max_ != acc.max_) return false;
  if (min_ != acc.min_) return false;
  if (!feasst::is_equal(val_moment_, acc.val_moment_, tolerance)) return false;
  if (block_power_ != acc.block_power_) return false;
  if (!feasst::is_equal(block_size_, acc.block_size_, tolerance)) return false;
  for (int av = 0; av < static_cast<int>(block_averages_.size()); ++av) {
    if (!block_averages_[av]->is_equal(*acc.block_averages_[av], tolerance)) {
      return false;
    }
  }
  if (!feasst::is_equal(blocks_, acc.blocks_, tolerance)) return false;
  return true;
}

int Accumulator::largest_block_operation(const int min) const {
  for (int op = static_cast<int>(blocks_.size()) - 1; op >= 0; --op) {
    if (static_cast<int>(blocks_[op].size()) >= min) {
      return op;
    }
  }
  return 0;
}

const std::vector<double> Accumulator::largest_blocks(const int min) const {
  return blocks_[largest_block_operation(min)];
}

double Accumulator::block_stdev(const Formula& formula, const int min) const {
  Accumulator avs;
  for (double val : largest_blocks(min)) {
    avs.accumulate(formula.evaluate(val));
  }
  return avs.stdev_of_av();
}

Accumulator::Accumulator(const Accumulator&) = default;
Accumulator& Accumulator::operator=(const Accumulator&) = default;

}  // namespace feasst
