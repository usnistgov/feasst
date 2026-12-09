#include "utils/include/io.h"
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/debug.h"
#include "netcdf/include/movie_netcdf.h"

namespace feasst {

FEASST_MAPPER(MovieNETCDF,);

static MapMovieNETCDF mapper_ = MapMovieNETCDF();

MovieNETCDF::MovieNETCDF(argtype * args)
: AnalyzeWriteOnly(args),
  xyz_(file_parse_(args)) {
  set_append();
}
MovieNETCDF::MovieNETCDF(argtype args) : MovieNETCDF(&args) {
  feasst_check_all_used(args);
}

void MovieNETCDF::initialize(Criteria * criteria,
  Analyze::initialize(mc);
    System * system,
    TrialFactory * trial_factory) {
  const std::string name = file_name(*criteria);
  ASSERT(!name.empty(), "file name required. Did you forget to " <<
    "Analyze::set_file_name()?");
  xyz_->initialize(system->configuration());
  // write xyz
  if (state() == criteria->state()) {
    xyz_->write(system->configuration());
  }
}

std::string MovieNETCDF::write(const Criteria& criteria,
    const System& system,
    const TrialFactory& trial_factory) {
  // ensure the following order matches the header from initialization.
  xyz_->write(system.configuration());
  //xyz_.write(file_name(criteria), system.configuration());
  return std::string("");
}

void MovieNETCDF::serialize(std::ostream& ostr) const {
  Stepper::serialize(ostr);
  feasst_serialize_version(7698, ostr);
  //feasst_serialize_fstobj(xyz_, ostr);
}

MovieNETCDF::MovieNETCDF(std::istream& istr) : AnalyzeWriteOnly(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version == 7698, "version mismatch:" << version);
  //feasst_deserialize_fstobj(&xyz_, istr);
}

}  // namespace feasst
