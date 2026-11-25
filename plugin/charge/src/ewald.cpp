#include <algorithm>
#include <cmath>  // isnan, pow
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>
#include "utils/include/arguments.h"
#include "utils/include/serialize.h"
#include "utils/include/utils.h"  // find_in_list
#include "math/include/constants.h"
#include "configuration/include/select.h"
#include "configuration/include/particle_factory.h"
#include "configuration/include/physical_constants.h"
#include "configuration/include/model_params.h"
#include "configuration/include/domain.h"
#include "configuration/include/visit_configuration.h"
#include "system/include/synchronize_data.h"
#include "charge/include/ewald.h"

#if defined(__GNUC__) || defined(__clang__)
  #define FEASST_RESTRICT __restrict__
#elif defined(_MSC_VER)
  #define FEASST_RESTRICT __restrict
#else
  #define FEASST_RESTRICT
#endif

namespace feasst {

namespace {

// Number of integers that describe a row of wave vectors (see wave_rows_).
constexpr int WAVE_ROW = 5;

// Group the wave vectors into rows of consecutive kz with the same kx and ky.
void build_wave_rows(const std::vector<int>& wave_num,
                     std::vector<int> * rows) {
  rows->clear();
  const int num_vectors = static_cast<int>(wave_num.size())/3;
  for (int k = 0; k < num_vectors; ++k) {
    const int kx = wave_num[3*k], ky = wave_num[3*k + 1],
              kz = wave_num[3*k + 2];
    const int last = static_cast<int>(rows->size()) - WAVE_ROW;
    if (last >= 0 && (*rows)[last] == kx && (*rows)[last + 1] == ky &&
        (*rows)[last + 2] + (*rows)[last + 3] == kz) {
      ++(*rows)[last + 3];
    } else {
      rows->insert(rows->end(), {kx, ky, kz, 1, k});
    }
  }
}

// Return the number of wave vectors in the rows.
int num_in_wave_rows(const std::vector<int>& rows) {
  int num = 0;
  for (int row = 0; row < static_cast<int>(rows.size()); row += WAVE_ROW) {
    num += rows[row + 3];
  }
  return num;
}

}  // namespace

FEASST_MAPPER(Ewald,);

Ewald::Ewald(argtype * args) {
  class_name_ = "Ewald";
  if (used("tolerance", *args)) {
    tolerance_ = std::make_shared<double>(dble("tolerance", args));
  }
  if (used("tolerance_num_sites", *args)) {
    tolerance_num_sites_ = std::make_shared<int>(integer("tolerance_num_sites", args));
  }
  if (used("alpha", *args)) {
    alpha_arg_ = std::make_shared<double>(dble("alpha", args));
  }
  if (used("kxmax", *args)) {
    kxmax_arg_ = std::make_shared<int>(integer("kxmax", args));
  }
  if (used("kymax", *args)) {
    kymax_arg_ = std::make_shared<int>(integer("kymax", args));
  }
  if (used("kzmax", *args)) {
    kzmax_arg_ = std::make_shared<int>(integer("kzmax", args));
  }
  if (used("kmax_squared", *args)) {
    kmax_sq_arg_ = std::make_shared<int>(integer("kmax_squared", args));
  }
  data_.get_dble_1D()->resize(9);
  data_.get_dble_2D()->resize(6);
  data_.get_dble_4D()->resize(1);
}
Ewald::Ewald(argtype args) : Ewald(&args) { feasst_check_all_used(args); }

void Ewald::tolerance_to_alpha_ks(const double tolerance,
    const Configuration& config, double * alpha,
    int * kxmax, int * kymax, int * kzmax) {
  const double cutoff = config.model_params().select("cutoff").max();
  int num_sites = config.num_sites();
  if (tolerance_num_sites_) {
    num_sites = *tolerance_num_sites_;
  }
  ASSERT(num_sites > 0, "the number of sites: " << num_sites
    << " must be > 0");

  // determine alpha
  *alpha = std::sqrt(num_sites*cutoff*config.domain().volume());
  *alpha *= tolerance/(2.*sum_squared_charge_(config, num_sites));
  if (*alpha >= 1.) {
    *alpha = (1.35 - 0.15*log(tolerance))/cutoff; // from LAMMPS
  } else {
    *alpha = std::sqrt(-log(*alpha))/cutoff;
  }
  DEBUG("alpha: " << *alpha);
  ASSERT(!std::isnan(*alpha), "alpha is nan");
  *kxmax = estimate_kmax_(*alpha, config, tolerance, 0, num_sites);
  *kymax = estimate_kmax_(*alpha, config, tolerance, 1, num_sites);
  *kzmax = estimate_kmax_(*alpha, config, tolerance, 2, num_sites);
  DEBUG("numkxyz " << *kxmax << " " << *kymax << " " << *kzmax);
}

void Ewald::update_wave_vectors(const Configuration& config,
    const double kmax_squared,
    std::vector<double> * wave_prefactor,
    std::vector<int> * wave_num,
    double* ux, double* uy, double* uz, double* vy, double* vz, double* wz) const {
  wave_prefactor->clear();
  wave_num->clear();
  const Domain& domain = config.domain();
  ASSERT(config.dimension() == 3, "assumes 3D");
  const double lx = domain.side_length(0);
  const double ly = domain.side_length(1);
  const double lz = domain.side_length(2);
  const double xy = domain.xy();
  const double xz = domain.xz();
  const double yz = domain.yz();
  *ux = 2*PI/lx;
  *uy = 2*PI*(-xy)/lx/ly;
  *uz = 2*PI*(xy*yz - ly*xz)/lx/ly/lz;
  *vy = 2*PI/ly;
  *vz = 2*PI*(-yz)/ly/lz;
  *wz = 2*PI/lz;
  const double volume = domain.volume();
  const double alpha = config.model_params().property("alpha");
  DEBUG("kxyzmax " << kxmax_ << " " << kymax_ << " " << kzmax_);
  for (int kx = 0; kx <= kxmax_; ++kx) {
  for (int ky = -kymax_; ky <= kymax_; ++ky) {
  for (int kz = -kzmax_; kz <= kzmax_; ++kz) {
    const double kvecx = kx*(*ux);
    const double kvecy = kx*(*uy) + ky*(*vy);
    const double kvecz = kx*(*uz) + ky*(*vz) + kz*(*wz);
    const double k_sq = kvecx*kvecx + kvecy*kvecy + kvecz*kvecz;
//    if (std::abs(k_sq - kmax_squared) < 1e-8) {
//      FATAL("round off error issues from bad choice of kmax_squared");
//    }
    if ( (k_sq < kmax_squared) && (std::abs(k_sq) > NEAR_ZERO) ) { // allen tildesley, srsw
    //if ( (k_sq <= kmax_squared) && (std::abs(k_sq) > NEAR_ZERO) ) { // gerhard
      double factor = 1.;
      if (kx != 0) factor = 2;
      wave_prefactor->push_back(2.*PI*factor*exp(-k_sq/4./alpha/alpha)/k_sq/volume);
      DEBUG(wave_prefactor->back() << " k2 " << k_sq << " alpha " << alpha << "  vol " << volume);
      DEBUG(2.*PI*factor*exp(-k_sq/4./alpha/alpha));
      DEBUG("kxyz " << kx << " " << ky << " " << kz);
      wave_num->push_back(kx);
      wave_num->push_back(ky);
      wave_num->push_back(kz);
    }
  }}}
  DEBUG("num vectors " << wave_prefactor->size());
  ASSERT(wave_prefactor->size() > 0, "num_vectors: " << wave_prefactor->size());
}

void Ewald::resize_struct_fact_new_(const int num_vectors) {
  struct_fact_real_new_()->resize(num_vectors);
  struct_fact_imag_new_()->resize(num_vectors);
}

void Ewald::update_kmax_squared_(const Configuration& config,
    double * kmax_squared) const {
  if (kmax_sq_arg_ && alpha_arg_) {
    *kmax_squared =
      *kmax_sq_arg_*std::pow(2.*PI/config.domain().min_side_length(), 2);
  } else {
    double gsqxmx = std::pow(2*PI*kxmax_/config.domain().side_length(0), 2);
    double gsqymx = std::pow(2*PI*kymax_/config.domain().side_length(1), 2);
    double gsqzmx = std::pow(2*PI*kzmax_/config.domain().side_length(2), 2);
    DEBUG("gsqxmx " << gsqxmx);
    DEBUG("2pi/lx " << 2*PI/config.domain().side_length(0));
    *kmax_squared = std::max(gsqxmx, gsqymx);
    *kmax_squared = std::max(*kmax_squared, gsqzmx);
  }
  *kmax_squared *= 1. - 1e-7;
  DEBUG("kmax_squared " << *kmax_squared);
}

void Ewald::precompute(Configuration * config, ModelParams * params) {
  VisitModel::precompute(config, params);
  if (kmax_sq_arg_ && alpha_arg_) {
    ASSERT(!kxmax_arg_ && !kymax_arg_ && !kzmax_arg_,
      "kmax_squared argument overrides k[x,y,z]max arguments.");
    ASSERT(config->domain().is_cubic(),
      "Domain must be cubic to set kmax_squared");
    const int kmax_ = static_cast<int>(std::sqrt(*kmax_sq_arg_)) + 1;
    kxmax_ = kmax_;
    kymax_ = kmax_;
    kzmax_ = kmax_;
    config->add_or_set_model_param("alpha", *alpha_arg_);
  } else {
    if (tolerance_) {
      ASSERT(!alpha_arg_ && !kxmax_arg_ && !kymax_arg_ && !kzmax_arg_,
        "tolerance overrides all other arguments");
      double alpha;
      tolerance_to_alpha_ks(*tolerance_, *config, &alpha, &kxmax_, &kymax_, &kzmax_);
      config->add_or_set_model_param("alpha", alpha);
    } else {
      ASSERT(kxmax_arg_ && kymax_arg_ && kzmax_arg_,
        "k[x,y,z]max arguments required if kmax_squared or tolerance not provided");
      kxmax_ = *kxmax_arg_;
      kymax_ = *kymax_arg_;
      kzmax_ = *kzmax_arg_;
      ASSERT(alpha_arg_,
        "if tolerance is not given, then alpha is required");
      config->add_or_set_model_param("alpha", *alpha_arg_);
    }
  }
  num_kx_ = kxmax_ + 1;
  num_ky_ = 2*kymax_ + 1;
  num_kz_ = 2*kzmax_ + 1;
  update_kmax_squared_(*config, kmax_squared_());
  update_wave_vectors(*config, kmax_squared(), wave_prefactor_(), &wave_num_,
                      ux_(), &uy_, &uz_, vy_(), &vz_, wz_());
  build_wave_rows(wave_num_, &wave_rows_);
  struct_fact_real_()->resize(wave_prefactor().size());
  struct_fact_imag_()->resize(wave_prefactor().size());
  resize_struct_fact_new_(wave_prefactor().size());
  std::cout << "# Ewald alpha: " << config->model_params().property("alpha") << std::endl;
  std::cout << "# Ewald kmax_squared " << kmax_squared() << std::endl;
}

void Ewald::resize_eik_(const Configuration& config) {
  int num_p = config.particles().num();
  int extra = num_p - eik().size();
  if (extra > 0) {
    eik_()->resize(eik_()->size() + extra);
    for (int lastp = num_p - extra; lastp < num_p; ++lastp) {
      const int num_sites = config.particles().particle(lastp).num_sites();
      (*eik_())[lastp].resize(num_sites);
      for (int site = 0; site < num_sites; ++site) {
        (*eik_())[lastp][site].resize(2*(num_kx_ + num_ky_ + num_kz_));
      }
    }
  }
}

void Ewald::resize_eik_(
  const std::vector<std::vector<std::vector<double> > >& eik2) {
  int num_p = static_cast<int>(eik2.size());
  int extra = num_p - eik().size();
  if (extra > 0) {
    eik_()->resize(eik_()->size() + extra);
    for (int lastp = num_p - extra; lastp < num_p; ++lastp) {
      const int num_sites = static_cast<int>(eik2[lastp].size());
      (*eik_())[lastp].resize(num_sites);
      for (int site = 0; site < num_sites; ++site) {
        (*eik_())[lastp][site].resize(2*(num_kx_ + num_ky_ + num_kz_));
      }
    }
  }
}

namespace {

// Return true if feasst_deserialize(double) reads back exactly the value
// written by feasst_serialize(double), which writes -0 and subnormals as 0.
bool is_serialized_exactly(const double value) {
  return !std::isnan(value) &&
    (std::abs(value) >= std::numeric_limits<double>::min() ||
     (value == 0. && !std::signbit(value)));
}

}  // namespace

std::vector<int> Ewald::eik_zero_indices_() const {
  const int rx0 = 0;
  const int ry0 = rx0 + kxmax_ + kymax_ + 1;
  const int rz0 = ry0 + kymax_ + kzmax_ + 1;
  const int ix0 = rz0 + kzmax_ + 1;
  const int iy0 = ix0 + kxmax_ + kymax_ + 1;
  const int iz0 = iy0 + kymax_ + kzmax_ + 1;
  return {rx0, ix0, ry0, iy0, rz0, iz0};
}

void Ewald::eik_by_recursion_(const double eikrx1, const double eikix1,
    const double eikry1, const double eikiy1,
    const double eikrz1, const double eikiz1,
    double * eikn) const {
  const std::vector<int> zero = eik_zero_indices_();
  const int eikrx0_index = zero[0];
  const int eikix0_index = zero[1];
  const int eikry0_index = zero[2];
  const int eikiy0_index = zero[3];
  const int eikrz0_index = zero[4];
  const int eikiz0_index = zero[5];
  eikn[eikrx0_index] = 1.;
  eikn[eikix0_index] = 0.;
  eikn[eikry0_index] = 1.;
  eikn[eikiy0_index] = 0.;
  eikn[eikrz0_index] = 1.;
  eikn[eikiz0_index] = 0.;
  eikn[eikrx0_index + 1] = eikrx1;
  eikn[eikix0_index + 1] = eikix1;
  eikn[eikry0_index + 1] = eikry1;
  eikn[eikiy0_index + 1] = eikiy1;
  eikn[eikrz0_index + 1] = eikrz1;
  eikn[eikiz0_index + 1] = eikiz1;
  eikn[eikry0_index - 1] = eikn[eikry0_index + 1];
  eikn[eikiy0_index - 1] = -eikn[eikiy0_index + 1];
  eikn[eikrz0_index - 1] = eikn[eikrz0_index + 1];
  eikn[eikiz0_index - 1] = -eikn[eikiz0_index + 1];
  for (int kx = 2; kx <= kxmax_; ++kx) {
    const double eikr2 = eikn[eikrx0_index + kx - 1]*eikn[eikrx0_index + 1] -
      eikn[eikix0_index + kx - 1]*eikn[eikix0_index + 1];
    eikn[eikrx0_index + kx] = eikr2;
    const double eiki2 = eikn[eikrx0_index + kx - 1]*eikn[eikix0_index + 1] +
      eikn[eikix0_index + kx - 1]*eikn[eikrx0_index + 1];
    eikn[eikix0_index + kx] = eiki2;
  }
  for (int ky = 2; ky <= kymax_; ++ky) {
    const double eikr2 = eikn[eikry0_index + ky - 1]*eikn[eikry0_index + 1] -
      eikn[eikiy0_index + ky - 1]*eikn[eikiy0_index + 1];
    eikn[eikry0_index + ky] = eikr2;
    const double eiki2 = eikn[eikry0_index + ky - 1]*eikn[eikiy0_index + 1] +
      eikn[eikiy0_index + ky - 1]*eikn[eikry0_index + 1];
    eikn[eikiy0_index + ky] = eiki2;
    eikn[eikry0_index - ky] = eikr2;
    eikn[eikiy0_index - ky] = -eiki2;
  }
  for (int kz = 2; kz <= kzmax_; ++kz) {
    const double eikr2 = eikn[eikrz0_index + kz - 1]*eikn[eikrz0_index + 1] -
      eikn[eikiz0_index + kz - 1]*eikn[eikiz0_index + 1];
    eikn[eikrz0_index + kz] = eikr2;
    const double eiki2 = eikn[eikrz0_index + kz - 1]*eikn[eikiz0_index + 1] +
      eikn[eikiz0_index + kz - 1]*eikn[eikrz0_index + 1];
    eikn[eikiz0_index + kz] = eiki2;
    eikn[eikrz0_index - kz] = eikr2;
    eikn[eikiz0_index - kz] = -eiki2;
  }
}

void Ewald::serialize_eik_(
    const std::vector<std::vector<std::vector<double> > >& eik,
    std::ostream& ostr) const {
  // For each site, if the recursion from the eik of kx, ky and kz = 1
  // reproduces all eik exactly (bit by bit), and those six are serialized
  // exactly, store only those six.
  const int num_eik = 2*(num_kx_ + num_ky_ + num_kz_);
  const std::vector<int> zero = eik_zero_indices_();
  std::vector<double> eik_rec(num_eik);
  ostr << eik.size() << " ";
  for (const std::vector<std::vector<double> >& eik_part : eik) {
    ostr << eik_part.size() << " ";
    for (const std::vector<double>& eik_site : eik_part) {
      bool is_rec = static_cast<int>(eik_site.size()) == num_eik &&
                    zero[5] + std::max(1, kzmax_) < num_eik;
      if (is_rec) {
        for (const int index : zero) {
          if (!is_serialized_exactly(eik_site[index + 1])) {
            is_rec = false;
          }
        }
      }
      if (is_rec) {
        eik_by_recursion_(eik_site[zero[0] + 1], eik_site[zero[1] + 1],
                          eik_site[zero[2] + 1], eik_site[zero[3] + 1],
                          eik_site[zero[4] + 1], eik_site[zero[5] + 1],
                          eik_rec.data());
        is_rec = std::memcmp(eik_site.data(), eik_rec.data(),
                             num_eik*sizeof(double)) == 0;
      }
      feasst_serialize(is_rec, ostr);
      if (is_rec) {
        for (const int index : zero) {
          feasst_serialize(eik_site[index + 1], ostr);
        }
      } else {
        feasst_serialize(eik_site, ostr);
      }
    }
  }
}

void Ewald::deserialize_eik_(std::istream& istr,
    std::vector<std::vector<std::vector<double> > > * eik) const {
  const int num_eik = 2*(num_kx_ + num_ky_ + num_kz_);
  int num_part;
  istr >> num_part;
  eik->resize(num_part);
  for (std::vector<std::vector<double> >& eik_part : *eik) {
    int num_site;
    istr >> num_site;
    eik_part.resize(num_site);
    for (std::vector<double>& eik_site : eik_part) {
      bool is_rec;
      feasst_deserialize(&is_rec, istr);
      if (is_rec) {
        std::vector<double> first(6);
        for (double& value : first) {
          feasst_deserialize(&value, istr);
        }
        eik_site.resize(num_eik);
        eik_by_recursion_(first[0], first[1], first[2], first[3], first[4],
                          first[5], eik_site.data());
      } else {
        feasst_deserialize(&eik_site, istr);
      }
    }
  }
}

void Ewald::update_struct_fact_eik(const Select& selection,
    const Configuration&  config,
    const std::vector<double>& wave_prefactor,
    const std::vector<int>& wave_num,
    const double ux, const double uy, const double uz,
    const double vy, const double vz, const double wz,
    std::vector<double> * sf_real,
    std::vector<double> * sf_imag,
    std::vector<std::vector<std::vector<double> > > * eik_new) const {
  ASSERT(charge_index() != -1,
    "The particle does not have charge as a Site Property");
  DEBUG("select " << selection.str());
//  ASSERT(sf_real->size() == struct_fact_real().size(),
//    "While struct_fact_real_ is of size: " << struct_fact_real().size() <<
//    " struct_fact_real is of size: " << sf_real->size());
//  const Domain& domain = config.domain();
//  const double lx = domain.side_length(0);
//  const double ly = domain.side_length(1);
//  const double lz = domain.side_length(2);
//  const double xy = domain.xy();
//  const double xz = domain.xz();
//  const double yz = domain.yz();
//  const double twopilx = 2.*PI/lx,
//               twopily = 2.*PI/ly,
//               twopilz = 2.*PI/lz;
  const int state = selection.trial_state();

  // The rows of wave vectors are stored for wave_num_ and wave_num_new_, and
  // otherwise found here.
  std::vector<int> local_rows;
  const std::vector<int> * rows = NULL;
  if (&wave_num == &wave_num_) {
    rows = &wave_rows_;
  } else if (&wave_num == &wave_num_new_) {
    rows = &wave_rows_new_;
  }
  if (!rows || 3*num_in_wave_rows(*rows) != static_cast<int>(wave_num.size())) {
    build_wave_rows(wave_num, &local_rows);
    rows = &local_rows;
  }
  ASSERT(3*static_cast<int>(wave_prefactor.size()) ==
         static_cast<int>(wave_num.size()), "size mismatch");

  // resize eik_new
  {
    int num_p = selection.num_particles();
    DEBUG("sizing eik_new " << num_p);
    int extra = num_p - eik_new->size();
    if (extra > 0) {
      eik_new->resize(eik_new->size() + extra);
      for (int lastp = num_p - extra; lastp < num_p; ++lastp) {
        const int num_sites = selection.num_sites(lastp);
        (*eik_new)[lastp].resize(num_sites);
        for (int site = 0; site < num_sites; ++site) {
          (*eik_new)[lastp][site].resize(2*(num_kx_ + num_ky_ + num_kz_));
        }
      }
    }

    // check size of sites in each particle
    for (int p = 0; p < num_p; ++p) {
      int num_sites = selection.num_sites(p);
      int extra_s = num_sites - static_cast<int>((*eik_new)[p].size());
      if (extra_s > 0) {
        (*eik_new)[p].resize(num_sites);
        for (int lasts = num_sites - extra_s; lasts < num_sites; ++lasts) {
          (*eik_new)[p][lasts].resize(2*(num_kx_ + num_ky_ + num_kz_));
        }
      }
    }
  }

  for (int select_index = 0;
       select_index < selection.num_particles();
       ++select_index) {
    const int part_index = selection.particle_index(select_index);
    const double struct_sign = sign_(selection, select_index);
    for (int ss_index = 0; ss_index < selection.num_sites(select_index); ++ss_index) {
      const int site_index = selection.site_index(select_index, ss_index);
      const Site& site = config.select_particle(part_index).site(site_index);
      if (site.is_physical()) {
        const int eikrx0_index = 0.;
        const int eikry0_index = eikrx0_index + kxmax_ + kymax_ + 1;//num_kx_ + kmax_;
        const int eikrz0_index = eikry0_index + kymax_ + kzmax_ + 1;//num_ky_;
        const int eikix0_index = eikrz0_index + kzmax_ + 1;//num_kx_ + num_ky_ + num_kz_;
        const int eikiy0_index = eikix0_index + kxmax_ + kymax_ + 1;//num_kx_ + kmax_;
        const int eikiz0_index = eikiy0_index + kymax_ + kzmax_ + 1;//num_ky_;
        TRACE(eikrx0_index << " " << eikry0_index << " " << eikrz0_index << " "
          << eikix0_index << " " << eikiy0_index << " " << eikiz0_index);
        const std::vector<double> * const_eikn;

        // update the eik of the selection
        if (state == 0 || state == 2) {
          const_eikn = const_cast<const std::vector<double>*>(
            &(eik()[part_index][site_index]));
        } else {
          std::vector<double> * eikn = &(*eik_new)[select_index][ss_index];
          const_eikn = const_cast<std::vector<double>*>(eikn);

          // calculate eik of kx, ky and kz = 1 explicitly, the rest by
          // recursion
          const std::vector<double>& pos = config.select_particle(part_index).site(site_index).position().coord();
          const double x = pos[0];
          const double y = pos[1];
          const double z = pos[2];
          //const double udotr = 2.*PI*(x/lx - y*xy/lx/ly + z*(xy*yz/lx/ly/lz - xz/lx/lz));
          const double udotr = ux*x + uy*y + uz*z;
          //const double vdotr = 2.*PI*(y/ly - z*yz/ly/lz);
          const double vdotr = vy*y + vz*z;
          //const double wdotr = 2.*PI*z/lz;
          const double wdotr = wz*z;
          eik_by_recursion_(std::cos(udotr), std::sin(udotr),
                            std::cos(vdotr), std::sin(vdotr),
                            std::cos(wdotr), std::sin(wdotr), eikn->data());
        }

        // compute structure factor
        const int type = site.type();
        const double charge = config.model_params().select(charge_index()).value(type);
        // A site without charge does not contribute.
        if (charge == 0.) {
          continue;
        }
        // For each row of wave vectors with the same kx and ky, the kz are
        // consecutive in eik. The operations for each wave vector are the
        // same as for each wave vector in wave_num.
        const double sign_charge = struct_sign*charge;
        const double * eikn = const_eikn->data();
        double * sfr = sf_real->data();
        double * sfi = sf_imag->data();
        for (int row = 0; row < static_cast<int>(rows->size());
             row += WAVE_ROW) {
          const int kx = (*rows)[row], ky = (*rows)[row + 1];
          const int kz_first = (*rows)[row + 2], num = (*rows)[row + 3];
          const int k_first = (*rows)[row + 4];
          const double eikrx = eikn[eikrx0_index + kx];
          const double eikix = eikn[eikix0_index + kx];
          const double eikry = eikn[eikry0_index + ky];
          const double eikiy = eikn[eikiy0_index + ky];
          const double * FEASST_RESTRICT rz = eikn + eikrz0_index + kz_first;
          const double * FEASST_RESTRICT iz = eikn + eikiz0_index + kz_first;
          double * FEASST_RESTRICT sfr_row = sfr + k_first;
          double * FEASST_RESTRICT sfi_row = sfi + k_first;
          for (int i = 0; i < num; ++i) {
            const double eikrz = rz[i];
            const double eikiz = iz[i];
            const double eikr = eikrx*eikry*eikrz
                       - eikix*eikiy*eikrz
                       - eikix*eikry*eikiz
                       - eikrx*eikiy*eikiz;
            const double eiki = -eikix*eikiy*eikiz
                       + eikrx*eikry*eikiz
                       + eikrx*eikiy*eikrz
                       + eikix*eikry*eikrz;
            sfr_row[i] += sign_charge*eikr;
            sfi_row[i] += sign_charge*eiki;
          }
        }
      }
    }
  }
}

void Ewald::serialize(std::ostream& ostr) const {
  ostr << class_name_ << " ";
  // The eik and eik_new are serialized below in a more compact form.
  SynchronizeData data = data_;
  data.get_dble_4D()->clear();
  SynchronizeData manual_data = manual_data_;
  manual_data.get_dble_3D()->clear();
  serialize_visit_model_(ostr, data, manual_data);
  feasst_serialize_version(321, ostr);
  feasst_serialize_sp(tolerance_, ostr);
  feasst_serialize_sp(tolerance_num_sites_, ostr);
  feasst_serialize_sp(alpha_arg_, ostr);
  feasst_serialize_sp(kxmax_arg_, ostr);
  feasst_serialize_sp(kymax_arg_, ostr);
  feasst_serialize_sp(kzmax_arg_, ostr);
  feasst_serialize_sp(kmax_sq_arg_, ostr);
  feasst_serialize(kxmax_, ostr);
  feasst_serialize(kymax_, ostr);
  feasst_serialize(kzmax_, ostr);
  //feasst_serialize(kmax_squared_, ostr);
  feasst_serialize(num_kx_, ostr);
  feasst_serialize(num_ky_, ostr);
  feasst_serialize(num_kz_, ostr);
  //feasst_serialize(wave_prefactor_, ostr);
  feasst_serialize(wave_num_, ostr);
  //feasst_serialize(ux_, ostr);
  feasst_serialize(uy_, ostr);
  feasst_serialize(uz_, ostr);
  //feasst_serialize(vy_, ostr);
  feasst_serialize(vz_, ostr);
  //feasst_serialize(wz_, ostr);
//  feasst_serialize(struct_fact_real_new_, ostr);
//  feasst_serialize(struct_fact_imag_new_, ostr);
  serialize_eik_(eik_new(), ostr);
  serialize_eik_(eik(), ostr);
  DEBUG("size: " << ostr.tellp());
}

Ewald::Ewald(std::istream& istr) : VisitModel(istr) {
  const int version = feasst_deserialize_version(istr);
  ASSERT(version >= 320 && version <= 321, version);
//  feasst_deserialize(tolerance_, istr);
//  feasst_deserialize(alpha_arg_, istr);
  double value;
  int existing;
  istr >> existing;
  if (existing != 0) {
    istr >> value;
    tolerance_ = std::make_shared<double>(value);
  }
  istr >> existing;
  if (existing != 0) {
    istr >> existing;
    tolerance_num_sites_ = std::make_shared<int>(existing);
  }
  istr >> existing;
  if (existing != 0) {
    istr >> value;
    alpha_arg_ = std::make_shared<double>(value);
  }
  //feasst_deserialize(kxmax_arg_, istr);
  //feasst_deserialize(kymax_arg_, istr);
  //feasst_deserialize(kzmax_arg_, istr);
  //feasst_deserialize(kmax_sq_arg_, istr);
  int int_value;
  istr >> existing;
  if (existing != 0) {
    istr >> int_value;
    kxmax_arg_ = std::make_shared<int>(int_value);
  }
  istr >> existing;
  if (existing != 0) {
    istr >> int_value;
    kymax_arg_ = std::make_shared<int>(int_value);
  }
  istr >> existing;
  if (existing != 0) {
    istr >> int_value;
    kzmax_arg_ = std::make_shared<int>(int_value);
  }
  istr >> existing;
  if (existing != 0) {
    istr >> int_value;
    kmax_sq_arg_ = std::make_shared<int>(int_value);
  }
  feasst_deserialize(&kxmax_, istr);
  feasst_deserialize(&kymax_, istr);
  feasst_deserialize(&kzmax_, istr);
  if (version <= 319) {
    double a;
    feasst_deserialize(&a, istr);
    *kmax_squared_() = a;
  }
  feasst_deserialize(&num_kx_, istr);
  feasst_deserialize(&num_ky_, istr);
  feasst_deserialize(&num_kz_, istr);
  //feasst_deserialize(&wave_prefactor_, istr);
  feasst_deserialize(&wave_num_, istr);
  build_wave_rows(wave_num_, &wave_rows_);
  //feasst_deserialize(&ux_, istr);
  feasst_deserialize(&uy_, istr);
  feasst_deserialize(&uz_, istr);
  //feasst_deserialize(&vy_, istr);
  feasst_deserialize(&vz_, istr);
  //feasst_deserialize(&wz_, istr);
  if (version <= 319) {
    WARN("Not exact deserialization due to version differences.");
    std::vector<double> a, b;
    feasst_deserialize(&a, istr);
    feasst_deserialize(&b, istr);
    *struct_fact_real_new_() = a;
    *struct_fact_imag_new_() = b;
  }
  if (version >= 321) {
    data_.get_dble_4D()->resize(1);
    deserialize_eik_(istr, eik_new_());
    deserialize_eik_(istr, eik_());
  }
}

class SumCharge : public LoopConfigOneBody {
 public:
  SumCharge(int charge_index) : charge_index_(charge_index) {}
  void work(const Site& site,
      const Configuration& config,
      const LoopDescriptor& data) override {
    const int type = site.type();
    ASSERT(charge_index_ != -1, "error");
    charge_ += config.model_params().select(charge_index_).value(type);
  }
  double charge() const { return charge_; }
 private:
  double charge_ = 0.;
  int charge_index_;
};

double Ewald::net_charge(const Configuration& config) const {
  SumCharge sum(config.model_params().index("charge"));
  VisitConfiguration().loop(config, &sum);
  return sum.charge();
}

void Ewald::compute(
    ModelOneBody * model,
    const ModelParams& model_params,
    Configuration * config,
    const int group_index) {
  DEBUG("compute");
  update_kmax_squared_(*config, kmax_squared_new_());
  std::fill(struct_fact_real_new_()->begin(), struct_fact_real_new_()->end(), 0.);
  std::fill(struct_fact_imag_new_()->begin(), struct_fact_imag_new_()->end(), 0.);
  resize_eik_(*config);
  update_wave_vectors(*config, kmax_squared_new(), wave_prefactor_new_(),
                      &wave_num_new_, ux_new_(), &uy_new_, &uz_new_,
                      vy_new_(), &vz_new_, wz_new_());
  build_wave_rows(wave_num_new_, &wave_rows_new_);
  resize_struct_fact_new_(wave_prefactor_new().size());
  update_struct_fact_eik(config->group_select(group_index), *config,
                         wave_prefactor_new(),
                         wave_num_new_,
                         ux_new(), uy_new_, uz_new_,
                         vy_new(), vz_new_, wz_new(),
                         struct_fact_real_new_(),
                         struct_fact_imag_new_(),
                         eik_new_());
  const double conversion = model_params.constants().charge_conversion();
  stored_energy_new_ = conversion*fourier_energy_(struct_fact_real_new(),
                                                  struct_fact_imag_new(),
                                                  wave_prefactor_new());
  DEBUG("stored_energy_ " << stored_energy_new_);
  set_energy(stored_energy_new_);
  finalizable_ = true;
}

void Ewald::compute(
    ModelOneBody * model,
    const ModelParams& model_params,
    const Select& selection,
    Configuration * config,
    const int group_index) {
  ASSERT(group_index == 0, "group index cannot be varied because redundant." <<
    "otherwise implement filtering of selection based on group.");
  double enrg = 0.;
  DEBUG("selection.trial_state() " << selection.trial_state());
  const int state = selection.trial_state();
  DEBUG("state " << state);
  if (state == 4) {
    compute(model, model_params, config, group_index);
    return;
  }
  ASSERT(state == 0 ||
         state == 1 ||
         state == 2 ||
         state == 3,
    "unrecognized trial_state: " << state);

  // initialize new structure factor, unless its a new move position
  if (state != 1) {
    *struct_fact_real_new_() = struct_fact_real();
    DEBUG("size " << struct_fact_real_new().size() << " " <<
          struct_fact_real().size());
    *struct_fact_imag_new_() = struct_fact_imag();
  }
  resize_eik_(*config);
  DEBUG("old struct fact " << struct_fact_real_new()[0]);
  update_struct_fact_eik(selection, *config,
    wave_prefactor(), wave_num_, ux(), uy_, uz_, vy(), vz_, wz(),
    struct_fact_real_new_(), struct_fact_imag_new_(), eik_new_());
  DEBUG("updated struct fact " << struct_fact_real_new()[0]);

  // compute new energy
  if (state != 0) {
    const double conversion = model_params.constants().charge_conversion();
    stored_energy_new_ = conversion*fourier_energy_(struct_fact_real_new(),
                                                    struct_fact_imag_new(),
                                                    wave_prefactor());
  }
  if (state == 0) {
    enrg = stored_energy();
  } else if (state == 1) {
    enrg = stored_energy_new_;
  } else if (state == 2) {
    // contribution = energy with - energy without
    // for remove, energy old - energy new
    enrg = stored_energy() - stored_energy_new_;
  } else if (state == 3) {
    // contribution = energy with - energy without
    // for add, energy new - energy old
    enrg = stored_energy_new_ - stored_energy();
  }
  DEBUG("enrg: " << enrg);
  DEBUG("stored_energy_ " << stored_energy() << " "
       "stored_energy_new_ " << stored_energy_new_);
  set_energy(enrg);
  finalizable_ = true;
}

void Ewald::finalize(const Select& select, Configuration * config) {
  VisitModel::finalize(select, config);
  if (finalizable_) {
    DEBUG("finalizing");
    ASSERT(struct_fact_real_new().size() > 0, "error");
    *stored_energy_() = stored_energy_new_;
    DEBUG("old struct fact " << struct_fact_real()[0]);
    DEBUG("new struct fact num " << struct_fact_real_new().size());
    *struct_fact_real_() = struct_fact_real_new();
    DEBUG("updated struct fact " << struct_fact_real()[0]);
    *struct_fact_imag_() = struct_fact_imag_new();
    finalizable_ = false;
    DEBUG("select " << select.str());

    resize_eik_(*config);

    // update eik using eik_new
    DEBUG(select.trial_state());
    if (select.trial_state() != 2) {
      for (int ipart = 0; ipart < select.num_particles(); ++ipart) {
        DEBUG("ipart " << ipart);
        const int part_index = select.particle_index(ipart);
        for (int isite = 0; isite < select.num_sites(ipart); ++isite) {
          DEBUG("isite " << isite);
          const int site_index = select.site_index(ipart, isite);
          DEBUG("eik new size " << eik_new().size());
          if (ipart < static_cast<int>(eik_new().size())) {
            const std::vector<double>& eiknew = eik_new()[ipart][isite];
            for (int k = 0; k < static_cast<int>(eiknew.size()); ++k) {
              TRACE("part_index " << part_index << " sz " << (*eik_()).size());
              (*eik_())[part_index][site_index][k] = eiknew[k];
            }
          }
        }
      }
    }

    if (select.trial_state() == 4) {
      *wave_prefactor_() = wave_prefactor_new();
      wave_num_ = wave_num_new_;
      wave_rows_ = wave_rows_new_;
      *kmax_squared_() = kmax_squared_new();
      *ux_() = ux_new();
      uy_ = uy_new_;
      uz_ = uz_new_;
      *vy_() = vy_new();
      vz_ = vz_new_;
      *wz_() = wz_new();
    }
  }
}

double Ewald::fourier_rms_(
    const double alpha,
    const int kmax,
    const Configuration& config,
    const int dimen,
    const int num_sites) {
  ASSERT(num_sites > 0, "error");
  ASSERT(!std::isnan(alpha), "alpha is nan");
  DEBUG("alpha: " << alpha);
  const double side_length = config.domain().side_length(dimen);
  DEBUG("side_length " << side_length);
  DEBUG("num_sites " << num_sites);
  return 2.*sum_squared_charge_(config, num_sites)*alpha/side_length *
    std::sqrt(1./(PI*kmax*num_sites)) *
    exp(-std::pow(PI*kmax/alpha/side_length, 2));
}

int Ewald::estimate_kmax_(
    const double alpha,
    const Configuration& config,
    const double tolerance,
    const int dimen,
    const int num_sites) {
  int kmax = 0;
  double err = NEAR_INFINITY;
  while (err > tolerance) {
    kmax += 1;
    err = fourier_rms_(alpha, kmax, config, dimen, num_sites);
    DEBUG("err " << err);
  }
  return kmax;
}

double Ewald::fourier_energy_(const std::vector<double>& struct_fact_real,
                              const std::vector<double>& struct_fact_imag,
                              const std::vector<double>& wave_prefactor) {
  double en = 0;
  for (int k = 0; k < static_cast<int>(wave_prefactor.size()); ++k) {
    en += wave_prefactor[k]*(struct_fact_real[k]*struct_fact_real[k]
                            + struct_fact_imag[k]*struct_fact_imag[k]);
  }
  return en;
}

double Ewald::sign_(const Select& select, const int pindex) const {
  int state = select.trial_state();
  DEBUG("state " << state);
  // ASSERT(state != -1, "error, state: " << state);
  if (state == 0 || state == 2) {
    return -1.0;
  }
  return 1.0;
}

std::vector<std::vector<std::vector<double> > > * Ewald::eik_() {
  return &(*manual_data_.get_dble_3D());
}

std::vector<std::vector<std::vector<double> > > * Ewald::eik_new_() {
  return &(*data_.get_dble_4D())[0];
}

const std::vector<std::vector<std::vector<double> > >& Ewald::eik_new() const {
  return data_.dble_4D()[0];
}

void Ewald::change_volume(const double delta_volume, const int dimension,
    Configuration * config) {
  DEBUG("updating Ewald for change in volume:" << config->domain().volume());
  //precompute(config);
//  update_kmax_squared_(*config, &kmax_squared_new_);
//  update_wave_vectors(*config, &wave_prefactor_new_, &wave_num_new_,
//                      &ux_new_, &uy_new_, &uz_new_,
//                      &vy_new_, &vz_new_, &wz_new_);
}

void Ewald::synchronize_(const VisitModel& visit, const Select& select) {
  VisitModel::synchronize_(visit, select);
  DEBUG("select " << select.str());
  resize_eik_(visit.manual_data().dble_3D());
  for (int ipart = 0; ipart < select.num_particles(); ++ipart) {
    const int part_index = select.particle_index(ipart);
    for (int isite = 0; isite < select.num_sites(ipart); ++isite) {
      const int site_index = select.site_index(ipart, isite);
      const std::vector<double>& eik_new =
        visit.manual_data().dble_3D()[part_index][site_index];
      for (int k = 0; k < static_cast<int>(eik_new.size()); ++k) {
        //DEBUG(part_index << " " << site_index << " " << k << " " << eik_new[k]);
        ASSERT(part_index < static_cast<int>((*eik_()).size()),
          "part_index: " << part_index << " >= size: " << (*eik_()).size());
        (*eik_())[part_index][site_index][k] = eik_new[k];
      }
    }
  }
}

void Ewald::check(const Configuration& config) const {
  DEBUG("checking");
  std::vector<double> wavep;
  std::vector<int> waven;
  DEBUG("vol " << config.domain().volume());
  double tux, tuy, tuz, tvy, tvz, twz, kmaxsq;
  update_kmax_squared_(config, &kmaxsq);
  update_wave_vectors(config, kmaxsq, &wavep, &waven, &tux, &tuy, &tuz, &tvy, &tvz, &twz);
  std::vector<double> sf_real(wavep.size());
  std::vector<double> sf_imag(wavep.size());
  std::vector<std::vector<std::vector<double> > > eikn;
  const Select& sel = config.selection_of_all();
  DEBUG("sel " << sel.str());
  update_struct_fact_eik(sel, config, wavep, waven, tux, tuy, tuz, tvy, tvz, twz,
                         &sf_real, &sf_imag, &eikn);
  DEBUG(config.selection_of_all().str());
  DEBUG(eikn.size());
  const double tolerance = 1e-4;
  std::stringstream ss;
  if (wavep.size() != wave_prefactor().size()) {
    ss << "wavep size: " << wavep.size()
       << " wave_prefactor size: " << wave_prefactor().size() << std::endl;
  }
  if (waven.size() != wave_num_.size()) {
    ss << "waven size: " << waven.size()
       << " wave_num size: " << wave_num_.size() << std::endl;
  }
  if (std::abs(kmaxsq - kmax_squared()) > tolerance) {
    ss << "kmaxsq: " << kmaxsq
       << " kmax_squared: " << kmax_squared() << std::endl;
  }
  if (std::abs(tux - ux()) > tolerance) {
    ss << "ux: " << tux << " ux_: " << ux() << std::endl;
  }
  if (std::abs(tuy - uy_) > tolerance) {
    ss << "uy: " << tuy << " uy_: " << uy_ << std::endl;
  }
  if (std::abs(tuz - uz_) > tolerance) {
    ss << "uz: " << tuz << " uz_: " << uz_ << std::endl;
  }
  if (std::abs(tvy - vy()) > tolerance) {
    ss << "vy: " << tvy << " vy_: " << vy() << std::endl;
  }
  if (std::abs(tvz - vz_) > tolerance) {
    ss << "vz: " << tvz << " vz_: " << vz_ << std::endl;
  }
  if (std::abs(twz - wz()) > tolerance) {
    ss << "wz: " << twz << " wz_: " << wz() << std::endl;
  }
  if (!is_equal(wavep, wave_prefactor(), tolerance)) {
    for (int ik = 0; ik < static_cast<int>(wavep.size()); ++ik) {
      if (std::abs(wavep[ik] - wave_prefactor()[ik]) > tolerance) {
        ss << "wavep(" << ik << "): " << wavep[ik]
           << " wave_prefactor()[" << ik << "]:" << wave_prefactor()[ik]
           << std::endl;
      }
    }
  }
  if (!is_equal(sf_real, struct_fact_real(), tolerance)) {
    for (int ik = 0; ik < static_cast<int>(sf_real.size()); ++ik) {
      if (std::abs(sf_real[ik] - struct_fact_real(ik)) > tolerance) {
        ss << MAX_PRECISION
           << "sf_real(" << ik << "): " << sf_real[ik]
           << " struct_fact_real(" << ik << "):" << struct_fact_real(ik)
           << std::endl;
      }
    }
  }
  if (!is_equal(sf_imag, struct_fact_imag(), tolerance)) {
    for (int ik = 0; ik < static_cast<int>(sf_imag.size()); ++ik) {
      if (std::abs(sf_imag[ik] - struct_fact_imag(ik)) > tolerance) {
        ss << "sf_imag(" << ik << "): " << sf_imag[ik]
           << " struct_fact_imag(" << ik << "):" << struct_fact_imag(ik)
           << std::endl;
      }
    }
  }
  for (int sp = 0; sp < sel.num_particles(); ++sp) {
    const int part = sel.particle_index(sp);
    if (sp >= static_cast<int>(eikn.size()) ||
        part >= static_cast<int>(eik().size())) {
      ss << "part " << part << " sp " << sp << " is beyond the size of eikn: "
         << eikn.size() << " or eik: " << eik().size() << std::endl;
    } else if (eikn[sp].size() != eik()[part].size()) {
      ss << "part " << part << " sp " << sp << " has " << eikn[sp].size()
         << " sites in eikn but " << eik()[part].size() << " in eik"
         << std::endl;
    } else if (!is_equal(eikn[sp], eik()[part], tolerance)) {
      ss << "part " << part << " sp " << sp
         << " eikn " << feasst_str(eikn[sp])
         << " eik " << feasst_str(eik()[part])
         << std::endl;
    }
  }
  if (!ss.str().empty()) {
    FATAL(ss.str());
  }
}

int Ewald::wave_num(const int vector_index, const int dim) const {
  return wave_num_[dimension_*vector_index + dim];
}

//double Ewald::eik(const int part_index, const int site_index,
//    const int vector_index, const int dim, const bool real) const {
//  // copy-pasted from update_struc_fact
//  const int eikrx0_index = 0.;
//  const int eikry0_index = eikrx0_index + kxmax_ + kymax_ + 1;//num_kx_ + kmax_;
//  const int eikrz0_index = eikry0_index + kymax_ + kzmax_ + 1;//num_ky_;
//  const int eikix0_index = eikrz0_index + kzmax_ + 1;//num_kx_ + num_ky_ + num_kz_;
//  const int eikiy0_index = eikix0_index + kxmax_ + kymax_ + 1;//num_kx_ + kmax_;
//  const int eikiz0_index = eikiy0_index + kymax_ + kzmax_ + 1;//num_ky_;
//  int index = -1;
//  if (dim == 0) {
//    if (real) {
//      index = eikrx0_index + wave_num(vector_index, dim);
//    } else {
//      index = eikix0_index + wave_num(vector_index, dim);
//    }
//  } else if (dim == 1) {
//    if (real) {
//      index = eikry0_index + wave_num(vector_index, dim);
//    } else {
//      index = eikiy0_index + wave_num(vector_index, dim);
//    }
//  } else if (dim == 2) {
//    if (real) {
//      index = eikrz0_index + wave_num(vector_index, dim);
//    } else {
//      index = eikiz0_index + wave_num(vector_index, dim);
//    }
//  }
//  return eik()[part_index][site_index][index];
//}

double Ewald::sum_squared_charge_(const Configuration& config, const int num_sites) {
  double sum_sq_q = 0.;
  if (config.num_sites() == 0) {
    ASSERT(num_sites != 0, "error");
    const double charge = config.model_params().select(charge_index()).value(0);
    sum_sq_q += charge*charge*num_sites;
  } else {
    const std::vector<int> num_sites_of_type = config.num_sites_of_type();
    for (int type = 0;
         type < static_cast<int>(num_sites_of_type.size());
         ++type) {
      const double charge = config.model_params().select(charge_index()).value(type);
      sum_sq_q += charge*charge*num_sites_of_type[type];
    }
  }
  return sum_sq_q;
}

}  // namespace feasst
