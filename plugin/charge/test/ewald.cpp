#include <cmath>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>
#include "utils/test/utils.h"
#include "configuration/test/config_utils.h"
#include "math/include/random_mt19937.h"
#include "system/include/model_empty.h"
#include "system/include/system.h"
#include "charge/include/slab_correction.h"
#include "charge/include/ewald.h"
#include "configuration/include/select.h"
#include "configuration/include/domain.h"
#include "configuration/include/model_params.h"
#include "math/include/constants.h"
#include "utils/include/io.h"
#include "charge/include/utils.h"
#include "charge/test/charge_utils.h"
#include "charge/test/system_example.h"
#include "monte_carlo/include/perturb_translate.h"
#include "monte_carlo/include/trial_select_particle.h"

namespace feasst {

TEST(Ewald, ewald) {
  Configuration config = spce_sample1();
  auto ewald = MakeEwald({
    {"alpha", str(5.6/config.domain().inscribed_sphere_diameter())},
    {"kmax_squared", "27"}
  });
  ewald->precompute(&config, config.get_model_params());

  ModelEmpty model;  // any place holder model is fine because its not used
  model.compute(&config, ewald.get());
  ewald->finalize(config.selection_of_all(), &config);
  // ewald.update_eik(config.selection_of_all(), &config);

  //const std::vector<double> eik = config.particle(0).site(0).properties().values();
  const std::vector<double>& eik = ewald->eik()[0][0];
  EXPECT_NEAR(eik[0], 1, NEAR_ZERO);
  EXPECT_NEAR(eik[1], -0.069470287276879206, NEAR_ZERO);
  EXPECT_NEAR(eik[2], -0.99034775837133582, NEAR_ZERO);
  const int ry0_index = 13;
  EXPECT_NEAR(eik[ry0_index + 0], 1, NEAR_ZERO);
  EXPECT_NEAR(eik[ry0_index + 1], -0.87389397051446949, NEAR_ZERO);
  EXPECT_NEAR(eik[ry0_index - 1], eik[ry0_index + 1], NEAR_ZERO);
  const int ix0_index = 33;
  EXPECT_NEAR(eik[ix0_index + 0], 0, NEAR_ZERO);
  EXPECT_NEAR(eik[ix0_index + 1], -0.99758402111584965, NEAR_ZERO);
  EXPECT_NEAR(eik[ix0_index + 2], 0.13860489705948481, NEAR_ZERO);
  const int iz0_index = 59;
  EXPECT_NEAR(eik[iz0_index + 0], 0, NEAR_ZERO);
  EXPECT_NEAR(eik[iz0_index + 1], -0.52837486359383823, NEAR_ZERO);
  EXPECT_NEAR(eik[iz0_index - 1], 0.52837486359383823, NEAR_ZERO);

  EXPECT_NEAR(ewald->struct_fact_real()[0], -1.829963812936731, 5e-15);
  EXPECT_NEAR(ewald->struct_fact_imag()[0], 2.3263016099862206, 5e-15);

  const double en = 52.13245734204947;
  EXPECT_NEAR(ewald->energy(), en, 1e-12);

  EXPECT_NEAR(ewald->net_charge(config), 0., NEAR_ZERO);

  // serialize
  auto ewald2 = test_serialize<Ewald, VisitModel>(*ewald);
  model.compute(&config, ewald2.get());
  ewald2->finalize(Select(), &config);
  EXPECT_NEAR(ewald2->energy(), en, 1e-12);
}

TEST(Ewald, serialize_eik) {
  Configuration config = spce_sample1();
  auto ewald = MakeEwald({
    {"alpha", str(5.6/config.domain().inscribed_sphere_diameter())},
    {"kmax_squared", "27"}
  });
  ewald->precompute(&config, config.get_model_params());
  ModelEmpty model;
  model.compute(&config, ewald.get());
  ewald->finalize(config.selection_of_all(), &config);
  auto ewald2 = test_serialize<Ewald, VisitModel>(*ewald);
  const Ewald& ewald3 = static_cast<const Ewald&>(*ewald2);
  ASSERT_FALSE(ewald->eik().empty());
  EXPECT_EQ(ewald->eik(), ewald3.eik());

  // eik and eik_new store 6 values per site instead of all of them.
  int num_eik = 0;
  for (const std::vector<std::vector<double> >& eik_part : ewald->eik()) {
    for (const std::vector<double>& eik_site : eik_part) {
      num_eik += static_cast<int>(eik_site.size());
    }
  }
  std::stringstream ss;
  ewald->serialize(ss);
  std::istringstream iss(ss.str());
  const int num_words = std::distance(std::istream_iterator<std::string>(iss),
                                      std::istream_iterator<std::string>());
  EXPECT_LT(num_words, num_eik/2);
}

TEST(Ewald, system) {
  const double en_lrc = -6.84874714555147;
  {
    System system = spce({{"physical_constants", "CODATA2010"},
      {"alpha", str(5.6/20)},
      {"kmax_squared", "27"},
      {"xyz_file", "../plugin/configuration/test/data/spce_sample_config_periodic1.xyz"}});
    system.add(MakePotential(MakeSlabCorrection({{"dimension", "0"}})));
    EXPECT_NEAR(-4061.7105293460118, system.energy(), 1e-10);
    // b4 table EXPECT_NEAR(-4061.7105206971828, system.energy(), 1e-10);
    EXPECT_NEAR(52.1324574151071, system.potential(0).stored_energy(), 1e-12);
    EXPECT_NEAR(-3819.2497205550849, system.potential(1).stored_energy(), 1e-10);
    // b4 table EXPECT_NEAR(-3819.2497119062596, system.potential(1).stored_energy(), 1e-10);
    EXPECT_NEAR(23363.573774608, system.potential(2).stored_energy(), 1e-10);
    EXPECT_NEAR(-23652.08040365018, system.potential(3).stored_energy(), 1e-12);
    EXPECT_NEAR(en_lrc, system.potential(4).stored_energy(), 1e-13);
    EXPECT_NEAR(0.7621099816966812, system.potential(5).stored_energy(), 1e-12);
  }
  {
    System system = spce({{"physical_constants", "CODATA2018"},
      {"alpha", str(5.6/20)},
      {"kmax_squared", "27"},
      {"xyz_file", "../plugin/configuration/test/data/spce_sample_config_periodic1.xyz"}});
    system.add(MakePotential(MakeSlabCorrection({{"dimension", "0"}})));
    EXPECT_EQ(system.potentials().num(), 6);
    EXPECT_NEAR(-4061.7105225037649, system.energy(), 1e-10);
    // b4 table EXPECT_NEAR(-4061.7105138549323, system.energy(), 1e-10);
    EXPECT_NEAR(52.13245734204947, system.potential(0).stored_energy(), 1e-12);
    EXPECT_NEAR(-3819.2497140430355, system.potential(1).stored_energy(), 1e-10);
    // b4 table refactor EXPECT_NEAR(-3819.2497053941993, system.potential(1).stored_energy(), 1e-10);
    EXPECT_NEAR(23363.573741866534, system.potential(2).stored_energy(), 1e-10);
    EXPECT_NEAR(-23652.080370504391, system.potential(3).stored_energy(), 1e-10);
    EXPECT_NEAR(en_lrc, system.potential(4).stored_energy(), 1e-13);
    EXPECT_NEAR(0.76210998062866941, system.potential(5).stored_energy(), 1e-12);
  }
}

TEST(Ewald, revert) {
  System system = spce({{"physical_constants", "CODATA2018"},
    {"alpha", str(5.6/20)},
    {"kmax_squared", "27"},
    {"xyz_file", "../plugin/configuration/test/data/spce_sample_config_periodic1.xyz"}});
  const double en = -4062.4726324843937;
  //const double en = -4062.4726238355574;  // before table refactor
  EXPECT_NEAR(en, system.energy(), 1e-10);
  PerturbTranslate perturb;
  TrialSelectParticle tsel;
  RandomMT19937 random;
  tsel.precompute(&system);
  tsel.sel(&system, &random);
  perturb.perturb(&system, &tsel, &random);
  EXPECT_GT(std::abs(en - system.energy()), 1e-10);
  perturb.revert(&system);
  EXPECT_NEAR(en, system.energy(), 1e-10);
}

TEST(Ewald, synchronize) {
  System s1 = spce({{"alpha", str(5.6/20)}, {"kmax_squared", "38"}, {"erfc_table_size", str(2e4)}});
  s1.get_configuration()->add_particle_of_type(0);
  s1.precompute();
  s1.energy();
  System s2 = test_serialize(s1);
  auto part = std::make_shared<Select>(0, s1.configuration().particle(0));
  Position disp({0.5, 0.5, 0.5});
  s1.get_configuration()->displace_particle(*part, disp);
  s1.energy();

  std::stringstream ss;
  s1.potential(0).visit_model().serialize(ss);
  //INFO(ss.str());
  Ewald ewald1(ss);
//  INFO(s1.potential(0).visit_model().manual_data().dble_3D().size());
//  INFO(ewald1.manual_data().dble_3D().size());
//  std::stringstream ss2;


  EXPECT_NEAR(s1.configuration().particle(0).site(0).position().coord(0), 0.5, NEAR_ZERO);
//  INFO(ewald1.eik().size());
  EXPECT_NEAR(ewald1.eik()[0][0][2], 0.95105651629515364, NEAR_ZERO);
  EXPECT_NEAR(s1.potential(0).visit_model().manual_data().dble_3D()[0][0][2], 0.95105651629515364, NEAR_ZERO);
  EXPECT_NEAR(s2.configuration().particle(0).site(0).position().coord(0), 0., NEAR_ZERO);
  EXPECT_NEAR(s2.potential(0).visit_model().manual_data().dble_3D()[0][0][2], 1, NEAR_ZERO);
  s2.synchronize_(s1, {part});
  EXPECT_NEAR(s2.configuration().particle(0).site(0).position().coord(0), 0.5, NEAR_ZERO);
  EXPECT_NEAR(s1.potential(0).visit_model().manual_data().dble_3D()[0][0][2], 0.95105651629515364, NEAR_ZERO);
  EXPECT_NEAR(s2.potential(0).visit_model().manual_data().dble_3D()[0][0][2], 0.95105651629515364, NEAR_ZERO);
}

TEST(Ewald, triclinic) {
  System system = spce({
    //{"xyz_file", "../plugin/charge/test/data/5spce_tilted.xyz"},
    {"xyz_file", "../plugin/charge/test/data/5spce.xyz"},
    {"tolerance", "0.0001"},
  });
  system.energy();
  std::stringstream ss;
  system.potential(0).visit_model().serialize(ss);
  Ewald ewald(ss);
  DEBUG("alpha " << system.configuration().model_params().property("alpha"));
  DEBUG("num_kx " << ewald.num_kx());
  DEBUG("num_ky " << ewald.num_ky());
  DEBUG("num_kz " << ewald.num_kz());
  DEBUG("kxmax " << ewald.kxmax());
  DEBUG("kymax " << ewald.kymax());
  DEBUG("kzmax " << ewald.kzmax());
  DEBUG(system.configuration().num_particles());
  DEBUG(system.stored_energy());
  for (const std::shared_ptr<Potential>& pot : system.potentials().potentials()) {
    DEBUG(pot->visit_model().class_name() << ":" << pot->model().class_name() <<
      " = " << pot->stored_energy());
  }
}

TEST(Ewald, srsw_ref_config) {
  System system;
  system.add(MakeConfiguration({
    {"side_length", "30.0,28.97777478867205,29.51512917398008"},
    {"xy", "7.764571353075622"},
    {"xz", "-2.6146722824297473"},
    {"yz", "-4.692615336756641"},
    {"xyz_file", "../plugin/charge/test/data/spce_triclinic_sample_periodic1.xyz"},
    {"particle_type", "../particle/spce_new.txt"},
    {"cutoff", "10"}}));
  system.add(MakePotential(MakeLennardJones()));
  system.add(MakePotential(MakeLongRangeCorrections()));
  system.add(MakePotential(MakeEwald({
    {"alpha", feasst::str(0.2850)},
    {"kxmax", "7"},
    {"kymax", "7"},
    {"kzmax", "7"}})));
  system.add(MakePotential(MakeChargeScreened()));
  system.add(MakePotential(MakeChargeScreenedIntra(), MakeVisitModelBond()));
  system.add(MakePotential(MakeChargeSelf()));
  system.energy();
  EXPECT_NEAR(system.stored_energy_profile()[0], 931.15451, 1e-4);
  EXPECT_NEAR(system.stored_energy_profile()[1], -34.16569, 1e-4);
  EXPECT_NEAR(system.stored_energy_profile()[2], 371.46525, 1e-4);
  EXPECT_NEAR(system.stored_energy_profile()[3], -6046.43627, 1e-4);
  EXPECT_NEAR(system.stored_energy_profile()[4], 95078.89447, 1e-4);
  EXPECT_NEAR(system.stored_energy_profile()[5], -96297.75579, 1e-4);
}

// The structure factor computed by rows of wave vectors is the same as for
// each wave vector, as computed before the rows, to within round-off.
TEST(Ewald, struct_fact_rows) {
  for (const bool zero_charge : {false, true}) {
    auto config = MakeConfiguration({{"side_length", "20,21,22"},
      {"xy", "1."}, {"xz", "-1.5"}, {"yz", "0.8"},
      {"particle_type", "spce:../particle/spce_new.txt"},
      {"add_num_spce_particles", "10"}});
    RandomMT19937 random(argtype({{"seed", "123"}}));
    for (int part = 0; part < config->num_particles(); ++part) {
      Select select;
      select.add_particle(config->particle(part), part);
      config->displace_particle(select,
        config->domain().random_position(&random));
    }
    if (zero_charge) {
      config->set_model_param("charge", 1, 0.);
    }
    Ewald ewald({{"alpha", str(5.6/20.)}, {"kxmax", "7"}, {"kymax", "7"},
                 {"kzmax", "7"}});
    ewald.precompute(config.get(), config->get_model_params());
    for (const double kmax : {3., 7.}) {
      const double kmax_squared = std::pow(2.*PI*kmax/20., 2);
      std::vector<double> wavep;
      std::vector<int> waven;
      double ux, uy, uz, vy, vz, wz;
      ewald.update_wave_vectors(*config, kmax_squared, &wavep, &waven,
                                &ux, &uy, &uz, &vy, &vz, &wz);
      const int num = static_cast<int>(wavep.size());
      EXPECT_GT(num, 10);
      std::vector<double> sfr(num, 0.), sfi(num, 0.);
      std::vector<std::vector<std::vector<double> > > eik;
      const Select& all = config->selection_of_all();
      ewald.update_struct_fact_eik(all, *config, wavep, waven,
        ux, uy, uz, vy, vz, wz, &sfr, &sfi, &eik);

      // the previous computation, from the same eik
      const int kxmax = ewald.kxmax(), kymax = ewald.kymax(),
                kzmax = ewald.kzmax();
      const int eikrx0_index = 0;
      const int eikry0_index = eikrx0_index + kxmax + kymax + 1;
      const int eikrz0_index = eikry0_index + kymax + kzmax + 1;
      const int eikix0_index = eikrz0_index + kzmax + 1;
      const int eikiy0_index = eikix0_index + kxmax + kymax + 1;
      const int eikiz0_index = eikiy0_index + kymax + kzmax + 1;
      std::vector<double> ref_r(num, 0.), ref_i(num, 0.);
      for (int sp = 0; sp < all.num_particles(); ++sp) {
        const int part = all.particle_index(sp);
        for (int ss = 0; ss < all.num_sites(sp); ++ss) {
          const int site = all.site_index(sp, ss);
          const int type = config->select_particle(part).site(site).type();
          const double charge =
            config->model_params().select("charge").value(type);
          const double struct_sign = 1.;
          const std::vector<double>& e = eik[sp][ss];
          for (int k = 0; k < num; ++k) {
            const double kx = waven[3*k];
            const double ky = waven[3*k + 1];
            const double kz = waven[3*k + 2];
            const double eikrx = e[eikrx0_index + kx];
            const double eikix = e[eikix0_index + kx];
            const double eikry = e[eikry0_index + ky];
            const double eikiy = e[eikiy0_index + ky];
            const double eikrz = e[eikrz0_index + kz];
            const double eikiz = e[eikiz0_index + kz];
            const double eikr = eikrx*eikry*eikrz
                       - eikix*eikiy*eikrz
                       - eikix*eikry*eikiz
                       - eikrx*eikiy*eikiz;
            const double eiki = -eikix*eikiy*eikiz
                       + eikrx*eikry*eikiz
                       + eikrx*eikiy*eikrz
                       + eikix*eikry*eikrz;
            ref_r[k] += struct_sign*charge*eikr;
            ref_i[k] += struct_sign*charge*eiki;
          }
        }
      }
      int num_nonzero = 0;
      for (int k = 0; k < num; ++k) {
        EXPECT_NEAR(ref_r[k], sfr[k], 1e-13) << k;
        EXPECT_NEAR(ref_i[k], sfi[k], 1e-13) << k;
        if (sfr[k] != 0.) {
          ++num_nonzero;
        }
      }
      EXPECT_GT(num_nonzero, num/2);
    }
  }
}

}  // namespace feasst
