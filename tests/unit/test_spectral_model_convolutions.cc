/* SpectralModel::computeStress, which assembles the traction from the five
 * convolutions of ModalConvolutionEngine, against the Cartesian formula of
 * eight convolutions computed by SpectralConvolutionManager. The formula is a
 * copy of SpectralModel::computeConvolutions<2> as it was before the engine;
 * a 2D interface is its case k = q, m = 0. */
#include <gtest/gtest.h>
#include "spectral_model.hh"
#include "modal_convolution_engine.hh"
#include "crack_profile.hh"
#include <cmath>
#include <cstring>
#include <filesystem>
#include <memory>
#include <random>
#include <vector>

namespace {

struct Material {
  Real nu, E, cs;
  UInt tcut;
};
const Material aluminium = {0.33, 71e9, 3100, 5};
const Material homalite = {0.35, 5.3e9, 1263, 7};

// The parts of SpectralModel before the engine that build the traction:
// modal numbers, convolution managers and computeConvolutions
class CartesianTraction {
public:
  CartesianTraction(std::vector<UInt> n_ele, UInt ntim, std::vector<Real> X, Material top,
                   Material bot, Real beta)
    : n_ele(n_ele) {
    interface_dim = (n_ele[1] == 1) ? 1 : 2;
    const Material mat[2] = {top, bot};
    for (UInt side = 0; side < 2; ++side) {
      nu[side] = mat[side].nu;
      mu[side] = mat[side].E / (2 * (1 + mat[side].nu));
      eta[side] = std::sqrt(2 * (1 - nu[side]) / (1 - 2 * nu[side]));
    }
    Real ksi = top.cs / bot.cs;
    Real dx0 = X[0] / (Real)n_ele[0];
    Real q00x = 2 * M_PI / (dx0 * (Real)n_ele[0]);
    Real dxmin = dx0, q01 = 0;
    if (interface_dim == 2) {
      Real dx1 = X[1] / (Real)n_ele[1];
      q01 = 2 * M_PI / (dx1 * (Real)n_ele[1]);
      dxmin = std::min(dx0, dx1);
    }
    nele_fft = {n_ele[0] / 2 + 1, n_ele[1]};
    total_nele_fft = nele_fft[0] * nele_fft[1];
    const UInt M = total_nele_fft - 1;
    q00.resize(M);
    kk.resize(M);
    mm.resize(M);
    if (interface_dim == 1) {
      for (UInt k = 0; k < nele_fft[0] - 1; ++k)
        kk[k] = q00[k] = (Real)(k + 1) * q00x;
    } else {
      for (UInt m = 0; m < nele_fft[1]; ++m) {
        for (UInt k = 0; k < nele_fft[0]; ++k) {
          if (k == 0 && m == 0) continue;
          if (m <= nele_fft[1] / 2) {
            q00[k + nele_fft[0] * m - 1] = sqrt((Real)k * q00x * (Real)k * q00x + (Real)m * q01 * (Real)m * q01);
            kk[k + nele_fft[0] * m - 1] = (Real)k * q00x;
            mm[k + nele_fft[0] * m - 1] = (Real)m * q01;
          } else {
            q00[k + nele_fft[0] * m - 1] = sqrt((Real)k * q00x * (Real)k * q00x + (Real)(nele_fft[1] - m) * q01 * (Real)(nele_fft[1] - m) * q01);
            kk[k + nele_fft[0] * m - 1] = (Real)k * q00x;
            mm[k + nele_fft[0] * m - 1] = -(Real)(nele_fft[1] - m) * q01;
          }
        }
      }
    }
    std::vector<std::string> name3 = {"_h11.dat", "_h11b.dat", "_h22.dat", "_h22b.dat", "_k12.dat", "_k12b.dat"};
    if ((nu[0] == nu[1]) && (mu[0] == mu[1]))
      name3 = {"_h11.dat", "_h11.dat", "_h22.dat", "_h22.dat", "_k12.dat", "_k12.dat"};
    std::vector<Real> kside = {1, ksi};
    for (UInt side = 0; side < 2; ++side) {
      std::vector<Real> mod_numb(M);
      for (UInt m = 0; m < M; ++m)
        mod_numb[m] = q00[m] / kside[side];
      managers[side] = std::make_unique<SpectralConvolutionManager>(beta * dxmin, mod_numb, 3, 4);
      managers[side]->init(mat[side].tcut, ntim, false);
      for (UInt i = 0; i < 3; ++i) {
        std::stringstream nuk;
        UInt nu_int = (UInt)(nu[side] * 1000);
        nu_int = 0.1 * (nu_int + 1);
        nuk << nu_int;
        managers[side]->loadKernel("nu_." + nuk.str() + name3[2 * i + side], i);
      }
      *managers[side]->getKernelFunctor(3) = new ConvolutionManager::H_33();
      U[side].assign(2 * M * 3, 0.);
      displacements[side].SetGridSize(n_ele, 3);
      displacements[side].initFFT(true, 3);
      stresses[side].SetGridSize(n_ele, 3);
      stresses[side].initFFT(false, 3);
    }
    F_k.assign(2 * total_nele_fft * 3, 0.);
    for (auto * h : {&h11u1, &h22u2, &h33u3, &h12u1, &h12u2, &h12u3, &h11u3, &h33u1})
      h->assign(2 * M, 0.);
  }
  ~CartesianTraction() {
    for (UInt side = 0; side < 2; ++side) {
      displacements[side].finalizeFFT();
      stresses[side].finalizeFFT();
    }
  }

  // fftOnDisplacements
  void push(const std::vector<Real> & displ_top, const std::vector<Real> & displ_bot) {
    displacements[0].getValues() = displ_top;
    displacements[1].getValues() = displ_bot;
    for (UInt side = 0; side < 2; ++side) {
      displacements[side].stridedFFT(U[side].data(), 3);
      // The history holds the samples rounded as the engine stores them
      // (unchanged in the default build); the instantaneous term uses U
      std::vector<Real> stored = U[side];
      for (Real & value : stored)
        value = ModalConvolutionEngine::HistoryValue(value);
      managers[side]->storeFields(stored.data());
    }
  }
  // computeStress without the loads
  std::vector<Real> stress(UInt side) {
    computeConvolutions(F_k.data(), side);
    for (UInt d = 0; d < 3; ++d)
      for (UInt img = 0; img < 2; ++img)
        F_k[d * (total_nele_fft * 2) + img] = 0.0;
    stresses[side].backwardFFT(F_k.data(), 3);
    stresses[side] *= 1 / (Real)(n_ele[0] * n_ele[1]);
    return stresses[side].getValues();
  }

  std::unique_ptr<SpectralConvolutionManager> managers[2];
  std::vector<Real> U[2];

private:
  // Copy of SpectralModel::computeConvolutions<2>
  void computeConvolutions(Real * F_it, UInt side) {
    managers[side]->computeConvolution(h11u1.data(), 0, 0);
    managers[side]->computeConvolution(h12u1.data(), 0, 2);
    managers[side]->computeConvolution(h12u2.data(), 1, 2);
    managers[side]->computeConvolution(h22u2.data(), 1, 1);
    managers[side]->computeConvolution(h33u3.data(), 2, 3);
    managers[side]->computeConvolution(h11u3.data(), 2, 0);
    managers[side]->computeConvolution(h12u3.data(), 2, 2);
    managers[side]->computeConvolution(h33u1.data(), 0, 3);
    Real *t11u1(h11u1.data()), *t11u3(h11u3.data()), *t12u1(h12u1.data()), *t12u2(h12u2.data()),
      *t12u3(h12u3.data()), *t22u2(h22u2.data()), *t33u1(h33u1.data()), *t33u3(h33u3.data());
    Real * U1_it = U[side].data();
    Real * U2_it = U[side].data() + 2 * (total_nele_fft - 1);
    Real * U3_it = U[side].data() + 4 * (total_nele_fft - 1);
    std::vector<Real> sgn = {1.0, -1.0};
    for (UInt mode = 0; mode < total_nele_fft - 1; ++mode) {
      for (UInt i = 0; i < 2; ++i) {
        *(F_it + 2 + i) = -sgn[side] * (mu[side] * q00[mode]) * *(t11u1 + i) * kk[mode] * kk[mode] / (q00[mode] * q00[mode])
          - sgn[side] * (mu[side] * q00[mode]) * *(t11u3 + i) * kk[mode] * mm[mode] / (q00[mode] * q00[mode])
          - sgn[side] * (mu[side] * q00[mode]) * *(t33u1 + i) * mm[mode] * mm[mode] / (q00[mode] * q00[mode])
          + sgn[side] * (mu[side] * q00[mode]) * *(t33u3 + i) * (kk[mode] * mm[mode]) / (q00[mode] * q00[mode])
          + sgn[1 - i] * (mu[side] * q00[mode]) * *(t12u2 + 1 - i) * (kk[mode]) / q00[mode]
          + sgn[1 - i] * (2 - eta[side]) * mu[side] * (kk[mode]) * *(U2_it + 1 - i);
        *(F_it + 2 * total_nele_fft + 2 + i) = -sgn[side] * (mu[side] * q00[mode]) * *(t22u2 + i)
          + sgn[i] * (mu[side] * q00[mode]) * *(t12u1 + 1 - i) * kk[mode] / q00[mode]
          + sgn[i] * (mu[side] * q00[mode]) * *(t12u3 + 1 - i) * mm[mode] / q00[mode]
          + sgn[i] * (2 - eta[side]) * mu[side] * (kk[mode] * *(U1_it + 1 - i) + mm[mode] * *(U3_it + 1 - i));
        *(F_it + 4 * total_nele_fft + 2 + i) = -sgn[side] * (mu[side] * q00[mode]) * *(t11u1 + i) * kk[mode] * mm[mode] / (q00[mode] * q00[mode])
          - sgn[side] * (mu[side] * q00[mode]) * *(t11u3 + i) * mm[mode] * mm[mode] / (q00[mode] * q00[mode])
          + sgn[side] * (mu[side] * q00[mode]) * *(t33u1 + i) * (kk[mode] * mm[mode]) / (q00[mode] * q00[mode])
          - sgn[side] * (mu[side] * q00[mode]) * *(t33u3 + i) * kk[mode] * kk[mode] / (q00[mode] * q00[mode])
          + sgn[1 - i] * (mu[side] * q00[mode]) * *(t12u2 + 1 - i) * (mm[mode]) / q00[mode]
          + sgn[1 - i] * (2 - eta[side]) * mu[side] * (mm[mode]) * *(U2_it + 1 - i);
      }
      F_it += 2; U1_it += 2; U2_it += 2; U3_it += 2;
      t11u1 += 2; t22u2 += 2; t33u3 += 2; t12u1 += 2; t12u2 += 2; t33u1 += 2; t11u3 += 2; t12u3 += 2;
    }
  }

  std::vector<UInt> n_ele, nele_fft;
  UInt interface_dim, total_nele_fft;
  Real nu[2], mu[2], eta[2];
  std::vector<Real> q00, kk, mm, F_k;
  std::vector<Real> h11u1, h22u2, h33u3, h12u1, h12u2, h12u3, h11u3, h33u1;
  CrackProfile displacements[2], stresses[2];
};

struct ModelCase {
  std::vector<UInt> n_ele;
  std::vector<Real> X;
  Material top, bot;
  UInt ntim;
};

std::unique_ptr<SpectralModel> makeModel(const ModelCase & c, const std::string & dir) {
  std::filesystem::create_directories(dir);
  auto model = std::make_unique<SpectralModel>(c.n_ele, c.ntim, c.X, c.top.nu, c.bot.nu, c.top.E,
                                               c.bot.E, c.top.cs, c.bot.cs, c.top.tcut,
                                               c.bot.tcut, "convolution_test", dir + "/");
  model->initModel();
  return model;
}

std::vector<Real> randomField(std::mt19937_64 & generator, Idx size) {
  std::uniform_real_distribution<Real> uniform(-1e-3, 1e-3);
  std::vector<Real> field(size);
  for (Real & v : field)
    v = uniform(generator);
  return field;
}

// The stress of a side within 1e-11 of the largest value of the formula's
void expectStressNear(const CrackProfile & stress, const std::vector<Real> & expected,
                      const std::string & where) {
  Real scale = 0;
  for (Real v : expected)
    scale = std::max(scale, std::abs(v));
  for (UInt i = 0; i < expected.size(); ++i)
    ASSERT_NEAR(stress[i], expected[i], 1e-11 * scale) << where << ", value " << i;
}

bool bitwiseEqual(const std::vector<Real> & a, const std::vector<Real> & b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Real)) == 0;
}

// dir: output directory of the model, distinct per test (ctest runs tests in parallel)
void compareWithCartesianFormula(const ModelCase & c, UInt nb_steps, const std::string & dir) {
  auto model = makeModel(c, dir);
  CartesianTraction cartesian(c.n_ele, c.ntim, c.X, c.top, c.bot, model->getBeta());
  const CrackProfile * stress[2] = {model->readData(_top_dynamic_stress),
                                    model->readData(_bottom_dynamic_stress)};
  const Idx size = 3 * c.n_ele[0] * c.n_ele[1];

  // Before any push the convolutions are zero, and so are the displacements
  model->computeStress();
  for (UInt side = 0; side < 2; ++side)
    for (Idx i = 0; i < size; ++i)
      ASSERT_EQ((*stress[side])[i], 0.);

  std::mt19937_64 generator(17);
  for (UInt step = 1; step <= nb_steps; ++step) {
    std::vector<Real> displ[2] = {randomField(generator, size), randomField(generator, size)};
    for (UInt side = 0; side < 2; ++side)
      model->setDisplacements(displ[side], side);
    model->fftOnDisplacements();
    model->computeStress();
    cartesian.push(displ[0], displ[1]);

    for (UInt side = 0; side < 2; ++side)
      expectStressNear(*stress[side], cartesian.stress(side),
                       "step " + std::to_string(step) + ", side " + std::to_string(side));

    // computeStress again gives the same bits
    std::vector<Real> first[2] = {stress[0]->getValues(), stress[1]->getValues()};
    model->computeStress();
    for (UInt side = 0; side < 2; ++side)
      ASSERT_TRUE(bitwiseEqual(first[side], stress[side]->getValues())) << "step " << step;
  }
}

} // namespace

/* -------------------------------------------------------------------------- */
// 16x8: Nyquist row and column, k = 0 and m = 0 modes, both signs of m;
// short history lengths (tcut 5 and 7) so that every ring wraps
TEST(SpectralModelConvolutions, Bimaterial3dMatchesCartesianFormula) {
  compareWithCartesianFormula({{16, 8}, {1.0, 0.6}, aluminium, homalite, 0}, 90, "convolution_out_bimaterial_3d");
}

TEST(SpectralModelConvolutions, Homogeneous3dMatchesCartesianFormula) {
  compareWithCartesianFormula({{16, 8}, {1.0, 1.0}, aluminium, aluminium, 0}, 70, "convolution_out_homogeneous_3d");
}

TEST(SpectralModelConvolutions, Bimaterial2dMatchesCartesianFormula) {
  compareWithCartesianFormula({{32, 1}, {1.0, 0.}, homalite, aluminium, 0}, 90, "convolution_out_bimaterial_2d");
}

/* -------------------------------------------------------------------------- */
// pauseModel / restartModel at several block phases: continuing is bitwise
// identical to the uninterrupted run
TEST(SpectralModelConvolutions, PauseRestartContinuesBitwise) {
  const ModelCase c = {{16, 8}, {1.0, 0.6}, aluminium, homalite, 0};
  const UInt B = ModalConvolutionEngine::block_length;
  const Idx size = 3 * c.n_ele[0] * c.n_ele[1];
  const UInt nb_continued = B + 3;

  for (UInt pause : {1u, B, B + 5}) {
    std::mt19937_64 generator(23 + pause);
    std::vector<std::vector<Real>> displ;
    for (UInt step = 0; step < 2 * (pause + nb_continued); ++step)
      displ.push_back(randomField(generator, size));

    auto run_step = [&](SpectralModel & model, UInt step) {
      model.setDisplacements(displ[2 * step], 0);
      model.setDisplacements(displ[2 * step + 1], 1);
      model.fftOnDisplacements();
      model.computeStress();
    };
    auto stresses = [](SpectralModel & model) {
      const CrackProfile * top = model.readData(_top_dynamic_stress);
      const CrackProfile * bot = model.readData(_bottom_dynamic_stress);
      std::vector<Real> s = top->getValues();
      s.insert(s.end(), bot->getValues().begin(), bot->getValues().end());
      return s;
    };

    // Uninterrupted run, pausing (writing files) on the way
    std::vector<std::vector<Real>> reference;
    {
      auto model = makeModel(c, "convolution_restart_out");
      for (UInt step = 0; step < pause + nb_continued; ++step) {
        run_step(*model, step);
        reference.push_back(stresses(*model));
        if (step + 1 == pause)
          model->pauseModel();
      }
    }

    auto model = makeModel(c, "convolution_restart_out");
    model->restartModel();
    EXPECT_EQ(model->getCurrentTimeStep(), pause + 1);

    for (UInt step = pause; step < pause + nb_continued; ++step) {
      run_step(*model, step);
      ASSERT_TRUE(bitwiseEqual(stresses(*model), reference[step]))
        << "pause " << pause << ", step " << step + 1;
    }
  }
}
