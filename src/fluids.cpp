#include "stomp/fluids.hpp"

#include <algorithm>
#include <cmath>

namespace stomp {

double FluidSystem::phase_viscosity_water(double p) const {
  return mu_ref_w * std::exp(0.2 * c_w * (p - p_ref));
}
double FluidSystem::phase_viscosity_oil(double p) const {
  return mu_ref_o * std::exp(0.2 * c_o * (p - p_ref));
}
double FluidSystem::phase_viscosity_gas(double p) const {
  return mu_ref_g * std::exp(0.2 * c_g * (p - p_ref));
}

std::array<double, 3> FluidSystem::relperm(double sw, double so, double sg) const {
  const double sden = 1.0 - swc - sor - sgr;
  const double swe = std::clamp((sw - swc) / sden, 0.0, 1.0);
  const double soe = std::clamp((so - sor) / sden, 0.0, 1.0);
  const double sge = std::clamp((sg - sgr) / sden, 0.0, 1.0);
  return {std::pow(swe, nw), std::pow(soe, no), std::pow(sge, ng)};
}

FlashResult FluidSystem::flash_cell(const std::array<double, 4>& zin, double p) const {
  FlashResult out{};
  std::array<double, 4> z = zin;
  double zsum = 0.0;
  for (double& zi : z) {
    zi = std::max(zi, 1e-12);
    zsum += zi;
  }
  for (double& zi : z) zi /= zsum;

  const double pf = std::clamp(p_ref / std::max(p, 1e5), 0.5, 2.5);
  const std::array<double, 4> K{2.0 * pf, 1.5 * pf, 0.08, 1e-6};

  double beta = 0.35;
  for (int it = 0; it < 12; ++it) {
    double rr = 0.0;
    double drr = 0.0;
    for (int c = 0; c < 4; ++c) {
      const double den = std::max(1.0 + beta * (K[c] - 1.0), 1e-12);
      rr += z[c] * (K[c] - 1.0) / den;
      drr -= z[c] * std::pow(K[c] - 1.0, 2) / (den * den);
    }
    if (std::abs(drr) < 1e-12) break;
    beta = std::clamp(beta - rr / drr, 0.0, 1.0);
  }

  double sx = 0.0;
  double sy = 0.0;
  for (int c = 0; c < 4; ++c) {
    const double den = std::max(1.0 + beta * (K[c] - 1.0), 1e-12);
    out.x_oil[c] = z[c] / den;
    out.y_gas[c] = K[c] * out.x_oil[c];
    sx += out.x_oil[c];
    sy += out.y_gas[c];
  }
  for (int c = 0; c < 4; ++c) {
    out.x_oil[c] /= std::max(sx, 1e-12);
    out.y_gas[c] /= std::max(sy, 1e-12);
  }
  out.beta = beta;
  return out;
}

}  // namespace stomp
