#pragma once

#include <array>

namespace stomp {

struct FlashResult {
  std::array<double, 4> x_oil{};
  std::array<double, 4> y_gas{};
  double beta{0.0};
};

struct FluidSystem {
  double p_ref{2.5e7};
  double swc{0.18}, sor{0.14}, sgr{0.06};
  double nw{2.0}, no{2.0}, ng{2.0};

  double mu_ref_w{0.5e-3};
  double mu_ref_o{1.2e-3};
  double mu_ref_g{0.07e-3};

  double c_w{4e-10};
  double c_o{1e-9};
  double c_g{2e-8};

  double phase_viscosity_water(double p) const;
  double phase_viscosity_oil(double p) const;
  double phase_viscosity_gas(double p) const;

  std::array<double, 3> relperm(double sw, double so, double sg) const;
  FlashResult flash_cell(const std::array<double, 4>& z, double p) const;
};

}  // namespace stomp
