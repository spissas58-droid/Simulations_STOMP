#include "stomp/solver.hpp"

#include <algorithm>

namespace stomp {

CompositionalReservoirSimulator::CompositionalReservoirSimulator(
    CartesianGrid3D grid, FluidSystem fluids, std::vector<Well> wells, double p_init_pa)
    : grid_(std::move(grid)), fluids_(fluids), wells_(std::move(wells)) {
  state_.pressure.assign(grid_.n, p_init_pa);
  state_.sw.assign(grid_.n, 0.22);
  state_.sg.assign(grid_.n, 0.05);
  state_.so.assign(grid_.n, 0.73);
  state_.z.assign(grid_.n, {0.03, 0.22, 0.50, 0.25});
  well_source_.assign(grid_.n, {0.0, 0.0, 0.0, 0.0});
}

std::array<std::vector<double>, 3> CompositionalReservoirSimulator::mobilities() const {
  std::array<std::vector<double>, 3> mob;
  mob[0].reserve(grid_.n);
  mob[1].reserve(grid_.n);
  mob[2].reserve(grid_.n);

  for (std::size_t i = 0; i < grid_.n; ++i) {
    const auto kr = fluids_.relperm(state_.sw[i], state_.so[i], state_.sg[i]);
    mob[0].push_back(kr[0] / std::max(fluids_.phase_viscosity_water(state_.pressure[i]), 1e-12));
    mob[1].push_back(kr[1] / std::max(fluids_.phase_viscosity_oil(state_.pressure[i]), 1e-12));
    mob[2].push_back(kr[2] / std::max(fluids_.phase_viscosity_gas(state_.pressure[i]), 1e-12));
  }
  return mob;
}

std::vector<double> CompositionalReservoirSimulator::neighbor_sum(const std::vector<double>& coeff,
                                                                  const std::vector<double>& x) const {
  std::vector<double> out(grid_.n, 0.0);
  for (std::size_t e = 0; e < grid_.neigh_rows.size(); ++e) {
    out[grid_.neigh_rows[e]] += coeff[e] * x[grid_.neigh_cols[e]];
  }
  return out;
}

std::vector<double> CompositionalReservoirSimulator::build_total_well_rates() {
  std::vector<double> q(grid_.n, 0.0);
  std::fill(well_source_.begin(), well_source_.end(), std::array<double, 4>{0.0, 0.0, 0.0, 0.0});

  for (const auto& w : wells_) {
    if (w.injector) {
      q[w.cell] += w.rate_m3_s();
      for (int c = 0; c < 4; ++c) well_source_[w.cell][c] += w.rate_m3_s() * w.composition[c];
    } else {
      const double qr = std::abs(w.rate_m3_s());
      q[w.cell] -= qr;
      for (int c = 0; c < 4; ++c) well_source_[w.cell][c] -= qr * state_.z[w.cell][c];
    }
  }
  return q;
}

void CompositionalReservoirSimulator::pressure_step(double dt_s) {
  const auto mob = mobilities();
  std::vector<double> lam_t(grid_.n, 0.0);
  for (std::size_t i = 0; i < grid_.n; ++i) lam_t[i] = mob[0][i] + mob[1][i] + mob[2][i];

  std::vector<double> coeff;
  coeff.reserve(grid_.transmissibility.size());
  for (std::size_t e = 0; e < grid_.transmissibility.size(); ++e) {
    const auto i = static_cast<std::size_t>(grid_.neigh_rows[e]);
    const auto j = static_cast<std::size_t>(grid_.neigh_cols[e]);
    coeff.push_back(grid_.transmissibility[e] * 0.5 * (lam_t[i] + lam_t[j]));
  }

  std::vector<double> diag(grid_.n, 0.0), rhs(grid_.n, 0.0);
  for (std::size_t e = 0; e < grid_.neigh_rows.size(); ++e) {
    const auto i = static_cast<std::size_t>(grid_.neigh_rows[e]);
    const auto j = static_cast<std::size_t>(grid_.neigh_cols[e]);
    diag[i] += coeff[e];
    rhs[i] += coeff[e] * state_.pressure[j];
  }

  for (std::size_t i = 0; i < grid_.n; ++i) {
    const double ct = state_.sw[i] * fluids_.c_w + state_.so[i] * fluids_.c_o + state_.sg[i] * fluids_.c_g;
    const double accum = grid_.pore_volume * std::max(ct, 1e-11) / std::max(dt_s, 1e-8);
    diag[i] += accum;
    rhs[i] += accum * state_.pressure[i];
  }

  const auto q = build_total_well_rates();
  for (std::size_t i = 0; i < grid_.n; ++i) rhs[i] += q[i];

  auto p_new = state_.pressure;
  for (int it = 0; it < 40; ++it) {
    const auto neigh = neighbor_sum(coeff, p_new);
    for (std::size_t i = 0; i < grid_.n; ++i) p_new[i] = (rhs[i] + neigh[i]) / std::max(diag[i], 1e-12);
  }
  state_.pressure = std::move(p_new);
}

void CompositionalReservoirSimulator::transport_step(double dt_s) {
  const auto mob = mobilities();
  std::vector<double> lam_t(grid_.n, 0.0);
  for (std::size_t i = 0; i < grid_.n; ++i) lam_t[i] = mob[0][i] + mob[1][i] + mob[2][i];

  std::vector<std::array<double, 4>> x_hc(grid_.n);
  std::vector<double> beta(grid_.n, 0.0);
  for (std::size_t i = 0; i < grid_.n; ++i) {
    const auto fl = fluids_.flash_cell(state_.z[i], state_.pressure[i]);
    beta[i] = fl.beta;
    for (int c = 0; c < 4; ++c) x_hc[i][c] = (1.0 - fl.beta) * fl.x_oil[c] + fl.beta * fl.y_gas[c];
  }

  std::vector<std::array<double, 4>> comp_div(grid_.n, {0.0, 0.0, 0.0, 0.0});
  for (std::size_t e = 0; e < grid_.transmissibility.size(); ++e) {
    const auto i = static_cast<std::size_t>(grid_.neigh_rows[e]);
    const auto j = static_cast<std::size_t>(grid_.neigh_cols[e]);
    const double v = grid_.transmissibility[e] * 0.5 * (lam_t[i] + lam_t[j]) *
                     (state_.pressure[i] - state_.pressure[j]);
    const std::size_t up = v >= 0.0 ? i : j;
    for (int c = 0; c < 4; ++c) {
      const double flux = v * x_hc[up][c];
      comp_div[i][c] += flux;
      comp_div[j][c] -= flux;
    }
  }

  const auto z_old = state_.z;
  for (std::size_t i = 0; i < grid_.n; ++i) {
    double zsum = 0.0;
    for (int c = 0; c < 4; ++c) {
      state_.z[i][c] += dt_s / std::max(grid_.pore_volume, 1e-12) * (-comp_div[i][c] + well_source_[i][c]);
      state_.z[i][c] = std::clamp(state_.z[i][c], 1e-8, 1.0);
      zsum += state_.z[i][c];
    }
    for (int c = 0; c < 4; ++c) state_.z[i][c] /= zsum;

    state_.sw[i] = std::clamp(state_.z[i][3], fluids_.swc, 1.0 - fluids_.sor);
    const double hc = std::max(1.0 - state_.sw[i], 1e-8);
    state_.sg[i] = std::clamp(beta[i] * hc, fluids_.sgr, 1.0);
    state_.so[i] = std::max(1.0 - state_.sw[i] - state_.sg[i], fluids_.sor);

    const double ts = state_.sw[i] + state_.so[i] + state_.sg[i];
    state_.sw[i] /= ts;
    state_.so[i] /= ts;
    state_.sg[i] /= ts;

    constexpr double damping = 0.15;
    zsum = 0.0;
    for (int c = 0; c < 4; ++c) {
      state_.z[i][c] = (1.0 - damping) * state_.z[i][c] + damping * z_old[i][c];
      zsum += state_.z[i][c];
    }
    for (int c = 0; c < 4; ++c) state_.z[i][c] /= zsum;
  }
}

void CompositionalReservoirSimulator::step(double dt_days) {
  const double dt_s = dt_days * 86400.0;
  pressure_step(dt_s);
  transport_step(dt_s);
}

std::vector<Summary> CompositionalReservoirSimulator::run(int n_steps, double dt_days,
                                                          int report_every) {
  std::vector<Summary> hist;
  for (int step_id = 1; step_id <= n_steps; ++step_id) {
    step(dt_days);
    if (step_id % report_every == 0) hist.push_back(summary(step_id, dt_days));
  }
  return hist;
}

Summary CompositionalReservoirSimulator::summary(int step, double dt_days) const {
  Summary s;
  s.step = step;
  s.time_days = step * dt_days;
  for (std::size_t i = 0; i < grid_.n; ++i) {
    s.p_avg_bar += state_.pressure[i] / 1e5;
    s.sg_avg += state_.sg[i];
    s.zco2_avg += state_.z[i][0];
  }
  s.p_avg_bar /= static_cast<double>(grid_.n);
  s.sg_avg /= static_cast<double>(grid_.n);
  s.zco2_avg /= static_cast<double>(grid_.n);
  return s;
}

}  // namespace stomp
