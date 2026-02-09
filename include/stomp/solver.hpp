#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "stomp/fluids.hpp"
#include "stomp/grid.hpp"

namespace stomp {

struct Well {
  std::string name;
  int cell{0};
  bool injector{true};
  double rate_m3_day{0.0};
  std::array<double, 4> composition{1.0, 0.0, 0.0, 0.0};

  double rate_m3_s() const { return rate_m3_day / 86400.0; }
};

struct SimulatorState {
  std::vector<double> pressure;
  std::vector<double> sw;
  std::vector<double> so;
  std::vector<double> sg;
  std::vector<std::array<double, 4>> z;
};

struct Summary {
  int step{0};
  double time_days{0.0};
  double p_avg_bar{0.0};
  double sg_avg{0.0};
  double zco2_avg{0.0};
};

class CompositionalReservoirSimulator {
 public:
  CompositionalReservoirSimulator(CartesianGrid3D grid, FluidSystem fluids,
                                  std::vector<Well> wells, double p_init_pa = 2.5e7);

  void step(double dt_days);
  std::vector<Summary> run(int n_steps, double dt_days, int report_every);

 private:
  CartesianGrid3D grid_;
  FluidSystem fluids_;
  std::vector<Well> wells_;
  SimulatorState state_;
  std::vector<std::array<double, 4>> well_source_;

  std::array<std::vector<double>, 3> mobilities() const;
  std::vector<double> neighbor_sum(const std::vector<double>& coeff,
                                   const std::vector<double>& x) const;
  std::vector<double> build_total_well_rates();
  void pressure_step(double dt_s);
  void transport_step(double dt_s);
  Summary summary(int step, double dt_days) const;
};

}  // namespace stomp
