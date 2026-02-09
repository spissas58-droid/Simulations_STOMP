#include <iomanip>
#include <iostream>
#include <vector>

#include "stomp/solver.hpp"

int main() {
  using namespace stomp;

  CartesianGrid3D grid(16, 16, 4, 30.0, 30.0, 6.0, 220e-15, 180e-15, 25e-15, 0.20);
  FluidSystem fluids;

  const Well injector{"INJ_CO2", grid.cell_index(1, 1, 2), true, 350.0, {0.90, 0.10, 0.0, 0.0}};
  const Well producer{"PRD_1", grid.cell_index(14, 14, 2), false, 350.0, {0.0, 0.0, 0.0, 0.0}};

  CompositionalReservoirSimulator sim(grid, fluids, std::vector<Well>{injector, producer});
  const auto hist = sim.run(80, 1.0, 10);

  for (const auto& row : hist) {
    std::cout << "step=" << std::setw(3) << row.step << " "
              << "time=" << std::fixed << std::setprecision(1) << std::setw(6) << row.time_days
              << " days "
              << "p_avg=" << std::setprecision(2) << std::setw(10) << row.p_avg_bar << " bar "
              << "sg_avg=" << std::setprecision(4) << row.sg_avg << " "
              << "zco2_avg=" << std::setprecision(4) << row.zco2_avg << '\n';
  }

  return 0;
}
