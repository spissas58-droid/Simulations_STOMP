#pragma once

#include <cstddef>
#include <vector>

namespace stomp {

struct CartesianGrid3D {
  int nx{0}, ny{0}, nz{0};
  double dx{0.0}, dy{0.0}, dz{0.0};
  double permx{0.0}, permy{0.0}, permz{0.0};
  double porosity{0.0};

  std::size_t n{0};
  double cell_volume{0.0};
  double pore_volume{0.0};

  std::vector<int> neigh_rows;
  std::vector<int> neigh_cols;
  std::vector<double> transmissibility;

  CartesianGrid3D(int nx_, int ny_, int nz_, double dx_, double dy_, double dz_,
                  double permx_, double permy_, double permz_, double porosity_);

  int cell_index(int i, int j, int k) const;

 private:
  void build_neighbors();
};

}  // namespace stomp
