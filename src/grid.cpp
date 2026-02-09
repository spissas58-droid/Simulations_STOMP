#include "stomp/grid.hpp"

namespace stomp {

CartesianGrid3D::CartesianGrid3D(int nx_, int ny_, int nz_, double dx_, double dy_,
                                 double dz_, double permx_, double permy_,
                                 double permz_, double porosity_)
    : nx(nx_),
      ny(ny_),
      nz(nz_),
      dx(dx_),
      dy(dy_),
      dz(dz_),
      permx(permx_),
      permy(permy_),
      permz(permz_),
      porosity(porosity_) {
  n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);
  cell_volume = dx * dy * dz;
  pore_volume = cell_volume * porosity;
  build_neighbors();
}

int CartesianGrid3D::cell_index(int i, int j, int k) const {
  return i + nx * (j + ny * k);
}

void CartesianGrid3D::build_neighbors() {
  const double tx = permx * dy * dz / dx;
  const double ty = permy * dx * dz / dy;
  const double tz = permz * dx * dy / dz;

  for (int k = 0; k < nz; ++k) {
    for (int j = 0; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        const int c = cell_index(i, j, k);
        if (i + 1 < nx) {
          const int nbh = cell_index(i + 1, j, k);
          neigh_rows.push_back(c);
          neigh_cols.push_back(nbh);
          transmissibility.push_back(tx);
          neigh_rows.push_back(nbh);
          neigh_cols.push_back(c);
          transmissibility.push_back(tx);
        }
        if (j + 1 < ny) {
          const int nbh = cell_index(i, j + 1, k);
          neigh_rows.push_back(c);
          neigh_cols.push_back(nbh);
          transmissibility.push_back(ty);
          neigh_rows.push_back(nbh);
          neigh_cols.push_back(c);
          transmissibility.push_back(ty);
        }
        if (k + 1 < nz) {
          const int nbh = cell_index(i, j, k + 1);
          neigh_rows.push_back(c);
          neigh_cols.push_back(nbh);
          transmissibility.push_back(tz);
          neigh_rows.push_back(nbh);
          neigh_cols.push_back(c);
          transmissibility.push_back(tz);
        }
      }
    }
  }
}

}  // namespace stomp
