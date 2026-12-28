#include "porous/solver.hpp"

#include <stdexcept>

#include "porous/stability.hpp"

namespace porous {

Solver::Solver(const Grid& grid, const TransportCoefficients& coefficients)
    : grid_(grid),
      coefficients_(coefficients),
      max_dt_(porous::max_stable_time_step(grid, coefficients)),
      next_(grid) {
    if (coefficients.vx != 0.0 || coefficients.vy != 0.0) {
        throw std::invalid_argument("Solver: advection is not supported yet");
    }
}

void Solver::step(Field& concentration, double dt) {
    if (!(dt > 0.0) || dt > max_dt_) {
        throw std::invalid_argument("Solver: time step outside (0, stability limit]");
    }

    const long nx = concentration.nx();
    const long ny = concentration.ny();
    if (nx != next_.nx() || ny != next_.ny()) {
        throw std::invalid_argument("Solver: field does not match the grid");
    }
    const double dx = grid_.dx();
    const double dy = grid_.dy();
    // Exchange rate with one neighbour: D / h^2 for a face at distance h.
    const double kx = dt * coefficients_.dxx / (dx * dx);
    const double ky = dt * coefficients_.dyy / (dy * dy);

    for (long j = 0; j < ny; ++j) {
        for (long i = 0; i < nx; ++i) {
            const double c = concentration(i, j);
            // A missing neighbour is an impermeable wall: no exchange.
            const double west = (i > 0) ? concentration(i - 1, j) - c : 0.0;
            const double east = (i + 1 < nx) ? concentration(i + 1, j) - c : 0.0;
            const double south = (j > 0) ? concentration(i, j - 1) - c : 0.0;
            const double north = (j + 1 < ny) ? concentration(i, j + 1) - c : 0.0;
            next_(i, j) = c + kx * (west + east) + ky * (south + north);
        }
    }
    concentration.swap(next_);
}

double Solver::mass(const Field& concentration) const noexcept {
    return concentration.sum() * grid_.cell_area();
}

}  // namespace porous
