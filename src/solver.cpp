#include "porous/solver.hpp"

#include <cmath>
#include <stdexcept>

#include "porous/stability.hpp"

namespace porous {

namespace {

/// Upwind advective flux through a face, from the cells on its two sides.
double upwind_flux(double velocity, double c_before, double c_after) noexcept {
    return velocity * (velocity > 0.0 ? c_before : c_after);
}

}  // namespace

Solver::Solver(const Grid& grid, const TransportCoefficients& coefficients,
               double inflow_concentration)
    : grid_(grid),
      coefficients_(coefficients),
      inflow_(inflow_concentration),
      max_dt_(porous::max_stable_time_step(grid, coefficients)),
      next_(grid) {
    if (!std::isfinite(inflow_concentration) || inflow_concentration < 0.0) {
        throw std::invalid_argument("Solver: inflow concentration must be finite and >= 0");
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
    const double vx = coefficients_.vx;
    const double vy = coefficients_.vy;
    // Exchange rate with one neighbour: D / h^2 for a face at distance h.
    const double kx = dt * coefficients_.dxx / (dx * dx);
    const double ky = dt * coefficients_.dyy / (dy * dy);

    for (long j = 0; j < ny; ++j) {
        for (long i = 0; i < nx; ++i) {
            const double c = concentration(i, j);
            // Dispersion: a missing neighbour is an impermeable wall.
            const double west = (i > 0) ? concentration(i - 1, j) - c : 0.0;
            const double east = (i + 1 < nx) ? concentration(i + 1, j) - c : 0.0;
            const double south = (j > 0) ? concentration(i, j - 1) - c : 0.0;
            const double north = (j + 1 < ny) ? concentration(i, j + 1) - c : 0.0;

            // Advection: outside the domain, the upstream side carries the
            // inflow concentration; the downstream side is never used.
            const double c_west = (i > 0) ? concentration(i - 1, j) : inflow_;
            const double c_east = (i + 1 < nx) ? concentration(i + 1, j) : inflow_;
            const double c_south = (j > 0) ? concentration(i, j - 1) : inflow_;
            const double c_north = (j + 1 < ny) ? concentration(i, j + 1) : inflow_;
            const double flux_in_x = upwind_flux(vx, c_west, c) - upwind_flux(vx, c, c_east);
            const double flux_in_y = upwind_flux(vy, c_south, c) - upwind_flux(vy, c, c_north);

            next_(i, j) = c + kx * (west + east) + ky * (south + north) +
                          dt * (flux_in_x / dx + flux_in_y / dy);
        }
    }
    concentration.swap(next_);
}

double Solver::mass(const Field& concentration) const noexcept {
    return concentration.sum() * grid_.cell_area();
}

}  // namespace porous
