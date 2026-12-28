#include "porous/stability.hpp"

#include <cmath>
#include <limits>

namespace porous {

double max_stable_time_step(const Grid& grid, const TransportCoefficients& coefficients) {
    const double dx = grid.dx();
    const double dy = grid.dy();
    const double rate = 2.0 * coefficients.dxx / (dx * dx) + 2.0 * coefficients.dyy / (dy * dy) +
                        std::abs(coefficients.vx) / dx + std::abs(coefficients.vy) / dy;
    if (rate == 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return 1.0 / rate;
}

}  // namespace porous
