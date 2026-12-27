#include "porous/transport_model.hpp"

#include <cmath>
#include <stdexcept>

namespace porous {

TransportCoefficients compute_coefficients(const TransportParameters& params) {
    if (!(params.molecular_diffusion >= 0.0)) {
        throw std::invalid_argument("molecular diffusion must be non-negative");
    }
    if (!(params.tortuosity_factor > 0.0) || params.tortuosity_factor > 1.0) {
        throw std::invalid_argument("tortuosity factor must lie in (0, 1]");
    }
    if (!(params.longitudinal_dispersivity >= 0.0) ||
        !(params.transverse_dispersivity >= 0.0)) {
        throw std::invalid_argument("dispersivities must be non-negative");
    }
    if (params.velocity_x != 0.0 && params.velocity_y != 0.0) {
        throw std::invalid_argument(
            "only axis-aligned velocities are supported (diagonal dispersion)");
    }

    const double vx = params.velocity_x;
    const double vy = params.velocity_y;
    const double effective = params.tortuosity_factor * params.molecular_diffusion;
    const double aL = params.longitudinal_dispersivity;
    const double aT = params.transverse_dispersivity;

    // For axis-aligned flow, v_i v_j / |v| reduces to |v_i| on the flow axis.
    TransportCoefficients c{};
    c.vx = vx;
    c.vy = vy;
    c.dxx = effective + aL * std::abs(vx) + aT * std::abs(vy);
    c.dyy = effective + aT * std::abs(vx) + aL * std::abs(vy);
    return c;
}

}  // namespace porous
