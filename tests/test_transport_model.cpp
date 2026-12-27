#include "porous/transport_model.hpp"

#include <gtest/gtest.h>

#include <stdexcept>

namespace {

// Representative values for a saturated sand, in SI units.
porous::TransportParameters sand_parameters() {
    porous::TransportParameters params;
    params.molecular_diffusion = 1.0e-9;
    params.tortuosity_factor = 0.7;
    params.longitudinal_dispersivity = 5.0e-3;
    params.transverse_dispersivity = 5.0e-4;
    return params;
}

TEST(TransportModelTest, PureDiffusionIsReducedByTortuosity) {
    const porous::TransportCoefficients c = porous::compute_coefficients(sand_parameters());
    EXPECT_DOUBLE_EQ(c.dxx, 7.0e-10);
    EXPECT_DOUBLE_EQ(c.dyy, 7.0e-10);
    EXPECT_DOUBLE_EQ(c.vx, 0.0);
    EXPECT_DOUBLE_EQ(c.vy, 0.0);
}

}  // namespace
