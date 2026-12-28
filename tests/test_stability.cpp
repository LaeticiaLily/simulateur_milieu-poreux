#include "porous/stability.hpp"

#include <gtest/gtest.h>

#include <cmath>

namespace {

// Sand of the course: tau = 0.7, alpha_L = 5 mm, alpha_T = 0.5 mm, 1 mm cells.
const porous::Grid millimetre_grid(100, 100, 0.1, 0.1);

porous::TransportCoefficients sand_coefficients(double velocity_x) {
    porous::TransportParameters params;
    params.molecular_diffusion = 1.0e-9;
    params.tortuosity_factor = 0.7;
    params.longitudinal_dispersivity = 5.0e-3;
    params.transverse_dispersivity = 5.0e-4;
    params.velocity_x = velocity_x;
    return porous::compute_coefficients(params);
}

TEST(StabilityTest, PureDiffusionLimitMatchesHandCalculation) {
    // 1 / (4 * 7e-10 / 1e-6) = 357.142857... s
    const double dt = porous::max_stable_time_step(millimetre_grid, sand_coefficients(0.0));
    EXPECT_NEAR(dt, 1.0 / 2.8e-3, 1.0e-9);
}

TEST(StabilityTest, AdvectionDispersionLimitMatchesHandCalculation) {
    // 1 / (2 * 1.45e-9 / 1e-6 + 2 * 7.75e-10 / 1e-6 + 1.5e-7 / 1e-3) = 217.391304... s
    const double dt = porous::max_stable_time_step(millimetre_grid, sand_coefficients(1.5e-7));
    EXPECT_NEAR(dt, 1.0 / 4.6e-3, 1.0e-9);
}

TEST(StabilityTest, HalvingCellSizeDividesDiffusiveLimitByFour) {
    const porous::Grid fine_grid(200, 200, 0.1, 0.1);
    const porous::TransportCoefficients c = sand_coefficients(0.0);
    const double coarse = porous::max_stable_time_step(millimetre_grid, c);
    const double fine = porous::max_stable_time_step(fine_grid, c);
    EXPECT_NEAR(coarse / fine, 4.0, 1.0e-12);
}

TEST(StabilityTest, NoTransportGivesUnboundedTimeStep) {
    const porous::TransportCoefficients still{0.0, 0.0, 0.0, 0.0};
    EXPECT_TRUE(std::isinf(porous::max_stable_time_step(millimetre_grid, still)));
}

}  // namespace
