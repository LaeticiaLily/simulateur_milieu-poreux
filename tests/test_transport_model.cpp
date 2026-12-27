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

TEST(TransportModelTest, FlowAlongXAddsLongitudinalAndTransverseDispersion) {
    porous::TransportParameters params = sand_parameters();
    params.velocity_x = 1.5e-7;
    const porous::TransportCoefficients c = porous::compute_coefficients(params);
    EXPECT_DOUBLE_EQ(c.dxx, 7.0e-10 + 5.0e-3 * 1.5e-7);
    EXPECT_DOUBLE_EQ(c.dyy, 7.0e-10 + 5.0e-4 * 1.5e-7);
    EXPECT_DOUBLE_EQ(c.vx, 1.5e-7);
    EXPECT_DOUBLE_EQ(c.vy, 0.0);
}

TEST(TransportModelTest, FlowAlongYSwapsDispersionAxes) {
    porous::TransportParameters params = sand_parameters();
    params.velocity_y = 1.5e-7;
    const porous::TransportCoefficients c = porous::compute_coefficients(params);
    EXPECT_DOUBLE_EQ(c.dxx, 7.0e-10 + 5.0e-4 * 1.5e-7);
    EXPECT_DOUBLE_EQ(c.dyy, 7.0e-10 + 5.0e-3 * 1.5e-7);
}

TEST(TransportModelTest, DispersionDoesNotDependOnFlowDirectionSign) {
    porous::TransportParameters forward = sand_parameters();
    forward.velocity_x = 1.5e-7;
    porous::TransportParameters backward = sand_parameters();
    backward.velocity_x = -1.5e-7;
    const porous::TransportCoefficients f = porous::compute_coefficients(forward);
    const porous::TransportCoefficients b = porous::compute_coefficients(backward);
    EXPECT_DOUBLE_EQ(f.dxx, b.dxx);
    EXPECT_DOUBLE_EQ(f.dyy, b.dyy);
    EXPECT_DOUBLE_EQ(b.vx, -1.5e-7);
}

TEST(TransportModelTest, RejectsNonPhysicalParameters) {
    porous::TransportParameters params = sand_parameters();
    params.molecular_diffusion = -1.0e-9;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);

    params = sand_parameters();
    params.tortuosity_factor = 0.0;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);

    params = sand_parameters();
    params.tortuosity_factor = 1.5;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);

    params = sand_parameters();
    params.longitudinal_dispersivity = -1.0e-3;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);

    params = sand_parameters();
    params.transverse_dispersivity = -1.0e-4;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);
}

TEST(TransportModelTest, RejectsVelocityNotAlignedWithAnAxis) {
    porous::TransportParameters params = sand_parameters();
    params.velocity_x = 1.0e-7;
    params.velocity_y = 1.0e-7;
    EXPECT_THROW(porous::compute_coefficients(params), std::invalid_argument);
}

}  // namespace
