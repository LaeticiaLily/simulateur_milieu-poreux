#include "porous/solver.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {

// Pure diffusion in the sand of the course: D = 0.7 * 1e-9 m^2/s.
const porous::TransportCoefficients diffusion{7.0e-10, 7.0e-10, 0.0, 0.0};

TEST(SolverTest, UniformFieldStaysUniform) {
    const porous::Grid grid(10, 8, 0.01, 0.008);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid, 3.0);
    for (int n = 0; n < 10; ++n) {
        solver.step(c, solver.max_stable_time_step());
    }
    for (double value : c.values()) {
        EXPECT_DOUBLE_EQ(value, 3.0);
    }
}

}  // namespace
