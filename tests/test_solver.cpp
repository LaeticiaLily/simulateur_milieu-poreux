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

TEST(SolverTest, SingleStepMatchesHandCalculation) {
    // 3 x 3 cells of 1 mm, unit concentration in the centre cell.
    const porous::Grid grid(3, 3, 3.0e-3, 3.0e-3);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid);
    c(1, 1) = 1.0;
    const double dt = 100.0;
    solver.step(c, dt);
    const double k = dt * 7.0e-10 / 1.0e-6;  // exchange with one neighbour: 0.07
    EXPECT_NEAR(c(1, 1), 1.0 - 4.0 * k, 1.0e-15);
    EXPECT_NEAR(c(0, 1), k, 1.0e-15);
    EXPECT_NEAR(c(2, 1), k, 1.0e-15);
    EXPECT_NEAR(c(1, 0), k, 1.0e-15);
    EXPECT_NEAR(c(1, 2), k, 1.0e-15);
    EXPECT_DOUBLE_EQ(c(0, 0), 0.0);  // diagonal cells are not neighbours
}

TEST(SolverTest, MassIsConservedWithImpermeableWalls) {
    const porous::Grid grid(50, 40, 0.05, 0.04);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid);
    c(10, 30) = 5.0;
    c(45, 2) = 1.0;  // close to a corner, so solute reaches the walls
    const double initial = solver.mass(c);
    for (int n = 0; n < 2000; ++n) {
        solver.step(c, 0.9 * solver.max_stable_time_step());
    }
    EXPECT_NEAR(solver.mass(c), initial, 1.0e-12 * initial);
}

TEST(SolverTest, CentredPeakSpreadsSymmetrically) {
    const porous::Grid grid(21, 21, 0.021, 0.021);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid);
    c(10, 10) = 1.0;
    for (int n = 0; n < 50; ++n) {
        solver.step(c, solver.max_stable_time_step());
    }
    for (long k = 1; k <= 10; ++k) {
        EXPECT_NEAR(c(10 - k, 10), c(10 + k, 10), 1.0e-15);
        EXPECT_NEAR(c(10, 10 - k), c(10, 10 + k), 1.0e-15);
        EXPECT_NEAR(c(10 + k, 10), c(10, 10 + k), 1.0e-15);  // Dxx = Dyy
    }
}

}  // namespace
