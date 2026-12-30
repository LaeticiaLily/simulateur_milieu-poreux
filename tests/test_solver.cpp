#include "porous/solver.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace {

// Pure diffusion in the sand of the course: D = 0.7 * 1e-9 m^2/s.
const porous::TransportCoefficients diffusion{7.0e-10, 7.0e-10, 0.0, 0.0};

// Same sand with water flowing along x at v = 1.5e-7 m/s:
// D_L = 7e-10 + 5e-3 * 1.5e-7 and D_T = 7e-10 + 5e-4 * 1.5e-7.
const porous::TransportCoefficients flow{1.45e-9, 7.75e-10, 1.5e-7, 0.0};

// Block of unit concentration, centred along y, 20 cells from the inlet.
porous::Field plume(const porous::Grid& grid) {
    porous::Field c(grid);
    for (long j = 8; j < 12; ++j) {
        for (long i = 20; i < 25; ++i) {
            c(i, j) = 1.0;
        }
    }
    return c;
}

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

TEST(SolverTest, ConcentrationStaysWithinInitialBounds) {
    const porous::Grid grid(30, 30, 0.03, 0.03);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid);
    for (long i = 5; i < 15; ++i) {
        c(i, 12) = 2.0;  // a sharp front, the hardest case for oscillations
    }
    for (int n = 0; n < 200; ++n) {
        solver.step(c, solver.max_stable_time_step());
        const auto [lowest, highest] = std::minmax_element(c.values().begin(), c.values().end());
        ASSERT_GE(*lowest, 0.0);
        ASSERT_LE(*highest, 2.0);
    }
}

TEST(SolverTest, RejectsInvalidTimeStep) {
    const porous::Grid grid(10, 10, 0.01, 0.01);
    porous::Solver solver(grid, diffusion);
    porous::Field c(grid);
    EXPECT_THROW(solver.step(c, 0.0), std::invalid_argument);
    EXPECT_THROW(solver.step(c, -1.0), std::invalid_argument);
    EXPECT_THROW(solver.step(c, 1.01 * solver.max_stable_time_step()), std::invalid_argument);
}

TEST(SolverTest, UniformFieldStaysUniformWithFlow) {
    const porous::Grid grid(10, 8, 0.01, 0.008);
    // The water entering upstream has the same concentration as the field.
    porous::Solver solver(grid, flow, 3.0);
    porous::Field c(grid, 3.0);
    for (int n = 0; n < 10; ++n) {
        solver.step(c, solver.max_stable_time_step());
    }
    for (double value : c.values()) {
        EXPECT_NEAR(value, 3.0, 1.0e-12);
    }
}

TEST(SolverTest, AdvectionStepMatchesHandCalculation) {
    // Pure advection, 5 x 3 cells of 1 mm, v = 1e-6 m/s along x.
    const porous::Grid grid(5, 3, 5.0e-3, 3.0e-3);
    porous::Solver solver(grid, porous::TransportCoefficients{0.0, 0.0, 1.0e-6, 0.0});
    porous::Field c(grid);
    c(1, 1) = 1.0;
    solver.step(c, 500.0);  // v * dt / dx = 0.5: half the cell moves on
    for (long j = 0; j < 3; ++j) {
        for (long i = 0; i < 5; ++i) {
            const bool on_path = (j == 1) && (i == 1 || i == 2);
            EXPECT_NEAR(c(i, j), on_path ? 0.5 : 0.0, 1.0e-15) << "cell " << i << ", " << j;
        }
    }
}

TEST(SolverTest, MassIsConservedBeforeThePlumeLeaves) {
    const porous::Grid grid(60, 20, 0.06, 0.02);
    porous::Solver solver(grid, flow);
    porous::Field c = plume(grid);
    const double initial = solver.mass(c);
    // The explicit scheme moves solute by at most one cell per step, so
    // after 30 steps nothing has reached the downstream boundary yet.
    for (int n = 0; n < 30; ++n) {
        solver.step(c, solver.max_stable_time_step());
    }
    EXPECT_NEAR(solver.mass(c), initial, 1.0e-12 * initial);
}

TEST(SolverTest, CentreOfMassMovesWithTheFlow) {
    const porous::Grid grid(60, 20, 0.06, 0.02);
    porous::Solver solver(grid, flow);
    porous::Field c = plume(grid);
    const auto centre = [&grid](const porous::Field& field) {
        double sum = 0.0;
        double sum_x = 0.0;
        double sum_y = 0.0;
        for (long j = 0; j < field.ny(); ++j) {
            for (long i = 0; i < field.nx(); ++i) {
                sum += field(i, j);
                sum_x += field(i, j) * grid.x(static_cast<std::size_t>(i));
                sum_y += field(i, j) * grid.y(static_cast<std::size_t>(j));
            }
        }
        return std::pair<double, double>{sum_x / sum, sum_y / sum};
    };
    const auto [x0, y0] = centre(c);
    const double dt = solver.max_stable_time_step();
    // 15 steps: the solute has not reached the inlet or outlet boundaries.
    for (int n = 0; n < 15; ++n) {
        solver.step(c, dt);
    }
    const auto [x1, y1] = centre(c);
    EXPECT_NEAR(x1 - x0, 1.5e-7 * 15.0 * dt, 1.0e-12);  // moves by v * t
    EXPECT_NEAR(y1, y0, 1.0e-12);                       // no flow along y
}

TEST(SolverTest, FlowKeepsConcentrationWithinBounds) {
    const porous::Grid grid(30, 30, 0.03, 0.03);
    porous::Solver solver(grid, flow);
    porous::Field c(grid);
    for (long j = 10; j < 20; ++j) {
        c(5, j) = 2.0;  // a sharp front facing the flow
    }
    for (int n = 0; n < 200; ++n) {
        solver.step(c, solver.max_stable_time_step());
        const auto [lowest, highest] = std::minmax_element(c.values().begin(), c.values().end());
        ASSERT_GE(*lowest, 0.0);
        ASSERT_LE(*highest, 2.0);
    }
}

}  // namespace
