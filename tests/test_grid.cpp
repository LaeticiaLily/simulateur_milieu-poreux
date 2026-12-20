#include "porous/grid.hpp"

#include <gtest/gtest.h>

#include <stdexcept>

namespace {

TEST(GridTest, CellSizesFollowFromDomainAndCellCounts) {
    const porous::Grid grid(200, 100, 0.20, 0.10);
    EXPECT_EQ(grid.nx(), 200u);
    EXPECT_EQ(grid.ny(), 100u);
    EXPECT_EQ(grid.cell_count(), 20000u);
    EXPECT_DOUBLE_EQ(grid.dx(), 1.0e-3);
    EXPECT_DOUBLE_EQ(grid.dy(), 1.0e-3);
    EXPECT_DOUBLE_EQ(grid.cell_area(), 1.0e-6);
}

TEST(GridTest, CellCentresAreOffsetByHalfACell) {
    const porous::Grid grid(4, 2, 1.0, 1.0);
    EXPECT_DOUBLE_EQ(grid.x(0), 0.125);
    EXPECT_DOUBLE_EQ(grid.x(3), 0.875);
    EXPECT_DOUBLE_EQ(grid.y(0), 0.25);
    EXPECT_DOUBLE_EQ(grid.y(1), 0.75);
}

TEST(GridTest, AnisotropicCellsAreSupported) {
    const porous::Grid grid(10, 4, 2.0, 1.0);
    EXPECT_DOUBLE_EQ(grid.dx(), 0.2);
    EXPECT_DOUBLE_EQ(grid.dy(), 0.25);
}

TEST(GridTest, SingleCellGridCoversWholeDomain) {
    const porous::Grid grid(1, 1, 3.0, 2.0);
    EXPECT_DOUBLE_EQ(grid.x(0), 1.5);
    EXPECT_DOUBLE_EQ(grid.y(0), 1.0);
    EXPECT_DOUBLE_EQ(grid.cell_area(), 6.0);
}

TEST(GridTest, RejectsInvalidArguments) {
    EXPECT_THROW(porous::Grid(0, 10, 1.0, 1.0), std::invalid_argument);
    EXPECT_THROW(porous::Grid(10, 0, 1.0, 1.0), std::invalid_argument);
    EXPECT_THROW(porous::Grid(10, 10, 0.0, 1.0), std::invalid_argument);
    EXPECT_THROW(porous::Grid(10, 10, 1.0, -1.0), std::invalid_argument);
}

}  // namespace
