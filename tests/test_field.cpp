#include "porous/field.hpp"

#include <gtest/gtest.h>

namespace {

TEST(FieldTest, MatchesGridShapeAndInitialValue) {
    const porous::Grid grid(5, 3, 1.0, 1.0);
    const porous::Field field(grid, 2.5);
    EXPECT_EQ(field.nx(), 5);
    EXPECT_EQ(field.ny(), 3);
    ASSERT_EQ(field.values().size(), 15u);
    for (double value : field.values()) {
        EXPECT_DOUBLE_EQ(value, 2.5);
    }
}

TEST(FieldTest, DefaultInitialValueIsZero) {
    const porous::Field field(porous::Grid(4, 4, 1.0, 1.0));
    EXPECT_DOUBLE_EQ(field.sum(), 0.0);
}

TEST(FieldTest, WrittenValueIsReadBack) {
    porous::Field field(porous::Grid(4, 3, 1.0, 1.0));
    field(2, 1) = 7.0;
    EXPECT_DOUBLE_EQ(field(2, 1), 7.0);
    EXPECT_DOUBLE_EQ(field(1, 2), 0.0);
}

TEST(FieldTest, StorageIsRowMajorWithXFastest) {
    porous::Field field(porous::Grid(4, 3, 1.0, 1.0));
    field(1, 0) = 1.0;
    field(0, 1) = 2.0;
    field(3, 2) = 3.0;
    EXPECT_DOUBLE_EQ(field.values()[1], 1.0);   // next cell along x
    EXPECT_DOUBLE_EQ(field.values()[4], 2.0);   // one full row further
    EXPECT_DOUBLE_EQ(field.values()[11], 3.0);  // last cell
}

TEST(FieldTest, SumAddsAllCells) {
    porous::Field field(porous::Grid(3, 2, 1.0, 1.0), 1.0);
    field(0, 0) = 4.0;
    EXPECT_DOUBLE_EQ(field.sum(), 9.0);
}

TEST(FieldTest, SwapExchangesContents) {
    const porous::Grid grid(2, 2, 1.0, 1.0);
    porous::Field a(grid, 1.0);
    porous::Field b(grid, 3.0);
    a.swap(b);
    EXPECT_DOUBLE_EQ(a.sum(), 12.0);
    EXPECT_DOUBLE_EQ(b.sum(), 4.0);
}

}  // namespace
