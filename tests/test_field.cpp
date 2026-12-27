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

}  // namespace
