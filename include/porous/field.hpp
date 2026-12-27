/**
 * @file field.hpp
 * @brief Scalar quantity stored on the cells of a Grid.
 */
#pragma once

#include <cstddef>
#include <vector>

#include "porous/grid.hpp"

namespace porous {

/**
 * @brief One scalar value per grid cell, stored contiguously row by row.
 *
 * Cell (i, j) is stored at position j * nx + i, so neighbouring cells along
 * x are adjacent in memory. Stencil loops should therefore iterate over i in
 * the innermost loop: every cache line loaded is then fully used and the
 * compiler can vectorise the loop.
 *
 * Indices are signed (long) so that neighbour offsets such as i - 1 can be
 * written without unsigned wrap-around.
 */
class Field {
public:
    /**
     * @brief Allocate a field matching @p grid.
     * @param grid Grid providing the number of cells along x and y.
     * @param value Initial value of every cell.
     */
    explicit Field(const Grid& grid, double value = 0.0);

    /**
     * @brief Access cell (i, j).
     * @warning No bounds checking: 0 <= i < nx() and 0 <= j < ny() is required.
     */
    double& operator()(long i, long j) noexcept { return values_[offset(i, j)]; }

    /// Read-only access to cell (i, j); same preconditions as the mutable overload.
    double operator()(long i, long j) const noexcept { return values_[offset(i, j)]; }

    long nx() const noexcept { return nx_; }  ///< Number of cells along x.
    long ny() const noexcept { return ny_; }  ///< Number of cells along y.

    /**
     * @brief Sum of all cell values.
     * @return Plain sum without area weighting; multiply by Grid::cell_area()
     *         to obtain the solute mass per unit depth.
     */
    double sum() const noexcept;

    /**
     * @brief Exchange contents with @p other in constant time.
     *
     * Used by time-stepping schemes that read one buffer and write another,
     * then swap them instead of copying.
     */
    void swap(Field& other) noexcept;

    /// Underlying storage of size nx() * ny(), in row-major order.
    const std::vector<double>& values() const noexcept { return values_; }

private:
    std::size_t offset(long i, long j) const noexcept {
        return static_cast<std::size_t>(j * nx_ + i);
    }

    long nx_;
    long ny_;
    std::vector<double> values_;
};

}  // namespace porous
