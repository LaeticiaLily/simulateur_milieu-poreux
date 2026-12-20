/**
 * @file grid.hpp
 * @brief Uniform 2D Cartesian grid of finite-volume cells.
 */
#pragma once

#include <cstddef>

namespace porous {

/**
 * @brief Uniform cell-centred Cartesian grid covering [0, lx] x [0, ly].
 *
 * Cell (i, j) has its centre at ((i + 0.5) dx, (j + 0.5) dy), with
 * 0 <= i < nx and 0 <= j < ny.
 */
class Grid {
public:
    /**
     * @brief Build a grid.
     * @param nx Number of cells along x (> 0).
     * @param ny Number of cells along y (> 0).
     * @param lx Domain length along x in metres (> 0).
     * @param ly Domain length along y in metres (> 0).
     * @throws std::invalid_argument if any argument is not strictly positive.
     */
    Grid(std::size_t nx, std::size_t ny, double lx, double ly);

    std::size_t nx() const noexcept { return nx_; }  ///< Cells along x.
    std::size_t ny() const noexcept { return ny_; }  ///< Cells along y.
    double lx() const noexcept { return lx_; }       ///< Length along x [m].
    double ly() const noexcept { return ly_; }       ///< Length along y [m].
    double dx() const noexcept { return dx_; }       ///< Cell size along x [m].
    double dy() const noexcept { return dy_; }       ///< Cell size along y [m].
    double cell_area() const noexcept { return dx_ * dy_; }  ///< Cell area [m^2].
    std::size_t cell_count() const noexcept { return nx_ * ny_; }  ///< nx * ny.

    /// x coordinate of the centre of column i [m].
    double x(std::size_t i) const noexcept { return (static_cast<double>(i) + 0.5) * dx_; }
    /// y coordinate of the centre of row j [m].
    double y(std::size_t j) const noexcept { return (static_cast<double>(j) + 0.5) * dy_; }

private:
    std::size_t nx_;
    std::size_t ny_;
    double lx_;
    double ly_;
    double dx_;
    double dy_;
};

}  // namespace porous
