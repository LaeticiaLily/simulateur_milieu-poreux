#include "porous/grid.hpp"

#include <stdexcept>

namespace porous {

Grid::Grid(std::size_t nx, std::size_t ny, double lx, double ly)
    : nx_(nx), ny_(ny), lx_(lx), ly_(ly), dx_(0.0), dy_(0.0) {
    if (nx == 0 || ny == 0) {
        throw std::invalid_argument("Grid: cell counts must be positive");
    }
    if (!(lx > 0.0) || !(ly > 0.0)) {
        throw std::invalid_argument("Grid: domain lengths must be positive");
    }
    dx_ = lx / static_cast<double>(nx);
    dy_ = ly / static_cast<double>(ny);
}

}  // namespace porous
