#include "porous/field.hpp"

#include <numeric>
#include <utility>

namespace porous {

Field::Field(const Grid& grid, double value)
    : nx_(static_cast<long>(grid.nx())),
      ny_(static_cast<long>(grid.ny())),
      values_(grid.cell_count(), value) {}

double Field::sum() const noexcept {
    return std::accumulate(values_.begin(), values_.end(), 0.0);
}

void Field::swap(Field& other) noexcept {
    std::swap(nx_, other.nx_);
    std::swap(ny_, other.ny_);
    values_.swap(other.values_);
}

}  // namespace porous
