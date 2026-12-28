/**
 * @file solver.hpp
 * @brief Explicit finite-volume solver for solute transport on a Grid.
 */
#pragma once

#include "porous/field.hpp"
#include "porous/grid.hpp"
#include "porous/transport_model.hpp"

namespace porous {

/**
 * @brief Explicit (forward Euler) cell-centred finite-volume solver.
 *
 * Each cell exchanges solute with its four neighbours through its faces.
 * The dispersive flux through a face uses a central difference of the two
 * adjacent cells, for instance on the east face of cell (i, j):
 *
 * @f[
 *   F_{i+\frac12,j} = -D_{xx} \, \frac{C_{i+1,j} - C_{i,j}}{\Delta x} .
 * @f]
 *
 * The domain is closed by impermeable walls: the flux through every boundary
 * face is zero. Since the flux leaving a cell enters its neighbour, the total
 * mass is conserved up to round-off.
 *
 * The step reads the current field and writes a separate buffer, so every
 * cell update is independent of the others.
 *
 * @note This version handles dispersion only; advection is added in a later
 *       step, and a non-zero velocity is rejected until then.
 */
class Solver {
public:
    /**
     * @brief Prepare the solver for a grid and a set of coefficients.
     * @param grid Computational grid.
     * @param coefficients Transport coefficients (velocity must be zero).
     * @throws std::invalid_argument if a velocity component is non-zero.
     */
    Solver(const Grid& grid, const TransportCoefficients& coefficients);

    /**
     * @brief Advance @p concentration by one time step.
     * @param concentration Field updated in place; must match the grid.
     * @param dt Time step [s], with 0 < dt <= max_stable_time_step().
     * @throws std::invalid_argument if dt is outside that range or if the
     *         field does not match the grid.
     */
    void step(Field& concentration, double dt);

    /// Largest stable time step for this grid and these coefficients [s].
    double max_stable_time_step() const noexcept { return max_dt_; }

    /**
     * @brief Total solute mass per unit depth [kg/m].
     * @return Sum of C times the cell area over the whole domain.
     */
    double mass(const Field& concentration) const noexcept;

private:
    Grid grid_;
    TransportCoefficients coefficients_;
    double max_dt_;
    Field next_;
};

}  // namespace porous
