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
 * The advective flux through a face uses the upwind value, taken in the cell
 * the water comes from, for instance on the east face when @f$v_x > 0@f$:
 *
 * @f[
 *   A_{i+\frac12,j} = v_x \, C_{i,j} .
 * @f]
 *
 * Boundary conditions:
 * - dispersion: impermeable walls, the dispersive flux through every boundary
 *   face is zero;
 * - advection: water enters through the upstream boundary with the inflow
 *   concentration and leaves through the downstream boundary carrying the
 *   concentration of the last cell.
 *
 * Since the flux leaving a cell enters its neighbour, the mass only changes
 * through the upstream and downstream boundaries.
 *
 * The step reads the current field and writes a separate buffer, so every
 * cell update is independent of the others.
 *
 */
class Solver {
public:
    /**
     * @brief Prepare the solver for a grid and a set of coefficients.
     * @param grid Computational grid.
     * @param coefficients Transport coefficients.
     * @param inflow_concentration Concentration of the water entering through
     *        the upstream boundary [kg/m^3], 0 for clean water.
     * @throws std::invalid_argument if the inflow concentration is negative
     *         or not finite.
     */
    Solver(const Grid& grid, const TransportCoefficients& coefficients,
           double inflow_concentration = 0.0);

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
    double inflow_;
    double max_dt_;
    Field next_;
};

}  // namespace porous
