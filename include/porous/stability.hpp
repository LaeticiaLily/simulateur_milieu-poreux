/**
 * @file stability.hpp
 * @brief Stability limit of the explicit advection-dispersion scheme.
 */
#pragma once

#include "porous/grid.hpp"
#include "porous/transport_model.hpp"

namespace porous {

/**
 * @brief Largest time step for which the explicit scheme stays stable.
 *
 * The forward Euler update with central dispersion and upwind advection
 * writes the new value of a cell as a weighted sum of its old value and of
 * its four neighbours. All weights are non-negative, hence the scheme is
 * stable and creates no negative concentration, as long as
 *
 * @f[
 *   \Delta t \le \left( \frac{2 D_{xx}}{\Delta x^2} + \frac{2 D_{yy}}{\Delta y^2}
 *                     + \frac{|v_x|}{\Delta x} + \frac{|v_y|}{\Delta y} \right)^{-1} .
 * @f]
 *
 * The advective part is the Courant-Friedrichs-Lewy (CFL) condition: the
 * fluid must not cross more than one cell per time step.
 *
 * @param grid Grid providing the cell sizes dx and dy [m].
 * @param coefficients Dispersion coefficients [m^2/s] and velocity [m/s].
 * @return Maximum stable time step [s]; +infinity when every coefficient is
 *         zero, since nothing then moves.
 * @note Halving dx and dy divides the diffusive limit by four.
 */
double max_stable_time_step(const Grid& grid, const TransportCoefficients& coefficients);

}  // namespace porous
