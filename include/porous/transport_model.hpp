/**
 * @file transport_model.hpp
 * @brief Continuum (Darcy-scale) model of solute transport in pore water.
 *
 * The solute concentration C [kg/m^3 of pore water] obeys the
 * advection-dispersion equation for a saturated, homogeneous medium of
 * constant porosity with a uniform pore-water velocity v:
 *
 * @f[
 *   \frac{\partial C}{\partial t}
 *   = \nabla \cdot (\mathbf{D} \nabla C) - \mathbf{v} \cdot \nabla C ,
 * @f]
 *
 * where the dispersion tensor follows Bear (1972) and Scheidegger (1961):
 *
 * @f[
 *   D_{ij} = \left(\tau D_m + \alpha_T |\mathbf{v}|\right) \delta_{ij}
 *          + (\alpha_L - \alpha_T) \frac{v_i v_j}{|\mathbf{v}|} .
 * @f]
 *
 * With v = 0 the model reduces to pure molecular diffusion attenuated by
 * the tortuosity factor tau (0 < tau <= 1).
 */
#pragma once

namespace porous {

/// Physical inputs of the transport model, in SI units.
struct TransportParameters {
    double molecular_diffusion = 1.0e-9;  ///< D_m, free-water diffusion [m^2/s].
    double tortuosity_factor = 1.0;       ///< tau in (0, 1], D_eff = tau * D_m [-].
    double longitudinal_dispersivity = 0.0;  ///< alpha_L [m].
    double transverse_dispersivity = 0.0;    ///< alpha_T [m].
    double velocity_x = 0.0;  ///< Pore-water (seepage) velocity along x [m/s].
    double velocity_y = 0.0;  ///< Pore-water (seepage) velocity along y [m/s].
};

/**
 * @brief Coefficients actually used by the discrete operator.
 *
 * Only axis-aligned flow is supported, so the dispersion tensor is
 * diagonal and the off-diagonal terms vanish exactly.
 */
struct TransportCoefficients {
    double dxx;  ///< Dispersion coefficient along x [m^2/s].
    double dyy;  ///< Dispersion coefficient along y [m^2/s].
    double vx;   ///< Velocity along x [m/s].
    double vy;   ///< Velocity along y [m/s].
};

/**
 * @brief Compute the dispersion coefficients from physical parameters.
 * @throws std::invalid_argument on non-physical inputs or if the velocity is
 *         not aligned with a grid axis (non-diagonal tensor).
 */
TransportCoefficients compute_coefficients(const TransportParameters& params);

}  // namespace porous
