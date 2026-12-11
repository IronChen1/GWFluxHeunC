#pragma once

#include "orbit.hpp"
#include <cmath>
#include <stdexcept>

namespace gwflux {

// Circular equatorial geodesic with Lz > 0. A signed spin specifies the
// orientation relative to the black hole, with p = r in units of M.
inline Orbit make_circular_orbit(double a, double r) {
    if (!(std::abs(a) < 1.0 && std::isfinite(r) &&
          r > 1.0 + std::sqrt((1.0-a)*(1.0+a)))) {
        throw std::invalid_argument("Expected a subextremal spin and a radius outside the horizon.");
    }
    const double root = std::sqrt(r), r32 = r*root;
    // Numerator of the radial epicyclic frequency squared. The factored
    // form also resolves the stable branch close to positive extremality.
    const double t = root - 1.0, d = 1.0 - a;
    if (!(t*t*t*(root+3.0) > d*(8.0*root-6.0+3.0*d))) {
        throw std::domain_error("The circular orbit must be outside the ISCO.");
    }
    const double den = std::pow(r, .75)*std::sqrt(r32-3.0*root+2.0*a);
    Orbit o{};
    o.a = a;
    o.p = r;
    o.xI = 1.0;
    o.E = (r32-2.0*root+a)/den;
    o.L = (r*r-2.0*a*root+a*a)/den;
    o.Omega_phi = 1.0/(r32+a);
    o.Gamma = r*r*(r32+a)/den;
    if (!(std::isfinite(o.E) && std::isfinite(o.L) && std::isfinite(o.Gamma))) {
        throw std::domain_error("Circular-orbit constants exceeded double-precision range.");
    }
    o.r = {r};
    o.theta = {orbit_detail::pi/2.0};
    o.qr = o.ur = o.dt_r = o.dphi_r = {0.0};
    o.qtheta = o.utheta = o.dt_theta = o.dphi_theta = {0.0};
    o.radial_jacobian = {1.0};
    return o;
}

} // namespace gwflux
