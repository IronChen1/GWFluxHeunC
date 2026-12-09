#ifndef GWFLUX_SPHERICAL_HPP
#define GWFLUX_SPHERICAL_HPP

#include "orbit.hpp"
#include <limits>

namespace gwflux {

// Exactly constant Boyer-Lindquist radius. The active harmonics are (ell,m,0,k).
inline Orbit make_spherical_orbit(double a,double r0,double xI,int nt,bool midpoint=false) {
    if (!(std::abs(a)<1 && std::abs(xI)>0 && std::abs(xI)<1 && nt>=2 &&
          std::isfinite(r0) && r0>1+std::sqrt((1-a)*(1+a))))
        throw std::invalid_argument("Spherical orbits require |a|<1, 0<|xI|<1, an exterior radius and at least two polar points.");

    // Write Lz = xI E b, b>0. Substitution of the polar turning point
    // into R=0 gives E^2 (f-2gb-hb^2)=d. Differentiate at fixed E,b
    // and eliminate E to impose R'=0. Use f-d to retain its O(r^3) term.
    const long double r=r0, spin=a, x=xI, a2=spin*spin, z2=(1-x)*(1+x);
    const long double delta=r*(r-2)+a2, delta_prime=2*(r-1);
    const long double d=delta*(r*r+a2*z2), dp=delta_prime*(r*r+a2*z2)+2*r*delta;
    const long double f_minus_d=2*r*(r*r+a2), fp_minus_dp=2*(3*r*r+a2);
    const long double h=r*(r-2)+a2*z2, g=2*spin*x*r;
    const long double A=dp*h-d*delta_prime, B=dp*g-d*2*spin*x;
    const long double C=dp*f_minus_d-d*fp_minus_dp;
    const long double root=std::sqrt(B*B+A*C);
    const long double b=B>=0 ? C/(B+root) : (root-B)/A;
    const long double excess=f_minus_d-b*(2*g+h*b);
    const long double E2=d/(d+excess), mu=excess/(d+excess);
    const long double E=std::sqrt(E2), L=x*E*b, Q=z2*(a2*mu+E2*b*b);
    if (!(b>0 && mu>0 && E2>0 && E2<1 && std::isfinite(Q)))
        throw std::domain_error("No bound timelike spherical orbit on the requested inclination branch.");

    // -R''(r0)/2 is positive for a stable radial equilibrium. Reject the
    // marginal orbit within the rounding uncertainty in the cancellation.
    const long double restoring=6*r*r*mu-6*r+a2*mu+L*L+Q;
    const long double stability_scale=6*r*r*mu+6*r+a2*mu+L*L+Q;
    if (!(restoring>64*std::numeric_limits<long double>::epsilon()*stability_scale))
        throw std::domain_error("Radius lies on or inside the marginally stable spherical orbit.");

    Orbit o{};
    o.a=a; o.p=r0; o.e=0; o.xI=xI; o.midpoint=midpoint; o.time_grid=false;
    o.E=static_cast<double>(E); o.L=static_cast<double>(L); o.Q=static_cast<double>(Q);
    o.r={r0}; o.qr={0}; o.ur={0}; o.dt_r={0}; o.dphi_r={0}; o.radial_jacobian={1};

    const auto polar=orbit_detail::sample_polar(o,nt);
    const double r2a2=r0*r0+a*a, P=o.E*r2a2-a*o.L;
    const double p_over_delta=P/static_cast<double>(delta);
    o.Gamma=r2a2*p_over_delta+polar.time+a*o.L-a*a*o.E;
    o.Omega_theta=o.Upsilon_theta/o.Gamma;
    o.Omega_phi=a==0 ? std::copysign(o.Omega_theta,xI)
                     : (a*p_over_delta+polar.azimuth-a*o.E)/o.Gamma;
    // The radial source is constant. There is no radial integration phase.
    o.Omega_r=0; o.Upsilon_r=0;
    if (!(o.Gamma>0 && o.Omega_theta>0 && std::isfinite(o.Omega_phi)))
        throw std::domain_error("Nonfinite spherical-orbit frequencies.");
    return o;
}
} // namespace gwflux
#endif
