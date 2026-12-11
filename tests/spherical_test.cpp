#include "spherical.hpp"
#include <cmath>
#include <iostream>

namespace {
void require(bool passed,const char* message) {
    if (!passed) throw std::runtime_error(message);
}
void check_potential(const gwflux::Orbit& o) {
    const double r=o.p, a=o.a, delta=r*(r-2)+a*a;
    const double P=(r*r+a*a)*o.E-a*o.L;
    const double A=r*r+std::pow(o.L-a*o.E,2)+o.Q;
    require(std::abs(P*P-delta*A)<3.e-14*P*P,"Spherical radial potential is nonzero.");
    require(std::abs(4*r*o.E*P-2*(r-1)*A-2*r*delta)<3.e-14*4*r*o.E*P,
            "Spherical radial potential has a nonzero derivative.");
}
}

int main() {
    try {
        for (double x : {-.8,.1,.99}) {
            const double r=8.;
            const auto o=gwflux::make_spherical_orbit(0.,r,x,33);
            const double Ltot=r/std::sqrt(r-3);
            require(std::abs(o.E-(r-2)/std::sqrt(r*(r-3)))<2.e-15 &&
                    std::abs(o.L-x*Ltot)<2.e-15 &&
                    std::abs(o.Q-(1-x*x)*Ltot*Ltot)<9.e-15,
                    "Schwarzschild spherical orbit constants disagree.");
            require(o.Omega_phi==std::copysign(o.Omega_theta,x) &&
                    std::abs(o.Omega_theta-1/(r*std::sqrt(r)))<2.e-16,
                    "Schwarzschild static frequency or orbital period is incorrect.");
            require(o.r.size()==1 && o.r[0]==r && o.ur[0]==0 && o.dt_r[0]==0 &&
                    o.e==0 && o.radial_jacobian[0]==1,"Radial motion must be exactly constant.");
        }
        for (double r : {5.,6.}) {
            bool rejected=false;
            try { gwflux::make_spherical_orbit(0.,r,.4,17); }
            catch (const std::domain_error&) { rejected=true; }
            require(rejected,"Unstable or marginal Schwarzschild sphere accepted.");
        }
        for (double x : {-.7,.005,.7}) {
            const auto o=gwflux::make_spherical_orbit(.9,10.,x,65);
            const auto mirror=gwflux::make_spherical_orbit(-.9,10.,-x,65);
            check_potential(o);
            require(mirror.Omega_phi==-o.Omega_phi && mirror.Omega_theta==o.Omega_theta,
                    "Kerr spin/inclination reversal failed.");
            require(std::abs(std::sin(o.theta.front())-std::abs(x))<3.e-15 &&
                    o.utheta.front()==0 && o.utheta.back()==0,"Polar turning points disagree.");
        }
        check_potential(gwflux::make_spherical_orbit(.9999,1.3,.999,33));
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
