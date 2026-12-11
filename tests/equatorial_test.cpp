#include "equatorial.hpp"
#include "mode.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void close(double actual, double expected, double tolerance, const char* name) {
    if (!(std::abs(actual-expected)<=tolerance*std::abs(expected))) {
        std::cerr<<name<<" expected "<<expected<<" got "<<actual<<"\n";
        throw std::runtime_error(name);
    }
}
}

int main() {
    try {
        const double e=.4, p=12;
        const auto orbit=gwflux::make_equatorial_orbit(0,p,e,1,129);
        close(orbit.E,std::sqrt(((p-2)*(p-2)-4*e*e)/(p*(p-3-e*e))),5e-15,"Schwarzschild E");
        close(orbit.L,p/std::sqrt(p-3-e*e),5e-15,"Schwarzschild Lz");
        if (orbit.Q!=0 || orbit.theta.size()!=1 || orbit.utheta[0]!=0)
            throw std::runtime_error("Expected a collapsed equatorial polar motion.");
        bool unstable=false;
        try {gwflux::make_equatorial_orbit(0,6+2*e,e,1,129);}
        catch(const std::domain_error&) {unstable=true;}
        if (!unstable) throw std::runtime_error("Accepted a separatrix.");

        // 65-digit solve of R(rp)=R(ra)=0 followed by independent
        // integration of d(lambda,t,phi)/dchi. This near-horizon orbit
        // exposes the cancellation in Delta=r*(r-2)+a*a at double precision.
        const auto near=gwflux::make_equatorial_orbit(.99999999,1.0058139182284387,
                                                      .00058139182284386163,1,5);
        close(near.Omega_r,.00013622575783374264,2e-11,"near-horizon Omega_r");
        close(near.Omega_phi,.4978438518963967,2e-12,"near-horizon Omega_phi");

        for (bool mapped : {false,true}) {
            const auto fine=gwflux::make_equatorial_orbit(.9,8,.6,1,129,false,mapped);
            const auto coarse=gwflux::make_equatorial_orbit(.9,8,.6,1,65,false,mapped);
            const auto mirror=gwflux::make_equatorial_orbit(-.9,8,.6,-1,65,false,mapped);
            close(mirror.L,-coarse.L,2e-14,"mirror Lz");
            close(mirror.Omega_phi,-coarse.Omega_phi,2e-14,"mirror Omega_phi");
            close(mirror.Omega_r,coarse.Omega_r,2e-14,"mirror Omega_r");
            double mass=0;
            for (std::size_t j=0;j<fine.r.size();++j) {
                mass+=(j==0 || j+1==fine.r.size() ? .5:1.)*fine.radial_jacobian[j]/128;
                if (j%2==0 && (fine.r[j]!=coarse.r[j/2] || fine.qr[j]!=coarse.qr[j/2]))
                    throw std::runtime_error("Nested grid lost a node.");
            }
            close(mass,1.,3e-12,"radial measure");
        }
        // MATLAB ecc_mode integrates one positive frequency and returns
        // twice its flux. Native compute_mode returns one signed mode.
        // Cases 47431 and 2208 of the archived kerr_eccentric_cpp_pilot.
        const auto pro=gwflux::make_equatorial_orbit(.90112629766140762,13.504553601941639,.140625,1,129);
        const auto pro_mode=gwflux::compute_mode(pro,2,2,0,0);
        close(2*pro_mode.flux_inf,8.64826338374593e-6,1e-8,"prograde infinity");
        close(2*pro_mode.flux_hor,-1.07446405189653e-8,1e-8,"prograde horizon");
        const auto retro=gwflux::make_equatorial_orbit(-.83138661781561773,18.873291665397954,.50625,1,129);
        const auto retro_mode=gwflux::compute_mode(retro,3,2,3,0);
        close(2*retro_mode.flux_inf,5.33316974312333e-10,1e-8,"retrograde infinity");
        close(2*retro_mode.flux_hor,1.40200440113249e-13,1e-8,"retrograde horizon");
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
}
