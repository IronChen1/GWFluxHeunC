#include "mode.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool passed,const char* message) {
    if(!passed) throw std::runtime_error(message);
}
}

int main() {
    try {
        // A strong eccentric orbit for which the uniform Nr=129 rule aliases large n.
        const auto coarse=gwflux::make_orbit(.5,6.45,.7,.4,129,33,false,true);
        const auto fine=gwflux::make_orbit(.5,6.45,.7,.4,257,33,false,true);
        const auto mid=gwflux::make_orbit(.5,6.45,.7,.4,128,33,true,true);
        const auto uniform=gwflux::make_orbit(.5,6.45,.7,.4,513,33);
        require(fine.qr.front()==0 && fine.qr.back()==gwflux::orbit_detail::pi,
                "Incorrect mapped endpoints.");
        double mass=0;
        for(std::size_t j=0;j<fine.qr.size();++j) {
            require(fine.radial_jacobian[j]>0,"Nonpositive map Jacobian.");
            require(j==0 || fine.qr[j]>fine.qr[j-1],"Nonmonotone grid.");
            if(j%2==0) require(fine.qr[j]==coarse.qr[j/2],"Endpoint refinement lost a node.");
            else require(fine.qr[j]==mid.qr[j/2],"Midpoint refinement lost a node.");
            const double weight=(j==0 || j+1==fine.qr.size())?.5:1.;
            mass+=weight*fine.radial_jacobian[j]/(fine.qr.size()-1);
        }
        require(std::abs(mass-1)<2.e-13,"Mapped quadrature misintegrates a constant.");
        for(double jac:uniform.radial_jacobian) require(jac==1.,"Uniform grid weight changed.");
        for(const auto& mode: {std::array<int,4>{2,2,0,0},std::array<int,4>{3,2,35,1}}) {
            auto x=gwflux::compute_mode(uniform,mode[0],mode[1],mode[2],mode[3]);
            auto y=gwflux::compute_mode(coarse,mode[0],mode[1],mode[2],mode[3]);
            const double tol=mode[2]==0?1.e-9:3.e-6;
            require(std::abs(y.flux_inf-x.flux_inf)<=tol*std::abs(x.flux_inf)
                 && std::abs(y.flux_hor-x.flux_hor)<=tol*std::abs(x.flux_hor),
                    "Mapped and fine uniform grids disagree on a reference mode.");
        }
        const auto g=gwflux::make_source_geometry(coarse);
        const auto nested=gwflux::compute_mode(coarse,g,3,2,35,1,true);
        double inf_change=0,hor_change=0;
        for(auto sizes:{std::array<int,2>{65,33},std::array<int,2>{129,17},std::array<int,2>{65,17}}) {
            const auto sub=gwflux::make_orbit(.5,6.45,.7,.4,sizes[0],sizes[1],false,true);
            const auto x=gwflux::compute_mode(sub,3,2,35,1);
            inf_change=std::max(inf_change,std::abs(x.flux_inf-nested.flux_inf));
            hor_change=std::max(hor_change,std::abs(x.flux_hor-nested.flux_hor));
        }
        require(std::abs(inf_change-nested.grid_inf_change)<3.e-11*std::abs(nested.flux_inf)
             && std::abs(hor_change-nested.grid_hor_change)<3.e-11*std::abs(nested.flux_hor),
                "Nested-grid diagnostic differs from separate integrations.");
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
