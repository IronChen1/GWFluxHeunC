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
        // The small addend is lost by ordinary summation and by Kahan
        // in this order. Test the two components independently.
        gwflux::source_detail::Integral cancellation;
        cancellation.add({1.e20,-1.e20});
        cancellation.add({1.,-2.});
        cancellation.add({-1.e20,1.e20});
        require(cancellation.value()==std::complex<double>(1.,-2.),"Lost a compensated residual.");

        // Compare the factored kernel with explicit pointwise integration,
        // including the q=0 limit, q=1/4 boundary, and reversed inclination.
        for(const auto& test:{
                gwflux::make_orbit(0.,12.,.1,.4,65,65),
                gwflux::make_orbit(.9,4.5,.25,.9,129,65),
                gwflux::make_orbit(.8,12.,.55,-.6,129,129,false,true),
                gwflux::make_orbit(.7,14.,.25,.5,128,128,true),
                gwflux::make_orbit(.7,14.,.25,.5,129,129,false,false,3.8,5.)}) {
            const auto fast=gwflux::make_source_geometry(test);
            const auto direct=gwflux::make_source_geometry(test,false);
            require(fast.moments>0 && fast.cells.empty() && direct.moments==0,
                    "Expected two distinct integration paths.");
            for(const auto& mode:{std::array<int,4>{2,2,0,0},std::array<int,4>{3,1,2,1}}) {
                auto run=[&](const gwflux::SourceGeometry& g) {
                    return gwflux::compute_mode(test,g,mode[0],mode[1],mode[2],mode[3],!test.midpoint);
                };
                const auto x=run(fast), y=run(direct);
                require(std::abs(x.Z_inf-y.Z_inf)<=2.e-10*std::abs(y.Z_inf)
                     && std::abs(x.Z_hor-y.Z_hor)<=2.e-10*std::abs(y.Z_hor),
                        "Polar moments changed a modal amplitude.");
                for(int i=0;i<3;++i) {
                    require(std::abs(x.inf_delta[i]-y.inf_delta[i])<=1.e-9*std::abs(y.flux_inf)
                         && std::abs(x.hor_delta[i]-y.hor_delta[i])<=1.e-9*std::abs(y.flux_hor),
                            "Polar moments changed a nested quadrature.");
                }
            }
        }
        const auto inner=gwflux::make_orbit(.99,3.5,.1,.95,129,129);
        require(gwflux::make_source_geometry(inner).moments==0,"Large spin/r must use direct integration.");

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
        // Verify the Appendix radial map for the high-eccentricity test orbit.
        const auto mapped=gwflux::make_orbit(.1,10,.9,.5,513,65,false,false,3.8,5.);
        const auto half=gwflux::make_orbit(.1,10,.9,.5,257,65,false,false,3.8,5.);
        require(mapped.radial_jacobian.front()==0. && mapped.radial_jacobian.back()==0.,
                "Bi-power endpoint Jacobians should vanish.");
        double mapped_mass=0.;
        for(std::size_t j=0;j<mapped.qr.size();++j) {
            if(j%2==0)
                require(mapped.qr[j]==half.qr[j/2] &&
                        mapped.radial_jacobian[j]==half.radial_jacobian[j/2],
                        "Bi-power refinement lost a shared node or its weight.");
            mapped_mass+=mapped.radial_jacobian[j]/(mapped.qr.size()-1);
        }
        require(std::abs(mapped_mass-1.)<1.e-10,"Bi-power map misintegrates a constant.");
        // The published comparison's independent BHPT reference for the
        // exceptionally weak (4,4,50,4) mode. A modest tolerance allows for
        // platform-dependent cancellation in the signed modal amplitude.
        const auto paper_mode=gwflux::compute_mode(mapped,4,4,50,4);
        require(std::abs(paper_mode.flux_inf/5.5188566617694873e-28-1.)<1.e-3 &&
                std::abs(paper_mode.flux_hor/1.5334675699789347e-36-1.)<1.e-5,
                "Bi-power quadrature disagrees with the weak-mode reference.");
        const auto weak=gwflux::compute_mode(gwflux::make_orbit(.1,10,.9,.5,513,129),4,4,50,4);
        const auto weak3=gwflux::compute_mode(gwflux::make_orbit(.1,10,.7,.1,513,129),4,4,3,4);
        const double weak_tol=std::numeric_limits<long double>::digits>53 ? 1.e-6 : 1.e-5;
        require(std::abs(weak.flux_inf/5.5188566617694873e-28-1.)<weak_tol &&
                std::abs(weak.flux_hor/1.5334675699789347e-36-1.)<weak_tol &&
                std::abs(weak3.flux_inf/2.5199456773033124e-27-1.)<weak_tol &&
                std::abs(weak3.flux_hor/5.349134853521951e-36-1.)<weak_tol,
                "Cancellation-sensitive mode outside its regression tolerance.");
        const auto g=gwflux::make_source_geometry(coarse);
        const auto nested=gwflux::compute_mode(coarse,g,3,2,35,1,true);
        double inf_change=0,hor_change=0;
        std::size_t direction=0;
        for(auto sizes:{std::array<int,2>{65,33},std::array<int,2>{129,17},std::array<int,2>{65,17}}) {
            const auto sub=gwflux::make_orbit(.5,6.45,.7,.4,sizes[0],sizes[1],false,true);
            const auto x=gwflux::compute_mode(sub,3,2,35,1);
            const double di=std::abs(x.flux_inf-nested.flux_inf);
            const double dh=std::abs(x.flux_hor-nested.flux_hor);
            require(std::abs(di-nested.inf_delta[direction]) < 3.e-11*std::abs(nested.flux_inf)
                 && std::abs(dh-nested.hor_delta[direction]) < 3.e-11*std::abs(nested.flux_hor),
                    "Directional error estimate disagrees with explicit coarsening.");
            ++direction;
            inf_change=std::max(inf_change,di);
            hor_change=std::max(hor_change,dh);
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
