#include "mode.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace gwflux;

void require(bool pass,const char* message) {
    if(!pass) throw std::runtime_error(message);
}

void check_angular() {
    using namespace angular_detail;
    double val=0.;
    const auto isolated=angular_operator(28,2,-1,.25);
    require(!isolated_mode(isolated,4,val).empty(),"Expected an isolated angular eigenvalue.");
    const Matrix overlapping{{1.,2.},{2.,2.}};
    require(isolated_mode(overlapping,1,val).empty(),"Overlapping intervals require the dense solve.");
    require(Methods{}.angular==AngularMethod::spectral,"Expected the optimized spectral method by default.");
    constexpr double pi=orbit_detail::pi;
    const std::vector<double> theta{.001,.49,pi/2,2.3,pi-.001};
    // For s=-2, l=m=2 and g=0, S = sqrt(5/(4 pi)) cos^4(theta/2).
    const double A=std::sqrt(5/(4*pi));
    for(auto method:{AngularMethod::spectral,AngularMethod::heunc}) {
        const auto h=make_angular(2,2,0.,theta,method);
        require(std::abs(h.S[2]-A/4)<1.e-12 && std::abs(h.L2S[2]+A)<1.e-12 &&
                std::abs(h.L1L2S[2]-3*A)<1.e-12,"Incorrect spherical limit at the equator.");
    }
    for(int m:{-3,0,2}) for(double g:{-.6,0.,.35,2.5}) {
        // Compare both public paths to a forced full spectral solve.
        const auto ref=make_angular_spectral(5,m,g,theta,false);
        for(auto method:{AngularMethod::spectral,AngularMethod::heunc}) {
            const auto h=make_angular(5,m,g,theta,method);
            require(std::abs(h.lambda-ref.lambda)<=1.e-11*(1+std::abs(ref.lambda)),
                    "Angular separation constants disagree.");
            auto compare=[&](const std::vector<double>& a,const std::vector<double>& b) {
                require(a.size()==theta.size() && b.size()==a.size(),"Incorrect angular grid.");
                for(std::size_t i=0;i<a.size();++i)
                    require(std::abs(a[i]-b[i])<=1.e-10*std::max(1.,std::abs(b[i])),
                            "Angular values or ladder operators disagree.");
            };
            compare(h.S,ref.S);
            compare(h.L2S,ref.L2S);
            compare(h.L1L2S,ref.L1L2S);
        }
    }
}

void check_flux() {
    const Methods base{AngularMethod::spectral,RadialMethod::standard,PhaseMethod::standard};
    auto sample=[](Methods method,double stretch,int nr=129) {
        return make_orbit(.7,14.,.25,.5,nr,65,false,false,1.,1.,method,stretch);
    };
    const auto ref=compute_mode(sample(base,1.),2,2,1,0);
    require(ref.flux_inf>0 && std::abs(ref.flux_hor)>0,"Degenerate reference mode.");
    auto compare=[&](Methods method,double stretch) {
        const auto f=compute_mode(sample(method,stretch),2,2,1,0);
        require(std::abs(f.flux_inf/ref.flux_inf-1.)<1.e-9 &&
                std::abs(f.flux_hor/ref.flux_hor-1.)<1.e-9,
                "Signed modal flux changed with a solver option.");
    };
    compare(Methods{},1.);
    auto test=base;
    test.radial=RadialMethod::extended;
    compare(test,1.);
    test=base;
    test.angular=AngularMethod::heunc;
    compare(test,1.);
    compare(base,2.);
    if constexpr(std::numeric_limits<long double>::digits>std::numeric_limits<double>::digits) {
        test=base;
        test.phase=PhaseMethod::extended;
        const auto orbit=sample(test,2.);
        require(orbit.precise.size()==orbit.qr.size(),"Missing extended radial phases.");
        compare(test,2.);
    }
    const auto fine=sample(base,2.), coarse=sample(base,2.,65);
    require(fine.radial_jacobian.front()==2. && fine.radial_jacobian.back()==.5,
            "Incorrect half-angle Jacobian at a turning point.");
    double mass=0.;
    for(std::size_t j=0;j<fine.qr.size();++j) {
        require(j==0 || fine.qr[j]>fine.qr[j-1],"Nonmonotone half-angle grid.");
        if(j%2==0) require(fine.qr[j]==coarse.qr[j/2],"Half-angle grid lost a nested node.");
        mass+=fine.radial_jacobian[j]*((j==0 || j+1==fine.qr.size())?.5:1.);
    }
    require(std::abs(mass/(fine.qr.size()-1)-1.)<1.e-13,"Half-angle weights are not normalized.");
}
} // namespace

int main() {
    try {
        check_angular();
        check_flux();
        return 0;
    } catch(const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
