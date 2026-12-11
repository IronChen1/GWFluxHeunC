#include "radial.hpp"
#include "angular.hpp"
#include <iostream>

using gwflux::Complex;

static void relative_close(Complex actual,Complex expected,double tolerance,const char* name) {
    const double error=std::abs((actual-expected)/expected);
    if (!(error<=tolerance)) {
        std::cerr << name << ": relative difference " << error << '\n';
        throw std::runtime_error("radial regression failed");
    }
}

int main() {
    // Exact confluent-Heun solution H=exp(-epsilon*z), including the
    // exponentially rescaled regular branch and the outgoing derivative.
    for (Complex e:{Complex(1.,0.),Complex(0.,1.),Complex(.8,-.4)}) {
        const gwflux::heun::Params p{2.*e,2.25*e,2.,.25,e};
        for (Complex z:{Complex(-.25,0.),Complex(-1.75,-.3)}) {
            const auto y=gwflux::heun::regular(p,z);
            const auto b=gwflux::heun::asymptotic_b(p,z);
            const auto exact=std::exp(-e*z);
            relative_close(y.v,exact,5e-14,"regular H");
            relative_close(y.d,-e*exact,5e-14,"regular derivative");
            relative_close(b.v,exact,5e-14,"outgoing H");
            relative_close(b.d,-e*exact,5e-14,"outgoing derivative");
        }
    }
    // Windows MATLAB R2026b, gwflux_core_v7 lines 340-382 with setup_v8,
    // a=.9, m=2, omega=.13, lambda=3.5, endpoints 5 and 7, default options.
    const auto y=gwflux::radial_solutions(.9,2,.13,3.5,{7.,5.,7.});
    relative_close(y.W,{-23681.1166400528,-1481.38034458766},1e-9,"Wronskian");
    relative_close(y.in[1],{295.869928931222,-50.4217236467534},1e-12,"Rin");
    relative_close(y.din[1],{308.415184680696,2.7215005732827},1e-12,"Rin'");
    relative_close(y.d2in[1],{230.26105125456,58.5602509427403},1e-12,"Rin''");
    relative_close(y.up[1],{938.867142645691,-46.1644166416423},5e-8,"Rup");
    relative_close(y.dup[1],{-258.585615789919,-162.712156886303},5e-8,"Rup'");
    relative_close(y.d2up[1],{78.500589218471,123.221448290874},5e-8,"Rup''");
    if (y.in.front()!=y.in.back() || y.up.front()!=y.up.back())
        throw std::runtime_error("repeated radius differs");
    // Independent propagation directions and far-field normalization at
    // l=12's zero-frequency separation constant, omega small and positive.
    const auto low=gwflux::radial_solutions(.5,-2,1.e-14,154.,{6.,10.});
    if (!(low.matching_W_relative_error<1e-7 && low.orbital_W_condition<1.1))
        throw std::runtime_error("low-frequency Wronskian disagreement");
    // Exercise the large-|m| near-extremal Frobenius seed, asymptotic
    // launch scale, and small-frequency representable continuation steps.
    double max_error=0.;
    for (double a:{.1,.9,.998}) for (double w:{1e-14,1e-7,.01,.1,1.2,3.})
        for (int l:{2,12,16}) for (int m:{-l,l}) {
            const double lambda=gwflux::make_angular(l,m,a*w,{1.1}).lambda;
            const auto r=gwflux::radial_solutions(a,m,w,lambda,{2.2,3.,15.,45.});
            if (!(r.matching_W_relative_error<1e-7)) throw std::runtime_error("radial Wronskian stress test failed");
            max_error=std::max(max_error,r.matching_W_relative_error);
        }
    std::cout << "108 radial modes, maximum relative Wronskian difference " << max_error << '\n';
}
