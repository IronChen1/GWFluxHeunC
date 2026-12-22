#pragma once

#include "heun.hpp"
#include "radial_march.hpp"
#include <numeric>
#include <vector>

namespace gwflux {
struct RadialSolutions {
    std::vector<Complex> in,din,d2in,up,dup,d2up;
    Complex W;
    double matching_W_relative_error;
    double orbital_W_condition;
    double outgoing_launch_relative_error=std::numeric_limits<double>::quiet_NaN();
};

// Homogeneous spin -2 or scalar radial solutions in units G=c=M=1. The normalization,
// infinity matching direction, and sign of W are those of the Table 5 solver.
inline RadialSolutions radial_solutions(double a,int m,double w,double lambda,
                                        const std::vector<double>& radius,
                                        bool extended_steps=false, int spin_weight=-2) {
    if ((spin_weight!=-2 && spin_weight!=0) ||
        !(std::abs(a)<1. && w>0. && std::isfinite(w) && std::isfinite(lambda)) || radius.empty())
        throw std::invalid_argument("Expected spin weight -2 or 0, valid radial mode and nonempty radius grid.");
    const double s=spin_weight;
    const Complex i(0.,1.);
    const double h=std::sqrt(1.-a*a), rp=1.+h, rm=1.-h, rx=rp-rm;
    const double u=rm-rp,a2=a*a,r2=rp*rp;
    for (double r:radius)
        if (!(r>rp && std::isfinite(r))) throw std::invalid_argument("Radius must be outside the outer horizon.");
    const Complex alpha=-2.*i*u*w;
    const Complex beta=(2.*i*a2*w+2.*i*w*r2-2.*i*a*double(m)-s*rm+s*rp)/u;
    const Complex gamma=(2.*i*a2*w+2.*i*w*rm*rm-2.*i*a*double(m)+s*rm-s*rp)/u;
    const Complex delta=2.*w*((rm+rp)*w+s*i)*u;
    const Complex eta=(-u*u*s*s+4.*u*u*(rp*w*i-.5)*s
        +((-8.*a2*rp-8.*rp*r2)*rm-4.*a2*a2+4.*r2*r2)*w*w
        +8.*a*m*(a2+rm*rp)*w-4.*a2*double(m)*m-2.*lambda*rm*rm+4.*lambda*rm*rp-2.*lambda*r2)/(2.*u*u);
    const heun::Params p{.5*alpha*beta-.5*beta*gamma+.5*alpha-.5*beta-eta-.5*gamma,
                         .5*alpha*beta+.5*alpha*gamma+alpha+delta,beta+1.,gamma+1.,alpha};
    const double kr=w-a*m/(2.*rp);
    const Complex bt=std::pow(rx,2.*s+2.*i*kr)*std::pow(2.,-2.*i*kr)*std::exp(i*kr*rp);
    const Complex ct=std::exp(-i*w*rp)*std::pow(rx,1.+2.*s-2.*i*w)*std::pow(2.,2.*i*w);
    // The large-l effective potential also sets the asymptotic scale. Keeping
    // only findR()/|epsilon| can place even an l=12 launch inside that barrier.
    const auto leading=[](const heun::Params& v) {
        const Complex nu=v.alpha/v.epsilon;
        return std::abs(-v.q+nu*(1.-v.gamma-v.delta+nu)+v.alpha);
    };
    const double launch_scale=std::max({12.*std::abs(alpha),heun::asymptotic_radius(),.75*leading(p),
                                        .75*leading(heun::flip(p))})/std::abs(alpha);
    const Complex match=std::polar(launch_scale,std::acos(-1.));
    const auto horizon=heun::regular(p,match);
    const auto inc=heun::asymptotic_a(p,match),out=heun::asymptotic_b(p,match);
    const Complex coef=(horizon.v*out.d-horizon.d*out.v)/(inc.v*out.d-inc.d*out.v);
    const Complex binc=std::pow(2.,-2.*i*w)*std::pow(rx,1.+2.*i*w)*std::exp(i*w*rp)*coef/bt;

    RadialSolutions result;
    const Complex matching_W=2.*i*w*binc;
    std::vector<std::size_t> order(radius.size());
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](auto j,auto k){return radius[j]<radius[k];});
    std::vector<double> grid(order.size());
    for (bool ingoing:{true,false}) {
        if (!ingoing) std::reverse(order.begin(),order.end());
        for (std::size_t j=0;j<order.size();++j) grid[j]=radius[order[j]];
        const double r=grid.front(),x=-(r-rp)/rx;
        // For omega>0 the B wave decays into the lower half-plane. Starting
        // on this ray suppresses incoming roundoff before returning to real r.
        const Complex infinity=std::polar(1.5*std::abs(match),-std::acos(-1.)+.5);
        const auto H=ingoing ? heun::regular(p,x) : heun::connect(p,infinity,heun::asymptotic_b(p,infinity),x);
        const Complex power_b=.5*(beta-s),power_g=.5*(gamma-s);
        const Complex scale=std::pow(-x,power_b)*std::pow(1.-x,power_g)*std::exp(.5*alpha*x)/(ingoing?bt:ct);
        const Complex v=scale*H.v,d=scale*(H.d+(power_b/x+power_g/(x-1.)+.5*alpha)*H.v)/u;
        auto& R=ingoing?result.in:result.up;
        auto& D=ingoing?result.din:result.dup;
        auto& DD=ingoing?result.d2in:result.d2up;
        R.resize(order.size()); D.resize(order.size()); DD.resize(order.size());
        radial_march(grid.data(),grid.size(),v,d,w,lambda,.8,a,m,[&](std::size_t j,Complex value,Complex deriv) {
            const double t=grid[j],del=(t-rp)*(t-rm),K=w*(t*t+a2)-a*m;
            const Complex potential=spin_weight==0 ? Complex(K*K/del-lambda)
                : (K*K+4.*i*(t-1.)*K)/del-8.*i*w*t-lambda;
            const auto k=order[j];
            R[k]=value; D[k]=deriv;
            DD[k]=(-2.*(s+1.)*(t-1.)*deriv-potential*value)/del;
            heun::check({value,deriv});
            if (!heun::finite(DD[k])) throw std::runtime_error("Nonfinite radial second derivative.");
        },extended_steps,spin_weight);
    }
    // Delta^(s+1)(Rin Rup' - Rup Rin') = 2 i omega B_inc for our
    // normalization. Choose the least-cancelled orbital sample.
    double best=-1.;
    for (std::size_t j=0;j<radius.size();++j) {
        const Complex left=result.in[j]*result.dup[j],right=result.up[j]*result.din[j];
        const double scale=std::max(std::abs(left),std::abs(right));
        if (!(scale>0. && std::isfinite(scale))) continue;
        const double conditioning=std::abs(left/scale-right/scale)/(std::abs(left/scale)+std::abs(right/scale));
        if (conditioning>best) {
            best=conditioning;
            const double del=(radius[j]-rp)*(radius[j]-rm);
            result.W=spin_weight==0 ? (left-right)*del : (left-right)/del;
        }
    }
    result.orbital_W_condition=best>0. ? 1./best : std::numeric_limits<double>::infinity();
    if (!(best>0.) || !heun::finite(result.W) || result.W==Complex{})
        throw std::runtime_error("No finite orbital Wronskian.");
    result.matching_W_relative_error=std::abs(matching_W/result.W-1.);
    if (!(result.matching_W_relative_error<=1.e-7)) {
        // The incident projection of an outgoing-dominated far field can lose
        // many digits. Check the independent B launch at another angle and
        // radius before accepting an orbital determinant in that case.
        const double r=grid.front(),x=-(r-rp)/rx;
        const Complex other=std::polar(1.8*launch_scale,-std::acos(-1.)+.65);
        const auto h=heun::connect(p,other,heun::asymptotic_b(p,other),x);
        const Complex b=.5*(beta-s),g=.5*(gamma-s);
        const Complex scale=std::pow(-x,b)*std::pow(1.-x,g)*std::exp(.5*alpha*x)/ct;
        const Complex up=scale*h.v,dup=scale*(h.d+(b/x+g/(x-1.)+.5*alpha)*h.v)/u;
        const auto k=order.front();
        result.outgoing_launch_relative_error=std::max(
            std::abs(up-result.up[k])/std::max(std::abs(up),std::abs(result.up[k])),
            std::abs(dup-result.dup[k])/std::max(std::abs(dup),std::abs(result.dup[k])));
        if (!(result.outgoing_launch_relative_error<=1.e-8) || result.orbital_W_condition*heun::eps>1.e-8)
            throw std::runtime_error("Independent radial normalizations disagree.");
    }
    return result;
}
} // namespace gwflux
