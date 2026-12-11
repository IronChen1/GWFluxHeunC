#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

// The local and asymptotic recurrences follow the project's MATLAB versions
// of Oleg V. Motygin's confluent Heun functions (GPL-3.0).
namespace gwflux::heun {
using C = std::complex<double>;
constexpr double eps = std::numeric_limits<double>::epsilon();
struct Params { C q, alpha, gamma, delta, epsilon; };
struct State { C v, d; };
struct Step { State y; double err; int n; double cancellation; };

inline bool finite(C x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
inline void check(State y) {
    if (!finite(y.v) || !finite(y.d)) throw std::runtime_error("Nonfinite radial Heun solution.");
}

// HeunC00gen, normalized by H(0)=1. For gravitational In with s=-2,
// Re(gamma)=3, including at the horizon's corotation frequency.
inline State regular_series(const Params& p, C z) {
    State y{1., -p.q/p.gamma};
    if (z == C{}) return y;
    C older=1., last=z*y.d;
    y.v += last;
    for (int k=2; k<=1000; ++k) {
        const double n=k;
        const C term=(last*z*(-p.q+(n-1.)*(p.gamma-p.epsilon+p.delta+n-2.))
                    + older*z*z*((n-2.)*p.epsilon+p.alpha))/(n*(p.gamma+n-1.));
        const State old=y;
        y.v += term;
        y.d += n*term/z;
        if (y.v==old.v && y.d==old.d && std::abs(term)<=eps) return y;
        older=last;
        last=term;
    }
    throw std::runtime_error("Horizon Frobenius series did not converge.");
}

inline Step taylor(const Params& p, C start, State data, C stop) {
    const C h=stop-start;
    if (h==C{}) return {data,0.,0,1.};
    const C h2=h*h, h3=h2*h, denominator=start*(start-1.);
    const C u=p.epsilon*start*start+(p.gamma-p.epsilon+p.delta)*start-p.gamma;
    const C v=p.alpha*start-p.q;
    C c3=data.v, c2=data.d*h;
    C c1=(c2*h*u+c3*h2*v)/(-2.*denominator);
    State y{c3+c2+c1,data.d+2.*c1/h};
    double largest=std::max({std::abs(c3),std::abs(c2),2.*std::abs(c1)});
    C dd=2.*c1/h2;
    for (int k=3; k<=1000; ++k) {
        const double n=k;
        const C c0=(c1*h*(n-1.)*(u+(2.*start-1.)*(n-2.))
                   + c2*h2*(v+(n-2.)*(2.*p.epsilon*start+p.gamma-p.epsilon+p.delta+n-3.))
                   + c3*h3*((n-3.)*p.epsilon+p.alpha))/(denominator*((1.-n)*n));
        const State old=y;
        y.v+=c0;
        y.d+=n*c0/h;
        largest=std::max(largest,n*std::abs(c0));
        dd+=(n*(n-1.))*c0/h2;
        if (old.v==y.v && old.d==y.d && std::abs(c0)<=eps*std::max(1.,std::abs(y.v))) {
            check(y);
            const C den=p.q-p.alpha*stop;
            double err=std::numeric_limits<double>::infinity();
            if (den!=C{}) {
                const C ode=(stop*(stop-1.)*dd+
                    (p.gamma*(stop-1.)+p.delta*stop+p.epsilon*stop*(stop-1.))*y.d)/den;
                err=std::abs(y.v-ode);
            }
            if (std::abs(den)<.01) err=std::min(err,std::abs(c0)*std::sqrt(n)+std::abs(y.v)*eps*n);
            const double amplitude=std::max(std::abs(y.v),std::abs(h*y.d));
            return {y,err,k,amplitude>0. ? largest/amplitude : (largest==0. ? 1. : std::numeric_limits<double>::infinity())};
        }
        c3=c2; c2=c1; c1=c0;
    }
    throw std::runtime_error("Radial Heun Taylor continuation did not converge.");
}

inline State connect(const Params& p, C start, State y, C goal) {
    if (start==goal) return y;
    // A low-frequency asymptotic launch can be far enough away that the
    // absolute default step is less than one representable increment.
    const double minimum_initial=64.*eps*std::abs(start);
    double h=std::max(minimum_initial,.5*std::min({std::abs(start),std::abs(start-1.),12./(1.+std::abs(p.epsilon))}));
    for (int j=0; j<200000; ++j) {
        h=std::min(h,.5*std::min(std::abs(start),std::abs(start-1.)));
        const C displacement=goal-start;
        const C next=std::abs(displacement)<=h ? goal : start+h*(displacement/std::abs(displacement));
        if (next==start) throw std::runtime_error("Radial Heun step underflow.");
        const Step s=taylor(p,start,y,next);
        if (s.cancellation>16.) { h=std::abs(next-start)*.5; continue; }
        if (j==0 && (s.err>=5.*eps || s.n>=50) && s.n>8) {
            // Avoid a zero step when the absolute residual scales with |H|.
            // Later steps adapt to series length, independently of normalization.
            const double shrink=std::max(s.err/(5.*eps),s.n/50.);
            if (shrink>1. && h>2.*minimum_initial) {
                h=std::max(minimum_initial,h/std::min(shrink,16.)); continue;
            }
        }
        start=next;
        y=s.y;
        if (start==goal) return y;
        h*=50./(s.n+eps);
    }
    throw std::runtime_error("Radial Heun continuation exceeded step limit.");
}

inline Params flip(const Params& p) {
    return {p.q-p.epsilon*p.gamma,p.alpha-p.epsilon*(p.gamma+p.delta),p.gamma,p.delta,-p.epsilon};
}
inline State regular(const Params& p, C z) {
    const bool growing=std::real(-p.epsilon*z)>0.;
    const Params pars=growing ? flip(p) : p;
    const double rho=std::min(.5,1./std::max(1.,std::abs(pars.q/pars.gamma)));
    const C seed=std::abs(z)>rho ? rho*z/std::abs(z) : z;
    State y=connect(pars,seed,regular_series(pars,seed),z);
    if (growing) {
        const C scale=std::exp(-p.epsilon*z);
        y={scale*y.v,scale*(y.d-p.epsilon*y.v)};
    }
    return y;
}

inline double asymptotic_radius() {
    static const double radius=[] {
        const double logeps=std::log(eps);
        double old=-logeps,fact=1.;
        for(int n=2; n<170; ++n) {
            fact*=n;
            const double next=(std::log(fact)-logeps)/n;
            if (next>old) return std::pow(fact/n/eps,1./(n-1.));
            old=next;
        }
        throw std::runtime_error("findR failed.");
    }();
    return radius;
}
inline State asymptotic_a(const Params& p, C z) {
    const C nu=p.alpha/p.epsilon;
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const double inf=std::numeric_limits<double>::infinity();
    auto first=[&](double n, C last) {
        return last*n/(z*p.epsilon)*(1.+(-p.q+nu*(2.*n-p.gamma-p.delta-1.+nu)
                +(p.gamma-p.epsilon+p.delta+1.)*(1.-n)+p.alpha-1.)/(n*n));
    };
    C c3=inf,c2=1.,c1=first(1.,c2);
    C d3=inf,d2=0.,d1=-c1/z;
    C value=c2+c1,derivative=d1;
    std::array<C,4> values{nan,nan,nan,value}, derivatives{nan,nan,nan,derivative};
    bool cv=false,cd=false,sv=false,sd=false;
    for(int k=2;k<=200 && (std::abs(c3)>std::sqrt(eps) || !(cv||sv) || !(cd||sd));++k) {
        const double n=k;
        const C c=first(n,c1)+c2/(z*z*p.epsilon)*((n-2.+nu)*(p.gamma-n+1.-nu))/n;
        const C d=-n*c/z;
        value+=c; derivative+=d;
        cv=cv || (std::abs(c)>std::abs(c1) && std::abs(c1)>std::abs(c2) && std::abs(c2)>std::abs(c3));
        cd=cd || (std::abs(d)>std::abs(d1) && std::abs(d1)>std::abs(d2) && std::abs(d2)>std::abs(d3));
        sv=sv || (values[0]==values[1] && values[1]==values[2] && values[2]==value);
        sd=sd || (derivatives[0]==derivatives[1] && derivatives[1]==derivatives[2] && derivatives[2]==derivative);
        if(std::abs(c2)>std::sqrt(eps) || !(cv||sv)) {
            c3=c2; c2=c1; c1=c;
            values={values[1],values[2],values[3],value};
        }
        if(std::abs(c2)>std::sqrt(eps) || !(cd||sd)) {
            d3=d2; d2=d1; d1=d;
            derivatives={derivatives[1],derivatives[2],derivatives[3],derivative};
        }
    }
    const C factor=std::pow(-z,-nu);
    State y{factor*values[0],factor*(derivatives[0]-nu*values[0]/z)};
    check(y);
    return y;
}
inline State asymptotic_b(const Params& p,C z) {
    const State y=asymptotic_a(flip(p),z);
    const C scale=std::exp(-p.epsilon*z);
    return {scale*y.v,scale*(y.d-p.epsilon*y.v)};
}
} // namespace gwflux::heun
