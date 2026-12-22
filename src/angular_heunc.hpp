#pragma once

// Both polar branches are evaluated by regular confluent-Heun series,
// including the spin-raising operators. The shooting solver matches them
// at the equator and determines their overall normalization.
namespace gwflux {
namespace angular_heunc_detail {
using Real = long double;
struct Jet { Real v, d, dd; };
struct Panel {
    Real start, end;
    std::array<Real,41> c{};
    Jet at(Real z) const {
        const Real h=end-start, t=(z-start)/h;
        Real v=c.back(), d=0, dd=0;
        for (int j=int(c.size())-2;j>=0;--j) {
            dd=t*dd+2*d;
            d=t*d+v;
            v=t*v+c[j];
        }
        return {v,d/h,dd/(h*h)};
    }
};

// D_s = d_theta - (m+s cos(theta))/sin(theta) + g sin(theta).
// In local coordinates remove the next spin's endpoint factors analytically.
// The resulting operator on H is A H' + B H, with no pole divisions.
struct Raise { Real A,B,dA,dB; };
inline Raise raise(int m,int s,Real z,Real b) {
    if (m>=-s) return {1-z,s-m+b*(1-z),-1,-b};
    if (m<=s) return {z,-m-s+b*z,1,b};
    return {z*(1-z),-m-s+2*s*z+b*z*(1-z),1-2*z,2*s+b*(1-2*z)};
}

struct Branch {
    int sign, m;
    Real eta, bias, scale=1;
    std::vector<Panel> pieces;
    // z=(1-sign*cos(theta))/2. Reflect m and g in the south.
    // S=z^(a/2) (1-z)^(b/2) exp(eta*z) H(z), eta^2=4g^2.
    // D H'' + [a+1-2(J+1)z+2 eta D] H' + (v0+v1 z)H=0.
    Branch(int side,int ell,int azimuth,Real g,Real lambda)
        :sign(side),m(side*azimuth),eta(-2*std::abs(g)),bias(eta+2*side*g) {
        constexpr int s=-2;
        const Real a=std::abs(m+s), b=std::abs(m-s), J=(a+b)/2;
        const Real v0=lambda+2*azimuth*g+s*(s+1)-J*(J+1)-2*s*side*g+eta*(a+1);
        const Real v1=4*s*side*g-2*eta*(J+1);
        const Real freq=ell+1+std::abs(eta);
        Real x=0;
        Jet init{1,0,0};
        pieces.reserve(24);
        while (x<.5L) {
            const Real D=x*(1-x), Dt=1-2*x;
            const Real P=a+1-2*(J+1)*x+2*eta*D, Pt=-2*(J+1)+2*eta*Dt;
            const Real V=v0+v1*x;
            const Real step=x==0 ? std::min(.25L,4/(freq*freq)) :
                std::min({.25L*x, 2*std::sqrt(D)/freq, 4*D/(1+std::abs(P))});
            const Real y=std::min(.5L,x+step), h=y-x;
            if (!(h>0) || pieces.size()>=4096)
                throw std::runtime_error("Angular Heun continuation exceeded its step budget.");
            pieces.push_back(Panel{x,y,{}});
            auto& c=pieces.back().c;
            c[0]=init.v;
            if (x==0) {
                // Regular Frobenius recurrence at this pole.
                for (int n=0;n+1<int(c.size());++n)
                    c[n+1]=-h*((V+n*(Pt-n+1))*c[n]+
                        (n ? h*(v1-2*eta*(n-1))*c[n-1] : 0))/((n+1)*(a+1+n));
            } else {
                c[1]=h*init.d;
                for (int n=0;n+2<int(c.size());++n)
                    c[n+2]=-h*((n+1)*(P+n*Dt)*c[n+1]+h*((V+n*(Pt-n+1))*c[n]+
                        (n ? h*(v1-2*eta*(n-1))*c[n-1] : 0)))/((n+1)*(n+2)*D);
            }
            init=pieces.back().at(y);
            x=y;
        }
    }
    std::array<Real,3> eval(Real z) const {
        const auto p=std::lower_bound(pieces.begin(),pieces.end(),z,
            [](const Panel& segment,Real q){return segment.end<q;});
        if (p==pieces.end()) throw std::domain_error("Angular Heun polar coordinate out of range.");
        const auto H=p->at(z);
        const auto L=raise(m,-2,z,bias), M=raise(m,-1,z,bias);
        const Real T=L.A*H.d+L.B*H.v;
        const Real dT=L.A*H.dd+(L.dA+L.B)*H.d+L.dB*H.v;
        const Real U=M.A*dT+M.B*T;
        const Real y=std::sqrt(z), c=std::sqrt(1-z), f=scale*std::exp(eta*z);
        auto weight=[&](int s) {
            return f*std::pow(y,std::abs(m+s))*std::pow(c,std::abs(m-s));
        };
        return {weight(-2)*H.v,sign*weight(-1)*T,weight(0)*U};
    }
};
} // namespace angular_heunc_detail
} // namespace gwflux
