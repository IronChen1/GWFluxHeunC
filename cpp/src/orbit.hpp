#ifndef GWFLUX_GENERIC_ORBIT_HPP
#define GWFLUX_GENERIC_ORBIT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace gwflux {

struct Orbit {
    double a,p,e,xI,E,L,Q,Omega_r,Omega_theta,Omega_phi,Gamma,Upsilon_r,Upsilon_theta;
    bool midpoint,time_grid;
    std::vector<double> qr,r,ur,dt_r,dphi_r,qtheta,theta,utheta,dt_theta,dphi_theta;
    std::vector<double> radial_jacobian; // dq_r/du on the uniform computational grid
};

namespace orbit_detail {
constexpr double pi=3.14159265358979323846;

// Schmidt turning-point equations, using the positive-spin frame and the
// symmetry (a,Lz) -> (-a,-Lz). Long intermediates limit cancellation at large p.
inline void constants(Orbit& o) {
    const long double a=std::abs(o.a), x=o.a<0?-o.xI:o.xI;
    const long double ra=o.p/(1.L-o.e),rp=o.p/(1.L+o.e);
    const auto row=[&](long double r) {
        const long double d=r*(r-2)+a*a,z=1-x*x;
        return std::array<long double,4>{d*(r*r+a*a*z),
            r*r*r*r+a*a*(r*(r+2)+z*d),2*a*r,r*(r-2)+z*d/(x*x)};
    };
    const auto outer=row(ra),inner=row(rp);
    const auto det=[&](int i,int j){return outer[i]*inner[j]-inner[i]*outer[j];};
    const auto k=det(0,3),v=det(0,2),r=det(1,3),t=det(1,2),s=det(2,3);
    const auto discr=s*(s*v*v+r*v*k-t*k*k);
    const auto E=std::sqrt((k*r+2*v*s-2*std::copysign(std::sqrt(discr),x))/(r*r+4*t*s));
    const auto d=outer[0], f=outer[1], g=outer[2], h=outer[3];
    const auto L=(-g*E+std::copysign(std::sqrt(g*g*E*E+h*(f*E*E-d)),x))/h;
    o.E=static_cast<double>(E); o.L=static_cast<double>(o.a<0?-L:L);
    o.Q=static_cast<double>((1-x*x)*(a*a*(1-E*E)+(L/x)*(L/x)));
    if(!(o.E>0 && o.E<1 && std::isfinite(o.Q) && std::isfinite(o.L)))
        throw std::domain_error("No real bound-orbit constants at these turning points.");
}

// Invert the quarter-period-normalized elliptic integral using descending Landen steps.
struct EllipticPhase {
    double K;
    std::vector<double> ratio;
    explicit EllipticPhase(double m) {
        if(!(m>=0 && m<1)) throw std::domain_error("Invalid bound-orbit elliptic parameter.");
        double a=1,b=std::sqrt(1-m);
        for(int i=0;i<32 && a-b>2.e-16*a;++i) {
            const double diff=(a-b)/2, next=(a+b)/2;
            ratio.push_back(diff/next);
            b=std::sqrt(a*b); a=next;
        }
        K=pi/(2*a);
    }
    double amplitude(double phase) const {
        if(std::abs(phase)==pi/2 || phase==0) return phase;
        double phi=std::ldexp(phase,static_cast<int>(ratio.size()));
        for(auto it=ratio.rbegin();it!=ratio.rend();++it)
            phi=(phi+std::asin(*it*std::sin(phi)))/2;
        return phi;
    }
};

template<class F> double gauss16(const F& f,double a,double b) {
    constexpr double nodes[]={.09501250983763744,.28160355077925891,.45801677765722739,
        .61787624440264375,.75540440835500303,.86563120238783174,.94457502307323258,.98940093499164993};
    constexpr double weights[]={.18945061045506850,.18260341504492359,.16915651939500254,
        .14959598881657673,.12462897125553387,.09515851168249278,.06225352393864789,.02715245941175409};
    const double mid=(a+b)/2,h=(b-a)/2;
    double sum=0;
    for(int i=0;i<8;++i) sum+=weights[i]*(f(mid-h*nodes[i])+f(mid+h*nodes[i]));
    return h*sum;
}
template<class F> double refine(const F& f,double a,double b,double full,int depth) {
    const double mid=(a+b)/2,left=gauss16(f,a,mid),right=gauss16(f,mid,b);
    if(std::abs(left+right-full)<=3.e-14*std::abs(left+right)+1.e-17*std::abs(b-a))
        return left+right;
    if(depth==0) throw std::runtime_error("Orbit phase quadrature did not converge.");
    return refine(f,a,mid,left,depth-1)+refine(f,mid,b,right,depth-1);
}
template<class F> double integral(const F& f,double b) {
    return b==0?0:refine(f,0,b,gauss16(f,0,b),20);
}
struct PolarMeans { double time, azimuth; };

inline PolarMeans sample_polar(Orbit& o,int Nt) {
    const double a=o.a,xI=o.xI,mu=(1-o.E)*(1+o.E);
    const bool midpoint=o.midpoint;
    const double zm2=(1-xI)*(1+xI),zm=std::sqrt(zm2);
    const double zp=std::sqrt(a*a*mu+(o.L/xI)*(o.L/xI)), mz=a*a*mu*zm2/(zp*zp);
    const EllipticPhase polar(mz);
    o.Upsilon_theta=pi*zp/(2*polar.K);
    auto dnt=[&](double phi){const double s=std::sin(phi);return std::sqrt(1-mz*s*s);};
    // Only the oscillatory polar time term contributes to its periodic primitive.
    auto polar_time=[&](double phi) {
        const double z=zm*std::sin(phi);
        return a*a*o.E*z*z/dnt(phi);
    };
    // tan(v)=|xI| tan(phi) removes the near-axis 1/sin(theta)^2 peak.
    auto polar_azimuth=[&](double v) {
        const double u=std::sin(v), t=std::abs(xI)*std::cos(v);
        return (o.L/std::abs(xI))*std::hypot(u,t)/std::hypot(std::sqrt(1-mz)*u,t);
    };
    const double Tt=integral(polar_time,pi/2),Pt=integral(polar_azimuth,pi/2);
    for(int i=0;i<Nt;++i) {
        const double f=midpoint?(i+.5)/Nt:double(i)/(Nt-1);
        const double q=f*pi,phi=polar.amplitude((f-.5)*pi);
        const bool turning=!midpoint && (i==0 || i==Nt-1);
        const double sn=std::sin(phi),cn=turning?0:std::cos(phi);
        const double sinth=std::hypot(cn,xI*sn),v=std::atan2(std::abs(xI)*sn,cn);
        o.qtheta.push_back(q); o.theta.push_back(std::atan2(sinth,-zm*sn));
        o.utheta.push_back(turning?0:zp*zm*cn*dnt(phi)/sinth);
        const double fraction=2*f-1;
        o.dt_theta.push_back(turning?0:(integral(polar_time,phi)-fraction*Tt)/zp);
        o.dphi_theta.push_back(turning?0:(integral(polar_azimuth,v)-fraction*Pt)/zp);
    }
    return {Tt/polar.K,Pt/polar.K};
}
} // namespace orbit_detail

inline Orbit make_orbit(double a,double p,double e,double xI,int Nr,int Nt,bool midpoint=false,
                        bool time_grid=false) {
    using namespace orbit_detail;
    if(!(std::abs(a)<1 && p>0 && e>0 && e<1 && std::abs(xI)>0 && std::abs(xI)<1
         && Nr>=2 && Nt>=2))
        throw std::invalid_argument("Expected a subextremal, eccentric, inclined orbit and at least two points per axis.");
    Orbit o{}; o.a=a; o.p=p; o.e=e; o.xI=xI; o.midpoint=midpoint; o.time_grid=time_grid;
    constants(o);
    const double ra=p/(1-e),rp=p/(1+e),mu=(1-o.E)*(1+o.E);
    const double sum=2/mu-ra-rp, prod=a*a*o.Q/(mu*ra*rp);
    const double r3=(sum+std::sqrt(sum*sum-4*prod))/2,r4=prod/r3;
    if(!(ra>rp && rp>r3 && r3>=r4 && rp>1+std::sqrt(1-a*a)))
        throw std::domain_error("Turning points are outside the stable bound-orbit branch.");
    const double hr=(ra-rp)/(ra-r3), mr=hr*(r3-r4)/(rp-r4);
    const EllipticPhase radial(mr);
    const double radial_scale=std::sqrt(mu*(ra-r3)*(rp-r4));
    o.Upsilon_r=pi*radial_scale/(2*radial.K);
    const double one_minus_hr=(rp-r3)/(ra-r3);
    const double one_minus_mr=one_minus_hr*(ra-r4)/(rp-r4);
    auto radial_den=[&](double phi) {
        const double s=std::sin(phi),c=std::cos(phi);
        return c*c+one_minus_hr*s*s;
    };
    auto radius=[&](double phi) { return r3+(rp-r3)/radial_den(phi); };
    auto dnr=[&](double phi){
        const double s=std::sin(phi),c=std::cos(phi);return std::sqrt(c*c+one_minus_mr*s*s);
    };
    auto radial_time=[&](double phi) {
        const double r=radius(phi),t=r*r+a*a,delta=r*(r-2)+a*a;
        return t*(o.E*t-a*o.L)/(delta*dnr(phi));
    };
    auto radial_azimuth=[&](double phi) {
        const double r=radius(phi),t=r*r+a*a,delta=r*(r-2)+a*a;
        return a*(o.E*t-a*o.L)/(delta*dnr(phi));
    };
    const double Tr=integral(radial_time,pi/2),Pr=integral(radial_azimuth,pi/2);
    const auto polar=sample_polar(o,Nt);
    o.Gamma=Tr/radial.K+polar.time+a*o.L-a*a*o.E;
    o.Omega_phi=(Pr/radial.K+polar.azimuth-a*o.E)/o.Gamma;
    o.Omega_r=o.Upsilon_r/o.Gamma;
    o.Omega_theta=o.Upsilon_theta/o.Gamma;
    for(int i=0;i<Nr;++i) {
        const double u=midpoint?(i+.5)/Nr:double(i)/(Nr-1); // normalized u/pi
        const bool turning=!midpoint && (i==0 || i==Nr-1);
        double f=u; // normalized q_r/pi
        auto du_dq=[&](double phi) {
            return .25+.75*(radial.K/Tr)*radial_time(phi)*dnr(phi);
        };
        if(time_grid && !turning) {
            // u/pi = (q_r/pi)/4 + (3/4) int_0^phi T_r/dn / int_0^(pi/2) T_r/dn.
            // Solve each point independently so nested refinements share their original nodes.
            double lo=0,hi=1;
            for(int trial=0;trial<64;++trial) {
                const double phi=radial.amplitude((pi/2)*f);
                const double residual=.25*f+.75*integral(radial_time,phi)/Tr-u;
                const double slope=du_dq(phi);
                if(!(slope>0 && std::isfinite(slope))) throw std::domain_error("Invalid radial time mapping.");
                if(std::abs(residual)<=4.e-16 || hi-lo<=4.e-16) break;
                if(residual<0) lo=f; else hi=f;
                const double step=f-residual/slope;
                f=(step>lo && step<hi)?step:(lo+hi)/2;
                if(trial==63) throw std::runtime_error("Radial time grid inversion did not converge.");
            }
        }
        const double q=f*pi,phi=radial.amplitude(q/2),sn=std::sin(phi),cn=std::cos(phi);
        o.radial_jacobian.push_back(time_grid?1/du_dq(phi):1.);
        const double den=radial_den(phi);
        o.qr.push_back(q); o.r.push_back(turning?(i==0?rp:ra):radius(phi));
        o.ur.push_back(turning?0:radial_scale*(rp-r3)*hr*sn*cn*dnr(phi)/(den*den));
        o.dt_r.push_back(turning?0:2*(integral(radial_time,phi)-f*Tr)/radial_scale);
        o.dphi_r.push_back(turning?0:2*(integral(radial_azimuth,phi)-f*Pr)/radial_scale);
    }
    return o;
}
} // namespace gwflux
#endif
