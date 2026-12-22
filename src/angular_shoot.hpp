#pragma once

// Diagnostic, independent of the spectral eigenproblem. Include this after
// angular_heunc.hpp. Both pole solutions have H(0)=1 before matching.
namespace gwflux {
namespace angular_shoot_detail {
using angular_heunc_detail::Branch;
using angular_heunc_detail::Real;
constexpr Real pi=3.141592653589793238462643383279502884L;

inline Real lin_dep(const Branch& a,const Branch& b,Real freq,Real* ratio=nullptr) {
    const auto u=a.eval(.5L), v=b.eval(.5L);
    // The zero-order term of L2 cancels in this determinant. Matching the
    // full vector is well conditioned also when the equator is a node.
    const Real x=u[0], y=u[1]/freq, p=v[0], q=v[1]/freq;
    const Real norm=std::hypot(x,y)*std::hypot(p,q);
    if (!(norm>0 && std::isfinite(norm)))
        throw std::runtime_error("Degenerate Heun equatorial Cauchy data.");
    if (ratio) *ratio=(x*p+y*q)/(p*p+q*q);
    return (x*q-y*p)/norm;
}

inline Real separation(int ell,int m,Real g) {
    // Track A=lambda+2mg-g^2. The bounded perturbation -g^2 x^2-4g x
    // limits each eigenvalue's displacement between consecutive steps.
    Real A=ell*(ell+1)-2, prev=0;
    const int steps=int(std::ceil(5*std::abs(g)));
    const Real tol=64*std::numeric_limits<Real>::epsilon();
    for (int j=1;j<=steps;++j) {
        const Real c=g*j/steps, offset=c*c-2*m*c;
        auto f=[&](Real trial) {
            const Branch north(1,ell,m,c,trial+offset);
            const Branch south(-1,ell,m,c,trial+offset);
            return lin_dep(north,south,ell+1);
        };
        const Real radius=std::abs(c-prev)*(4+std::abs(c+prev))+tol*(1+std::abs(A));
        Real lo=A-radius, hi=A+radius, fl=f(lo), fh=f(hi);
        if ((fl>0 && fh>0) || (fl<0 && fh<0))
            throw std::runtime_error("Angular Heun continuation lost the eigenvalue bracket.");
        // Safeguarded secant. Periodic bisection prevents endpoint stagnation.
        for (int it=0;it<96;++it) {
            A=std::abs(fl)<std::abs(fh) ? lo : hi;
            if (std::min(std::abs(fl),std::abs(fh))<=tol || hi-lo<=tol*(1+std::abs(A))) break;
            Real z=lo-(hi-lo)*fl/(fh-fl);
            if (!(z>lo && z<hi) || it%5==4) z=(lo+hi)/2;
            const Real fz=f(z);
            if (std::signbit(fl)==std::signbit(fz)) {lo=z;fl=fz;}
            else {hi=z;fh=fz;}
            if (it==95) throw std::runtime_error("Angular Heun shooting did not converge.");
        }
        prev=c;
    }
    return A+g*g-2*m*g;
}

// Gauss-Legendre in z on each hemisphere. In particular the normalization
// does not depend on the location or size of the user's angular sample grid.
template<int N> inline Real mass(const Branch& north,const Branch& south) {
    static_assert(N%2==0);
    static const auto rule=[] {
        std::array<std::array<Real,2>,N/2> nodes{};
        for (int i=0;i<N/2;++i) {
            Real x=std::cos(pi*(i+.75L)/(N+.5L));
            for (int it=0;it<24;++it) {
                Real p=1,q=x;
                for (int n=2;n<=N;++n) {
                    const Real next=((2*n-1)*x*q-(n-1)*p)/n;
                    p=q;q=next;
                }
                const Real dp=N*(p-x*q)/(1-x*x), dx=q/dp;
                if (std::abs(dx)<=4*std::numeric_limits<Real>::epsilon()) {
                    nodes[i]={x,2/((1-x*x)*dp*dp)};
                    break;
                }
                x-=dx;
                if (it==23) throw std::runtime_error("Angular quadrature node did not converge.");
            }
        }
        return nodes;
    }();
    Real sum=0;
    for (const auto& item:rule) for (int sign:{1,-1}) {
        const Real z=(1+sign*item[0])/4;
        const Real a=north.eval(z)[0],b=south.eval(z)[0];
        sum+=item[1]*(a*a+b*b);
    }
    return pi*sum; // 2*pi * 2 * (1/4)
}

inline void check_nodes(int ell,int m,const Branch& north,const Branch& south) {
    const int n=16*(ell+1);
    int count=0,last=0;
    for (int i=0;i<n;++i) {
        const bool upper=i<n/2;
        const Real x=std::sin((upper ? i+.5L : n-i-.5L)*pi/(2*n));
        const Real v=(upper ? north : south).eval(x*x)[0];
        if (v==0) continue;
        const int sign=v>0 ? 1 : -1;
        if (last && sign!=last) ++count;
        last=sign;
    }
    if (count!=ell-std::max(2,std::abs(m)))
        throw std::runtime_error("Angular Heun root has the wrong nodal count.");
}
} // namespace angular_shoot_detail

inline Angular make_angular_shoot(int ell,int m,double g,const std::vector<double>& theta) {
    using namespace angular_shoot_detail;
    if (ell<2 || ell>24 || m < -ell || m>ell || !std::isfinite(g) || std::abs(g)>2.5)
        throw std::invalid_argument("Angular shooting requires 2<=ell<=24, |m|<=ell, |a omega|<=2.5.");
    const Real lambda=separation(ell,m,g);
    Branch north(1,ell,m,g,lambda),south(-1,ell,m,g,lambda);
    Real ratio=0;
    if (std::abs(lin_dep(north,south,ell+1,&ratio))>2.e-11L || !std::isfinite(ratio) || ratio==0)
        throw std::runtime_error("Angular Heun root did not match at the equator.");
    south.scale=ratio;
    check_nodes(ell,m,north,south);
    const Real norm=mass<64>(north,south), check=mass<48>(north,south);
    if (!(std::isfinite(norm) && norm>0 && std::abs(check/norm-1)<2.e-11L))
        throw std::runtime_error("Angular Heun normalization failed the quadrature check.");
    // Fix the sign of the regular north-pole coefficient by continuation
    // from the spin -2 spherical harmonic at g=0.
    north.scale=(std::max(m-2,0)%2 ? -1 : 1)/std::sqrt(norm);
    south.scale*=north.scale;
    Angular out{};
    out.lambda=double(lambda);
    out.S.reserve(theta.size()); out.L2S.reserve(theta.size()); out.L1L2S.reserve(theta.size());
    for (Real t:theta) {
        if (!(t>=0 && t<=angular_shoot_detail::pi))
            throw std::domain_error("Invalid polar angle in Heun shooting.");
        const bool upper=t<=angular_shoot_detail::pi/2;
        const Real x=upper ? std::sin(t/2) : std::cos(t/2);
        const auto v=(upper ? north : south).eval(std::min(.5L,x*x));
        for (Real f:v) if (!std::isfinite(double(f)))
            throw std::runtime_error("Nonfinite angular shooting solution.");
        out.S.push_back(double(v[0])); out.L2S.push_back(double(v[1])); out.L1L2S.push_back(double(v[2]));
    }
    return out;
}
} // namespace gwflux
