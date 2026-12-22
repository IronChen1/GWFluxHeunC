#ifndef GWFLUX_GENERIC_ANGULAR_HPP
#define GWFLUX_GENERIC_ANGULAR_HPP
#include "methods.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <list>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace gwflux {

struct Angular {
    double lambda;
    std::vector<double> S, L2S, L1L2S;
};

namespace angular_detail {

using Matrix = std::vector<std::vector<double>>;

template<int spin=-2>
inline Matrix angular_operator(int size,int j0,int m,double g) {
    std::vector<double> diagonal(size+1), upper(size+1);
    for(int i=0;i<=size;++i) {
        const double j=j0+i, k=j+1;
        // The scalar cos(theta) operator has zero diagonal, including j=m=0.
        if constexpr(spin==0) diagonal[i]=0;
        else diagonal[i]=-double(m)*spin/(j*(j+1));
        upper[i]=std::sqrt((k*k-m*m)*(k*k-spin*spin)/(k*k*(4*k*k-1)));
    }
    Matrix H(size,std::vector<double>(size));
    for(int i=0;i<size;++i) {
        const double j=j0+i, d=diagonal[i], lower=i>0?upper[i-1]:0;
        H[i][i]=j*(j+1)-spin*(spin+1)+g*g-2*m*g+2*spin*g*d
              -g*g*(lower*lower+d*d+upper[i]*upper[i]);
        if(i+1<size) H[i][i+1]=H[i+1][i]=upper[i]*(2*spin*g-g*g*(d+diagonal[i+1]));
        if(i+2<size) H[i][i+2]=H[i+2][i]=-g*g*upper[i]*upper[i+1];
    }
    return H;
}

// Cyclic symmetric Jacobi diagonalization. The subsequent bordered solves
// recover the physically tiny high-degree coefficients below the eigensolver noise.
inline std::vector<double> eigenmode(const Matrix& H,int index,double& lambda) {
    const int n=static_cast<int>(H.size());
    Matrix D=H, V(n,std::vector<double>(n));
    for(int i=0;i<n;++i) V[i][i]=1;
    for(int sweep=0;sweep<64;++sweep) {
        bool changed=false;
        for(int p=0;p<n;++p) for(int q=p+1;q<n;++q) {
            const double off=D[p][q];
            if(std::abs(off)<=std::numeric_limits<double>::epsilon()*
                                std::sqrt(std::abs(D[p][p]*D[q][q]))) continue;
            const double tau=(D[q][q]-D[p][p])/(2*off);
            const double t=std::copysign(1.0,tau)/(std::abs(tau)+std::hypot(1.0,tau));
            const double c=1/std::hypot(1.0,t),s=t*c;
            D[p][p]-=t*off; D[q][q]+=t*off; D[p][q]=D[q][p]=0;
            for(int k=0;k<n;++k) {
                if(k!=p && k!=q) {
                    const double x=D[k][p], y=D[k][q];
                    D[k][p]=D[p][k]=c*x-s*y; D[k][q]=D[q][k]=s*x+c*y;
                }
                const double x=V[k][p], y=V[k][q];
                V[k][p]=c*x-s*y; V[k][q]=s*x+c*y;
            }
            changed=true;
        }
        if(!changed) break;
        if(sweep==63) throw std::runtime_error("Angular Jacobi eigensolve did not converge.");
    }
    std::vector<int> order(n); std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int i,int j){return D[i][i]<D[j][j];});
    const int column=order[index];
    lambda=D[column][column];
    int pivot=0;
    for(int i=1;i<n;++i) if(std::abs(V[i][column])>std::abs(V[pivot][column])) pivot=i;
    std::vector<int> other;
    for(int i=0;i<n;++i) if(i!=pivot) other.push_back(i);
    std::vector<double> b(n);
    for(int iteration=0;iteration<2;++iteration) {
        Matrix M(n-1,std::vector<double>(n));
        for(int i=0;i<n-1;++i) {
            for(int j=0;j<n-1;++j) M[i][j]=H[other[i]][other[j]];
            M[i][i]-=lambda;
            M[i][n-1]=-H[other[i]][pivot];
        }
        for(int j=0;j<n-1;++j) {
            int best=j;
            for(int i=j+1;i<n-1;++i) if(std::abs(M[i][j])>std::abs(M[best][j])) best=i;
            std::swap(M[best],M[j]);
            if(M[j][j]==0) throw std::runtime_error("Singular angular refinement.");
            for(int i=j+1;i<n-1;++i) {
                if(M[i][j]==0) continue;
                const double f=M[i][j]/M[j][j];
                for(int k=j+1;k<n;++k) M[i][k]-=f*M[j][k];
            }
        }
        b[pivot]=1;
        for(int j=n-2;j>=0;--j) {
            double v=M[j][n-1];
            for(int k=j+1;k<n-1;++k) v-=M[j][k]*b[other[k]];
            b[other[j]]=v/M[j][j];
        }
        const double norm=std::sqrt(std::inner_product(b.begin(),b.end(),b.begin(),0.));
        for(double& v:b) v/=norm;
        lambda=0;
        for(int i=0;i<n;++i)
            lambda+=b[i]*std::inner_product(H[i].begin(),H[i].end(),b.begin(),0.);
    }
    if(b[index]<0) for(double& v:b) v=-v;
    return b;
}

inline double spherical(int spin,int l,int m,double theta) {
    if(l<std::max(std::abs(spin),std::abs(m))) return 0;
    constexpr double pi=3.14159265358979323846;
    const int a=std::abs(m+spin), b=std::abs(m-spin), n=l-(a+b)/2;
    const double x=std::cos(theta);
    double prev=1, cur=(a-b+(a+b+2)*x)/2;
    for(int k=2;k<=n;++k) {
        const double h=2*k+a+b;
        const double next=((h-1)*(h*(h-2)*x+a*a-b*b)*cur
            -2*(k+a-1.)*(k+b-1.)*h*prev)/(2*k*(k+a+b)*(h-2));
        prev=cur; cur=next;
    }
    const double norm=std::exp(.5*(std::log((2*l+1)/(4*pi))+
        std::lgamma(n+1.)+std::lgamma(n+a+b+1.)-std::lgamma(n+a+1.)-std::lgamma(n+b+1.)));
    const double sign=(spin+std::max(m+spin,0))%2==0?1:-1;
    return sign*norm*std::pow(std::sin(theta/2),a)*std::pow(std::cos(theta/2),b)*(n?cur:1);
}

inline void compensated_add(double x,double& sum,double& correction) {
    const double y=x-correction,t=sum+y;
    correction=(t-sum)-y; sum=t;
}

// The spherical basis depends on the signed m and the actual polar grid, not
// on spheroidicity. Store its unscaled samples so contractions retain their
// original multiplication order. Frequencies and mode sums stay uncached.
struct SphericalBasis {
    int m;
    std::vector<double> theta;
    std::vector<std::vector<std::array<double,3>>> degrees;
    std::size_t bytes() const {
        return theta.size()*sizeof(double)*(1+3*degrees.size());
    }
    void extend(int size) {
        const int j0=std::max(2,std::abs(m));
        while(static_cast<int>(degrees.size())<size) {
            const int l=j0+static_cast<int>(degrees.size());
            std::vector<std::array<double,3>> samples;
            samples.reserve(theta.size());
            for(double t:theta)
                samples.push_back({spherical(-2,l,m,t),spherical(-1,l,m,t),spherical(0,l,m,t)});
            degrees.push_back(std::move(samples));
        }
    }
};

inline const SphericalBasis& basis_for(int m,const std::vector<double>& theta,int size,
                                        SphericalBasis& temporary) {
    constexpr std::size_t byte_limit=16*1024*1024, entry_limit=16;
    const std::size_t bytes=theta.size()*sizeof(double)*(1+3*std::size_t(size));
    if(bytes>byte_limit) {
        temporary={m,theta,{}};
        temporary.extend(size);
        return temporary;
    }
    thread_local std::list<SphericalBasis> recent;
    const auto hit=std::find_if(recent.begin(),recent.end(),[&](const SphericalBasis& entry){
        return entry.m==m && entry.theta==theta;
    });
    if(hit==recent.end()) recent.push_front({m,theta,{}});
    else recent.splice(recent.begin(),recent,hit);
    recent.front().extend(size);
    std::size_t used=0;
    for(const auto& e:recent) used+=e.bytes();
    while(recent.size()>entry_limit || used>byte_limit) {
        used-=recent.back().bytes();
        recent.pop_back();
    }
    return recent.front();
}
} // namespace angular_detail

} // namespace gwflux
#include "spectral_band.hpp"
namespace gwflux {

namespace angular_detail {
template<int s>
inline std::vector<double> spectral_coefficients(int ell,int m,double g,bool band,double& lambda) {
    const int j0=std::max(std::abs(s),std::abs(m));
    int size=std::max(20,ell-j0+12+int(std::ceil(2*std::abs(g))));
    std::vector<double> old,b;
    const double eps=std::numeric_limits<double>::epsilon();
    if(g==0) {
        b.assign(ell-j0+1,0.); b.back()=1.; lambda=double(ell)*(ell+1)-s*(s+1);
    } else for(int attempt=0;attempt<8;++attempt,size+=8) {
        const auto h=angular_operator<s>(size,j0,m,g);
        if(band) b=isolated_mode(h,ell-j0,lambda);
        if(!band || b.empty()) b=eigenmode(h,ell-j0,lambda);
        double tail=0,change=0;
        for(int i=size-4;i<size;++i) tail+=std::abs(b[i]);
        for(int i=0;i<size;++i) change+=std::abs(b[i]-(i<int(old.size())?old[i]:0));
        if(!old.empty() && tail<eps*eps && change<64*eps) break;
        if(attempt==7) throw std::runtime_error("Angular harmonic truncation did not converge.");
        old=b;
    }
    return b;
}
} // namespace angular_detail

// Scalar S(theta) exp(i m phi) has unit norm on the sphere. The separation
// constant is the radial lambda = A + g^2 - 2 m g, as for the spin -2 branch.
inline Angular make_scalar_angular(int ell,int m,double g,const std::vector<double>& theta) {
    using namespace angular_detail;
    if(ell<0 || m < -ell || m>ell || !std::isfinite(g))
        throw std::invalid_argument("Invalid scalar angular mode.");
    Angular out{};
    const auto b=spectral_coefficients<0>(ell,m,g,true,out.lambda);
    const int j0=std::abs(m);
    // The spin -2 basis cache starts at max(2,|m|) and omits scalar l=0,1.
    out.S.reserve(theta.size());
    for(double t:theta) {
        double S=0,cS=0;
        for(int i=0;i<int(b.size());++i)
            if(b[i]!=0) compensated_add(b[i]*spherical(0,j0+i,m,t),S,cS);
        out.S.push_back(S);
    }
    return out;
}

inline Angular make_angular_spectral(int ell,int m,double g,const std::vector<double>& theta,
                                     bool band=true) {
    using namespace angular_detail;
    constexpr int s=-2;
    if(ell<2 || m < -ell || m>ell || !std::isfinite(g))
        throw std::invalid_argument("Invalid spin -2 angular mode.");
    const int j0=std::max(2,std::abs(m));
    Angular out{};
    const auto b=spectral_coefficients<s>(ell,m,g,band,out.lambda);
    SphericalBasis temporary{};
    const auto& basis=basis_for(m,theta,static_cast<int>(b.size()),temporary);
    for(std::size_t j=0;j<theta.size();++j) {
        const double t=theta[j];
        double S=0,T=0,U=0,cS=0,cT=0,cU=0;
        for(int i=0;i<int(b.size());++i) {
            if(b[i]==0) continue;
            const int l=j0+i;
            const double r=std::sqrt(double(l-s)*(l+s+1));
            const double r2=std::sqrt(double(l-s-1)*(l+s+2));
            const auto& Y=basis.degrees[i][j];
            compensated_add(b[i]*Y[0],S,cS);
            compensated_add(-b[i]*r*Y[1],T,cT);
            compensated_add(b[i]*r*r2*Y[2],U,cU);
        }
        const double gs=g*std::sin(t);
        out.S.push_back(S); out.L2S.push_back(T+gs*S); out.L1L2S.push_back(U+2*gs*T+gs*gs*S);
    }
    return out;
}
} // namespace gwflux
#include "angular_heunc.hpp"
#include "angular_shoot.hpp"
namespace gwflux {
inline Angular make_angular(int ell,int m,double g,const std::vector<double>& theta,
                            AngularMethod method=AngularMethod::spectral) {
    if(method==AngularMethod::heunc) return make_angular_shoot(ell,m,g,theta);
    return make_angular_spectral(ell,m,g,theta);
}
} // namespace gwflux
#endif
