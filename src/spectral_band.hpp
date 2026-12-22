#pragma once

// Included by angular.hpp after declaration of the symmetric angular operator.
namespace gwflux { namespace angular_detail {
// Seek just the desired eigenpair of the five-diagonal angular matrix.
// The pivot component b[p] is fixed to one. If a Gershgorin interval
// overlaps another row, the caller uses the full ordered eigensystem.
inline std::vector<double> isolated_mode(const Matrix& h,int p,double& lambda) {
    const int n=int(h.size());
    const double eps=std::numeric_limits<double>::epsilon();
    auto width=[&](int i) {
        double r=0;
        for(int j=std::max(0,i-2);j<=std::min(n-1,i+2);++j)
            if(i!=j) r+=std::abs(h[i][j]);
        return r+128*eps*(1+std::abs(h[i][i]));
    };
    const double center=h[p][p], half=width(p);
    for(int i=0;i<n;++i) {
        if(i<p && h[i][i]+width(i)>=center-half) return {};
        if(i>p && h[i][i]-width(i)<=center+half) return {};
    }
    struct Row { double d,u,v; };
    std::vector<Row> lu(n);
    std::vector<double> b(n);
    lambda=center;
    for(int step=0;step<9;++step) {
        // LDL^T on the complementary principal minor. Keep a unit dummy
        // row in the pivot slot so the band indexing doesn't change.
        for(int i=0;i<n;++i) {
            if(i==p) { lu[i]={1,0,0}; b[i]=0; continue; }
            const double v=i>=2 && i-2!=p ? h[i][i-2]/lu[i-2].d : 0;
            double u=i && i-1!=p ? h[i][i-1] : 0;
            if(i>=2) u-=v*lu[i-2].d*lu[i-1].u;
            if(i) u/=lu[i-1].d;
            double d=h[i][i]-lambda, rhs=-h[i][p];
            if(i) { d-=u*u*lu[i-1].d; rhs-=u*b[i-1]; }
            if(i>=2) { d-=v*v*lu[i-2].d; rhs-=v*b[i-2]; }
            if(!(std::abs(d)>eps*(1+std::abs(lambda)))) return {};
            lu[i]={d,u,v}; b[i]=rhs;
        }
        double norm2=1;
        for(int i=n-1;i>=0;--i) {
            b[i]/=lu[i].d;
            if(i+1<n) b[i]-=lu[i+1].u*b[i+1];
            if(i+2<n) b[i]-=lu[i+2].v*b[i+2];
            norm2+=b[i]*b[i];
        }
        b[p]=1;
        double f=center-lambda;
        for(int j=std::max(0,p-2);j<=std::min(n-1,p+2);++j)
            if(j!=p) f+=h[p][j]*b[j];
        // Derivative of the Schur complement is -||b||^2.
        const double next=lambda+f/norm2;
        if(!std::isfinite(next) || std::abs(next-center)>half) return {};
        if(next==lambda || std::abs(f)<=eps*(1+std::abs(lambda))) {
            const double norm=std::sqrt(norm2);
            for(double& v:b) v/=norm;
            lambda=next;
            for(int i=0;i<n;++i) {
                double r=(h[i][i]-lambda)*b[i];
                for(int j=std::max(0,i-2);j<=std::min(n-1,i+2);++j)
                    if(j!=i) r+=h[i][j]*b[j];
                if(!(std::abs(r)<=32*eps*(1+std::abs(lambda)))) return {};
            }
            return b;
        }
        lambda=next;
    }
    return {};
}
} } // namespace gwflux::angular_detail
