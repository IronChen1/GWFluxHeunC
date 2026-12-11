#ifndef GWFLUX_GENERIC_MODE_HPP
#define GWFLUX_GENERIC_MODE_HPP

#include "angular.hpp"
#include "orbit.hpp"
#include "radial.hpp"
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

namespace gwflux {

struct EnergyMode {
    double omega = 0, lambda = 0, flux_inf = 0, flux_hor = 0;
    double grid_inf_change = 0, grid_hor_change = 0;
    // Amplitudes and separation constant belong to the positive-frequency representative.
    std::complex<double> Z_inf{}, Z_hor{};
};

struct SourceGeometry {
    struct Cell { std::complex<double> rotation, conjugate_rho, rho_sum, rho_diff; };
    const Orbit* orbit;
    std::vector<Cell> cells;
};

inline SourceGeometry make_source_geometry(const Orbit& o) {
    SourceGeometry g{&o,{}};
    g.cells.reserve(o.r.size()*o.theta.size());
    for (double theta:o.theta) {
        const double ac=o.a*std::cos(theta);
        for (double r:o.r) {
            const std::complex<double> u(-r,ac);
            const auto bar=1./std::conj(u), rot=u*bar;
            g.cells.push_back({rot,bar,(1.+rot)*bar,(1.-rot)*bar});
        }
    }
    return g;
}

namespace source_detail {

using C = std::complex<double>;

struct Integral {
    C value{}, compensation{};
    void add(C term) {
        const C increment = term-compensation;
        const C next = value+increment;
        compensation = (next-value)-increment;
        value = next;
    }
};

inline double weight(std::size_t i, std::size_t size, bool midpoint) {
    return size>1 && !midpoint && (i==0 || i+1==size) ? 0.5 : 1.;
}

} // namespace source_detail

// One (ell,m,n,k), its radial and polar half-periods, and four velocity signs.
// Each supplied signed tuple has unit multiplicity.
template<bool CheckGrid>
inline EnergyMode compute_mode_impl(const Orbit& o, const SourceGeometry& geometry, int ell, int m, int n, int k) {
    if (geometry.orbit!=&o) throw std::invalid_argument("Source geometry belongs to a different orbit.");
    const bool fixed_r=o.r.size()==1, fixed_theta=o.theta.size()==1;
    if ((fixed_r && n!=0) || (fixed_theta && k!=0))
        throw std::invalid_argument("A constant orbital coordinate has only its zero harmonic.");
    if constexpr (CheckGrid) {
        auto valid=[](std::size_t count){return count==1 || (count>=5 && count%2==1);};
        if (o.midpoint || !valid(o.r.size()) || !valid(o.theta.size()))
            throw std::invalid_argument("Nested quadrature needs an odd endpoint grid of at least five nodes on each varying axis.");
    }
    using source_detail::C;
    const C I(0,1);
    constexpr double pi = 3.1415926535897932384626433832795;
    const double sqrt2 = std::sqrt(2.);
    if (ell<2 || std::abs(static_cast<long long>(m))>ell)
        throw std::invalid_argument("Gravitational modes require ell >= 2 and |m| <= ell.");
    EnergyMode out;
    out.omega = m*o.Omega_phi + k*o.Omega_theta + n*o.Omega_r;
    if (out.omega==0) return out;
    if (out.omega<0) {
        if (n==std::numeric_limits<int>::min() || k==std::numeric_limits<int>::min())
            throw std::invalid_argument("Harmonic index too large for frequency reflection.");
        m=-m; n=-n; k=-k;
    }
    const double w = std::abs(out.omega), a = o.a;
    const auto ang = make_angular(ell,m,a*w,o.theta);
    const double lambda = out.lambda = ang.lambda;
    const auto rs = radial_solutions(a,m,w,lambda,o.r);
    if (std::abs(rs.W)==0 || !std::isfinite(std::abs(rs.W)))
        throw std::runtime_error("Nonfinite or zero radial Wronskian.");

    // All four velocity signs are retained analytically. With u=1/rho and
    // v=conj(u), the common factors from Cnn,Cnm,Cmm cancel the inverse
    // powers in the angular coefficients, leaving u/v and 1/v.
    struct RadialPoint {
        double kd, inverse_sqrt2_D, inverse_2_D2, cosine_pair;
        C derivative_factor, nn, nm;
    };
    std::vector<RadialPoint> rgrid;
    rgrid.reserve(o.r.size());
    for (std::size_t j=0;j<o.r.size();++j) {
        const double r=o.r[j], r2a2=r*r+a*a, D=r2a2-2*r;
        const double P=o.E*r2a2-a*o.L, u=o.ur[j], kd=(r2a2*w-m*a)/D;
        const double phase=w*o.dt_r[j]-m*o.dphi_r[j]+n*o.qr[j];
        const double cp=std::cos(phase), sp=std::sin(phase);
        const double wr=source_detail::weight(j,o.r.size(),o.midpoint)*o.radial_jacobian[j];
        rgrid.push_back({kd,1./(sqrt2*D),1./(2*D*D),wr*2*cp,
            C(kd*kd,2*w*r/D-2*(r-1)*kd/D),
            wr*C(.5*(P*P+u*u)*cp,P*u*sp),wr*C(P*cp,u*sp)});
    }

    source_detail::Integral inf,hor;
    std::array<source_detail::Integral,3> sub_inf{},sub_hor{};
    for (std::size_t h=0;h<o.theta.size();++h) {
        const double st=std::sin(o.theta[h]);
        const double S=ang.S[h], T=ang.L2S[h], U=ang.L1L2S[h];
        const double H=st*(a*o.E-o.L/(st*st)), v=o.utheta[h];
        const double phase=w*o.dt_theta[h]-m*o.dphi_theta[h]+k*o.qtheta[h];
        const double ct=std::cos(phase), sp=std::sin(phase);
        const double wt=source_detail::weight(h,o.theta.size(),o.midpoint);
        const double nn_h=wt*2*ct, nm_h=wt*sqrt2*(H*ct+v*sp);
        const double mm_h=wt*((v*v-H*H)*ct-2*H*v*sp);
        const auto* cells=geometry.cells.data()+h*o.r.size();
        for (std::size_t j=0;j<o.r.size();++j) {
            const auto& r=rgrid[j];
            const auto& c=cells[j];
            const C nn=r.nn*(-nn_h*r.inverse_2_D2);
            const C nm=I*r.nm*(nm_h*r.inverse_sqrt2_D);
            const double mm=r.cosine_pair*mm_h*S*.25;
            const C rotated_kd=r.kd*c.rotation;
            const C A=nn*(c.rotation*U+2.*I*(a*st*T)*c.conjugate_rho)
                +nm*((c.rho_sum-I*rotated_kd)*T+c.rho_diff*(a*st*S*r.kd))
                +mm*(c.rotation*r.derivative_factor+2.*I*c.conjugate_rho*r.kd);
            // B is the coefficient of dR/dr after the integration-by-parts minus sign.
            const C B=nm*(c.rotation*T+I*c.rho_diff*(a*st*S))
                +2*mm*(I*rotated_kd-c.conjugate_rho);
            const C F=-mm*c.rotation;
            const C source_inf=A*rs.in[j]+B*rs.din[j]+F*rs.d2in[j];
            const C source_hor=A*rs.up[j]+B*rs.dup[j]+F*rs.d2up[j];
            inf.add(source_inf);
            hor.add(source_hor);
            if constexpr (CheckGrid) {
                if (j%2==0) {sub_inf[0].add(source_inf); sub_hor[0].add(source_hor);}
                if (h%2==0) {sub_inf[1].add(source_inf); sub_hor[1].add(source_hor);}
                if (j%2==0 && h%2==0) {sub_inf[2].add(source_inf); sub_hor[2].add(source_hor);}
            }
        }
    }

    // The computational radial coordinate u is uniform even for a time-mapped qr(u).
    // A constant coordinate integrates exactly over its full half-period.
    const double area=(pi/(fixed_r?1:o.r.size()-(o.midpoint?0:1)))
                     *(pi/(fixed_theta?1:o.theta.size()-(o.midpoint?0:1)));
    const C norm=(2*area/pi)/(rs.W*o.Gamma);
    out.Z_inf=norm*inf.value;
    out.Z_hor=norm*hor.value;
    const double rr=std::sqrt(1-a*a), rp=1+rr, kappa=w-m*a/(2*rp), eps=rr/(4*rp);
    const double amw=a*m*w, aaww=a*a*w*w;
    const double starobinsky=((lambda+2)*(lambda+2)+4*amw-4*aaww)
                          *(lambda*lambda+36*amw-36*aaww)
                          +(2*lambda+3)*(96*aaww-48*amw)+144*w*w*(1-a*a);
    const double absorption=256*std::pow(2*rp,5)*kappa*(kappa*kappa+4*eps*eps)
                           *(kappa*kappa+16*eps*eps)*w*w*w/starobinsky;
    out.flux_inf=std::norm(out.Z_inf)/(4*pi*w*w);
    out.flux_hor=absorption*std::norm(out.Z_hor)/(4*pi*w*w);
    if (!std::isfinite(out.flux_inf) || !std::isfinite(out.flux_hor))
        throw std::runtime_error("Nonfinite modal energy flux.");
    if constexpr (CheckGrid) {
        // The retained endpoint weights are identical; only the step areas
        // grow by factors of two (one axis) or four (both axes).
        const double radial_step=fixed_r?1.:2., polar_step=fixed_theta?1.:2.;
        const double step_factors[]={radial_step,polar_step,radial_step*polar_step};
        for (std::size_t i=0;i<3;++i) {
            const C sub_norm=step_factors[i]*norm;
            const double ei=std::norm(sub_norm*sub_inf[i].value)/(4*pi*w*w);
            const double eh=absorption*std::norm(sub_norm*sub_hor[i].value)/(4*pi*w*w);
            if (!std::isfinite(ei) || !std::isfinite(eh))
                throw std::runtime_error("Nonfinite nested-grid energy flux.");
            out.grid_inf_change=std::max(out.grid_inf_change,std::abs(ei-out.flux_inf));
            out.grid_hor_change=std::max(out.grid_hor_change,std::abs(eh-out.flux_hor));
        }
    }
    return out;
}

inline EnergyMode compute_mode(const Orbit& o, const SourceGeometry& g,
                               int ell,int m,int n,int k,bool check_grid=false) {
    return check_grid ? compute_mode_impl<true>(o,g,ell,m,n,k)
                      : compute_mode_impl<false>(o,g,ell,m,n,k);
}

inline EnergyMode compute_mode(const Orbit& o,int ell,int m,int n,int k) {
    return compute_mode(o,make_source_geometry(o),ell,m,n,k);
}

} // namespace gwflux
#endif
