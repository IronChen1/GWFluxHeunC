#pragma once
#include "mode.hpp"

namespace gwflux {

// One signed Fourier mode of a massless scalar field sourced by a unit
// point charge. S exp(i m phi) has unit norm on the sphere. Each average
// below is over one half-period after combining the two velocity signs.
inline EnergyMode scalar_mode(const Orbit& o, int ell, int m, int n, int k) {
    if (ell < 0 || m < -ell || m > ell)
        throw std::invalid_argument("Scalar modes require ell >= 0 and |m| <= ell.");
    if ((o.r.size()==1 && n!=0) || (o.theta.size()==1 && k!=0))
        throw std::invalid_argument("A fixed coordinate requires its zero harmonic.");
    if (o.methods.angular != AngularMethod::spectral)
        throw std::invalid_argument("Scalar modes currently require --angular spectral.");
    EnergyMode out;
    out.omega = m*o.Omega_phi + k*o.Omega_theta + n*o.Omega_r;
    // Equatorial reflection gives (-1)^(ell+m+k) for a scalar source.
    if (out.omega==0. || ((ell & 1) ^ (m & 1) ^ (k & 1))) return out;
    if (out.omega<0.) {
        if (n==std::numeric_limits<int>::min() || k==std::numeric_limits<int>::min())
            throw std::invalid_argument("Harmonic index too large for frequency reflection.");
        m=-m; n=-n; k=-k;
    }
    const double w=std::abs(out.omega), a=o.a;
    const auto ang=make_scalar_angular(ell,m,a*w,o.theta);
    out.lambda=ang.lambda;
    const auto rs=radial_solutions(a,m,w,ang.lambda,o.r,o.methods.long_steps(o.e),0);
    const auto weight=[&](std::size_t j,std::size_t size) {
        return source_detail::weight(j,size,o.midpoint)/(size==1 || o.midpoint ? size : size-1);
    };
    // Sigma = r^2 + a^2 cos^2(theta) separates into two products.
    source_detail::Integral polar,polar2;
    for (std::size_t j=0;j<o.theta.size();++j) {
        const double phase=w*o.dt_theta[j]-m*o.dphi_theta[j]+k*o.qtheta[j];
        const double term=weight(j,o.theta.size())*std::cos(phase)*ang.S[j];
        const double z=a*std::cos(o.theta[j]);
        polar.add(term);
        polar2.add(z*z*term);
    }
    const auto t0=polar.value(), t2=polar2.value();
    source_detail::Integral inf,hor;
    for (std::size_t j=0;j<o.r.size();++j) {
        double c;
        if (o.precise.empty()) {
            c=std::cos(w*o.dt_r[j]-m*o.dphi_r[j]+n*o.qr[j]);
        } else {
            const auto& q=o.precise[j];
            c=double(std::cos(w*q.dt-m*q.dphi+n*q.q));
        }
        const auto term=weight(j,o.r.size())*o.radial_jacobian[j]*c*(o.r[j]*o.r[j]*t0+t2);
        inf.add(term*rs.in[j]);
        hor.add(term*rs.up[j]);
    }
    constexpr double four_pi=4.*orbit_detail::pi;
    const auto norm=-four_pi/(rs.W*o.Gamma);
    out.Z_inf=norm*inf.value();
    out.Z_hor=norm*hor.value();
    const double rp=1.+std::sqrt(1.-a*a);
    out.flux_inf=w*w*std::norm(out.Z_inf)/four_pi;
    out.flux_hor=2.*rp*w*(w-m*a/(2.*rp))*std::norm(out.Z_hor)/four_pi;
    if (!std::isfinite(out.flux_inf) || !std::isfinite(out.flux_hor))
        throw std::runtime_error("Nonfinite scalar field flux.");
    return out;
}
} // namespace gwflux
