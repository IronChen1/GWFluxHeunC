#ifndef GWFLUX_EQUATORIAL_HPP
#define GWFLUX_EQUATORIAL_HPP

#include "orbit.hpp"
#include <limits>

namespace gwflux {

// An eccentric equatorial orbit, r = p/(1+e cos chi). lz_sign is the
// coordinate sign of L_z, including when spin a is negative or zero.
inline Orbit make_equatorial_orbit(double a, double p, double e, int lz_sign,
                                   int nr, bool midpoint=false, bool time_grid=false) {
    using orbit_detail::integral;
    using orbit_detail::pi;
    if (!(std::abs(a)<1 && std::isfinite(p) && p>0 && e>0 && e<1 &&
          (lz_sign==1 || lz_sign==-1) && nr>=2))
        throw std::invalid_argument("Expected |a|<1, p>0, 0<e<1, Lz sign +/-1 and at least two radial nodes.");

    // R(r)/r = -mu*r^3 + 2*r^2 - (a^2+x^2+2*a*E*x)*r + 2*x^2,
    // x = Lz-a*E. Insert rp and ra, and solve the resulting quadratic
    // for y=x^2/p. The divided differences have been taken analytically,
    // so these constants are well conditioned as eccentricity tends to zero.
    const long double spin=a, P=p, ecc=e;
    const long double g=(1-ecc)*(1+ecc), ecc2=ecc*ecc, d=P-1;
    const long double k=(1-spin)*(1+spin), horizon_gap=std::sqrt(k), c=d+k;
    const long double rp=P/(1+ecc), ra=P/(1-ecc);
    if (!(d-ecc>(1+ecc)*horizon_gap && std::isfinite(double(ra))))
        throw std::domain_error("Equatorial periapsis must lie outside the outer horizon.");
    // P*radicand = (1+e)^2 Delta(rp) * (1-e)^2 Delta(ra).
    // Factoring both Delta terms avoids cancellation near an extremal horizon.
    const auto scaled_delta=[&](long double offset, long double den) {
        return (offset-den*horizon_gap)*(offset+den*horizon_gap);
    };
    const long double h=d*d+(2-d)*ecc2-k*(d+3*ecc2+2);
    const long double radicand=scaled_delta(d-ecc,1+ecc)*scaled_delta(d+ecc,1-ecc)/P;
    const long double denom=h+2*lz_sign*spin*std::sqrt(radicand);
    const long double y=c*c/denom;
    const long double binding=1-g*y/P, mu=g*binding/P;
    if (!(y>0 && mu>0 && mu<1)) throw std::domain_error("No bound equatorial energy at these turning points.");
    const long double E=std::sqrt(1-mu), x=lz_sign*std::sqrt(P*y);
    const long double r3=2*y/binding;
    if (!(rp-r3>32*std::numeric_limits<double>::epsilon()*rp))
        throw std::domain_error("Equatorial orbit is at or below the stable bound separatrix.");

    Orbit o{};
    o.a=a; o.p=p; o.e=e; o.xI=lz_sign; o.E=double(E); o.L=double(x+spin*E); o.Q=0;
    o.midpoint=midpoint; o.time_grid=time_grid;
    // d(lambda,t,phi)/dchi stay finite at both turning points. Use
    // half-angle forms to resolve small rp-r3 and the apoapsis denominator.
    const double gap=double(rp-r3), launch=double(rp), factor=std::sqrt(double(g/mu));
    const double periapsis_offset=double(d-ecc), boundary=double(horizon_gap);
    const double numerator_offset=double(E-spin*x);
    auto motion=[&](double chi) {
        const double s=std::sin(chi/2), q=std::cos(chi/2);
        const double den=(1-e)+2*e*q*q;
        const double rm1=(periapsis_offset+2*e*s*s)/den, r=1+rm1;
        const double dl=factor/(den*std::sqrt(r*(gap+2*launch*e*s*s/den)));
        const double delta=(rm1-boundary)*(rm1+boundary), varpi=r*r+a*a;
        const double ratio=(numerator_offset+o.E*rm1*(2+rm1))/delta;
        return std::array<double,5>{dl,(varpi*ratio+a*double(x))*dl,(a*ratio+double(x))*dl,
                                    r,(p*e*std::sin(chi)/(den*den))/dl};
    };
    auto lam=[&](double chi){return motion(chi)[0];};
    auto time=[&](double chi){return motion(chi)[1];};
    auto azimuth=[&](double chi){return motion(chi)[2];};
    const double half_lam=integral(lam,pi), half_time=integral(time,pi);
    const double half_azimuth=integral(azimuth,pi);
    if (!(std::isfinite(half_lam) && half_lam>0 && std::isfinite(half_time) && half_time>0 &&
          std::isfinite(half_azimuth)))
        throw std::runtime_error("Nonfinite equatorial orbital period.");
    o.Gamma=half_time/half_lam;
    o.Upsilon_r=pi/half_lam; o.Omega_r=pi/half_time; o.Omega_phi=half_azimuth/half_time;

    for (int j=0;j<nr;++j) {
        const double fraction=midpoint?(j+.5)/nr:double(j)/(nr-1);
        const bool turning=!midpoint && (j==0 || j+1==nr);
        double chi=pi*fraction;
        if (time_grid && !turning) {
            // Blend true radial phase and coordinate time. Compute each
            // inverse independently to preserve nesting under grid refinement.
            double lo=0, hi=pi;
            for (int trial=0;trial<64;++trial) {
                const double residual=.25*integral(lam,chi)/half_lam+
                                      .75*integral(time,chi)/half_time-fraction;
                if (std::abs(residual)<4.e-16 || hi-lo<2.e-15) break;
                if (trial==63) throw std::runtime_error("Equatorial time grid inversion did not converge.");
                if (residual<0) lo=chi; else hi=chi;
                const auto v=motion(chi);
                const double step=chi-residual/(.25*v[0]/half_lam+.75*v[1]/half_time);
                chi=(step>lo && step<hi)?step:(lo+hi)/2;
            }
        }
        const auto v=motion(chi);
        const double f=turning?fraction:integral(lam,chi)/half_lam;
        o.qr.push_back(f*pi);
        o.r.push_back(turning?(j==0 ? double(rp) : double(ra)):v[3]);
        o.ur.push_back(turning?0:v[4]);
        o.dt_r.push_back(turning?0:integral(time,chi)-f*half_time);
        o.dphi_r.push_back(turning?0:integral(azimuth,chi)-f*half_azimuth);
        const double dq_dchi=o.Upsilon_r*v[0];
        const double du_dchi=time_grid ? pi*(.25*v[0]/half_lam+.75*v[1]/half_time) : 1.;
        o.radial_jacobian.push_back(dq_dchi/du_dchi);
    }
    // Constant polar coordinate: the source integral has one polar sample,
    // zero polar velocity, and k=0 is the only nonvanishing polar harmonic.
    o.qtheta={0}; o.theta={pi/2}; o.utheta={0}; o.dt_theta={0}; o.dphi_theta={0};
    return o;
}
} // namespace gwflux
#endif
