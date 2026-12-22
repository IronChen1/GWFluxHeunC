#ifndef GWFLUX_RADIAL_MARCH_HPP
#define GWFLUX_RADIAL_MARCH_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>

namespace gwflux {

using Complex = std::complex<double>;

template<class T, class U, std::size_t N, std::size_t M>
auto convolve(const std::array<T,N>& x, const std::array<U,M>& y)
    -> std::array<decltype(x[0]*y[0]), N+M-1> {
    std::array<decltype(x[0]*y[0]), N+M-1> result{};
    for (std::size_t j=0; j<N; ++j)
        for (std::size_t k=0; k<M; ++k)
            result[j+k] += x[j]*y[k];
    return result;
}

// Solve Delta^2 R'' + 2(s+1)(r-1)Delta R'
//     + [K^2-2is(r-1)K+(4iswr-lambda)Delta]R=0, with s the spin weight.
// The radius grid can march outward or inward and may contain repeated points.
template<class Sink>
void radial_march(const double* radii, std::size_t count, Complex value, Complex derivative,
                  double w, double lambda, double factor, double spin, double m, Sink emit,
                  bool extended_steps=false, int spin_weight=-2) {
    if ((spin_weight!=-2 && spin_weight!=0) ||
        count==0 || !std::isfinite(w) || !std::isfinite(lambda) || !std::isfinite(m) ||
        !(std::abs(spin)<=1) || !(factor>0 && std::isfinite(factor)))
        throw std::invalid_argument("Invalid radial march parameters.");
    const double horizon_offset = std::sqrt(1-spin*spin);
    const double first_derivative=2.*(spin_weight+1);
    const double imag_k=-2.*spin_weight, imag_w=-4.*spin_weight;
    double a = radii[0];
    const double end = radii[count-1];
    const int direction = end>=a ? 1 : -1;
    for (std::size_t i=0; i<count; ++i) {
        if (!std::isfinite(radii[i]) || radii[i]<=1+horizon_offset ||
            (i>0 && direction*(radii[i]-radii[i-1])<0))
            throw std::invalid_argument("Expected monotone finite radii outside the horizon.");
    }
    if (end==a) {
        for (std::size_t i=0; i<count; ++i) emit(i,value,derivative);
        return;
    }
    emit(0,value,derivative);
    std::size_t next = 1;
    constexpr int order = 32;
    std::array<Complex,order+1> c;
    bool retry=false;
    while (next<count) {
        const double D = a*(a-2)+spin*spin;
        const double remaining = std::abs(end-a);
        const double angular_scale = std::sqrt(std::abs(lambda)/D);
        const double base_step = std::min({remaining, .15*(a-1-horizon_offset),
            factor/(1+std::abs(w*a*a/D)+angular_scale)});
        double step = base_step;
        if (extended_steps && !retry) {
            // Limit the larger step by the local oscillation scale and horizon distance.
            const double speed = (std::abs(w)*(a*a+spin*spin)+std::abs(spin*m))/D + angular_scale;
            const double trial_step = std::min({remaining, .205*(a-1-horizon_offset),
                                               2*factor/(speed+1.e-12)});
            if (trial_step>1.25*base_step) step = trial_step;
        }
        const double b = step>=remaining ? end : a+direction*step;
        const double h = b-a;
        if (!(direction*h>0)) throw std::runtime_error("Radial Taylor step underflow.");

        const std::array<double,2> linear{a-1,h};
        const std::array<double,3> delta{D,2*(a-1)*h,h*h};
        const std::array<double,3> k{w*(a*a+spin*spin)-spin*m,2*w*a*h,w*h*h};
        const std::array<Complex,2> frequency{Complex(lambda,imag_w*w*a),Complex(0,imag_w*w*h)};
        const auto A = convolve(delta,delta);
        auto B = convolve(linear,delta);
        for (auto& x : B) x *= first_derivative*h;
        const auto k2 = convolve(k,k);
        const auto linear_k = convolve(linear,k);
        const auto frequency_delta = convolve(frequency,delta);
        std::array<Complex,5> C;
        for (int j=0; j<4; ++j)
            C[j] = h*h*(Complex(k2[j],imag_k*linear_k[j])-frequency_delta[j]);
        C[4] = h*h*k2[4];

        c[0] = value;
        c[1] = h*derivative;
        for (int n=0; n<=order-2; ++n) {
            Complex a_sum{}, b_sum{}, c_sum{};
            for (int j=1; j<=std::min(4,n); ++j)
                a_sum += (A[j]*(n-j+2)*(n-j+1))*c[n-j+2];
            for (int j=0; j<=std::min(3,n); ++j)
                b_sum += (B[j]*(n-j+1))*c[n-j+1];
            for (int j=0; j<=std::min(4,n); ++j)
                c_sum += C[j]*c[n-j];
            c[n+2] = -(a_sum+b_sum+c_sum)/(A[0]*(n+2)*(n+1));
        }

        if (step>base_step) {
            // Differentiate the polynomial in t=(r-a)/h independently of the ODE.
            // Its last four coefficients bound their own contribution to dR/dt.
            double tail=0.;
            for (int j=order-3; j<=order; ++j) tail+=j*std::abs(c[j]);
            const auto accept = [&](double t) {
                Complex v=c.back(), d{}, dd{};
                for (int j=order-1; j>=0; --j) {
                    dd=dd*t+2.*d;
                    d=d*t+v;
                    v=t*v+c[j];
                }
                if (!(tail<=2.e-16*(std::abs(v)+std::abs(d)))) return false;
                const double r=a+t*h, del=r*(r-2)+spin*spin;
                const double K=w*(r*r+spin*spin)-spin*m;
                const Complex a0=del*dd, a1=first_derivative*(r-1)*h*d;
                const Complex a2=h*h*(Complex(K*K,imag_k*(r-1)*K)/del-Complex(lambda,imag_w*w*r))*v;
                const double scale=std::abs(a0)+std::abs(a1)+std::abs(a2);
                return scale>0. && std::isfinite(scale) && std::abs(a0+a1+a2)<=5.e-13*scale;
            };
            if (!accept(.5) || !accept(1.)) {
                // Nothing emitted yet. Rebuild once at the original step.
                retry=true;
                continue;
            }
        }
        retry=false;
        auto evaluate = [&](double t) {
            value = c.back();
            derivative = 0;
            for (int j=order-1; j>=0; --j) {
                derivative = t*derivative+value;
                value = t*value+c[j];
            }
            derivative /= h;
        };
        while (next<count && direction*(radii[next]-b)<=0) {
            evaluate((radii[next]-a)/h);
            emit(next,value,derivative);
            ++next;
        }
        evaluate(1);
        a = b;
    }
}

} // namespace gwflux
#endif
