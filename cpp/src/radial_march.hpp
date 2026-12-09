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

// Solve Delta^2 R'' - 2(r-1)Delta R' + [K^2+4i(r-1)K-(8iwr+L)Delta]R=0.
// The radius grid can march outward or inward and may contain repeated points.
template<class Sink>
void radial_march(const double* radii, std::size_t count, Complex value, Complex derivative,
                  double w, double lambda, double factor, double spin, double m, Sink emit) {
    if (count==0 || !std::isfinite(w) || !std::isfinite(lambda) || !std::isfinite(m) ||
        !(std::abs(spin)<=1) || !(factor>0 && std::isfinite(factor)))
        throw std::invalid_argument("Invalid radial march parameters.");
    const double horizon_offset = std::sqrt(1-spin*spin);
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
    while (next<count) {
        const double D = a*(a-2)+spin*spin;
        const double remaining = std::abs(end-a);
        const double step = std::min({remaining, .15*(a-1-horizon_offset),
            factor/(1+std::abs(w*a*a/D)+std::sqrt(std::abs(lambda)/D))});
        const double b = step>=remaining ? end : a+direction*step;
        const double h = b-a;
        if (!(direction*h>0)) throw std::runtime_error("Radial Taylor step underflow.");

        const std::array<double,2> linear{a-1,h};
        const std::array<double,3> delta{D,2*(a-1)*h,h*h};
        const std::array<double,3> k{w*(a*a+spin*spin)-spin*m,2*w*a*h,w*h*h};
        const std::array<Complex,2> frequency{Complex(lambda,8*w*a),Complex(0,8*w*h)};
        const auto A = convolve(delta,delta);
        auto B = convolve(linear,delta);
        for (auto& x : B) x *= -2*h;
        const auto k2 = convolve(k,k);
        const auto linear_k = convolve(linear,k);
        const auto frequency_delta = convolve(frequency,delta);
        std::array<Complex,5> C;
        for (int j=0; j<4; ++j)
            C[j] = h*h*(Complex(k2[j],4*linear_k[j])-frequency_delta[j]);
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
