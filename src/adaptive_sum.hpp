#pragma once

#include "mode.hpp"
#include "worker_fp.hpp"
#include <array>
#include <cstdint>
#include <exception>
#include <sstream>

namespace gwflux {
struct AdaptiveSum {
    long double flux_inf=0,flux_hor=0,grid_inf_change=0,grid_hor_change=0;
    std::array<long double,3> inf_delta{},hor_delta{};
    long double ell_inf_tail=0,ell_hor_tail=0,n_inf_tail=0,n_hor_tail=0,k_inf_tail=0,k_hor_tail=0;
    std::uint64_t pairs=0,unresolved_n_strips=0,unresolved_k_sides=0;
    int ell_used=0,n_used=0,k_used=0;
    bool ell_pass=false,n_pass=false,k_pass=false,grid_pass=false;
};

namespace adaptive_detail {
struct Pair {
    long double inf=0,hor=0;
    Pair& operator+=(Pair b) { inf+=b.inf; hor+=b.hor; return *this; }
};
inline Pair magnitude(Pair p) { return {std::abs(p.inf),std::abs(p.hor)}; }
inline Pair scaled(Pair p,long double s) { return {p.inf*s,p.hor*s}; }
inline Pair maximum(Pair p,Pair q) { return {std::max(p.inf,q.inf),std::max(p.hor,q.hor)}; }
inline bool within(Pair p,Pair budget) { return p.inf<=budget.inf && p.hor<=budget.hor; }

// Absolute flux in consecutive shells, augmented by a geometric continuation
// when two successive blocks exhibit slow decay. A flat numerical floor may
// pass only when the enlarged estimate itself fits the allocated tolerance.
struct Tail {
    std::array<Pair,6> mass{};
    int count=0;
    void add(Pair p) {
        std::move(mass.begin()+1,mass.end(),mass.begin());
        mass.back()=p; ++count;
    }
    Pair estimate() const {
        Pair old=mass[0],last=mass[3];
        old+=mass[1]; old+=mass[2]; last+=mass[4]; last+=mass[5];
        auto extrapolate=[&](long double a,long double b) {
            if (count<6 || b==0) return b;
            const long double ratio=a>0?b/a:1;
            return b/std::max(.05L,1.L-ratio);
        };
        return {extrapolate(old.inf,last.inf),extrapolate(old.hor,last.hor)};
    }
    bool passed(Pair budget) const { return count>=3 && within(estimate(),budget); }
};

struct RadialSlopes {
    // d(n q_r + omega Delta t_r - m Delta phi_r +/- omega r*)/dq_r.
    // The three eikonal phases give a mandatory contiguous search interval;
    // Fourier amplitudes outside this interval are tested numerically.
    std::vector<std::array<double,2>> slopes;
    explicit RadialSlopes(const Orbit& o) {
        const double h=std::sqrt(1.-o.a*o.a),rp=1.+h,rm=1.-h;
        for(std::size_t j=1;j<o.r.size();++j) {
            const double dq=o.qr[j]-o.qr[j-1],dr=o.r[j]-o.r[j-1];
            if (!(dq>0.)) throw std::invalid_argument("Adaptive search requires ordered radial phases.");
            const double star=(dr+rp/h*std::log1p(dr/(o.r[j-1]-rp))
                                 -rm/h*std::log1p(dr/(o.r[j-1]-rm)))/dq;
            const double dt=(o.dt_r[j]-o.dt_r[j-1])/dq;
            const double dp=(o.dphi_r[j]-o.dphi_r[j-1])/dq;
            for (double slope:{dt-star,dt,dt+star}) slopes.push_back({slope,dp});
        }
    }
    std::array<double,2> radial_band(const Orbit& o,int m,int k) const {
        const double scale=1.-o.e;
        const double floor=2.+std::ceil(o.e/(scale*std::sqrt(scale)));
        double lo=-floor,hi=floor;
        for (const auto& v:slopes) {
            const double denom=1.+o.Omega_r*v[0];
            if (!(denom>0.)) return {-INFINITY,INFINITY};
            const double n=(m*v[1]-(m*o.Omega_phi+k*o.Omega_theta)*v[0])/denom;
            lo=std::min(lo,std::floor(n)-2.);
            hi=std::max(hi,std::ceil(n)+2.);
        }
        return {lo,hi};
    }
};

struct Strip {
    Pair total,absolute,grid,tail;
    std::array<Pair,3> delta{};
    bool radial_ok=true;
    int n_max=0;
    std::uint64_t pairs=0;
};
inline Strip radial_strip(const Orbit& o,const SourceGeometry& g,const RadialSlopes& slopes,
                          int l,int m,int k,int cap,double tol,Pair floor,bool checked) {
    Strip result;
    const bool axis=(m==0 && k==0);
    const int lowest=axis?1:-cap;
    if (lowest>cap) { result.radial_ok=false; return result; }
    const auto band=slopes.radial_band(o,m,k);
    const auto clip=[&](double x) {return static_cast<int>(std::clamp(x,double(lowest),double(cap)));};
    const int lo=clip(band[0]),hi=clip(band[1]);
    auto one=[&](int n) {
        EnergyMode v;
        try { v=compute_mode(o,g,l,m,n,k,checked); }
        catch(const std::exception& e) {
            std::ostringstream msg;msg<<"Mode "<<l<<","<<m<<","<<n<<","<<k<<": "<<e.what();
            throw std::runtime_error(msg.str());
        }
        const Pair f{2.L*v.flux_inf,2.L*v.flux_hor},ab=magnitude(f);
        result.total+=f;
        result.absolute+=ab;
        result.grid+={2.L*v.grid_inf_change,2.L*v.grid_hor_change};
        for(unsigned i=0;i<3;++i) result.delta[i]+={2.L*v.inf_delta[i],2.L*v.hor_delta[i]};
        ++result.pairs;
        result.n_max=std::max(result.n_max,std::abs(n));
        return ab;
    };
    std::array<Pair,3> first{};
    Tail upper,lower;
    for(int n=lo;n<=hi;++n) {
        const Pair x=one(n);
        upper.add(x);
        if(n-lo<3) first[n-lo]=x;
    }
    for(int j=std::min(2,hi-lo);j>=0;--j) lower.add(first[j]);
    auto extend=[&](int start,int sign,int bound,double required,Tail& tail) {
        int n=start;
        for(;;) {
            const Pair budget=scaled(maximum(result.absolute,floor),tol/8.);
            // Require three actual modes beyond the physical search interval.
            if (sign*(n-required)>=3 && tail.passed(budget)) break;
            if (n==bound) { result.radial_ok=false; break; }
            n+=sign;
            tail.add(one(n));
        }
        result.tail+=tail.estimate();
    };
    if(!axis) extend(lo,-1,lowest,band[0],lower);
    extend(hi,1,cap,band[1],upper);
    return result;
}

struct PolarSide { int m,sign; Tail history; bool done=false; };
struct Work { int m,k,side; };
} // namespace adaptive_detail

inline AdaptiveSum adaptive_sum(const Orbit& orbit,const SourceGeometry& geometry,
                                int ellmax,int nmax,int kmax,double tol,int threads,bool check_grid,
                                void (*progress)(int,std::uint64_t,long double,long double)=nullptr,
                                const Orbit* slope_orbit=nullptr) {
    using namespace adaptive_detail;
    if (ellmax<2 || nmax<0 || kmax<0 || threads<1 || !(tol>0. && tol<1.) ||
        std::max({ellmax,kmax,nmax})>std::numeric_limits<int>::max()/4)
        throw std::invalid_argument("Invalid adaptive harmonic caps or tolerance.");
#ifndef _OPENMP
    if(threads!=1) throw std::invalid_argument("Multiple threads require an OpenMP build.");
#endif
    const RadialSlopes slopes(slope_orbit ? *slope_orbit : orbit);
    AdaptiveSum result;
    Pair total,grids,ntails,ktails;
    Tail lshells;
    for(int l=2;l<=ellmax;++l) {
        Pair shell;
        std::vector<Pair> m_scales(l+1);
        std::vector<PolarSide> sides;
        for(int m=0;m<=l;++m) {
            sides.push_back({m,1,{},false});
            if(m>0) sides.push_back({m,-1,{},false});
        }
        for(int absk=0;absk<=kmax;++absk) {
            std::vector<Work> work;
            if(!absk) for(int m=0;m<=l;++m) work.push_back({m,0,-1});
            else for(std::size_t j=0;j<sides.size();++j) {
                if(!sides[j].done) work.push_back({sides[j].m,sides[j].sign*absk,static_cast<int>(j)});
            }
            if (work.empty()) break;
            const Pair scale=magnitude(total);
            const Pair floor=scaled(scale,1.L/((l+1.)*(l+1.)*(2.*l+1.)*(4.*l+5.)));
            std::vector<Strip> values(work.size());
            std::vector<std::exception_ptr> errors(work.size());
#ifdef _OPENMP
            const WorkerFpMode caller_mode;
            #pragma omp parallel num_threads(threads) if(work.size()>1 && threads>1)
            {
                const ScopedWorkerFpMode scope(caller_mode);
                #pragma omp for schedule(dynamic)
#endif
            for(int j=0;j<static_cast<int>(work.size());++j) {
                try { values[j]=radial_strip(orbit,geometry,slopes,l,work[j].m,work[j].k,nmax,tol,floor,check_grid); }
                catch(...) { errors[j]=std::current_exception(); }
            }
#ifdef _OPENMP
            }
#endif
            for(std::size_t j=0;j<work.size();++j) {
                if(errors[j]) std::rethrow_exception(errors[j]);
                const auto& w=work[j]; const auto& v=values[j];
                result.pairs+=v.pairs;
                result.n_used=std::max(result.n_used,v.n_max);
                result.k_used=std::max(result.k_used,absk);
                total+=v.total; shell+=v.absolute; m_scales[w.m]+=v.absolute;
                for(unsigned i=0;i<3;++i) {
                    result.inf_delta[i]+=v.delta[i].inf;
                    result.hor_delta[i]+=v.delta[i].hor;
                }
                grids+=v.grid; ntails+=v.tail;
                if(!v.radial_ok) ++result.unresolved_n_strips;
                if(absk) {
                    auto& side=sides[w.side];
                    side.history.add(v.absolute);
                    // In the spherical limit j=m sign(xI)+k runs from -l
                    // to +l. Cover that complete interval and |k|<=l+2.
                    const int center=(orbit.xI>0 ? -w.m : w.m);
                    const int edge=std::max(l+2,l+side.sign*center);
                    const Pair budget=scaled(maximum(m_scales[w.m],scaled(floor,4.*l+5.)),tol/8.);
                    side.done=(absk>=edge+3 && side.history.passed(budget));
                }
            }
        }
        for(const auto& side:sides) {
            ktails+=side.history.estimate();
            if(!side.done) ++result.unresolved_k_sides;
        }
        lshells.add(shell); result.ell_used=l;
        if(progress) progress(l,result.pairs,total.inf,total.hor);
        if (l>=5 && lshells.passed(scaled(magnitude(total),tol))) { result.ell_pass=true; break; }
    }
    result.flux_inf=total.inf; result.flux_hor=total.hor;
    result.grid_inf_change=grids.inf; result.grid_hor_change=grids.hor;
    const Pair ltail=lshells.estimate(),limit=scaled(magnitude(total),tol);
    result.ell_inf_tail=ltail.inf; result.ell_hor_tail=ltail.hor;
    result.n_inf_tail=ntails.inf; result.n_hor_tail=ntails.hor;
    result.k_inf_tail=ktails.inf; result.k_hor_tail=ktails.hor;
    result.n_pass=result.unresolved_n_strips==0 && within(ntails,limit);
    result.k_pass=result.unresolved_k_sides==0 && within(ktails,limit);
    result.grid_pass=check_grid && within(grids,limit);
    return result;
}
} // namespace gwflux
