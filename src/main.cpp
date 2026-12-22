#include "mode.hpp"
#include "scalar_mode.hpp"
#include "equatorial.hpp"
#include "circular.hpp"
#include "spherical.hpp"
#include "adaptive_sum.hpp"
#include "worker_fp.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <cstdint>
#include <utility>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
using Indices = std::array<int,4>;  // ell, m, n (radial), k (polar)
struct Flux { double inf, hor; };
struct Totals {
    long double inf=0, hor=0;
    void add(Flux f, int weight=1) { inf += weight*f.inf; hor += weight*f.hor; }
};
enum class Family { generic, eccentric, spherical, circular };
bool has_radial_motion(Family f) { return f==Family::generic || f==Family::eccentric; }
bool has_polar_motion(Family f) { return f==Family::generic || f==Family::spherical; }
struct Options {
    int nr=129, nt=129, threads=1, lz_sign=1, spin_weight=-2;
    double tol=1e-6;
    bool midpoint=false, time_grid=false, uniform=false, bipower=false;
    double power_low=1., power_high=1.;
    bool half=false;
    double stretch=1.;
    gwflux::Methods methods{};
    int nr_max=4097, nt_max=513, ell_cap=48, n_cap=160, k_cap=64;
};
constexpr const char* usage=R"(gwflux mode a p e xI ell m n k [options]
gwflux list a p e xI modes.txt [options]
gwflux sum  a p e xI ellmax nmax kmax [options]
gwflux orbit a p e xI ellmax nmax kmax [options]
gwflux auto a p e xI --tol T [--nr N --nt N --nr-max N --nt-max N]
    [--ell-cap L --n-cap N --k-cap K] [--threads J]
gwflux adaptive a p e xI ellcap ncap kcap [options]
gwflux eccentric [orbit|sum] a p e ellmax nmax [--lz-sign +1|-1] [--nr N] [options]
gwflux eccentric mode a p e ell m n [options]
gwflux eccentric list a p e modes.txt [options]      (rows: ell m n)
gwflux spherical [orbit|sum] a r0 xI ellmax kmax [--nt N] [options]
gwflux spherical mode a r0 xI ell m k [options]
gwflux spherical list a r0 xI modes.txt [options]    (rows: ell m k)
gwflux circular [orbit|sum] a r0 ellmax [options]   (positive Lz, n=k=0)
gwflux circular mode a r0 ell m [options]
gwflux circular list a r0 modes.txt [options]        (rows: ell m)
Options: --nr N --nt N --threads N --tol T --midpoint
    --spin-weight -2|0   (-2 gravity, 0 massless scalar for mode/list with spectral angular)
    --angular spectral|heunc    (default: spectral)
    --radial extended|standard  (default for eccentric orbits: extended)
Generic Kerr: --phase auto|double|extended
    --uniform | --time-grid | --bi-power LOW HIGH | --half-angle G
Equatorial eccentric orbits also support --time-grid.
Default phase grid: 128 intervals (129 endpoint nodes) per varying half-period.
Units: G=c=M=1. Signed energy flux per squared source mass. Indices: ell,m,n,k.
list takes four integers per line; it returns each listed mode without multiplicities.
sum covers all signed m,n,k in the box and both energy channels. Its JSON includes
three-shell tail diagnostics for each axis; exit 2 means a finite box with unresolved tails.
The result is a torus average. Increase the grid separately to test integration accuracy.
orbit additionally checks three nested quadratures per signed mode (odd endpoint grids
of at least five points) and sums their absolute flux changes for each channel.
adaptive follows the same nested-grid checks and extends Fourier tails within the supplied
caps. Its truncation estimates are empirical. Use orbit for exhaustive signed-box checks.
)";

double real(const std::string& s) {
    std::size_t end=0; double x=std::stod(s,&end);
    if (end!=s.size() || !std::isfinite(x)) throw std::invalid_argument("Invalid number: "+s);
    return x;
}
int integer(const std::string& s) {
    std::size_t end=0; int x=std::stoi(s,&end);
    if (end!=s.size()) throw std::invalid_argument("Invalid integer: "+s);
    return x;
}
Options options(int argc,char** argv,int start,Family family,bool auto_grid=false) {
    Options o;
    if(!has_polar_motion(family)) o.nt=1;
    if(!has_radial_motion(family)) o.nr=1;
    for(int j=start;j<argc;++j) {
        std::string key=argv[j];
        if(family==Family::generic && key=="--uniform") { o.uniform=true; continue; }
        if(key=="--bi-power" && family==Family::generic) {
            if(j+2>=argc) throw std::invalid_argument("--bi-power requires two endpoint powers >=1.");
            o.power_low=real(argv[++j]); o.power_high=real(argv[++j]); o.bipower=true;
            if(o.power_low<1 || o.power_high<1 || o.power_low>32 || o.power_high>32)
                throw std::invalid_argument("Supported bi-power exponents are in [1,32].");
            continue;
        }
        if(key=="--midpoint") { o.midpoint=true; continue; }
        if(key=="--time-grid") { o.time_grid=true; continue; }
        if(++j>=argc) throw std::invalid_argument("Missing value for "+key);
        const std::string value=argv[j];
        if(key=="--spin-weight") {
            o.spin_weight=integer(value);
            if(o.spin_weight!=-2 && o.spin_weight!=0)
                throw std::invalid_argument("Supported spin weights: -2 (gravity) and 0 (massless scalar).");
            if(auto_grid && o.spin_weight!=-2)
                throw std::invalid_argument("Scalar fields support mode and list only.");
        } else if(key=="--angular") {
            using A=gwflux::AngularMethod;
            if(value=="spectral") o.methods.angular=A::spectral;
            else if(value=="heunc") o.methods.angular=A::heunc;
            else throw std::invalid_argument("Choose --angular spectral or --angular heunc.");
        } else if(key=="--radial") {
            using R=gwflux::RadialMethod;
            if(value=="standard") o.methods.radial=R::standard;
            else if(value=="extended") o.methods.radial=R::extended;
            else throw std::invalid_argument("Unknown radial step policy: "+value);
        } else if(family==Family::generic && key=="--phase") {
            using P=gwflux::PhaseMethod;
            if(value=="auto") o.methods.phase=P::automatic;
            else if(value=="double") o.methods.phase=P::standard;
            else if(value=="extended") o.methods.phase=P::extended;
            else throw std::invalid_argument("Unknown radial phase precision: "+value);
        } else if(family==Family::generic && key=="--half-angle") {
            o.half=true; o.stretch=real(value);
            if(o.stretch<1./32 || o.stretch>32)
                throw std::invalid_argument("Half-angle stretch must be in [1/32,32].");
        } else if(key=="--nr") o.nr=integer(argv[j]);
        else if(key=="--nt") o.nt=integer(argv[j]);
        else if(auto_grid && key=="--nr-max") o.nr_max=integer(argv[j]);
        else if(auto_grid && key=="--nt-max") o.nt_max=integer(argv[j]);
        else if(auto_grid && key=="--ell-cap") o.ell_cap=integer(argv[j]);
        else if(auto_grid && key=="--n-cap") o.n_cap=integer(argv[j]);
        else if(auto_grid && key=="--k-cap") o.k_cap=integer(argv[j]);
        else if(key=="--threads") o.threads=integer(argv[j]);
        else if(key=="--lz-sign" && family==Family::eccentric) o.lz_sign=integer(argv[j]);
        else if(key=="--tol") o.tol=real(argv[j]);
        else throw std::invalid_argument("Unknown option: "+key);
    }
    if((has_radial_motion(family) ? o.nr<2 : o.nr!=1) ||
       (has_polar_motion(family) ? o.nt<2 : o.nt!=1))
        throw std::invalid_argument("A varying coordinate needs >=2 nodes; a constant coordinate uses one.");
    if(o.lz_sign!=1 && o.lz_sign!=-1) throw std::invalid_argument("--lz-sign must be +1 or -1.");
    if(!has_radial_motion(family) && o.time_grid) throw std::invalid_argument("--time-grid requires radial motion.");
    if(family==Family::circular && o.midpoint) throw std::invalid_argument("--midpoint requires a varying coordinate.");
    if(o.threads<1||!(o.tol>0 && o.tol<1)) throw std::invalid_argument("Need positive threads and 0<tol<1.");
    if(int(o.bipower)+o.time_grid+o.uniform+o.half>1)
        throw std::invalid_argument("Choose one radial mapping.");
    if(o.methods.phase==gwflux::PhaseMethod::extended
            && std::numeric_limits<long double>::digits<=std::numeric_limits<double>::digits)
        throw std::invalid_argument("Requested extended precision requires a wider long double on this platform.");
    return o;
}
void check(const Indices& u,int spin_weight) {
    if(u[0]<std::abs(spin_weight) || u[1]<-u[0] || u[1]>u[0])
        throw std::invalid_argument("Require ell>=|s| and -ell<=m<=ell.");
}
std::vector<Indices> read_modes(const std::string& file,Family family,int spin_weight) {
    std::ifstream in(file); if(!in) throw std::runtime_error("Cannot open "+file);
    std::vector<Indices> out; std::set<Indices> seen;
    std::string line;
    while(std::getline(in,line)) {
        auto comment=line.find('#'); if(comment!=std::string::npos) line.resize(comment);
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line); row>>std::ws; if(row.eof()) continue;
        Indices u{}; std::string extra;
        row>>u[0]>>u[1];
        if(has_radial_motion(family)) row>>u[2];
        if(has_polar_motion(family)) row>>u[3];
        if(!row || row>>extra) throw std::invalid_argument("Invalid mode list row: "+line);
        check(u,spin_weight);
        if(!seen.insert(u).second) throw std::invalid_argument("Duplicate mode: "+line);
        out.push_back(u);
    }
    if(out.empty()) throw std::invalid_argument("Empty mode list.");
    return out;
}
using Result=decltype(gwflux::compute_mode(std::declval<const gwflux::Orbit&>(),2,2,0,0));
std::vector<Result> evaluate(const gwflux::Orbit& orbit,const gwflux::SourceGeometry& geometry,
                             const std::vector<Indices>& modes,int threads,bool check_grid=false,int spin_weight=-2) {
    std::vector<Result> out(modes.size());
    std::atomic<std::size_t> next{0};
    std::atomic<bool> stop{false};
    auto work=[&](std::exception_ptr& error) {
        while(!stop.load()) {
            const auto i=next.fetch_add(1);
            if(i>=modes.size()) break;
            const auto& u=modes[i];
            try {
                auto r=spin_weight==0 ? gwflux::scalar_mode(orbit,u[0],u[1],u[2],u[3])
                    : gwflux::compute_mode(orbit,geometry,u[0],u[1],u[2],u[3],check_grid);
                if(!std::isfinite(r.flux_inf)||!std::isfinite(r.flux_hor)||r.flux_inf<0)
                    throw std::runtime_error("Non-finite flux, or negative flux at infinity.");
                out[i]=r;
            } catch(const std::exception& e) {
                std::ostringstream msg; msg<<"Mode "<<u[0]<<","<<u[1]<<","<<u[2]<<","<<u[3]<<": "<<e.what();
                error=std::make_exception_ptr(std::runtime_error(msg.str())); stop=true;
            } catch(...) { error=std::current_exception(); stop=true; }
        }
    };
    const auto count=std::min<std::size_t>(threads,modes.size());
    if(!count) return out;
    std::vector<std::exception_ptr> errors(count);
#ifdef _OPENMP
    const int workers=static_cast<int>(count);
    const gwflux::WorkerFpMode caller_mode;
    #pragma omp parallel for num_threads(workers) schedule(static)
    for(int t=0;t<workers;++t) {
        const gwflux::ScopedWorkerFpMode scope(caller_mode);
        work(errors[t]);
    }
#else
    if(count>1) throw std::invalid_argument("Build with OpenMP to use multiple threads.");
    work(errors[0]);
#endif
    for(auto& error:errors) if(error) std::rethrow_exception(error);
    return out;
}
struct Boundary { double inf,hor; bool full,pass; };
Boundary boundary(const std::vector<Totals>& mass,const Totals& total,double tol,std::size_t first) {
    long double inf=0,hor=0;
    const bool full=mass.size()>=first+4; // at least one interior shell and three outer shells
    for(std::size_t i=std::max(first,mass.size()>3?mass.size()-3:0);i<mass.size();++i) {
        inf+=mass[i].inf; hor+=mass[i].hor;
    }
    auto ratio=[](long double x,long double y) {
        return y!=0?static_cast<double>(x/std::abs(y)):(x==0?0.0:std::numeric_limits<double>::infinity());
    };
    auto x=ratio(inf,total.inf), y=ratio(hor,total.hor);
    return {x,y,full,full&&x<=tol&&y<=tol};
}
void json_number(double x) { if(std::isfinite(x)) std::cout<<x; else std::cout<<"null"; }
void write_boundary(const char* name,Boundary s) {
    std::cout<<",\""<<name<<"\":{\"inf\":";json_number(s.inf);
    std::cout<<",\"hor\":";json_number(s.hor);
    std::cout<<",\"enough_shells\":"<<s.full<<",\"passed\":"<<s.pass<<"}";
}
using FluxPair=gwflux::adaptive_detail::Pair;
long double relative_change(long double delta,long double flux) {
    if(flux==0.) return delta==0. ? 0.L : std::numeric_limits<long double>::infinity();
    return std::abs(delta/flux);
}
long double worse_channel(FluxPair change,FluxPair flux) {
    return std::max(relative_change(change.inf,flux.inf),relative_change(change.hor,flux.hor));
}
struct RadialMap { double low=1., high=1.; bool time=false; double stretch=1.; };
std::string method_info(const Options& o,double e,RadialMap map,bool json=true) {
    std::ostringstream s;
    const auto name=map.time?"time":map.stretch!=1.?"half_angle":
                    map.low==1.&&map.high==1.?"uniform":"bi_power";
    const auto radial=e==0.?"fixed":o.methods.long_steps(e)?"extended":"standard";
    const auto phase=o.methods.phase==gwflux::PhaseMethod::extended?"extended":"double";
    const auto angular=gwflux::angular_name(o.methods.angular);
    s<<std::setprecision(17);
    if(json) s<<",\"angular\":\""<<angular<<"\",\"radial\":\""<<radial<<"\",\"phase\":\""<<phase
              <<"\",\"map\":\""<<name<<"\",\"stretch\":"<<map.stretch
              <<",\"p_l\":"<<map.low<<",\"p_h\":"<<map.high;
    else s<<" angular="<<angular<<" radial="<<radial<<" phase="<<phase<<" map="<<name
          <<" stretch="<<map.stretch<<" p_l="<<map.low<<" p_h="<<map.high;
    return s.str();
}
struct Pilot { FluxPair mass,radial,polar; };
Pilot grid_pilot(const gwflux::Orbit& orbit,int n_cap) {
    const auto geometry=gwflux::make_source_geometry(orbit);
    // Use carrier and sidebands for coordinate selection; the acceptance test
    // below includes all retained modes.
    const int side=static_cast<int>(std::min(50.,std::ceil(2./std::pow(1.-orbit.e,1.5))));
    const Indices probes[]={{2,2,0,0},{2,2,side,0},{3,1,-side,1},{4,4,side,2},
                            {4,2,2*side,-4},{5,2,side,5},{5,3,-side,-5},
                            {2,2,4*side,0},{3,2,8*side,1}};
    Pilot result;
    for(const auto& u:probes) {
        // A resolved carrier can coexist with severely aliased sidebands.
        // Probe the outer ones only below the coarse-grid Nyquist frequency.
        if(std::abs(u[2])>n_cap || (u[2]>2*side && 2*std::size_t(u[2])>=orbit.r.size()-1))
            continue;
        const auto v=gwflux::compute_mode(orbit,geometry,u[0],u[1],u[2],u[3],true);
        result.mass+={std::abs(v.flux_inf),std::abs(v.flux_hor)};
        result.radial+={v.inf_delta[0],v.hor_delta[0]};
        result.polar+={v.inf_delta[1],v.hor_delta[1]};
    }
    return result;
}
RadialMap choose_map(double a,double p,double e,double x,const Options& o) {
    if(o.bipower) return {o.power_low,o.power_high};
    if(o.half) return {1.,1.,false,o.stretch};
    if(o.uniform || o.time_grid) return {1.,1.,o.time_grid};
    auto score=[&](RadialMap map) {
        const auto pilot=grid_pilot(gwflux::make_orbit(a,p,e,x,o.nr,o.nt,false,map.time,map.low,map.high,o.methods,map.stretch),o.n_cap);
        return worse_channel(pilot.radial,pilot.mass);
    };
    RadialMap best;
    auto smallest=score(best);
    if(smallest<=o.tol/4.) return best;
    for(const auto map:{RadialMap{3.8,5.}, RadialMap{1.,1.,true}}) {
        const auto value=score(map);
        if(value<smallest) { best=map; smallest=value; }
    }
    return best;
}
struct GridPass {
    int nr,nt;
    FluxPair radial,polar;
    double seconds;
    const char* next;
};
int auto_grid(double a,double p,double e,double x,const Options& o) {
    auto valid=[](int n){return n>=5 && n%2==1;};
    if(!valid(o.nr)||!valid(o.nt)||o.midpoint||o.nr_max<o.nr||o.nt_max<o.nt)
        throw std::invalid_argument("auto needs odd endpoint grids >=5 and caps >= initial counts.");
    if(o.ell_cap<5 || o.n_cap<3 || o.k_cap<3)
        throw std::invalid_argument("Need ell cap >=5 and n,k caps >=3 for tail checks.");
    const auto begin=Clock::now();
    auto elapsed=[&]{return std::chrono::duration<double>(Clock::now()-begin).count();};
    const auto map=choose_map(a,p,e,x,o);
    // Tightly clustered mapped nodes may coalesce at the last turning point.
    // Estimate harmonic search slopes on a separate uniform physical-phase grid.
    const auto slope_orbit=gwflux::make_orbit(a,p,e,x,257,5,false,false);
    int nr=o.nr,nt=o.nt;
    const double budget=o.tol/4.;
    bool verifying=false,converged=false,compared=false;
    FluxPair baseline,comparison;
    std::vector<GridPass> history;
    gwflux::AdaptiveSum s;
    const char* reason="";
    auto can_grow=[](int n,int cap){return 2LL*n-1<=cap;};
    for(;;) {
        const double start=elapsed();
        const auto orbit=gwflux::make_orbit(a,p,e,x,nr,nt,false,map.time,map.low,map.high,o.methods,map.stretch);
        // A pilot may request more resolution but never accept an orbit.
        // Skip it on the final confirmation, which must use the full mode sum.
        if(!verifying) {
            const auto pilot=grid_pilot(orbit,o.n_cap);
            const bool radial=worse_channel(pilot.radial,pilot.mass)>budget;
            const bool polar=worse_channel(pilot.polar,pilot.mass)>budget;
            if((radial||polar) && (!radial||can_grow(nr,o.nr_max)) && (!polar||can_grow(nt,o.nt_max))) {
                const char* step=radial&&polar?"pilot_both":radial?"pilot_radial":"pilot_polar";
                history.push_back({nr,nt,pilot.radial,pilot.polar,elapsed()-start,step});
                std::cerr<<"auto "<<nr<<"x"<<nt<<" "<<step<<"\n";
                if(radial) nr=static_cast<int>(2LL*nr-1);
                if(polar) nt=static_cast<int>(2LL*nt-1);
                continue;
            }
        }
        const auto geometry=gwflux::make_source_geometry(orbit);
        s=gwflux::adaptive_sum(orbit,geometry,o.ell_cap,o.n_cap,o.k_cap,budget,o.threads,true,nullptr,&slope_orbit);
        for(long double value:{s.flux_inf,s.flux_hor,s.grid_inf_change,s.grid_hor_change,
                              s.ell_inf_tail,s.ell_hor_tail,s.n_inf_tail,s.n_hor_tail,s.k_inf_tail,s.k_hor_tail})
            if(!std::isfinite(value)) throw std::runtime_error("Nonfinite accumulated flux or error estimate.");
        const FluxPair flux{s.flux_inf,s.flux_hor};
        const FluxPair radial{s.inf_delta[0],s.hor_delta[0]},polar{s.inf_delta[1],s.hor_delta[1]};
        const bool tails=s.ell_pass && s.n_pass && s.k_pass;
        bool grow_r=worse_channel(radial,flux)>budget;
        bool grow_t=worse_channel(polar,flux)>budget;
        compared=verifying;
        if(compared) comparison={std::abs(flux.inf-baseline.inf),std::abs(flux.hor-baseline.hor)};
        verifying=false;
        if(flux.inf==0. || flux.hor==0.) {
            reason="zero_relative_denominator";
        } else if(!s.grid_pass) {
            // A mixed-axis change can dominate both single-axis changes.
            if(!grow_r && !grow_t) grow_r=grow_t=true;
        } else if(!tails) {
            reason="harmonic_tails";
        } else if(compared && worse_channel(comparison,flux)<=budget) {
            reason="converged"; converged=true;
        } else {
            grow_r=grow_t=true; verifying=true; baseline=flux;
        }
        if((grow_r&&!can_grow(nr,o.nr_max))||(grow_t&&!can_grow(nt,o.nt_max))) reason="grid_cap";
        const char* action=*reason?reason:verifying?"confirm_both":grow_r&&grow_t?"refine_both":grow_r?"refine_radial":"refine_polar";
        history.push_back({nr,nt,radial,polar,elapsed()-start,action});
        std::cerr<<"auto "<<nr<<"x"<<nt<<" "<<action<<" pairs="<<s.pairs<<" seconds="<<history.back().seconds<<"\n";
        if(*reason) break;
        if(grow_r) nr=static_cast<int>(2LL*nr-1);
        if(grow_t) nt=static_cast<int>(2LL*nt-1);
    }
    std::cout<<std::setprecision(17)<<std::boolalpha
             <<"{\"method\":\"auto\",\"converged\":"<<converged<<",\"reason\":\""<<reason<<"\""
             <<",\"a\":"<<a<<",\"p\":"<<p<<",\"e\":"<<e<<",\"xI\":"<<x
             <<",\"tol\":"<<o.tol<<",\"Nr\":"<<nr<<",\"Nt\":"<<nt
             <<method_info(o,e,map)
             <<",\"ell_cap\":"<<o.ell_cap<<",\"n_cap\":"<<o.n_cap<<",\"k_cap\":"<<o.k_cap
             <<",\"ell_used\":"<<s.ell_used<<",\"n_used\":"<<s.n_used<<",\"k_used\":"<<s.k_used
             <<",\"pairs\":"<<s.pairs<<",\"flux_inf\":"<<s.flux_inf<<",\"flux_hor\":"<<s.flux_hor
             <<",\"grid_inf_abs_change\":"<<s.grid_inf_change<<",\"grid_hor_abs_change\":"<<s.grid_hor_change
             <<",\"grid_pass\":"<<s.grid_pass<<",\"tail_pass\":"<<(s.ell_pass&&s.n_pass&&s.k_pass)
             <<",\"ell_pass\":"<<s.ell_pass<<",\"n_pass\":"<<s.n_pass<<",\"k_pass\":"<<s.k_pass
             <<",\"confirmation_relative\":";
    if(compared) {
        std::cout<<"["; json_number(relative_change(comparison.inf,s.flux_inf));
        std::cout<<","; json_number(relative_change(comparison.hor,s.flux_hor)); std::cout<<"]";
    } else std::cout<<"null";
    std::cout<<",\"seconds\":"<<elapsed()<<",\"history\":[";
    for(std::size_t j=0;j<history.size();++j) {
        const auto& h=history[j];
        if(j) std::cout<<",";
        std::cout<<"{\"Nr\":"<<h.nr<<",\"Nt\":"<<h.nt<<",\"next\":\""<<h.next<<"\""
                 <<",\"radial_abs\":["<<h.radial.inf<<","<<h.radial.hor<<"]"
                 <<",\"polar_abs\":["<<h.polar.inf<<","<<h.polar.hor<<"],\"seconds\":"<<h.seconds<<"}";
    }
    std::cout<<"]}\n";
    return converged?0:2;
}
int run(int argc,char** argv) {
    if(argc==1 || std::string(argv[1])=="--help"){std::cout<<usage;return 0;}
    const std::string first=argv[1];
    const Family family=first=="eccentric"?Family::eccentric:first=="spherical"?Family::spherical:
                        first=="circular"?Family::circular:Family::generic;
    const bool generic=family==Family::generic;
    const bool radial=has_radial_motion(family), polar=has_polar_motion(family);
    std::string cmd=first;
    int offset=2;
    if(!generic) {
        if(argc==2 || std::string(argv[2])=="--help"){std::cout<<usage;return 0;}
        const std::string action=argv[2];
        if(action=="mode" || action=="list" || action=="sum" || action=="orbit") { cmd=action; ++offset; }
        else cmd="orbit";
    }
    if(generic && cmd=="auto") {
        if(argc<6) throw std::invalid_argument(usage);
        return auto_grid(real(argv[2]),real(argv[3]),real(argv[4]),real(argv[5]),options(argc,argv,6,family,true));
    }
    const bool adaptive=cmd=="adaptive",checked=cmd=="orbit" || adaptive,summed=cmd=="sum" || checked;
    if(!summed && cmd!="mode" && cmd!="list") throw std::invalid_argument(usage);
    const int harmonic=offset+2+int(radial)+int(polar);
    const int start=harmonic+(cmd=="list"?1:(cmd=="mode"?2:1)+int(radial)+int(polar));
    if(argc<start) throw std::invalid_argument(usage);
    const auto o=options(argc,argv,start,family);
    if(o.spin_weight==0 && (summed || o.methods.angular!=gwflux::AngularMethod::spectral))
        throw std::invalid_argument("Scalar fields support mode and list with --angular spectral only.");
    const auto grid_ok_for_check=[](int size){return size==1 || (size>=5 && size%2==1);};
    if(checked && (o.midpoint || !grid_ok_for_check(o.nr) || !grid_ok_for_check(o.nt)))
        throw std::invalid_argument("orbit requires odd endpoint grids >=5 for nested quadrature.");
    const double a=real(argv[offset]),p=real(argv[offset+1]);
    const double e=radial?real(argv[offset+2]):0;
    const double x=polar?real(argv[offset+2+int(radial)]):o.lz_sign;
    const auto begin=Clock::now();
    const RadialMap map{o.power_low,o.power_high,o.time_grid,o.stretch};
    auto orbit=generic?gwflux::make_orbit(a,p,e,x,o.nr,o.nt,o.midpoint,o.time_grid,o.power_low,o.power_high,o.methods,o.stretch)
        :family==Family::circular?gwflux::make_circular_orbit(a,p)
        :family==Family::eccentric?gwflux::make_equatorial_orbit(a,p,e,o.lz_sign,o.nr,o.midpoint,o.time_grid)
                  :gwflux::make_spherical_orbit(a,p,x,o.nt,o.midpoint);
    orbit.methods=o.methods;
    const auto geometry=o.spin_weight==0 ? gwflux::SourceGeometry{&orbit,{}}
                                         : gwflux::make_source_geometry(orbit);
    auto seconds=[&] {return std::chrono::duration<double>(Clock::now()-begin).count();};
    std::cout<<std::setprecision(17)<<std::boolalpha;
    if(!summed) {
        std::vector<Indices> modes;
        if(cmd=="list") modes=read_modes(argv[harmonic],family,o.spin_weight);
        else {
            Indices u{integer(argv[harmonic]),integer(argv[harmonic+1]),0,0};
            if(radial) u[2]=integer(argv[harmonic+2]);
            if(polar) u[3]=integer(argv[harmonic+2+int(radial)]);
            check(u,o.spin_weight);
            modes.push_back(u);
        }
        const auto values=evaluate(orbit,geometry,modes,o.threads,false,o.spin_weight);
        Totals total;
        std::cout<<"ell,m,n,k,omega,flux_inf,flux_hor\n";
        for(std::size_t i=0;i<modes.size();++i) {
            for(int v:modes[i]) std::cout<<v<<",";
            const auto& v=values[i]; total.add({v.flux_inf,v.flux_hor});
            std::cout<<v.omega<<","<<v.flux_inf<<","<<v.flux_hor<<"\n";
        }
        std::cerr<<std::setprecision(17)<<"listed_modes="<<modes.size()<<" flux_inf="<<total.inf
                 <<" flux_hor="<<total.hor<<" seconds="<<seconds()<<method_info(o,e,map,false)
                 <<" spin_weight="<<o.spin_weight<<"\n";
        return 0;
    }
    const int lmax=integer(argv[harmonic]);
    const int nmax=radial?integer(argv[harmonic+1]):0;
    const int kmax=polar?integer(argv[harmonic+1+int(radial)]):0;
    if(lmax<2||nmax<0||kmax<0||std::max({lmax,nmax,kmax})==std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid harmonic box.");
    if(adaptive) {
        auto progress=[](int ell,std::uint64_t pairs,long double inf,long double hor) {
            std::cerr<<std::setprecision(12)<<"ell="<<ell<<" pairs="<<pairs<<" inf="<<inf<<" hor="<<hor<<"\n";
        };
        const auto slope_orbit=(o.bipower || o.half) ? gwflux::make_orbit(a,p,e,x,257,5,false,false) : gwflux::Orbit{};
        const auto s=gwflux::adaptive_sum(orbit,geometry,lmax,nmax,kmax,o.tol,o.threads,true,progress,
                                          (o.bipower || o.half) ? &slope_orbit : nullptr);
        const bool tails=s.ell_pass && s.n_pass && s.k_pass;
        std::cout<<"{\"method\":\"adaptive\",\"a\":"<<a<<",\"p\":"<<p<<",\"e\":"<<e<<",\"xI\":"<<x
                 <<",\"Nr\":"<<o.nr<<",\"Nt\":"<<o.nt<<",\"time_grid\":"<<o.time_grid
                 <<method_info(o,e,map)
                 <<",\"ell_cap\":"<<lmax<<",\"n_cap\":"<<nmax<<",\"k_cap\":"<<kmax
                 <<",\"ell_used\":"<<s.ell_used<<",\"n_used\":"<<s.n_used<<",\"k_used\":"<<s.k_used
                 <<",\"pairs\":"<<s.pairs<<",\"signed_modes\":"<<2*s.pairs
                 <<",\"flux_inf\":"<<s.flux_inf<<",\"flux_hor\":"<<s.flux_hor
                 <<",\"seconds\":"<<seconds()<<",\"threads\":"<<o.threads<<",\"tail_tol\":"<<o.tol
                 <<",\"tail_pass\":"<<tails<<",\"ell_pass\":"<<s.ell_pass<<",\"n_pass\":"<<s.n_pass
                 <<",\"k_pass\":"<<s.k_pass<<",\"unresolved_n_strips\":"<<s.unresolved_n_strips
                 <<",\"unresolved_k_sides\":"<<s.unresolved_k_sides
                 <<",\"ell_abs_tail\":["<<s.ell_inf_tail<<","<<s.ell_hor_tail<<"]"
                 <<",\"n_abs_tail\":["<<s.n_inf_tail<<","<<s.n_hor_tail<<"]"
                 <<",\"k_abs_tail\":["<<s.k_inf_tail<<","<<s.k_hor_tail<<"]"
                 <<",\"grid_inf_abs_change\":"<<s.grid_inf_change<<",\"grid_hor_abs_change\":"<<s.grid_hor_change
                 <<",\"grid_pass\":"<<s.grid_pass<<"}\n";
        return tails && s.grid_pass?0:2;
    }
    std::vector<Totals> lm(lmax+1),nm(nmax+1),km(kmax+1);
    Totals total,grid_change; std::uint64_t pairs=0;
    for(int l=2;l<=lmax;++l) {
        std::vector<Indices> modes;
        for(int m=0;m<=l;++m) for(int n=m==0?0:-nmax;n<=nmax;++n)
            for(int k=(m==0 && n==0)?1:-kmax;k<=kmax;++k) modes.push_back({l,m,n,k});
        const auto values=evaluate(orbit,geometry,modes,o.threads,checked);
        for(std::size_t i=0;i<modes.size();++i) {
            Flux f{values[i].flux_inf,values[i].flux_hor};
            if(checked) grid_change.add({values[i].grid_inf_change,values[i].grid_hor_change},2);
            total.add(f,2); const Flux absf{std::abs(f.inf),std::abs(f.hor)};
            lm[l].add(absf,2); nm[std::abs(modes[i][2])].add(absf,2); km[std::abs(modes[i][3])].add(absf,2);
        }
        pairs+=modes.size();
        std::cerr<<"ell="<<l<<" pairs="<<pairs<<" inf="<<std::setprecision(12)<<total.inf<<" hor="<<total.hor<<" s="<<seconds()<<"\n";
    }
    const auto lt=boundary(lm,total,o.tol,2),nt=boundary(nm,total,o.tol,0),kt=boundary(km,total,o.tol,0);
    const bool tails=lt.pass&&(!radial || nt.pass)&&(!polar || kt.pass);
    const bool grid_ok=checked && grid_change.inf<=o.tol*std::abs(total.inf)
                               && grid_change.hor<=o.tol*std::abs(total.hor);
    std::cout<<"{\"a\":"<<a<<",\"p\":"<<p<<",\"e\":"<<e<<",\"xI\":"<<x
             <<",\"Nr\":"<<o.nr<<",\"Nt\":"<<o.nt<<",\"midpoint\":"<<o.midpoint<<",\"time_grid\":"<<o.time_grid
             <<method_info(o,e,map)
             <<",\"ell_max\":"<<lmax<<",\"n_max\":"<<nmax<<",\"k_max\":"<<kmax
             <<",\"pairs\":"<<pairs<<",\"signed_modes\":"<<2*pairs<<",\"threads\":"<<o.threads
             <<",\"flux_inf\":"<<total.inf<<",\"flux_hor\":"<<total.hor
             <<",\"seconds\":"<<seconds()<<",\"tail_tol\":"<<o.tol<<",\"tail_pass\":"<<tails
             <<",\"quadrature_checked\":"<<checked;
    if(checked) std::cout<<",\"grid_inf_abs_change\":"<<grid_change.inf
                         <<",\"grid_hor_abs_change\":"<<grid_change.hor
                         <<",\"grid_pass\":"<<grid_ok;
    write_boundary("ell_tail",lt);
    if(radial) write_boundary("n_tail",nt); else std::cout<<",\"n_tail\":null";
    if(polar) write_boundary("k_tail",kt); else std::cout<<",\"k_tail\":null";
    if(!generic) std::cout<<",\"family\":\""<<first<<"\"";
    std::cout<<"}\n"; return tails && (!checked || grid_ok)?0:2;
}
} // namespace
int main(int argc,char** argv) {
    try { return run(argc,argv); }
    catch(const std::exception& e) { std::cerr<<"gwflux: "<<e.what()<<"\n"; return 1; }
}
