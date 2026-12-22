#pragma once

namespace gwflux {
// An orbit owns its choices. No process-wide mutable flags or thread-local selectors.
enum class AngularMethod { spectral, heunc };
enum class RadialMethod { standard, extended };
enum class PhaseMethod { automatic, standard, extended };

struct Methods {
    AngularMethod angular=AngularMethod::spectral;
    RadialMethod radial=RadialMethod::extended;
    PhaseMethod phase=PhaseMethod::automatic;
    bool long_steps(double e) const {
        return e>0. && radial==RadialMethod::extended;
    }
};

inline const char* angular_name(AngularMethod method) {
    return method==AngularMethod::heunc ? "heunc" : "spectral";
}
} // namespace gwflux
