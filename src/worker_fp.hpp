#pragma once

// MinGW-w64's startup and its OpenMP workers can use different x87 precision
// controls (64 vs 53 significand bits). Some complex/long-double library
// routines observe that control even in an otherwise SSE2 build.
#if defined(__MINGW32__) && defined(__x86_64__)
#include <cfenv>
#include <xmmintrin.h>
#endif

namespace gwflux {
struct WorkerFpMode {
#if defined(__MINGW32__) && defined(__x86_64__)
    unsigned short x87;
    unsigned int mxcsr;
    WorkerFpMode() noexcept : mxcsr(_mm_getcsr()) {
        __asm__ volatile("fnstcw %0" : "=m"(x87));
    }
#endif
};

class ScopedWorkerFpMode {
public:
#if defined(__MINGW32__) && defined(__x86_64__)
    explicit ScopedWorkerFpMode(const WorkerFpMode& caller) noexcept {
        std::fegetenv(&saved_env_);
        // fesetenv alone does not transfer the x87 precision on this runtime.
        __asm__ volatile("fldcw %0" :: "m"(caller.x87) : "memory");
        _mm_setcsr(caller.mxcsr);
    }
    ~ScopedWorkerFpMode() noexcept {
        std::fesetenv(&saved_env_);
        __asm__ volatile("fldcw %0" :: "m"(saved_mode_.x87) : "memory");
        _mm_setcsr(saved_mode_.mxcsr);
    }
#else
    explicit ScopedWorkerFpMode(const WorkerFpMode&) noexcept {}
#endif
    ScopedWorkerFpMode(const ScopedWorkerFpMode&)=delete;
    ScopedWorkerFpMode& operator=(const ScopedWorkerFpMode&)=delete;
private:
#if defined(__MINGW32__) && defined(__x86_64__)
    WorkerFpMode saved_mode_;
    std::fenv_t saved_env_;
#endif
};
} // namespace gwflux
