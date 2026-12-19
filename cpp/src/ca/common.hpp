// common.hpp - constants and small helpers for the GPS L1 C/A + GAGAN (SBAS L1) software receiver.
// Same structure as the NavIC L5 / GPS L5 receiver (namespace l1 instead of navic).
#pragma once
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

namespace l1 {

using cf = std::complex<float>;
using cd = std::complex<double>;

constexpr double PI        = 3.1415926535898;        // GPS ICD value
constexpr double TWO_PI    = 2.0 * PI;
constexpr double C_LIGHT   = 299792458.0;
constexpr double MU        = 3.986005e14;            // WGS-84 (IS-GPS-200)
constexpr double OMEGA_E   = 7.2921151467e-5;        // Earth rotation rate, rad/s
constexpr double F_REL     = -4.442807633e-10;       // relativistic clock constant
constexpr double F_L1      = 1575.42e6;
constexpr double CHIP_RATE = 1.023e6;
constexpr int    CODE_LEN  = 1023;
constexpr double LAMBDA_L1 = C_LIGHT / F_L1;
constexpr double DEG       = PI / 180.0;

// keep a time difference within +-half a week
inline double wrap_week(double t) {
    const double half = 302400.0;
    if (t > half) t -= 2 * half;
    if (t < -half) t += 2 * half;
    return t;
}

// read access to the sample stream by absolute sample index (complex int8 at baseband)
struct SampleSource {
    virtual ~SampleSource() = default;
    virtual bool get(int64_t first, int n, const int8_t*& iq) const = 0;   // pointer to 2n int8 values
};

// PRN classes: GPS 1-32, SBAS 120-158 (GAGAN: 127, 128, 132)
inline bool is_sbas(int prn) { return prn >= 120 && prn <= 158; }

}  // namespace l1
