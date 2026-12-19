// common.hpp - constants and small helpers for the NavIC L1 / GPS L1C software receiver (from l5_rx).
// Licence: GPL-3.0-or-later (algorithms ported from the authors' MATLAB receiver).
#pragma once
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

namespace navic {

using cf = std::complex<float>;
using cd = std::complex<double>;

constexpr double PI        = 3.1415926535898;        // GPS/IRNSS ICD value
constexpr double TWO_PI    = 2.0 * PI;
constexpr double C_LIGHT   = 299792458.0;
constexpr double MU        = 3.986005e14;            // WGS-84 (ICD)
constexpr double OMEGA_E   = 7.2921151467e-5;        // Earth rotation rate, rad/s
constexpr double F_REL     = -4.442807633e-10;       // relativistic clock constant
constexpr double F_L5      = 1176.45e6;
constexpr double F_S_BAND  = 2492.028e6;
constexpr double F_L1      = 1575.42e6;
constexpr double CHIP_RATE = 1.023e6;
constexpr int    CODE_LEN  = 1023;
constexpr double LAMBDA_L5 = C_LIGHT / F_L5;
constexpr double LAMBDA_L1 = C_LIGHT / F_L1;
constexpr int    L1_CODE_LEN = 10230;      // NavIC L1 / GPS L1C primary codes (10 ms)
constexpr int    L1_OVL_LEN  = 1800;       // pilot overlay (18 s)

inline double wrap_week(double t) {                  // keep a time difference within +-half a week
    const double half = 302400.0;
    if (t > half) t -= 2 * half;
    if (t < -half) t += 2 * half;
    return t;
}

}  // namespace navic
