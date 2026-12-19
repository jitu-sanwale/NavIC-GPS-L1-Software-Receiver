// l1_smooth.hpp - carrier smoothing of the code (Hatch-type, with fitted code-minus-carrier rate),
// copied unchanged from the GAGAN-GPS receiver (src/main.cpp, struct Smooth), namespace navic.
#pragma once
#include <algorithm>
#include <cmath>

namespace navic {

// Carrier smoothing of the code-minus-carrier. y = code + lambda * carrier (m) is the pseudorange
// minus the carrier range change: a constant ambiguity plus a slowly varying part, namely the
// front-end LO offset (4.19 m/s on this HackRF, the same on every channel) and twice the ionospheric
// change. The Hatch filter averages y, which lags a ramp by (rate x window): with a 100-s window a
// rate error of 1 cm per epoch became 10 m, different for satellites of different smoothing age, so
// a new or restarted satellite stepped the solution. Here the level of y is its exponentially
// weighted mean over the window, moved from the mean time to the current epoch with the rate of y,
// which is fitted (least squares) over a three times longer window, where it is well determined:
// unbiased for any constant rate (no LO offset to estimate, each satellite's ionospheric divergence
// followed), with the noise of an average. Smoothed pseudorange = level - lambda * carrier.
struct Smooth {
    bool init = false; int n = 0;
    double t0 = 0, y0 = 0;                            // origins of time and y (numerics)
    double S0 = 0, S1 = 0, Sy = 0;                    // window sums (mean level)
    double L0 = 0, L1 = 0, L2 = 0, Ly = 0, Lty = 0;   // 3x longer window (rate)
    double q = 0;                                     // smoothed pseudorange at the last update (m)
    double rate() const {
        if (n < 10) return 0.0;
        const double det = L0 * L2 - L1 * L1;
        return det > 1e-9 * L0 * L0 ? (L0 * Lty - L1 * Ly) / det : 0.0;
    }
    double level(double tau) const { const double b = rate(); return (Sy - b * S1) / S0 + b * tau; }
    // returns false (and restarts) on a jump of the code against the carrier larger than jumpM
    bool update(double t, double qRaw, double adrCyc, double lambda, int window, double jumpM) {
        const double y = qRaw + lambda * adrCyc;
        bool ok = true;
        if (init && n >= 10 && std::fabs(y - y0 - level(t - t0)) > jumpM) { init = false; ok = false; }
        if (!init) { *this = Smooth(); init = true; t0 = t; y0 = y; }
        const double f = 1.0 - 1.0 / std::max(1, window), fl = 1.0 - 1.0 / std::max(1, 3 * window);
        const double tau = t - t0, v = y - y0;
        S0 = f * S0 + 1; S1 = f * S1 + tau; Sy = f * Sy + v;
        L0 = fl * L0 + 1; L1 = fl * L1 + tau; L2 = fl * L2 + tau * tau; Ly = fl * Ly + v; Lty = fl * Lty + tau * v;
        ++n;
        q = level(tau) + y0 - lambda * adrCyc;
        return ok;
    }
};

}  // namespace navic
