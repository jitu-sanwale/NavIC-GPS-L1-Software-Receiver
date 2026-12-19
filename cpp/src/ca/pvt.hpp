// pvt.hpp - position, velocity and time for GPS L1 C/A, without and with GAGAN (SBAS) corrections.
// Least squares as in the L5 receiver (lsInitFix.m port: Earth rotation during travel, iterated),
// Klobuchar ionosphere (GPS LNAV subframe 4 page 18), and the DO-229D models:
//   troposphere  A.4.2.4 (MOPS model: latitude/season tables, mapping 1.001/sqrt(0.002001+sin^2 E))
//   SBAS         corrected pseudorange PR + FC + RRC(t - tof) - IONO - TROPO, satellite position and
//                clock with the long-term corrections, weighted least squares (W = 1/sigma^2)
//   integrity    sigma^2 = sigma_flt^2 + sigma_UIRE^2 + sigma_air^2 + sigma_tropo^2 (J.1),
//                HPL = K_H d_major, VPL = K_V d_U (J.2; K_V = 5.33, K_H = 6.0 PA / 6.18 NPA),
//                airborne accuracy designator A (2.1.4.1.3) with the multipath model
#pragma once
#include "sbas.hpp"
#include <array>

namespace l1 {

struct Geodetic { double lat, lon, h; };           // rad, rad, m

inline Geodetic ecef2geo(const double* x) {
    const double a = 6378137.0, f = 1 / 298.257223563, e2 = f * (2 - f);
    const double p = std::hypot(x[0], x[1]);
    double lat = std::atan2(x[2], p * (1 - e2)), h = 0;
    for (int i = 0; i < 10; ++i) {
        const double N = a / std::sqrt(1 - e2 * std::sin(lat) * std::sin(lat));
        h = p / std::cos(lat) - N;
        lat = std::atan2(x[2], p * (1 - e2 * N / (N + h)));
    }
    return {lat, std::atan2(x[1], x[0]), h};
}

inline void enu_axes(const Geodetic& g, double E[3], double N[3], double U[3]) {
    const double sl = std::sin(g.lat), cl = std::cos(g.lat), so = std::sin(g.lon), co = std::cos(g.lon);
    E[0] = -so; E[1] = co; E[2] = 0;
    N[0] = -sl * co; N[1] = -sl * so; N[2] = cl;
    U[0] = cl * co; U[1] = cl * so; U[2] = sl;
}

inline void az_el(const double* rx, const double* sv, double& az, double& el) {
    const Geodetic g = ecef2geo(rx);
    double E[3], N[3], U[3]; enu_axes(g, E, N, U);
    const double d[3] = {sv[0] - rx[0], sv[1] - rx[1], sv[2] - rx[2]};
    const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    const double e = (d[0] * E[0] + d[1] * E[1] + d[2] * E[2]) / r;
    const double n = (d[0] * N[0] + d[1] * N[1] + d[2] * N[2]) / r;
    const double u = (d[0] * U[0] + d[1] * U[1] + d[2] * U[2]) / r;
    az = std::atan2(e, n); el = std::asin(u);
}

// Klobuchar L1 delay (s); lat/lon/az/el in rad, t = GPS time of week (s)
inline double klobuchar(const double a[4], const double b[4], double lat, double lon, double az, double el, double t) {
    const double phiU = lat / PI, lamU = lon / PI, E = el / PI;
    const double psi = 0.0137 / (E + 0.11) - 0.022;
    double phiI = phiU + psi * std::cos(az);
    phiI = std::max(-0.416, std::min(0.416, phiI));
    const double lamI = lamU + psi * std::sin(az) / std::cos(phiI * PI);
    const double phiM = phiI + 0.064 * std::cos((lamI - 1.617) * PI);
    double tl = std::fmod(4.32e4 * lamI + t, 86400.0); if (tl < 0) tl += 86400.0;
    const double F = 1.0 + 16.0 * std::pow(0.53 - E, 3);
    double amp = a[0] + phiM * (a[1] + phiM * (a[2] + phiM * a[3])); amp = std::max(amp, 0.0);
    double per = b[0] + phiM * (b[1] + phiM * (b[2] + phiM * b[3])); per = std::max(per, 72000.0);
    const double x = TWO_PI * (tl - 50400.0) / per;
    return (std::fabs(x) < 1.57) ? F * (5e-9 + amp * (1 - x * x / 2 + x * x * x * x / 24)) : F * 5e-9;
}

// DO-229D A.4.2.4 tropospheric delay (m) at elevation el (rad); lat (rad), h (m), day of year
inline double mops_tropo(double lat, double h, double el, double doy) {
    static const double LAT[5] = {15, 30, 45, 60, 75};
    static const double AVG[5][5] = {{1013.25, 299.65, 26.31, 6.30e-3, 2.77}, {1017.25, 294.15, 21.79, 6.05e-3, 3.15},
                                     {1015.75, 283.15, 11.66, 5.58e-3, 2.57}, {1011.75, 272.15, 6.78, 5.39e-3, 1.81},
                                     {1013.00, 263.65, 4.11, 4.53e-3, 1.55}};
    static const double SEA[5][5] = {{0, 0, 0, 0, 0}, {-3.75, 7.0, 8.85, 0.25e-3, 0.33}, {-2.25, 11.0, 7.24, 0.32e-3, 0.46},
                                     {-1.75, 15.0, 5.36, 0.81e-3, 0.74}, {-0.50, 14.5, 3.39, 0.62e-3, 0.30}};
    const double la = std::fabs(lat) / DEG;
    const double dmin = lat >= 0 ? 28.0 : 211.0;
    double p[5];
    for (int k = 0; k < 5; ++k) {
        double a0, s0;
        if (la <= 15) { a0 = AVG[0][k]; s0 = SEA[0][k]; }
        else if (la >= 75) { a0 = AVG[4][k]; s0 = SEA[4][k]; }
        else {
            int i = 0; while (la > LAT[i + 1]) ++i;
            const double f = (la - LAT[i]) / 15.0;
            a0 = AVG[i][k] + (AVG[i + 1][k] - AVG[i][k]) * f;
            s0 = SEA[i][k] + (SEA[i + 1][k] - SEA[i][k]) * f;
        }
        p[k] = a0 - s0 * std::cos(TWO_PI * (doy - dmin) / 365.25);
    }
    const double P = p[0], T = p[1], e = p[2], beta = p[3], lam = p[4];
    const double k1 = 77.604, k2 = 382000.0, Rd = 287.054, gm = 9.784, g = 9.80665;
    const double zh = 1e-6 * k1 * Rd * P / gm;
    const double zw = 1e-6 * k2 * Rd / (gm * (lam + 1) - beta * Rd) * e / T;
    const double H = std::max(0.0, h);
    const double base = std::max(1e-6, 1 - beta * H / T);
    const double dh = std::pow(base, g / (Rd * beta)) * zh;
    const double dw = std::pow(base, (lam + 1) * g / (Rd * beta) - 1) * zw;
    const double s = std::sin(el);
    const double m = 1.001 / std::sqrt(0.002001 + s * s);
    return (dh + dw) * m;
}
inline double tropo_sig2(double el) { const double s = std::sin(el); const double m = 1.001 / std::sqrt(0.002001 + s * s); return std::pow(0.12 * m, 2); }
// airborne equipment, accuracy designator A (DO-229D 2.1.4.1.3): noise+divergence and multipath
inline double air_sig2(double el) { const double mp = 0.13 + 0.53 * std::exp(-el / DEG / 10.0); return 0.36 * 0.36 + mp * mp; }

struct Meas {
    int prn; double tTx; double doppler; const LnavEphemeris* eph;
    double cn0 = 0;
    // filled by the solver
    double az = 0, el = 0, resid = 0, range = 0, iono = 0, tropo = 0, prc = 0, sig2 = 0; int udrei = -1;
    bool sbasOk = false; const char* why = ""; SatState sat;
};

struct Solution {
    bool ok = false; int nUsed = 0, iter = 0;
    double x[3] = {0, 0, 0}, b = 0;              // ECEF (m), receiver clock bias (m)
    double v[3] = {0, 0, 0}, bdot = 0;           // m/s, clock drift (m/s)
    double gdop = 0, pdop = 0, hdop = 0, vdop = 0;
    Geodetic geo{0, 0, 0}; double venu[3] = {0, 0, 0};
    bool sbas = false; int geo_prn = 0;          // SBAS-corrected solution, from this GEO
    bool vt = false;                             // vector-filter solution
    double hpl = 0, vpl = 0;                     // protection levels (m), SBAS solution only
    double rms = 0;                              // post-fit residual rms (m)
};

// a fix whose post-fit residuals exceed this rms (m) is rejected (e.g. at a break in the input,
// when the channels' timing is broken before they are declared lost)
inline double g_maxRms = 30.0;

// least squares with weights w (empty: unweighted); n = 4 parameters
inline bool solve4(const std::vector<std::array<double, 4>>& H, const std::vector<double>& y, const std::vector<double>& w,
                   double dx[4], double Q[4][4]) {
    double A[4][8] = {};
    for (size_t i = 0; i < H.size(); ++i) {
        const double wi = w.empty() ? 1.0 : w[i];
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) A[r][c] += wi * H[i][r] * H[i][c];
    }
    for (int r = 0; r < 4; ++r) A[r][4 + r] = 1;
    for (int c = 0; c < 4; ++c) {
        int p = c; for (int r = c + 1; r < 4; ++r) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
        if (std::fabs(A[p][c]) < 1e-12) return false;
        for (int k = 0; k < 8; ++k) std::swap(A[c][k], A[p][k]);
        const double d = A[c][c]; for (int k = 0; k < 8; ++k) A[c][k] /= d;
        for (int r = 0; r < 4; ++r) if (r != c) { const double f = A[r][c]; for (int k = 0; k < 8; ++k) A[r][k] -= f * A[c][k]; }
    }
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) Q[r][c] = A[r][4 + c];
    double g[4] = {};
    for (size_t i = 0; i < H.size(); ++i) { const double wi = w.empty() ? 1.0 : w[i]; for (int r = 0; r < 4; ++r) g[r] += wi * H[i][r] * y[i]; }
    for (int r = 0; r < 4; ++r) { dx[r] = 0; for (int c = 0; c < 4; ++c) dx[r] += Q[r][c] * g[c]; }
    return true;
}

inline bool g_atmo = true;                       // --no-atmo: no iono / tropo (simulator files)
inline double g_elMask = 5.0 * DEG;              // elevation mask (applied once a position is known)

// Solve. tRx: receiver time (GPS time of week) at the epoch; doy: day of year (troposphere).
// sb == nullptr: GPS only (Klobuchar from io). sb != nullptr: GAGAN-corrected, weighted; satellites
// without a valid correction are left out. tS: stream time (SBAS time-outs).
inline Solution solve_pvt(std::vector<Meas>& m, double tRx, const double* x0, const LnavIono* io, double doy,
                          const SbasData* sb = nullptr, double tS = 0) {
    Solution s;
    for (int k = 0; k < 3; ++k) s.x[k] = x0 ? x0[k] : 0.0;
    const bool haveX0 = x0 && std::sqrt(x0[0] * x0[0] + x0[1] * x0[1] + x0[2] * x0[2]) > 6.0e6;
    double Q[4][4] = {};
    std::vector<Meas*> used;
    for (s.iter = 0; s.iter < 12; ++s.iter) {
        std::vector<std::array<double, 4>> H; std::vector<double> y, w;
        used.clear();
        const bool haveX = std::sqrt(s.x[0] * s.x[0] + s.x[1] * s.x[1] + s.x[2] * s.x[2]) > 6.0e6;
        const Geodetic g = haveX ? ecef2geo(s.x) : Geodetic{0, 0, 0};
        for (auto& mi : m) {
            const double tau = tRx - s.b / C_LIGHT - mi.tTx;
            const double tsv = mi.tTx - sat_clock(*mi.eph, mi.tTx);
            mi.sat = sat_state(*mi.eph, tsv);
            double clk = mi.sat.clk, pos[3] = {mi.sat.pos[0], mi.sat.pos[1], mi.sat.pos[2]};
            mi.prc = 0; mi.sbasOk = false; mi.sig2 = 0;
            if (sb) {
                const SatCorr c = sb->corr(mi.prn, mi.eph->iode(), tS, tRx);
                mi.why = c.why; mi.udrei = c.udrei;
                if (!c.ok) continue;
                for (int k = 0; k < 3; ++k) pos[k] += c.dpos[k];
                clk += c.dclk; mi.prc = c.prc; mi.sig2 = c.sig2flt; mi.sbasOk = true;
            }
            const double th = OMEGA_E * tau;
            const double sv[3] = {std::cos(th) * pos[0] + std::sin(th) * pos[1], -std::sin(th) * pos[0] + std::cos(th) * pos[1], pos[2]};
            const double d[3] = {sv[0] - s.x[0], sv[1] - s.x[1], sv[2] - s.x[2]};
            const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            double corr = C_LIGHT * clk + mi.prc;
            mi.iono = 0; mi.tropo = 0;
            if (haveX) {
                az_el(s.x, sv, mi.az, mi.el);
                if (mi.el < g_elMask && (haveX0 || s.iter > 3)) continue;
                if (g_atmo) {
                    const double el = std::max(mi.el, 0.05);
                    mi.tropo = mops_tropo(g.lat, g.h, el, doy);
                    if (sb) {
                        const IonoCorr ic = sb->iono(g.lat, g.lon, mi.az, el, tS);
                        if (!ic.ok && (haveX0 || s.iter > 3)) { mi.sbasOk = false; mi.why = "no iono grid"; continue; }
                        mi.iono = ic.delay;
                        mi.sig2 += ic.sig2 + air_sig2(el) + tropo_sig2(el);
                    } else if (io && io->valid) {
                        mi.iono = C_LIGHT * klobuchar(io->alpha, io->beta, g.lat, g.lon, mi.az, el, tRx);
                    }
                    corr -= mi.iono + mi.tropo;
                }
            }
            const double rho = C_LIGHT * (tRx - mi.tTx) + corr;
            mi.range = r;
            mi.resid = rho - (r + s.b);
            H.push_back({-d[0] / r, -d[1] / r, -d[2] / r, 1.0});
            y.push_back(mi.resid);
            w.push_back(sb && mi.sig2 > 0 ? 1.0 / mi.sig2 : 1.0);
            used.push_back(&mi);
        }
        if (H.size() < 4) return s;
        double dx[4];
        if (!solve4(H, y, w, dx, Q)) return s;
        for (int k = 0; k < 3; ++k) s.x[k] += dx[k];
        s.b += dx[3];
        if (std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]) < 1e-3 && haveX) {
            s.geo = ecef2geo(s.x);
            double E[3], N[3], U[3]; enu_axes(s.geo, E, N, U);
            // DOP from the unweighted geometry; protection levels from the weighted covariance
            std::vector<std::array<double, 4>> Hu; for (auto* mi : used) {
                const double d[3] = {mi->sat.pos[0] - s.x[0], mi->sat.pos[1] - s.x[1], mi->sat.pos[2] - s.x[2]};
                const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                Hu.push_back({-d[0] / r, -d[1] / r, -d[2] / r, 1.0});
            }
            double Qu[4][4], dd[4]; std::vector<double> yz(Hu.size(), 0.0);
            if (solve4(Hu, yz, {}, dd, Qu)) {
                auto q = [&](const double* a, const double* c, double M[4][4]) { double v = 0; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) v += a[i] * M[i][j] * c[j]; return v; };
                s.hdop = std::sqrt(q(E, E, Qu) + q(N, N, Qu)); s.vdop = std::sqrt(q(U, U, Qu));
                s.pdop = std::sqrt(Qu[0][0] + Qu[1][1] + Qu[2][2]); s.gdop = std::sqrt(Qu[0][0] + Qu[1][1] + Qu[2][2] + Qu[3][3]);
                if (sb) {
                    const double dE2 = q(E, E, Q), dN2 = q(N, N, Q), dEN = q(E, N, Q), dU2 = q(U, U, Q);
                    const double dmaj = std::sqrt((dE2 + dN2) / 2 + std::sqrt(std::pow((dE2 - dN2) / 2, 2) + dEN * dEN));
                    s.hpl = (sb->pa ? 6.0 : 6.18) * dmaj;
                    s.vpl = 5.33 * std::sqrt(dU2);
                }
            }
            double ss = 0; for (auto* mi : used) ss += mi->resid * mi->resid;
            s.rms = std::sqrt(ss / double(used.size()));
            if (s.rms > g_maxRms) return s;          // inconsistent measurements: no fix
            s.ok = true; s.nUsed = int(used.size()); s.sbas = sb != nullptr; s.geo_prn = sb ? sb->geoPrn : 0;
            break;
        }
    }
    if (!s.ok) return s;
    // velocity and clock drift from Doppler: rho_dot = -lambda f_D + c clkRate
    std::vector<std::array<double, 4>> H; std::vector<double> y;
    for (auto* mi : used) {
        const double d[3] = {mi->sat.pos[0] - s.x[0], mi->sat.pos[1] - s.x[1], mi->sat.pos[2] - s.x[2]};
        const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        const double u[3] = {d[0] / r, d[1] / r, d[2] / r};
        const double rhodot = -LAMBDA_L1 * mi->doppler + C_LIGHT * mi->sat.clkRate;
        H.push_back({-u[0], -u[1], -u[2], 1.0});
        y.push_back(rhodot - (u[0] * mi->sat.vel[0] + u[1] * mi->sat.vel[1] + u[2] * mi->sat.vel[2]));
    }
    double dv[4], Qv[4][4];
    if (solve4(H, y, {}, dv, Qv)) {
        for (int k = 0; k < 3; ++k) s.v[k] = dv[k];
        s.bdot = dv[3];
        double E[3], N[3], U[3]; enu_axes(s.geo, E, N, U);
        s.venu[0] = E[0] * s.v[0] + E[1] * s.v[1] + E[2] * s.v[2];
        s.venu[1] = N[0] * s.v[0] + N[1] * s.v[1] + N[2] * s.v[2];
        s.venu[2] = U[0] * s.v[0] + U[1] * s.v[1] + U[2] * s.v[2];
    }
    return s;
}

// day of year from GPS week and time of week (troposphere season)
inline double gps_doy(int week, double tow) {
    // GPS epoch 1980-01-06 = day 6 of 1980; days since then
    const double days = week * 7.0 + tow / 86400.0 + 5.0;     // days since 1980-01-01 (0-based)
    double d = days; int y = 1980;
    while (true) { const int n = (y % 4 == 0 && (y % 100 != 0 || y % 400 == 0)) ? 366 : 365; if (d < n) break; d -= n; ++y; }
    return d + 1.0;
}

}  // namespace l1
