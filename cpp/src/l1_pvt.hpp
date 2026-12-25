// l1_pvt.hpp - least-squares position from GPS L1 C/A (LNAV ephemeris) and NavIC L1 SPS pilot
// (CNAV-2-style ephemeris, l1_nav.hpp) pseudoranges, with a NavIC-minus-GPS inter-system bias.
//   rho_i = c (tRx - tTx_i) = |r_sat - r| + b + isb [NavIC] - c dt_sat + I + T
//   GPS:   dt_sat = af0.. + relativistic - TGD (IS-GPS-200, as l1::sat_state)
//   NavIC: dt_sat = af0.. + relativistic - TGD + ISC_L1P (RSF = 1) or - TGD (RSF = 0)  (ICD App. B, C)
//   I: Klobuchar (GPS broadcast alpha/beta, same L1 frequency), T: MOPS (DO-229D) troposphere
//   Earth rotation during the signal travel time; weights 1 / sigma^2 with sigma = s0 / sin(el).
// Helpers (geodetic conversion, az/el, Klobuchar, MOPS) from the GAGAN-GPS receiver (ca/pvt.hpp).
#pragma once
#include "ca/pvt.hpp"
#include "l1_nav.hpp"

namespace navic {

struct PvtMeas {
    int sys = 0;                         // 0 GPS (C/A), 1 NavIC (L1 pilot)
    int prn = 0;
    double tTx = 0;                      // system transmit time (s of week) before clock correction
    const l1::LnavEphemeris* geph = nullptr;
    const L1Eph* neph = nullptr;
    double cn0 = 0;
    // results
    double el = 0, az = 0, resid = 0, iono = 0, tropo = 0;
    bool used = false;
};

struct PvtSol {
    bool ok = false;
    double x[3] = {0, 0, 0}, b = 0, isb = 0;   // m
    bool hasIsb = false;
    int nG = 0, nI = 0, iter = 0;
    double pdop = 0, hdop = 0, vdop = 0, rms = 0;
    l1::Geodetic geo{0, 0, 0};
};

inline bool solve_normal(int n, double A[6][6], double y[6], double x[6]) {   // Gauss-Jordan, A x = y
    double M[6][7];
    for (int i = 0; i < n; ++i) { for (int j = 0; j < n; ++j) M[i][j] = A[i][j]; M[i][n] = y[i]; }
    for (int c = 0; c < n; ++c) {
        int p = c; for (int r = c + 1; r < n; ++r) if (std::fabs(M[r][c]) > std::fabs(M[p][c])) p = r;
        if (std::fabs(M[p][c]) < 1e-12) return false;
        if (p != c) for (int j = 0; j <= n; ++j) std::swap(M[c][j], M[p][j]);
        for (int r = 0; r < n; ++r) if (r != c) { const double f = M[r][c] / M[c][c]; for (int j = c; j <= n; ++j) M[r][j] -= f * M[c][j]; }
    }
    for (int i = 0; i < n; ++i) x[i] = M[i][n] / M[i][i];
    return true;
}

inline bool invert(int n, double A[6][6], double Q[6][6]) {
    for (int k = 0; k < n; ++k) {
        double e[6] = {0, 0, 0, 0, 0, 0}, q[6];
        e[k] = 1;
        double Ac[6][6]; for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) Ac[i][j] = A[i][j];
        if (!solve_normal(n, Ac, e, q)) return false;
        for (int i = 0; i < n; ++i) Q[i][k] = q[i];
    }
    return true;
}

// gpsOnly: ignore NavIC measurements. iono: GPS broadcast Klobuchar (may be null). doy: day of year.
inline PvtSol solve_l1_pvt(std::vector<PvtMeas>& m, double tRx, const double* x0, const l1::LnavIono* iono, double doy,
                           bool gpsOnly, double elMask = 5.0 * PI / 180.0, const double* isbFixed = nullptr) {
    PvtSol s;
    if (x0) for (int k = 0; k < 3; ++k) s.x[k] = x0[k];
    int nG = 0, nI = 0;
    for (auto& mi : m) { if (mi.sys == 0) ++nG; else if (!gpsOnly) ++nI; }
    // isbFixed: NavIC-minus-GPS inter-system bias (m) known from the broadcast NavIC-GPS time offset
    // (message type 17): it is then held, not estimated, and four satellites suffice
    const bool fixedIsb = !gpsOnly && isbFixed != nullptr;
    const bool useI = !gpsOnly && nI > 0 && nG >= 1 && nG + nI >= (fixedIsb ? 4 : 5);
    // the combined (GPS + NavIC) solution always contains NavIC: without NavIC measurements, or without
    // enough satellites to estimate the inter-system bias, no combined fix is produced (no silent
    // fall-back to GPS only; the GPS-only solution is computed separately with gpsOnly = true)
    if (!gpsOnly && !useI) return s;
    const int nu = (useI && !fixedIsb) ? 5 : 4;
    if (fixedIsb) s.isb = *isbFixed;
    for (s.iter = 0; s.iter < 15; ++s.iter) {
        const double rx = std::sqrt(s.x[0] * s.x[0] + s.x[1] * s.x[1] + s.x[2] * s.x[2]);
        const bool haveX = rx > 6.0e6;
        const l1::Geodetic g = haveX ? l1::ecef2geo(s.x) : l1::Geodetic{0, 0, 0};
        double A[6][6] = {}, y[6] = {};
        int n = 0; double sse = 0;
        s.nG = s.nI = 0;
        for (auto& mi : m) {
            mi.used = false;
            if (mi.sys == 1 && !useI) continue;
            const double tau = tRx - s.b / C_LIGHT - mi.tTx;
            double pos[3], clk;
            if (mi.sys == 0) {
                const double tsv = mi.tTx - l1::sat_clock(*mi.geph, mi.tTx);
                const l1::SatState st = l1::sat_state(*mi.geph, tsv);
                for (int k = 0; k < 3; ++k) pos[k] = st.pos[k];
                clk = st.clk;
            } else {
                double c0; l1_sat_state(*mi.neph, mi.tTx, pos, c0);
                l1_sat_state(*mi.neph, mi.tTx - c0, pos, clk);
                clk += -mi.neph->TGD + (mi.neph->rsf == 1 ? mi.neph->ISC1 : 0.0);
            }
            const double th = OMEGA_E * tau;
            const double sv[3] = {std::cos(th) * pos[0] + std::sin(th) * pos[1], -std::sin(th) * pos[0] + std::cos(th) * pos[1], pos[2]};
            const double d[3] = {sv[0] - s.x[0], sv[1] - s.x[1], sv[2] - s.x[2]};
            const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            double w = 1.0;
            mi.iono = mi.tropo = 0;
            if (haveX) {
                l1::az_el(s.x, sv, mi.az, mi.el);
                if (mi.el < elMask && s.iter > 2) continue;
                const double el = std::max(mi.el, 0.05);
                mi.tropo = l1::mops_tropo(g.lat, g.h, el, doy);
                if (iono && iono->valid) mi.iono = C_LIGHT * l1::klobuchar(iono->alpha, iono->beta, g.lat, g.lon, mi.az, el, tRx);
                const double se = std::sin(el); w = se * se;
            }
            const double rho = C_LIGHT * (tRx - mi.tTx);
            const double pred = r + s.b + (mi.sys == 1 ? s.isb : 0.0) - C_LIGHT * clk + mi.iono + mi.tropo;
            mi.resid = rho - pred;
            double h[6] = {-d[0] / r, -d[1] / r, -d[2] / r, 1, 0, 0};
            if (nu == 5) h[4] = (mi.sys == 1) ? 1 : 0;
            for (int i = 0; i < nu; ++i) { y[i] += w * h[i] * mi.resid; for (int j = 0; j < nu; ++j) A[i][j] += w * h[i] * h[j]; }
            sse += w * mi.resid * mi.resid; ++n;
            mi.used = true;
            (mi.sys == 0 ? s.nG : s.nI)++;
        }
        if (n < nu) return s;
        double dx[6];
        if (!solve_normal(nu, A, y, dx)) return s;
        for (int k = 0; k < 3; ++k) s.x[k] += dx[k];
        s.b += dx[3];
        if (nu == 5) s.isb += dx[4];
        if (std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]) < 1e-3 && s.iter > 3) {
            s.rms = std::sqrt(sse / std::max(n, 1));
            break;
        }
    }
    // DOP (unweighted, ENU)
    {
        const l1::Geodetic g = l1::ecef2geo(s.x);
        double E[3], N[3], U[3]; l1::enu_axes(g, E, N, U);
        double A[6][6] = {}; int n = 0;
        for (auto& mi : m) {
            if (!mi.used) continue;
            const double ce = std::cos(mi.el);
            const double u[3] = {ce * std::sin(mi.az), ce * std::cos(mi.az), std::sin(mi.el)};   // ENU line of sight
            double h[6] = {-u[0], -u[1], -u[2], 1, 0, 0};
            if (nu == 5) h[4] = (mi.sys == 1) ? 1 : 0;
            for (int i = 0; i < nu; ++i) for (int j = 0; j < nu; ++j) A[i][j] += h[i] * h[j];
            ++n;
        }
        double Q[6][6];
        if (n >= nu && invert(nu, A, Q)) {
            s.hdop = std::sqrt(Q[0][0] + Q[1][1]); s.vdop = std::sqrt(Q[2][2]); s.pdop = std::sqrt(Q[0][0] + Q[1][1] + Q[2][2]);
        }
        (void)E; (void)N; (void)U;
        s.geo = g;
    }
    s.hasIsb = useI;
    s.ok = s.iter < 15 && s.rms < 100.0 && std::isfinite(s.x[0]) && (gpsOnly || s.nI > 0);
    return s;
}

// NavIC gross-error gate: the pre-fit residual of each NavIC pseudorange against a GPS-only fix
// (position x, receiver clock b) is the NavIC-GPS inter-system bias (metres to tens of metres) plus
// errors. A NavIC measurement whose residual exceeds maxAbs is removed from m, so that a satellite whose
// broadcast orbit or range the solution cannot fit - NavIC PRN 11 on L1, broadcast orbit radius
// 52,000-57,000 km - cannot spoil the combined fix (least squares would spread its error over all
// satellites). Returns the PRNs removed.
inline std::vector<int> gate_navic(std::vector<PvtMeas>& m, const PvtSol& ref, double tRx, const l1::LnavIono* iono,
                                   double doy, double maxAbs = 1000.0) {
    std::vector<int> out;
    if (!ref.ok) return out;
    const l1::Geodetic g = l1::ecef2geo(ref.x);
    std::vector<PvtMeas> keep;
    for (auto& mi : m) {
        if (mi.sys != 1) { keep.push_back(mi); continue; }
        const double tau = tRx - ref.b / C_LIGHT - mi.tTx;
        double pos[3], c0, clk;
        l1_sat_state(*mi.neph, mi.tTx, pos, c0);
        l1_sat_state(*mi.neph, mi.tTx - c0, pos, clk);
        clk += -mi.neph->TGD + (mi.neph->rsf == 1 ? mi.neph->ISC1 : 0.0);
        const double th = OMEGA_E * tau;
        const double sv[3] = {std::cos(th) * pos[0] + std::sin(th) * pos[1], -std::sin(th) * pos[0] + std::cos(th) * pos[1], pos[2]};
        const double d[3] = {sv[0] - ref.x[0], sv[1] - ref.x[1], sv[2] - ref.x[2]};
        const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        double az, el; l1::az_el(ref.x, sv, az, el);
        const double e = std::max(el, 0.05);
        const double io = (iono && iono->valid) ? C_LIGHT * l1::klobuchar(iono->alpha, iono->beta, g.lat, g.lon, az, e, tRx) : 0.0;
        const double res = C_LIGHT * (tRx - mi.tTx) - (r + ref.b - C_LIGHT * clk + io + l1::mops_tropo(g.lat, g.h, e, doy));
        if (std::isfinite(res) && std::fabs(res) <= maxAbs) keep.push_back(mi);
        else out.push_back(mi.prn);
    }
    if (!out.empty()) m.swap(keep);
    return out;
}

}  // namespace navic
