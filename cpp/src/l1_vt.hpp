// l1_vt.hpp - vector tracking for GPS L1 C/A + NavIC L1 SPS: a navigation EKF that closes the code
// loops of all channels (VDLL), the carrier staying with each channel's PLL. Port of the GAGAN-GPS
// receiver's VectorTracker (itself from the NavIC L5 / GPS L5 receiver) with:
//   - the L5 filter's inter-system bias (here NavIC minus GPS, added to the NavIC code measurements)
//   - a satellite model per measurement: GPS LNAV (l1::sat_state) or NavIC L1 (l1_sat_state; velocity
//     and clock rate by a symmetric difference; group delay TGD / ISC_L1P per RSF, ICD App. C)
//   - a discriminator scale per channel: tau (chips) = discScale * D, D = (|E|-|L|)/(|E|+|L|)
//     C/A, E/L +-1/2 chip: 1/2; NavIC BOC(1,1), E/L +-1/8 chip (R ~ 1 - 3|tau|): (1 - 3/8)/3 = 0.2083
// State (13): p (3), v (3), a (3), clock bias b (m), drift bd (m/s), d (carrier-minus-code rate of
// the front-end LO, m/s), isb (m). Receiver time tRx = tS + T0 (T0 fixed at init; b absorbs the clock).
//   code:  rho = c (tRx - tTx_replica) - c lambda... see update(); model |r_sat - p| + b [+ isb]
//   rate:  -lambda f + c clkRate, model u . (v_sat - v) + bd + d
//   code NCO command: f = chip rate (1 - rhodot_hat / c) - (rho_hat - rho_replica) / (lambda_c Tcmd)
#pragma once
#include "l1_pvt.hpp"
#include <array>

namespace navic {

constexpr int VNX = 13;
using VVec = std::array<double, VNX>;
using VMat = std::array<std::array<double, VNX>, VNX>;

struct VtMeas {
    int sys = 0, prn = 0;           // sys 0: GPS C/A, 1: NavIC L1 pilot
    int key = 0;                    // receiver channel key
    double tTxRep = 0;              // replica transmit time at the update sample (s of week)
    double disc = 0;                // mean normalized E-L discriminator since the last update
    double discScale = 0.5;         // chips per unit of discriminator
    double sigFloor = 0.5;          // code noise floor (m); NavIC 3 m while its +-3 m satellite offsets are unexplained
    double doppler = 0;             // mean carrier frequency over the update interval (Hz), from the carrier phase
    bool hasRate = false;
    double cn0 = 0;
    const l1::LnavEphemeris* geph = nullptr;
    const L1Eph* neph = nullptr;
    bool useMeas = true;            // false: steered only (coasting)
    // filled by the filter
    double codeFreqCmd = CHIP_RATE, dopplerCmd = 0, resid = 0, residRate = 0, el = 0, az = 0, iono = 0, tropo = 0;
    bool accepted = false;
};

// NavIC L1 pilot satellite state at system time t (s of week, before clock correction)
inline void navic_l1_pv(const L1Eph& e, double t, double pos[3], double vel[3], double& clk, double& clkRate) {
    double c0, p1[3], p2[3], c1, c2;
    l1_sat_state(e, t, pos, c0);
    const double ts = t - c0;
    l1_sat_state(e, ts, pos, clk);
    l1_sat_state(e, ts - 0.5, p1, c1);
    l1_sat_state(e, ts + 0.5, p2, c2);
    for (int k = 0; k < 3; ++k) vel[k] = p2[k] - p1[k];
    clkRate = c2 - c1;
    clk += -e.TGD + (e.rsf == 1 ? e.ISC1 : 0.0);
}

class L1VectorTracker {
public:
    double qJerk = 0.5;             // white-jerk spectral density (m^2/s^5)
    double qB = 0.1, qBd = 0.01, qD = 1e-6, qIsb = 1e-4;
    bool running = false;
    double T0 = 0;
    VVec x{}; VMat P{};
    double nisAvg = 1.0;
    int nUsed = 0;
    const l1::LnavIono* iono = nullptr;
    double doy = 349.0;

    // from a least-squares fix (position, clock bias, ISB) at sample time tS with receiver time tRx,
    // and the clock drift bd (m/s) estimated from consecutive fixes
    void init(const PvtSol& s, double bd, double tS, double tRx) {
        x.fill(0);
        for (int k = 0; k < 3; ++k) x[k] = s.x[k];
        T0 = tRx - tS;
        x[9] = s.b; x[10] = bd; x[11] = 0; x[12] = s.hasIsb ? s.isb : 0.0;
        for (auto& r : P) r.fill(0);
        const double sp = 10.0 * std::max(1.0, s.pdop);
        for (int k = 0; k < 3; ++k) { P[k][k] = sp * sp; P[3 + k][3 + k] = 0.5 * 0.5; P[6 + k][6 + k] = 0.5; }
        P[9][9] = sp * sp; P[10][10] = 1.0; P[11][11] = 100.0;
        P[12][12] = s.hasIsb ? 25.0 : 1.0e4;
        running = true; nisAvg = 1.0;
    }

    void predict(double dt) {
        VMat F{}; for (int i = 0; i < VNX; ++i) F[i][i] = 1;
        for (int k = 0; k < 3; ++k) { F[k][3 + k] = dt; F[k][6 + k] = 0.5 * dt * dt; F[3 + k][6 + k] = dt; }
        F[9][10] = dt;
        VVec xn{};
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) xn[i] += F[i][j] * x[j];
        x = xn;
        VMat FP{}, Pn{};
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) { double s = 0; for (int k = 0; k < VNX; ++k) s += F[i][k] * P[k][j]; FP[i][j] = s; }
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) { double s = 0; for (int k = 0; k < VNX; ++k) s += FP[i][k] * F[j][k]; Pn[i][j] = s; }
        const double d2 = dt * dt, d3 = d2 * dt, d4 = d3 * dt, d5 = d4 * dt;
        for (int k = 0; k < 3; ++k) {
            const int p = k, v = 3 + k, a = 6 + k;
            Pn[p][p] += qJerk * d5 / 20; Pn[p][v] += qJerk * d4 / 8; Pn[p][a] += qJerk * d3 / 6;
            Pn[v][p] += qJerk * d4 / 8;  Pn[v][v] += qJerk * d3 / 3; Pn[v][a] += qJerk * d2 / 2;
            Pn[a][p] += qJerk * d3 / 6;  Pn[a][v] += qJerk * d2 / 2; Pn[a][a] += qJerk * dt;
        }
        Pn[9][9] += qB * dt + qBd * d3 / 3; Pn[9][10] += qBd * d2 / 2; Pn[10][9] += qBd * d2 / 2; Pn[10][10] += qBd * dt;
        Pn[11][11] += qD * dt;
        Pn[12][12] += qIsb * dt;
        P = Pn;
    }

    void update(std::vector<VtMeas>& m, double tS, double Tcmd, double elMask = 5.0 * PI / 180.0) {
        const double tRx = tS + T0;
        nUsed = 0;
        double nisSum = 0; int nisN = 0;
        struct Geo { double sv[3], vel[3], clk, clkRate, u[3], r; };
        std::vector<Geo> g(m.size());
        const l1::Geodetic gp = l1::ecef2geo(x.data());
        for (size_t i = 0; i < m.size(); ++i) {
            VtMeas& mi = m[i];
            const double tau = tRx - x[9] / C_LIGHT - mi.tTxRep;
            double p0[3], vel[3], clk, clkRate;
            if (mi.sys == 0) {
                const l1::SatState s = l1::sat_state(*mi.geph, mi.tTxRep - l1::sat_clock(*mi.geph, mi.tTxRep));
                for (int k = 0; k < 3; ++k) { p0[k] = s.pos[k]; vel[k] = s.vel[k]; }
                clk = s.clk; clkRate = s.clkRate;
            } else navic_l1_pv(*mi.neph, mi.tTxRep, p0, vel, clk, clkRate);
            const double th = OMEGA_E * tau;
            Geo& gi = g[i];
            gi.sv[0] = std::cos(th) * p0[0] + std::sin(th) * p0[1];
            gi.sv[1] = -std::sin(th) * p0[0] + std::cos(th) * p0[1];
            gi.sv[2] = p0[2];
            for (int k = 0; k < 3; ++k) gi.vel[k] = vel[k];
            gi.clk = clk; gi.clkRate = clkRate;
            l1::az_el(x.data(), gi.sv, mi.az, mi.el);
            const double el = std::max(mi.el, 0.05);
            mi.tropo = l1::mops_tropo(gp.lat, gp.h, el, doy);
            mi.iono = (iono && iono->valid) ? C_LIGHT * l1::klobuchar(iono->alpha, iono->beta, gp.lat, gp.lon, mi.az, el, tRx) : 0.0;
            const double dv[3] = {gi.sv[0] - x[0], gi.sv[1] - x[1], gi.sv[2] - x[2]};
            gi.r = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            for (int k = 0; k < 3; ++k) gi.u[k] = dv[k] / gi.r;
        }
        auto corrRho = [&](const VtMeas& mi, const Geo& gi, double tTx) {
            return C_LIGHT * (tRx - tTx) + C_LIGHT * gi.clk - mi.iono - mi.tropo;
        };
        const double lamC = C_LIGHT / CHIP_RATE;
        for (size_t i = 0; i < m.size(); ++i) {
            VtMeas& mi = m[i]; Geo& gi = g[i];
            mi.accepted = false;
            if (!mi.useMeas || mi.el < elMask) continue;
            // code noise: DLL expression for the mean discriminator over Tcmd (inflated by 1.5, as in the
            // L5 and GAGAN receivers), scaled by the discriminator gain of the signal
            const double sigDll = 1.5 * lamC * (mi.discScale / 0.5) * std::sqrt(0.5 / (4.0 * std::pow(10.0, mi.cn0 / 10) * Tcmd));
            const double R = std::max(mi.sigFloor * mi.sigFloor, sigDll * sigDll);
            const double z = corrRho(mi, gi, mi.tTxRep - mi.discScale * mi.disc / CHIP_RATE);
            const double isbH = (mi.sys == 1) ? 1.0 : 0.0;
            const double h = gi.r + x[9] + isbH * x[12];
            double H[VNX] = {}; H[0] = -gi.u[0]; H[1] = -gi.u[1]; H[2] = -gi.u[2]; H[9] = 1; H[12] = isbH;
            double S = 0;
            if (scalarUpdate(H, z - h, R, 5.0, S)) { mi.accepted = true; ++nUsed; nisSum += (z - h) * (z - h) / S; ++nisN; }
            mi.resid = z - h;
            if (!mi.hasRate) continue;
            const double zr = -LAMBDA_L1 * mi.doppler + C_LIGHT * gi.clkRate;
            const double hr = gi.u[0] * (gi.vel[0] - x[3]) + gi.u[1] * (gi.vel[1] - x[4]) + gi.u[2] * (gi.vel[2] - x[5]) + x[10] + x[11];
            double Hr[VNX] = {}; Hr[3] = -gi.u[0]; Hr[4] = -gi.u[1]; Hr[5] = -gi.u[2]; Hr[10] = 1; Hr[11] = 1;
            double Sr = 0;
            scalarUpdate(Hr, zr - hr, 0.1 * 0.1, 5.0, Sr);
            mi.residRate = zr - hr;
        }
        if (nisN > 0) nisAvg = 0.98 * nisAvg + 0.02 * (nisSum / nisN);
        for (size_t i = 0; i < m.size(); ++i) {
            VtMeas& mi = m[i]; Geo& gi = g[i];
            const double dv[3] = {gi.sv[0] - x[0], gi.sv[1] - x[1], gi.sv[2] - x[2]};
            const double r = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            const double rhoHat = r + x[9] + (mi.sys == 1 ? x[12] : 0.0);
            const double rhoRep = corrRho(mi, gi, mi.tTxRep);
            const double rateHat = gi.u[0] * (gi.vel[0] - x[3]) + gi.u[1] * (gi.vel[1] - x[4]) + gi.u[2] * (gi.vel[2] - x[5]) + x[10];
            const double eChips = (rhoHat - rhoRep) / lamC;
            mi.codeFreqCmd = CHIP_RATE * (1.0 - (rateHat - C_LIGHT * gi.clkRate) / C_LIGHT) - eChips / Tcmd;
            mi.dopplerCmd = -(rateHat + x[11] - C_LIGHT * gi.clkRate) / LAMBDA_L1;
        }
    }

    PvtSol solution() const {
        PvtSol s; s.ok = running;
        for (int k = 0; k < 3; ++k) s.x[k] = x[k];
        s.b = x[9]; s.isb = x[12]; s.hasIsb = true; s.nG = nUsed;
        s.geo = l1::ecef2geo(x.data());
        s.pdop = std::sqrt(P[0][0] + P[1][1] + P[2][2]);            // here: 1-sigma position (m)
        return s;
    }

private:
    bool scalarUpdate(const double* H, double nu, double R, double gate, double& S) {
        double PH[VNX];
        for (int i = 0; i < VNX; ++i) { double s = 0; for (int j = 0; j < VNX; ++j) s += P[i][j] * H[j]; PH[i] = s; }
        S = R; for (int i = 0; i < VNX; ++i) S += H[i] * PH[i];
        if (nu * nu > gate * gate * S) return false;
        double K[VNX]; for (int i = 0; i < VNX; ++i) K[i] = PH[i] / S;
        for (int i = 0; i < VNX; ++i) x[i] += K[i] * nu;
        VMat A{};
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) A[i][j] = (i == j ? 1.0 : 0.0) - K[i] * H[j];
        VMat AP{}, Pn{};
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) { double s = 0; for (int k = 0; k < VNX; ++k) s += A[i][k] * P[k][j]; AP[i][j] = s; }
        for (int i = 0; i < VNX; ++i) for (int j = 0; j < VNX; ++j) { double s = 0; for (int k = 0; k < VNX; ++k) s += AP[i][k] * A[j][k]; Pn[i][j] = s + K[i] * R * K[j]; }
        P = Pn;
        return true;
    }
};

}  // namespace navic
