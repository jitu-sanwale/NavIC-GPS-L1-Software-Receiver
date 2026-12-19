// lnav.hpp - GPS L1 C/A legacy navigation message (LNAV), ported from the CU Boulder SoftGNSS
// MATLAB receiver (CU BOLDER/GPS_L1CA):
//   navPartyChk.m  -> lnav_parity(): parity of one 30-bit word with D29*, D30* (+-1 arithmetic)
//   checkPhase.m   -> data bits d1..d24 inverted when D30* = 1
//   ephemeris.m    -> lnav_subframe(): subframes 1, 2, 3 (same bit positions and scale factors)
//   NAVdecoding.m  -> preamble 10001011 search with parity of TLM and HOW; here in a streaming
//                     form (channel.hpp) instead of the one-shot 1500-bit block of the MATLAB code
// Additions to the MATLAB decoder:
//   * subframe 4 page 18 (SV ID 56): Klobuchar ionosphere and GPS-UTC parameters (ephemeris.m
//     skips subframes 4 and 5);
//   * week number: ephemeris.m adds 1024 (first rollover); the 10-bit week is resolved here
//     against the second rollover (April 2019), i.e. week = 10-bit + 2048;
//   * an ephemeris is committed only as a consistent set (IODC low 8 bits = IODE of subframes 2
//     and 3), so an update never mixes old and new data.
#pragma once
#include "common.hpp"
#include <cstring>

namespace l1 {

struct LnavEphemeris {
    bool got1 = false, got2 = false, got3 = false;
    int prn = 0, week = 0, ura = 0, health = 0, iodc = -1, iode2 = -1, iode3 = -1;
    double tgd = 0, toc = 0, af0 = 0, af1 = 0, af2 = 0;
    double crs = 0, deltan = 0, m0 = 0, cuc = 0, ecc = 0, cus = 0, sqrta = 0, toe = 0;
    double cic = 0, omega0 = 0, cis = 0, i0 = 0, crc = 0, w = 0, omegadot = 0, idot = 0;
    bool complete() const { return got1 && got2 && got3 && iode2 == iode3 && (iodc & 0xFF) == iode2; }
    bool plausible() const { return complete() && sqrta > 5000 && sqrta < 5300 && ecc < 0.05; }
    int iode() const { return iode2; }
};

struct LnavIono { bool valid = false; double alpha[4] = {0, 0, 0, 0}, beta[4] = {0, 0, 0, 0}; };
struct LnavUtc { bool valid = false; double a0 = 0, a1 = 0, tot = 0; int wnt = 0, dtls = 18; };

// ---- navPartyChk.m: ndat[0] = D29*, ndat[1] = D30*, ndat[2..25] = d1..d24 (as transmitted),
// ndat[26..31] = D25..D30; values +-1. Returns -D30* if the parity is correct (the polarity of the
// data bits: +1 data as received, -1 data inverted), 0 if the parity fails.
inline int lnav_parity(const int* in) {
    int nd[32];
    std::memcpy(nd, in, sizeof nd);
    if (nd[1] != 1) for (int i = 2; i < 26; ++i) nd[i] = -nd[i];
    auto P = [&](std::initializer_list<int> idx) { int p = 1; for (int i : idx) p *= nd[i - 1]; return p; };
    int par[6];
    par[0] = P({1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22, 25});
    par[1] = P({2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23, 26});
    par[2] = P({1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24});
    par[3] = P({2, 4, 6, 7, 8, 10, 11, 15, 16, 17, 18, 19, 22, 23, 25});
    par[4] = P({2, 3, 5, 7, 8, 9, 11, 12, 16, 17, 18, 19, 20, 23, 24, 26});
    par[5] = P({1, 5, 7, 8, 10, 11, 12, 13, 15, 17, 21, 24, 25, 26});
    for (int k = 0; k < 6; ++k) if (par[k] != nd[26 + k]) return 0;
    return -nd[1];
}

// field helpers on a 300-bit subframe of 0/1 data bits (polarity corrected); 1-based inclusive
// positions as in ephemeris.m
inline double lu(const uint8_t* d, int a, int b) { double v = 0; for (int i = a; i <= b; ++i) v = 2 * v + d[i - 1]; return v; }
inline double ls(const uint8_t* d, int a, int b) { double v = lu(d, a, b); if (d[a - 1]) v -= std::ldexp(1.0, b - a + 1); return v; }
// two pieces concatenated (e.g. [subframe(107:114) subframe(121:144)])
inline double lu2(const uint8_t* d, int a1, int b1, int a2, int b2) { return lu(d, a1, b1) * std::ldexp(1.0, b2 - a2 + 1) + lu(d, a2, b2); }
inline double ls2(const uint8_t* d, int a1, int b1, int a2, int b2) {
    double v = lu2(d, a1, b1, a2, b2);
    if (d[a1 - 1]) v -= std::ldexp(1.0, (b1 - a1 + 1) + (b2 - a2 + 1));
    return v;
}

struct LnavSubframe { bool ok = false; int id = 0; int page = 0; double tow = 0; };   // tow: time of this subframe's start

// one subframe (300 data bits, 0/1, polarity corrected; parity bits present but not used here)
inline LnavSubframe lnav_subframe(const uint8_t* s, LnavEphemeris& e, LnavIono& io, LnavUtc& utc) {
    LnavSubframe r;
    const double gpsPi = PI;
    r.id = int(lu(s, 50, 52));
    r.tow = lu(s, 31, 47) * 6.0 - 6.0;          // HOW TOW count = time of the next subframe start
    switch (r.id) {
    case 1:
        e.week = int(lu(s, 61, 70)) + 2048;      // ephemeris.m: + 1024 (before the 2019 rollover)
        e.ura = int(lu(s, 73, 76));
        e.health = int(lu(s, 77, 82));
        e.tgd = ls(s, 197, 204) * std::ldexp(1.0, -31);
        e.iodc = int(lu2(s, 83, 84, 211, 218));
        e.toc = lu(s, 219, 234) * 16.0;
        e.af2 = ls(s, 241, 248) * std::ldexp(1.0, -55);
        e.af1 = ls(s, 249, 264) * std::ldexp(1.0, -43);
        e.af0 = ls(s, 271, 292) * std::ldexp(1.0, -31);
        e.got1 = true;
        break;
    case 2:
        e.iode2 = int(lu(s, 61, 68));
        e.crs = ls(s, 69, 84) * std::ldexp(1.0, -5);
        e.deltan = ls(s, 91, 106) * std::ldexp(1.0, -43) * gpsPi;
        e.m0 = ls2(s, 107, 114, 121, 144) * std::ldexp(1.0, -31) * gpsPi;
        e.cuc = ls(s, 151, 166) * std::ldexp(1.0, -29);
        e.ecc = lu2(s, 167, 174, 181, 204) * std::ldexp(1.0, -33);
        e.cus = ls(s, 211, 226) * std::ldexp(1.0, -29);
        e.sqrta = lu2(s, 227, 234, 241, 264) * std::ldexp(1.0, -19);
        e.toe = lu(s, 271, 286) * 16.0;
        e.got2 = true;
        break;
    case 3:
        e.cic = ls(s, 61, 76) * std::ldexp(1.0, -29);
        e.omega0 = ls2(s, 77, 84, 91, 114) * std::ldexp(1.0, -31) * gpsPi;
        e.cis = ls(s, 121, 136) * std::ldexp(1.0, -29);
        e.i0 = ls2(s, 137, 144, 151, 174) * std::ldexp(1.0, -31) * gpsPi;
        e.crc = ls(s, 181, 196) * std::ldexp(1.0, -5);
        e.w = ls2(s, 197, 204, 211, 234) * std::ldexp(1.0, -31) * gpsPi;
        e.omegadot = ls(s, 241, 264) * std::ldexp(1.0, -43) * gpsPi;
        e.iode3 = int(lu(s, 271, 278));
        e.idot = ls(s, 279, 292) * std::ldexp(1.0, -43) * gpsPi;
        e.got3 = true;
        break;
    case 4: {
        r.page = int(lu(s, 63, 68));             // SV ID of the page (56 = page 18)
        if (r.page == 56) {
            io.alpha[0] = ls(s, 69, 76) * std::ldexp(1.0, -30);
            io.alpha[1] = ls(s, 77, 84) * std::ldexp(1.0, -27);
            io.alpha[2] = ls(s, 91, 98) * std::ldexp(1.0, -24);
            io.alpha[3] = ls(s, 99, 106) * std::ldexp(1.0, -24);
            io.beta[0] = ls(s, 107, 114) * std::ldexp(1.0, 11);
            io.beta[1] = ls(s, 121, 128) * std::ldexp(1.0, 14);
            io.beta[2] = ls(s, 129, 136) * std::ldexp(1.0, 16);
            io.beta[3] = ls(s, 137, 144) * std::ldexp(1.0, 16);
            io.valid = true;
            utc.a1 = ls(s, 151, 174) * std::ldexp(1.0, -50);
            utc.a0 = ls2(s, 181, 204, 211, 218) * std::ldexp(1.0, -30);
            utc.tot = lu(s, 219, 226) * 4096.0;
            utc.wnt = int(lu(s, 227, 234));
            utc.dtls = int(ls(s, 241, 248));
            utc.valid = true;
        }
        break;
    }
    case 5: r.page = int(lu(s, 63, 68)); break;
    default: return r;                           // not a valid subframe ID
    }
    r.ok = true;
    return r;
}

// ---- satellite position, velocity and clock (IS-GPS-200 Table 20-IV; satpos.m)
struct SatState {
    double pos[3] = {0, 0, 0}, vel[3] = {0, 0, 0};
    double clk = 0;        // satellite clock correction incl. relativistic term minus TGD (L1 C/A user), s
    double clkRate = 0;    // s/s
};

// t: GPS time of transmission (corrected for the satellite clock), s of week
inline SatState sat_state(const LnavEphemeris& e, double t) {
    SatState s;
    const double A = e.sqrta * e.sqrta;
    const double n = std::sqrt(MU / (A * A * A)) + e.deltan;
    const double tk = wrap_week(t - e.toe);
    const double M = std::fmod(e.m0 + n * tk + 2 * TWO_PI, TWO_PI);
    double E = M;
    for (int i = 0; i < 12; ++i) { const double En = M + e.ecc * std::sin(E); if (std::fabs(En - E) < 1e-13) { E = En; break; } E = En; }
    const double cE = std::cos(E), sE = std::sin(E);
    const double c1 = 1 - e.ecc * cE, Edot = n / c1, c2 = std::sqrt(1 - e.ecc * e.ecc);
    const double v = std::atan2(c2 * sE / c1, (cE - e.ecc) / c1), vdot = Edot * c2 / c1;
    const double phi = v + e.w, c2p = std::cos(2 * phi), s2p = std::sin(2 * phi);
    const double u = phi + e.cus * s2p + e.cuc * c2p;
    const double r = A * c1 + e.crs * s2p + e.crc * c2p;
    const double i = e.i0 + e.cis * s2p + e.cic * c2p + e.idot * tk;
    const double udot = vdot * (1 + 2 * (e.cus * c2p - e.cuc * s2p));
    const double rdot = A * e.ecc * Edot * sE + 2 * vdot * (e.crs * c2p - e.crc * s2p);
    const double idot = e.idot + 2 * vdot * (e.cis * c2p - e.cic * s2p);
    const double x = r * std::cos(u), y = r * std::sin(u);
    const double xd = rdot * std::cos(u) - udot * y, yd = rdot * std::sin(u) + udot * x;
    const double Od = e.omegadot - OMEGA_E;
    const double O = e.omega0 + Od * tk - OMEGA_E * e.toe;
    const double cO = std::cos(O), sO = std::sin(O), ci = std::cos(i), si = std::sin(i);
    s.pos[0] = x * cO - y * ci * sO;
    s.pos[1] = x * sO + y * ci * cO;
    s.pos[2] = y * si;
    s.vel[0] = xd * cO - Od * x * sO - yd * ci * sO + idot * y * si * sO - Od * y * ci * cO;
    s.vel[1] = xd * sO + Od * x * cO + yd * ci * cO - idot * y * si * cO - Od * y * ci * sO;
    s.vel[2] = yd * si + idot * y * ci;
    const double tkc = wrap_week(t - e.toc);
    s.clk = e.af0 + e.af1 * tkc + e.af2 * tkc * tkc + F_REL * e.ecc * e.sqrta * sE - e.tgd;
    s.clkRate = e.af1 + 2 * e.af2 * tkc + F_REL * e.ecc * e.sqrta * cE * Edot;
    return s;
}

inline double sat_clock(const LnavEphemeris& e, double t) {
    const double tkc = wrap_week(t - e.toc);
    return e.af0 + e.af1 * tkc + e.af2 * tkc * tkc - e.tgd;
}

}  // namespace l1
