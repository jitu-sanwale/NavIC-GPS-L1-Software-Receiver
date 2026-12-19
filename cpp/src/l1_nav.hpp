// l1_nav.hpp - navigation-frame decoding for NavIC L1 SPS (ICD v1.0 sec. 5-6, App. A-B) and
// GPS L1C CNAV-2 (IS-GPS-800; field layout as FGI-GSRx gpsl1cDecodeEphemeris.m). Ported from the
// Python reference python/navic_l1/navdata.py, which decoded sky frames (CRC-24Q and LDPC syndrome
// zero on every NavIC frame of 2026-12-15).
//
// Frame (1800 soft symbols, + = bit 0, aligned with the pilot overlay: overlay chip 0 = symbol 1):
//   SF1 52: TOI, systematic BCH (NavIC: 9 TOI bits then o[k+9] = xor of o[k + {0,1,2,3,4,5,7,8}];
//           GPS: BCH(51,8) octal 763 + MSB), decoded by maximum likelihood over all 512 words
//   SF2+SF3 1748: block de-interleave (deint[i*46 + j] = rx[i + 38 j]), LDPC rate 1/2 with
//           normalized min-sum: SF2 1200 -> 600 bits (576 + CRC-24Q), SF3 548 -> 274 (250 + CRC)
#pragma once
#include "common.hpp"
#include "l1_codes.hpp"
#include "l1_ldpc_tables.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <string>
#include <vector>

namespace navic {

inline bool crc24q_ok(const uint8_t* bits, int n) {          // data followed by 24 parity bits
    uint32_t reg = 0;
    for (int i = 0; i < n; ++i) {
        reg = (reg << 1) | bits[i];
        if (reg & (1u << 24)) reg ^= 0x1864CFBu;
    }
    return (reg & 0xFFFFFFu) == 0;
}

class LdpcCode {
public:
    LdpcCode(const uint16_t (*edges)[2], int E, int m, int n) : m_(m), n_(n), row_(size_t(E)), col_(size_t(E)), rs_(size_t(m) + 1, 0) {
        for (int e = 0; e < E; ++e) { row_[size_t(e)] = edges[e][0]; col_[size_t(e)] = edges[e][1]; ++rs_[size_t(edges[e][0]) + 1]; }
        for (int r = 0; r < m; ++r) rs_[size_t(r) + 1] += rs_[size_t(r)];
    }
    int n() const { return n_; }
    // llr > 0: bit 0. Returns true if the syndrome is zero; bits: n hard decisions
    bool decode(const float* llr, std::vector<uint8_t>& bits, int iters = 50, float alpha = 0.75f) const {
        const size_t E = row_.size();
        std::vector<float> cv(E, 0.0f), total(static_cast<size_t>(n_)), vc(E);
        bits.assign(size_t(n_), 0);
        for (int it = 0; it <= iters; ++it) {
            for (int v = 0; v < n_; ++v) total[size_t(v)] = llr[v];
            for (size_t e = 0; e < E; ++e) total[col_[e]] += cv[e];
            for (int v = 0; v < n_; ++v) bits[size_t(v)] = total[size_t(v)] < 0 ? 1 : 0;
            bool ok = true;
            for (int r = 0; r < m_ && ok; ++r) {
                int s = 0;
                for (int e = rs_[size_t(r)]; e < rs_[size_t(r) + 1]; ++e) s ^= bits[col_[size_t(e)]];
                ok = (s == 0);
            }
            if (ok) return true;
            if (it == iters) break;
            for (size_t e = 0; e < E; ++e) vc[e] = total[col_[e]] - cv[e];
            for (int r = 0; r < m_; ++r) {
                const int a = rs_[size_t(r)], b = rs_[size_t(r) + 1];
                float m1 = 1e30f, m2 = 1e30f; int i1 = a, neg = 0;
                for (int e = a; e < b; ++e) {
                    const float g = std::fabs(vc[size_t(e)]);
                    if (vc[size_t(e)] < 0) neg ^= 1;
                    if (g < m1) { m2 = m1; m1 = g; i1 = e; } else if (g < m2) m2 = g;
                }
                for (int e = a; e < b; ++e) {
                    const int sgn = neg ^ (vc[size_t(e)] < 0 ? 1 : 0);
                    const float mag = alpha * (e == i1 ? m2 : m1);
                    cv[size_t(e)] = sgn ? -mag : mag;
                }
            }
        }
        return false;
    }
private:
    int m_, n_;
    std::vector<uint16_t> row_, col_;
    std::vector<int> rs_;
};

inline const LdpcCode& ldpc(L1Sys sys, int sf) {
    static const LdpcCode n2(NAVIC_H2_EDGES, NAVIC_H2_E, NAVIC_H2_M, NAVIC_H2_N), n3(NAVIC_H3_EDGES, NAVIC_H3_E, NAVIC_H3_M, NAVIC_H3_N);
    static const LdpcCode g2(GPS_H2_EDGES, GPS_H2_E, GPS_H2_M, GPS_H2_N), g3(GPS_H3_EDGES, GPS_H3_E, GPS_H3_M, GPS_H3_N);
    return sys == L1Sys::NAVIC ? (sf == 2 ? n2 : n3) : (sf == 2 ? g2 : g3);
}

// 512 TOI codewords (0/1), 52 symbols each
inline const std::vector<std::array<uint8_t, 52>>& toi_codebook(L1Sys sys) {
    static std::vector<std::array<uint8_t, 52>> cb[2];
    auto& c = cb[int(sys)];
    if (!c.empty()) return c;
    c.resize(512);
    for (int v = 0; v < 512; ++v) {
        std::array<uint8_t, 52>& o = c[size_t(v)];
        if (sys == L1Sys::NAVIC) {
            for (int i = 0; i < 9; ++i) o[size_t(i)] = uint8_t((v >> (8 - i)) & 1);
            static const int taps[8] = {0, 1, 2, 3, 4, 5, 7, 8};
            for (int k = 0; k < 43; ++k) { int fb = 0; for (int t : taps) fb ^= o[size_t(k + t)]; o[size_t(k + 9)] = uint8_t(fb); }
        } else {
            static const int g[8] = {1, 1, 1, 1, 1, 0, 0, 1};
            const int msb = (v >> 8) & 1;
            int st[8]; for (int i = 0; i < 8; ++i) st[i] = (v >> (7 - i)) & 1;
            o[0] = uint8_t(msb);
            for (int k = 0; k < 51; ++k) {
                o[size_t(k + 1)] = uint8_t(st[0] ^ msb);
                int fb = 0; for (int i = 0; i < 8; ++i) fb ^= g[i] & st[i];
                for (int i = 0; i < 7; ++i) st[i] = st[i + 1];
                st[7] = fb;
            }
        }
    }
    return c;
}

struct L1Eph {                       // CNAV-2-style ephemeris (both systems)
    bool valid = false;
    L1Sys sys = L1Sys::NAVIC; int prn = 0;
    int WN = 0, ITOW = 0, health = 0, IODEC = 0, URAI = 0, prnField = 0, alert = 0;
    double toec = 0, dA = 0, Adot = 0, dn0 = 0, dn0dot = 0, M0 = 0, e = 0, omega = 0, Omega0 = 0, OmegaDot = 0,
           i0 = 0, IDOT = 0, Cis = 0, Cic = 0, Crs = 0, Crc = 0, Cus = 0, Cuc = 0, af0 = 0, af1 = 0, af2 = 0,
           TGD = 0, ISC1 = 0, ISC2 = 0, Aref = 0;
    int rsf = 1;                     // NavIC reference signal flag (ICD App. C)
};

// NavIC time offset to GPS time (SF3 message type 17, ICD Table 19, App. F.2):
//   t_GPS = t_NavIC - (A0 + A1 (t - tug + 604800 (WN - WNug)))
struct L1TimeOffset {
    bool valid = false;
    int iodt = 0, WNug = 0;
    double tug = 0, A0 = 0, A1 = 0;
    double delta(double t, int wn) const { return A0 + A1 * (t - tug + 604800.0 * (wn - WNug)); }   // s
};

struct L1Frame {
    int toi = -1; double toiCorr = 0;
    bool sf2ok = false, sf3ok = false;
    int msgId = -1;
    L1Eph eph;
    std::vector<uint8_t> sf2, sf3;
    bool nullData = false;           // all-zero frame (GPS L1C currently broadcasts no CNAV-2 content)
    L1TimeOffset gpsOffset;          // from message type 17 (NavIC only)
    double frameTow() const { return eph.ITOW * 7200.0 + 18.0 * (toi - 1); }   // TOW at the frame start
};

namespace detail {
inline uint64_t u(const std::vector<uint8_t>& b, int a, int e) { uint64_t v = 0; for (int i = a; i <= e; ++i) v = (v << 1) | b[size_t(i - 1)]; return v; }
inline int64_t s(const std::vector<uint8_t>& b, int a, int e) {
    const uint64_t v = u(b, a, e); const int n = e - a + 1;
    return (v >> (n - 1)) ? int64_t(v) - (int64_t(1) << n) : int64_t(v);
}
}

inline L1Frame decode_frame(L1Sys sys, int prn, const float* sym) {
    using detail::s; using detail::u;
    L1Frame f;
    // SF1: TOI
    const auto& cb = toi_codebook(sys);
    double norm = 0; for (int i = 0; i < 52; ++i) norm += std::fabs(sym[i]);
    double best = 0; int bk = 0;
    for (int k = 0; k < 512; ++k) {
        double c = 0;
        for (int i = 0; i < 52; ++i) c += (cb[size_t(k)][size_t(i)] ? -sym[i] : sym[i]);
        if (std::fabs(c) > std::fabs(best)) { best = c; bk = k; }
    }
    f.toi = bk; f.toiCorr = norm > 0 ? best / norm : 0;
    // SF2 + SF3: de-interleave and LDPC
    float nav[1748];
    for (int i = 0; i < 38; ++i) for (int j = 0; j < 46; ++j) nav[i * 46 + j] = sym[52 + i + 38 * j];
    std::vector<uint8_t> b2, b3;
    f.sf2ok = ldpc(sys, 2).decode(nav, b2) && crc24q_ok(b2.data(), 600);
    f.sf3ok = ldpc(sys, 3).decode(nav + 1200, b3) && crc24q_ok(b3.data(), 274);
    f.sf2.assign(b2.begin(), b2.begin() + 600); f.sf3.assign(b3.begin(), b3.begin() + 274);
    if (f.sf3ok) f.msgId = int(u(f.sf3, 1, 6));
    if (sys == L1Sys::NAVIC && f.sf3ok && f.msgId == 17 && u(f.sf3, 7, 7) == 0) {    // ICD Table 19
        const int a[3] = {138, 171, 204};               // GNSS ID slots: ID (3), valid (1), A0 (16), A1 (13)
        for (int k = 0; k < 3; ++k) {
            if (u(f.sf3, a[k], a[k] + 2) != 0 || u(f.sf3, a[k] + 3, a[k] + 3) != 1) continue;   // GNSS ID 0 = GPS, valid
            L1TimeOffset& o = f.gpsOffset;
            o.valid = true; o.iodt = int(u(f.sf3, 8, 10)); o.tug = u(f.sf3, 11, 18) * 3600.0; o.WNug = int(u(f.sf3, 19, 31));
            o.A0 = s(f.sf3, a[k] + 4, a[k] + 19) * std::ldexp(1.0, -35);
            o.A1 = s(f.sf3, a[k] + 20, a[k] + 32) * std::ldexp(1.0, -51);
            break;
        }
    }
    f.nullData = f.toi == 0 && std::all_of(f.sf2.begin(), f.sf2.end(), [](uint8_t x) { return x == 0; });
    if (!f.sf2ok || f.nullData) return f;
    const std::vector<uint8_t>& b = f.sf2;
    L1Eph& e = f.eph;
    e.sys = sys; e.prn = prn; e.WN = int(u(b, 1, 13)); e.ITOW = int(u(b, 14, 21));
    if (sys == L1Sys::NAVIC) {                 // ICD Table 13
        e.alert = int(u(b, 22, 22)); e.health = int(u(b, 23, 23)); e.IODEC = int(u(b, 24, 27)); e.URAI = int(s(b, 28, 32));
        e.toec = u(b, 33, 43) * 300.0; e.dA = s(b, 44, 69) * std::ldexp(1.0, -9); e.Adot = s(b, 70, 95) * std::ldexp(1.0, -21);
        e.dn0 = s(b, 96, 114) * std::ldexp(1.0, -44) * PI; e.dn0dot = s(b, 115, 137) * std::ldexp(1.0, -57) * PI;
        e.M0 = s(b, 138, 170) * std::ldexp(1.0, -32) * PI; e.e = u(b, 171, 203) * std::ldexp(1.0, -34);
        e.omega = s(b, 204, 236) * std::ldexp(1.0, -32) * PI; e.Omega0 = s(b, 237, 269) * std::ldexp(1.0, -32) * PI;
        e.OmegaDot = s(b, 270, 294) * std::ldexp(1.0, -44) * PI; e.i0 = s(b, 295, 327) * std::ldexp(1.0, -32) * PI;
        e.IDOT = s(b, 328, 342) * std::ldexp(1.0, -44) * PI;
        e.Cis = s(b, 343, 358) * std::ldexp(1.0, -30); e.Cic = s(b, 359, 374) * std::ldexp(1.0, -30);
        e.Crs = s(b, 375, 398) * std::ldexp(1.0, -8); e.Crc = s(b, 399, 422) * std::ldexp(1.0, -8);
        e.Cus = s(b, 423, 443) * std::ldexp(1.0, -30); e.Cuc = s(b, 444, 464) * std::ldexp(1.0, -30);
        e.af0 = s(b, 465, 493) * std::ldexp(1.0, -35); e.af1 = s(b, 494, 515) * std::ldexp(1.0, -50); e.af2 = s(b, 516, 530) * std::ldexp(1.0, -66);
        e.TGD = s(b, 531, 542) * std::ldexp(1.0, -35); e.ISC1 = s(b, 543, 554) * std::ldexp(1.0, -35); e.ISC2 = s(b, 555, 566) * std::ldexp(1.0, -35);
        e.rsf = int(u(b, 567, 567)); e.prnField = int(u(b, 571, 576)); e.Aref = 42164200.0;
    } else {                                    // IS-GPS-800 CNAV-2 subframe 2
        e.health = int(u(b, 33, 33)); e.URAI = int(s(b, 34, 38)); e.toec = u(b, 39, 49) * 300.0;
        e.dA = s(b, 50, 75) * std::ldexp(1.0, -9); e.Adot = s(b, 76, 100) * std::ldexp(1.0, -21);
        e.dn0 = s(b, 101, 117) * std::ldexp(1.0, -44) * PI; e.dn0dot = s(b, 118, 140) * std::ldexp(1.0, -57) * PI;
        e.M0 = s(b, 141, 173) * std::ldexp(1.0, -32) * PI; e.e = u(b, 174, 206) * std::ldexp(1.0, -34);
        e.omega = s(b, 207, 239) * std::ldexp(1.0, -32) * PI; e.Omega0 = s(b, 240, 272) * std::ldexp(1.0, -32) * PI;
        e.i0 = s(b, 273, 305) * std::ldexp(1.0, -32) * PI;
        e.OmegaDot = -2.6e-9 * PI + s(b, 306, 322) * std::ldexp(1.0, -44) * PI; e.IDOT = s(b, 323, 337) * std::ldexp(1.0, -44) * PI;
        e.Cis = s(b, 338, 353) * std::ldexp(1.0, -30); e.Cic = s(b, 354, 369) * std::ldexp(1.0, -30);
        e.Crs = s(b, 370, 393) * std::ldexp(1.0, -8); e.Crc = s(b, 394, 417) * std::ldexp(1.0, -8);
        e.Cus = s(b, 418, 438) * std::ldexp(1.0, -30); e.Cuc = s(b, 439, 459) * std::ldexp(1.0, -30);
        e.af0 = s(b, 471, 496) * std::ldexp(1.0, -35); e.af1 = s(b, 497, 516) * std::ldexp(1.0, -48); e.af2 = s(b, 517, 526) * std::ldexp(1.0, -60);
        e.TGD = s(b, 527, 539) * std::ldexp(1.0, -35); e.ISC1 = s(b, 540, 552) * std::ldexp(1.0, -35); e.ISC2 = s(b, 553, 565) * std::ldexp(1.0, -35);
        e.prnField = prn; e.Aref = 26559710.0;
    }
    e.valid = true;
    return f;
}

// satellite ECEF position (m) and clock offset (s, incl. relativistic term, without group delays) at
// transmit time t (s of week) - ICD Appendix A / B (same form for GPS CNAV-2)
inline void l1_sat_state(const L1Eph& e, double t, double pos[3], double& clk) {
    const double tk = wrap_week(t - e.toec);
    const double A0 = e.Aref + e.dA, a = A0 + e.Adot * tk;
    const double n = std::sqrt(MU / (A0 * A0 * A0)) + e.dn0 + 0.5 * e.dn0dot * tk;
    const double M = e.M0 + n * tk;
    double E = M;
    for (int i = 0; i < 30; ++i) E = M + e.e * std::sin(E);
    const double v = std::atan2(std::sqrt(1 - e.e * e.e) * std::sin(E), std::cos(E) - e.e);
    const double phi = v + e.omega;
    const double u = phi + e.Cus * std::sin(2 * phi) + e.Cuc * std::cos(2 * phi);
    const double r = a * (1 - e.e * std::cos(E)) + e.Crs * std::sin(2 * phi) + e.Crc * std::cos(2 * phi);
    const double inc = e.i0 + e.Cis * std::sin(2 * phi) + e.Cic * std::cos(2 * phi) + e.IDOT * tk;
    const double xp = r * std::cos(u), yp = r * std::sin(u);
    const double Om = e.Omega0 + (e.OmegaDot - OMEGA_E) * tk - OMEGA_E * e.toec;
    pos[0] = xp * std::cos(Om) - yp * std::cos(inc) * std::sin(Om);
    pos[1] = xp * std::sin(Om) + yp * std::cos(inc) * std::cos(Om);
    pos[2] = yp * std::sin(inc);
    clk = e.af0 + e.af1 * tk + e.af2 * tk * tk + F_REL * e.e * std::sqrt(A0) * std::sin(E);
}

}  // namespace navic
