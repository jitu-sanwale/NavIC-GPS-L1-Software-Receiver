// l1_codes.hpp - NavIC L1 SPS (IZ4 primary, Z4 overlay) and GPS L1C (Weil primary, LFSR overlay)
// ranging codes. Chips are returned as uint8 0/1 (BPSK value 1 - 2 chip). Verified against the
// Python generators (themselves verified against ICD Tables 7-9) by the self-test.
#pragma once
#include "common.hpp"
#include "l1_tables.hpp"
#include <array>
#include <vector>

namespace navic {

enum class L1Sys { NAVIC = 0, GPS = 1 };

inline int bit(uint64_t r, int i) { return int((r >> i) & 1u); }

// ICD section 4.1: two 55-tap registers R0, R1 and the 5-tap cycling register C
inline std::vector<uint8_t> navic_l1_primary(const Iz4Init& ini) {
    std::vector<uint8_t> out(L1_CODE_LEN);
    uint64_t r0 = ini.r0, r1 = ini.r1;
    unsigned c = ini.c;
    for (int t = 0; t < L1_CODE_LEN; ++t) {
        out[size_t(t)] = uint8_t((c & 1u) ^ unsigned(bit(r1, 0)));
        const int a50 = bit(r0, 50), a45 = bit(r0, 45), a40 = bit(r0, 40), a35 = bit(r0, 35), a30 = bit(r0, 30),
                  a25 = bit(r0, 25), a20 = bit(r0, 20), a15 = bit(r0, 15), a10 = bit(r0, 10), a5 = bit(r0, 5), a0 = bit(r0, 0);
        const int fb0 = a50 ^ a45 ^ a40 ^ a20 ^ a10 ^ a5 ^ a0;                        // eq. 13
        const int s2a = (a50 ^ a45 ^ a40) & (a20 ^ a10 ^ a5 ^ a0);                     // eq. 14
        const int s2b = ((a50 ^ a45) & a40) ^ ((a20 ^ a10) & (a5 ^ a0));              // eq. 15
        const int s2c = (a50 & a45) ^ (a20 & a10) ^ (a5 & a0);                         // eq. 16
        const int r1a = (s2a ^ s2b ^ s2c) ^ a40 ^ a35 ^ a30 ^ a25 ^ a15 ^ a0;          // eq. 17-18
        const int r1b = bit(r1, 50) ^ bit(r1, 45) ^ bit(r1, 40) ^ bit(r1, 20) ^ bit(r1, 10) ^ bit(r1, 5) ^ bit(r1, 0);
        r0 = (r0 >> 1) | (uint64_t(fb0) << 54);
        r1 = (r1 >> 1) | (uint64_t(r1a ^ r1b) << 54);                                   // eq. 20
        c = (c >> 1) | ((c & 1u) << 4);                                                 // C(0) -> C(4)
    }
    return out;
}

// ICD section 4.2: two 10-tap registers, output R1(0), 1800 chips
inline std::vector<uint8_t> navic_l1_overlay(const OvlInit& ini) {
    std::vector<uint8_t> out(L1_OVL_LEN);
    uint64_t r0 = ini.r0, r1 = ini.r1;
    for (int t = 0; t < L1_OVL_LEN; ++t) {
        out[size_t(t)] = uint8_t(bit(r1, 0));
        const int a6 = bit(r0, 6), a5 = bit(r0, 5), a3 = bit(r0, 3), a2 = bit(r0, 2), a1 = bit(r0, 1), a0 = bit(r0, 0);
        const int fb0 = a5 ^ a2 ^ a1 ^ a0;                                              // eq. 21
        const int s2 = ((a5 ^ a2) & (a1 ^ a0)) ^ ((a5 & a2) ^ (a1 & a0));               // eq. 22-24
        const int r1a = s2 ^ a6 ^ a3 ^ a2 ^ a0;                                         // eq. 25
        const int r1b = bit(r1, 5) ^ bit(r1, 2) ^ bit(r1, 1) ^ bit(r1, 0);              // eq. 26
        r0 = (r0 >> 1) | (uint64_t(fb0) << 9);
        r1 = (r1 >> 1) | (uint64_t(r1a ^ r1b) << 9);
    }
    return out;
}

// IS-GPS-800: Legendre sequence of length 10223, Weil code W(t) = L(t) xor L(t + w), 7-chip pad
// 0110100 inserted at index p (1-based)
inline std::vector<uint8_t> gps_l1c_primary(int w, int p) {
    constexpr int N = 10223;
    static std::vector<uint8_t> leg;
    if (leg.empty()) {
        leg.assign(N, 0);
        for (long i = 0; i < N; ++i) leg[size_t((i * i) % N)] = 1;
        leg[0] = 0;
    }
    std::vector<uint8_t> W(N);
    for (int t = 0; t < N; ++t) W[size_t(t)] = leg[size_t(t)] ^ leg[size_t((t + w) % N)];
    static const uint8_t pad[7] = {0, 1, 1, 0, 1, 0, 0};
    std::vector<uint8_t> out;
    out.reserve(L1_CODE_LEN);
    out.insert(out.end(), W.begin(), W.begin() + (p - 1));
    out.insert(out.end(), pad, pad + 7);
    out.insert(out.end(), W.begin() + (p - 1), W.end());
    return out;
}

inline std::vector<uint8_t> gps_l1c_overlay(int prn) {
    // 12-bit words, MSB first: coefficients = first 11 bits, state = bits 2..12 (FGI-GSRx convention)
    int coef[11], st[11];
    const unsigned poly = GPS_L1C_OVERLAY_POLY[prn - 1], init = GPS_L1C_OVERLAY_INIT[prn - 1];
    for (int i = 0; i < 11; ++i) { coef[i] = (poly >> (11 - i)) & 1; st[i] = (init >> (10 - i)) & 1; }
    std::vector<uint8_t> out(L1_OVL_LEN);
    for (int t = 0; t < L1_OVL_LEN; ++t) {
        out[size_t(t)] = uint8_t(st[0]);
        int fb = 0;
        for (int i = 0; i < 11; ++i) fb ^= coef[i] & st[i];
        for (int i = 0; i < 10; ++i) st[i] = st[i + 1];
        st[10] = fb;
    }
    return out;
}

struct L1Codes { std::vector<uint8_t> pilot, data, overlay; };

// NavIC PRN 1..64, GPS PRN 1..63
inline L1Codes l1_codes(L1Sys sys, int prn) {
    L1Codes c;
    if (sys == L1Sys::NAVIC) {
        c.pilot = navic_l1_primary(NAVIC_L1_PILOT_INIT[prn - 1]);
        c.data = navic_l1_primary(NAVIC_L1_DATA_INIT[prn - 1]);
        c.overlay = navic_l1_overlay(NAVIC_L1_OVERLAY_INIT[prn - 1]);
    } else {
        c.pilot = gps_l1c_primary(GPS_L1C_PILOT_WEIL[prn - 1][0], GPS_L1C_PILOT_WEIL[prn - 1][1]);
        c.data = gps_l1c_primary(GPS_L1C_DATA_WEIL[prn - 1][0], GPS_L1C_DATA_WEIL[prn - 1][1]);
        c.overlay = gps_l1c_overlay(prn);
    }
    return c;
}

}  // namespace navic
