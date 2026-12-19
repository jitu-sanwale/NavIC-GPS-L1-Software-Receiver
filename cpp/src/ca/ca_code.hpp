// ca_code.hpp - GPS L1 C/A and SBAS L1 ranging codes (Gold codes, IS-GPS-200 3.3.2.3 and RTCA
// DO-229D Appendix A, Table A-1): C/A(t) = G1(t) xor G2(t - delay), with the G2 delays of
// generateCAcode.m (CU Boulder SoftGNSS) for PRN 1-32 and the DO-229D delays for PRN 120-158.
// Chips are returned as +-1 floats (logic 0 -> +1, logic 1 -> -1).
#pragma once
#include "common.hpp"
#include <array>

namespace l1 {

inline int g2_delay(int prn) {
    static const int gps[32] = {5, 6, 7, 8, 17, 18, 139, 140, 141, 251, 252, 254, 255, 256, 257, 258,
                                469, 470, 471, 472, 473, 474, 509, 512, 513, 514, 515, 516, 859, 860, 861, 862};
    static const int sbas[39] = {145, 175, 52, 21, 237, 235, 886, 657, 634, 762, 355, 1012, 176, 603, 130, 359, 595, 68,
                                 386, 797, 456, 499, 883, 307, 127, 211, 121, 118, 163, 628, 853, 484, 289, 811, 202,
                                 1021, 463, 568, 904};
    if (prn >= 1 && prn <= 32) return gps[prn - 1];
    if (prn >= 120 && prn <= 158) return sbas[prn - 120];
    return -1;
}

inline std::array<float, CODE_LEN> ca_code(int prn) {
    std::array<uint8_t, CODE_LEN> g1{}, g2{};
    int r1[10], r2[10];
    for (int i = 0; i < 10; ++i) { r1[i] = 1; r2[i] = 1; }
    for (int i = 0; i < CODE_LEN; ++i) {
        g1[i] = uint8_t(r1[9]); g2[i] = uint8_t(r2[9]);
        const int f1 = r1[2] ^ r1[9];
        const int f2 = r2[1] ^ r2[2] ^ r2[5] ^ r2[7] ^ r2[8] ^ r2[9];
        for (int k = 9; k > 0; --k) { r1[k] = r1[k - 1]; r2[k] = r2[k - 1]; }
        r1[0] = f1; r2[0] = f2;
    }
    const int d = g2_delay(prn);
    std::array<float, CODE_LEN> c{};
    for (int i = 0; i < CODE_LEN; ++i) {
        const int b = g1[i] ^ g2[(i - d + CODE_LEN) % CODE_LEN];
        c[i] = b ? -1.0f : 1.0f;
    }
    return c;
}

// first 10 chips in octal (IS-GPS-200 Table 3-Ia check: PRN 1 -> 1440)
inline int first10_octal(int prn) {
    const auto c = ca_code(prn);
    int v = 0;
    for (int i = 0; i < 10; ++i) v = 2 * v + (c[i] < 0 ? 1 : 0);
    return v;
}

}  // namespace l1
