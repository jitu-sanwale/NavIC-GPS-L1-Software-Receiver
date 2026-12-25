// l1_correlator.hpp - carrier wipe-off and six BOC(1,1) correlators over a block of samples, with
// SIMD (NEON on the Raspberry Pi 5, SSE2 on x86-64, scalar otherwise). Adapted from l5_rx
// correlator.hpp (packed chip table, 4-lane carrier phasor, sign-bit XOR accumulation).
//
// Exact 1/8-chip table: a sine-phased BOC(1,1) replica at code position x is
//   code[floor(x) mod L] * (frac(x) < 1/2 ? +1 : -1).
// All correlator offsets are multiples of 1/8 chip (VE/VL -+1/2, E/L -+1/8, P 0), so for a sample at
// code phase tc every replica value depends only on H = floor(8 tc): one table look-up gives all six
// signs. Table bits (set = replica -1):
//   0 VE, 1 E, 2 P, 3 L, 4 VL  (pilot code)     5 DP (data code, prompt)
// The table is built for tc + 1 (one chip of margin for slightly negative code phases).
#pragma once
#include "common.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define L1_NEON 1
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#define L1_SSE2 1
#endif

namespace navic {

constexpr int L1_Q = 8;                 // table resolution: 1/8 chip
constexpr int L1_NCORR = 6;             // VE, E, P, L, VL (pilot), DP (data)
constexpr int L1_SEG = 1024;            // carrier phasor restarted from the exact phase every SEG samples
constexpr int L1_OFF8[5] = {-4, -1, 0, 1, 4};   // pilot offsets in 1/8 chip: -1/2, -1/8, 0, +1/8, +1/2
constexpr double L1_EL = 0.125;         // default early/late offset (chips)
inline int g_l1El8 = 1;                 // early/late offset in 1/8 chip (l1_rx --el, for the spacing test)

inline std::vector<uint8_t> pack_boc_l1(const std::vector<uint8_t>& pilot, const std::vector<uint8_t>& data) {
    const int L = int(pilot.size());
    const int nH = L1_Q * (L + 4);
    std::vector<uint8_t> t(size_t(nH), 0);
    auto rep_neg = [&](const std::vector<uint8_t>& c, int h8) {      // h8: position in 1/8 chip (tc + 1 frame)
        const int x8 = h8 - L1_Q;                                    // back to tc frame
        const int chip = ((x8 >= 0 ? x8 / L1_Q : -((-x8 + L1_Q - 1) / L1_Q)) % L + L) % L;
        const int sub = ((x8 % L1_Q) + L1_Q) % L1_Q;                 // 0..7 within the chip
        const int v = (1 - 2 * c[size_t(chip)]) * (sub < L1_Q / 2 ? 1 : -1);
        return v < 0;
    };
    for (int H = 0; H < nH; ++H) {
        uint8_t b = 0;
        const int off8[5] = {L1_OFF8[0], -g_l1El8, 0, g_l1El8, L1_OFF8[4]};
        for (int j = 0; j < 5; ++j) if (rep_neg(pilot, H + off8[j])) b |= uint8_t(1u << j);
        if (rep_neg(data, H)) b |= uint8_t(1u << 5);
        t[size_t(H)] = b;
    }
    return t;
}

// iq: n complex int8 samples; ph0: carrier phase at the first sample (cycles); dph: carrier phase
// increment per sample (cycles); code0: code phase (chips, tc + 1 frame) at the first sample;
// cstep: chips per sample; out: 12 floats (re, im of VE, E, P, L, VL, DP)
inline void correlate_l1(const int8_t* iq, int n, double ph0, double dph, double code0, double cstep,
                         const uint8_t* pack, float* out) {
    constexpr int nout = L1_NCORR;
    double acc[2 * nout] = {0};
    const double TWO_PI_ = 6.283185307179586;
    const double SC = double(L1_Q) * 4294967296.0;                    // fixed point: 2^32 per 1/8 chip
    const int64_t stepFx = int64_t(std::llround(cstep * SC));
    const double w1r = std::cos(-TWO_PI_ * dph), w1i = std::sin(-TWO_PI_ * dph);
    const double w4r = std::cos(-TWO_PI_ * dph * 4), w4i = std::sin(-TWO_PI_ * dph * 4);
    alignas(16) int32_t hb[4];
    for (int s0 = 0; s0 < n; s0 += L1_SEG) {
        const int m = std::min(L1_SEG, n - s0);
        const int m4 = m & ~3;
        const double zr0 = std::cos(-TWO_PI_ * (ph0 + dph * s0)), zi0 = std::sin(-TWO_PI_ * (ph0 + dph * s0));
        alignas(16) float lr[4], li[4];
        {
            double ar = zr0, ai = zi0;
            for (int k = 0; k < 4; ++k) { lr[k] = float(ar); li[k] = float(ai); const double t = ar * w1r - ai * w1i; ai = ar * w1i + ai * w1r; ar = t; }
        }
        int64_t p = int64_t(std::llround((code0 + cstep * s0) * SC));
        const int8_t* x = iq + 2 * s0;
        float seg[2 * nout] = {0};
#if defined(L1_NEON)
        float32x4_t zr = vld1q_f32(lr), zi = vld1q_f32(li);
        const float32x4_t wr = vdupq_n_f32(float(w4r)), wi = vdupq_n_f32(float(w4i));
        float32x4_t sr[nout], si[nout];
        for (int j = 0; j < nout; ++j) { sr[j] = vdupq_n_f32(0); si[j] = vdupq_n_f32(0); }
        for (int k = 0; k < m4; k += 4) {
            const int8x8_t b8 = vld1_s8(x + 2 * k);
            const int32x4_t w32 = vreinterpretq_s32_s16(vmovl_s8(b8));
            const float32x4_t xr = vcvtq_f32_s32(vshrq_n_s32(vshlq_n_s32(w32, 16), 16));
            const float32x4_t xi = vcvtq_f32_s32(vshrq_n_s32(w32, 16));
            const float32x4_t br = vmlsq_f32(vmulq_f32(xr, zr), xi, zi);
            const float32x4_t bi = vmlaq_f32(vmulq_f32(xr, zi), xi, zr);
            const float32x4_t nzr = vmlsq_f32(vmulq_f32(zr, wr), zi, wi);
            zi = vmlaq_f32(vmulq_f32(zr, wi), zi, wr); zr = nzr;
            for (int q = 0; q < 4; ++q, p += stepFx) hb[q] = pack[p >> 32];
            const uint32x4_t bits = vreinterpretq_u32_s32(vld1q_s32(hb));
            for (int j = 0; j < nout; ++j) {
                const uint32x4_t sgn = vshlq_n_u32(vandq_u32(vshlq_u32(bits, vdupq_n_s32(-j)), vdupq_n_u32(1)), 31);
                sr[j] = vaddq_f32(sr[j], vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(br), sgn)));
                si[j] = vaddq_f32(si[j], vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(bi), sgn)));
            }
        }
        for (int j = 0; j < nout; ++j) { seg[2 * j] = vaddvq_f32(sr[j]); seg[2 * j + 1] = vaddvq_f32(si[j]); }
#elif defined(L1_SSE2)
        __m128 zr = _mm_load_ps(lr), zi = _mm_load_ps(li);
        const __m128 wr = _mm_set1_ps(float(w4r)), wi = _mm_set1_ps(float(w4i));
        __m128 sr[nout], si[nout];
        for (int j = 0; j < nout; ++j) { sr[j] = _mm_setzero_ps(); si[j] = _mm_setzero_ps(); }
        for (int k = 0; k < m4; k += 4) {
            const __m128i b8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(x + 2 * k));
            const __m128i b16 = _mm_srai_epi16(_mm_unpacklo_epi8(b8, b8), 8);
            const __m128 xr = _mm_cvtepi32_ps(_mm_srai_epi32(_mm_slli_epi32(b16, 16), 16));
            const __m128 xi = _mm_cvtepi32_ps(_mm_srai_epi32(b16, 16));
            const __m128 br = _mm_sub_ps(_mm_mul_ps(xr, zr), _mm_mul_ps(xi, zi));
            const __m128 bi = _mm_add_ps(_mm_mul_ps(xr, zi), _mm_mul_ps(xi, zr));
            const __m128 nzr = _mm_sub_ps(_mm_mul_ps(zr, wr), _mm_mul_ps(zi, wi));
            zi = _mm_add_ps(_mm_mul_ps(zr, wi), _mm_mul_ps(zi, wr)); zr = nzr;
            for (int q = 0; q < 4; ++q, p += stepFx) hb[q] = pack[p >> 32];
            const __m128i bits = _mm_load_si128(reinterpret_cast<const __m128i*>(hb));
            for (int j = 0; j < nout; ++j) {
                const __m128 sgn = _mm_castsi128_ps(_mm_slli_epi32(_mm_srli_epi32(bits, j), 31));
                sr[j] = _mm_add_ps(sr[j], _mm_xor_ps(br, sgn));
                si[j] = _mm_add_ps(si[j], _mm_xor_ps(bi, sgn));
            }
        }
        for (int j = 0; j < nout; ++j) {
            alignas(16) float a[4], b[4];
            _mm_store_ps(a, sr[j]); _mm_store_ps(b, si[j]);
            seg[2 * j] = (a[0] + a[1]) + (a[2] + a[3]); seg[2 * j + 1] = (b[0] + b[1]) + (b[2] + b[3]);
        }
#else
        float zr = lr[0], zi = li[0];
        for (int k = 0; k < m4; ++k, p += stepFx) {
            const float xr = x[2 * k], xi = x[2 * k + 1];
            const float br = xr * zr - xi * zi, bi = xr * zi + xi * zr;
            const float t = zr * float(w1r) - zi * float(w1i); zi = zr * float(w1i) + zi * float(w1r); zr = t;
            const unsigned b = pack[p >> 32];
            for (int j = 0; j < nout; ++j) { const float s = ((b >> j) & 1u) ? -1.0f : 1.0f; seg[2 * j] += s * br; seg[2 * j + 1] += s * bi; }
        }
#endif
        for (int k = m4; k < m; ++k, p += stepFx) {               // tail: scalar from the exact phase
            const double ph = -TWO_PI_ * (ph0 + dph * (s0 + k));
            const float zr1 = float(std::cos(ph)), zi1 = float(std::sin(ph));
            const float xr = x[2 * k], xi = x[2 * k + 1];
            const float br = xr * zr1 - xi * zi1, bi = xr * zi1 + xi * zr1;
            const unsigned b = pack[p >> 32];
            for (int j = 0; j < nout; ++j) { const float s = ((b >> j) & 1u) ? -1.0f : 1.0f; seg[2 * j] += s * br; seg[2 * j + 1] += s * bi; }
        }
        for (int i = 0; i < 2 * nout; ++i) acc[i] += seg[i];
    }
    for (int i = 0; i < 2 * nout; ++i) out[i] = float(acc[i]);
}

}  // namespace navic
