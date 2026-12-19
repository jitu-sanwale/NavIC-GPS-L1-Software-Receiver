// correlator.hpp - carrier wipe-off and early/prompt/late correlation over one code period with
// SIMD (SSE2 on x86-64, NEON on ARM64 such as the Raspberry Pi 5; scalar fallback otherwise).
// Taken from the NavIC L5 / GPS L5 receiver; here used with one code table (GPS L1 C/A or SBAS L1).
//
// Packed chips: with an early-late spacing of exactly 0.5 chip, the early, prompt, and late chips
// at code phase tc (chips) depend only on the half-chip index H = floor(2 tc):
//   E = c[(H - 1) >> 1],  P = c[H >> 1],  L = c[(H + 1) >> 1]
// (floor(tc -+ 0.5) = floor((H -+ 1) / 2) for any tc with floor(2 tc) = H). A per-channel table
// pack[H] holds the three chips of up to two codes as bits (bit 3 t + j: code t, offset j = E, P, L;
// set = chip -1), so each sample needs one table look-up for all 3 (NavIC) or 6 (GPS) chips.
// The code phase advances in 32.32 fixed point (half-chip index = phase >> 31).
//
// Per 4 samples: sign-extend and deinterleave the int8 I/Q, rotate by a 4-lane carrier phasor
// (z_k = z_0 w^k, advanced by w^4 per step and restarted from the exact phase every SEG samples),
// and for each chip flip the sign of the baseband sample (XOR of the float sign bit) and accumulate.
// Result: out[2 * (3 t + j) + {0, 1}] = re, im of the correlation of code t at offset j.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define L1_NEON 1
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#include <emmintrin.h>
#define L1_SSE2 1
#endif

namespace l1 {

constexpr int CORR_SEG = 1024;

// packed E/P/L chip table for up to two extended code tables (entry i + 1 holds chip i), length len
// chips each; index H = floor(2 tc) with tc including the +1 table offset
inline std::vector<uint8_t> pack_epl(const float* const* tables, int ntab, int len) {
    std::vector<uint8_t> p(size_t(2 * (len + 4)), 0);
    const int ext = len + 4;
    for (int H = 1; H + 1 < 2 * ext; ++H)
        for (int t = 0; t < ntab; ++t) {
            const int idx[3] = {(H - 1) >> 1, H >> 1, (H + 1) >> 1};
            for (int j = 0; j < 3; ++j)
                if (idx[j] < ext && tables[t][idx[j]] < 0) p[size_t(H)] |= uint8_t(1u << (3 * t + j));
        }
    return p;
}

// iq: n complex int8 samples; ph0: carrier phase at the first sample (cycles); dph: carrier phase
// increment per sample (cycles); code0: code phase (chips, with the +1 table offset) at the first
// sample; cstep: chips per sample; pack: table of pack_epl; ntab: 1 or 2; out: 6 * ntab floats
template <int NTAB>
inline void correlate_epl_t(const int8_t* iq, int n, double ph0, double dph, double code0, double cstep,
                            const uint8_t* pack, float* out) {
    constexpr int nout = 3 * NTAB;
    double acc[12] = {0};
    const double TWO_PI_ = 6.283185307179586;
    const double HALF = double(int64_t(1) << 31);           // fixed point: 2^32 per chip, 2^31 per half chip
    const int64_t stepFx = int64_t(std::llround(cstep * 2.0 * HALF));
    const double w1r = std::cos(-TWO_PI_ * dph), w1i = std::sin(-TWO_PI_ * dph);
    const double w4r = std::cos(-TWO_PI_ * dph * 4), w4i = std::sin(-TWO_PI_ * dph * 4);
    alignas(16) int32_t hb[4];
    for (int s0 = 0; s0 < n; s0 += CORR_SEG) {
        const int m = std::min(CORR_SEG, n - s0);
        const int m4 = m & ~3;
        // exact phasor at the segment start, then z_k = z_0 w^k for the first 4 lanes
        double zr0 = std::cos(-TWO_PI_ * (ph0 + dph * s0)), zi0 = std::sin(-TWO_PI_ * (ph0 + dph * s0));
        alignas(16) float lr[4], li[4];
        {
            double ar = zr0, ai = zi0;
            for (int k = 0; k < 4; ++k) { lr[k] = float(ar); li[k] = float(ai); const double t = ar * w1r - ai * w1i; ai = ar * w1i + ai * w1r; ar = t; }
        }
        int64_t p = int64_t(std::llround((code0 + cstep * s0) * 2.0 * HALF));
        const int8_t* x = iq + 2 * s0;
        float seg[12] = {0};
#if defined(L1_SSE2)
        __m128 zr = _mm_load_ps(lr), zi = _mm_load_ps(li);
        const __m128 wr = _mm_set1_ps(float(w4r)), wi = _mm_set1_ps(float(w4i));
        __m128 sr[nout], si[nout];
        for (int j = 0; j < nout; ++j) { sr[j] = _mm_setzero_ps(); si[j] = _mm_setzero_ps(); }
        for (int k = 0; k < m4; k += 4) {
            // 4 complex int8 -> int16 (r0 i0 r1 i1 ...) -> int32 re, im -> float
            const __m128i b8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(x + 2 * k));
            const __m128i b16 = _mm_srai_epi16(_mm_unpacklo_epi8(b8, b8), 8);
            const __m128 xr = _mm_cvtepi32_ps(_mm_srai_epi32(_mm_slli_epi32(b16, 16), 16));
            const __m128 xi = _mm_cvtepi32_ps(_mm_srai_epi32(b16, 16));
            // baseband b = x z
            const __m128 br = _mm_sub_ps(_mm_mul_ps(xr, zr), _mm_mul_ps(xi, zi));
            const __m128 bi = _mm_add_ps(_mm_mul_ps(xr, zi), _mm_mul_ps(xi, zr));
            const __m128 nzr = _mm_sub_ps(_mm_mul_ps(zr, wr), _mm_mul_ps(zi, wi));
            zi = _mm_add_ps(_mm_mul_ps(zr, wi), _mm_mul_ps(zi, wr)); zr = nzr;
            // packed chips of the 4 samples
            for (int q = 0; q < 4; ++q, p += stepFx) hb[q] = pack[p >> 31];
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
        _mm_store_ps(lr, zr); _mm_store_ps(li, zi);
#elif defined(L1_NEON)
        float32x4_t zr = vld1q_f32(lr), zi = vld1q_f32(li);
        const float32x4_t wr = vdupq_n_f32(float(w4r)), wi = vdupq_n_f32(float(w4i));
        float32x4_t sr[nout], si[nout];
        for (int j = 0; j < nout; ++j) { sr[j] = vdupq_n_f32(0); si[j] = vdupq_n_f32(0); }
        for (int k = 0; k < m4; k += 4) {
            const int8x8_t b8 = vld1_s8(x + 2 * k);                       // r0 i0 r1 i1 r2 i2 r3 i3
            const int16x8_t b16 = vmovl_s8(b8);
            const int32x4_t w32 = vreinterpretq_s32_s16(b16);              // lane j = (i_j << 16) | r_j
            const float32x4_t xr = vcvtq_f32_s32(vshrq_n_s32(vshlq_n_s32(w32, 16), 16));
            const float32x4_t xi = vcvtq_f32_s32(vshrq_n_s32(w32, 16));
            const float32x4_t br = vmlsq_f32(vmulq_f32(xr, zr), xi, zi);
            const float32x4_t bi = vmlaq_f32(vmulq_f32(xr, zi), xi, zr);
            const float32x4_t nzr = vmlsq_f32(vmulq_f32(zr, wr), zi, wi);
            zi = vmlaq_f32(vmulq_f32(zr, wi), zi, wr); zr = nzr;
            for (int q = 0; q < 4; ++q, p += stepFx) hb[q] = pack[p >> 31];
            const uint32x4_t bits = vreinterpretq_u32_s32(vld1q_s32(hb));
            for (int j = 0; j < nout; ++j) {
                const uint32x4_t sgn = vshlq_n_u32(vandq_u32(vshlq_u32(bits, vdupq_n_s32(-j)), vdupq_n_u32(1)), 31);
                sr[j] = vaddq_f32(sr[j], vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(br), sgn)));
                si[j] = vaddq_f32(si[j], vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(bi), sgn)));
            }
        }
        for (int j = 0; j < nout; ++j) { seg[2 * j] = vaddvq_f32(sr[j]); seg[2 * j + 1] = vaddvq_f32(si[j]); }
        vst1q_f32(lr, zr); vst1q_f32(li, zi);
#else
        float zr = lr[0], zi = li[0];
        for (int k = 0; k < m4; ++k, p += stepFx) {
            const float xr = x[2 * k], xi = x[2 * k + 1];
            const float br = xr * zr - xi * zi, bi = xr * zi + xi * zr;
            const float t = zr * float(w1r) - zi * float(w1i); zi = zr * float(w1i) + zi * float(w1r); zr = t;
            const unsigned b = pack[p >> 31];
            for (int j = 0; j < nout; ++j) { const float s = ((b >> j) & 1u) ? -1.0f : 1.0f; seg[2 * j] += s * br; seg[2 * j + 1] += s * bi; }
        }
        lr[0] = zr; li[0] = zi;
#endif
        // tail (fewer than 4 samples): scalar from the exact phase
        for (int k = m4; k < m; ++k, p += stepFx) {
            const double ph = -TWO_PI_ * (ph0 + dph * (s0 + k));
            const float zr1 = float(std::cos(ph)), zi1 = float(std::sin(ph));
            const float xr = x[2 * k], xi = x[2 * k + 1];
            const float br = xr * zr1 - xi * zi1, bi = xr * zi1 + xi * zr1;
            const unsigned b = pack[p >> 31];
            for (int j = 0; j < nout; ++j) { const float s = ((b >> j) & 1u) ? -1.0f : 1.0f; seg[2 * j] += s * br; seg[2 * j + 1] += s * bi; }
        }
        for (int i = 0; i < 2 * nout; ++i) acc[i] += seg[i];
    }
    for (int i = 0; i < 2 * nout; ++i) out[i] = float(acc[i]);
}

// ntab = 1 (one code: GPS L1 C/A, SBAS) or 2 (two codes); the number of outputs is a compile-time
// constant inside, so the accumulators stay in registers
inline void correlate_epl(const int8_t* iq, int n, double ph0, double dph, double code0, double cstep,
                          const uint8_t* pack, int ntab, float* out) {
    if (ntab == 2) correlate_epl_t<2>(iq, n, ph0, dph, code0, cstep, pack, out);
    else correlate_epl_t<1>(iq, n, ph0, dph, code0, cstep, pack, out);
}

}  // namespace l1
