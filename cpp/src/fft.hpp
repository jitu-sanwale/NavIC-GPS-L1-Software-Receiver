// fft.hpp - small mixed-radix FFT (factors 2, 3, 4, 5 and any remaining prime by DFT).
// Enough for acquisition FFTs of one code period (e.g. 5000 = 2^3 * 5^4 or 4000 points).
#pragma once
#include "common.hpp"
#include <vector>

namespace navic {

class FFT {
public:
    explicit FFT(int n) : n_(n), tw_(n), buf_(n) {
        for (int k = 0; k < n; ++k) tw_[k] = std::polar(1.0, -TWO_PI * k / n);
        int m = n;
        for (int p : {4, 2, 3, 5}) while (m % p == 0) { fac_.push_back(p); m /= p; }
        for (int p = 7; m > 1; p += 2) while (m % p == 0) { fac_.push_back(p); m /= p; }
    }
    int size() const { return n_; }
    // in-place forward (sign = -1) or inverse (sign = +1, unscaled) transform
    void transform(std::vector<cd>& x, bool inverse = false) {
        rec(x.data(), buf_.data(), n_, 1, 0, inverse);
    }

private:
    int n_;
    std::vector<cd> tw_, buf_;
    std::vector<int> fac_;

    cd w(long k, bool inv) const {                   // e^{-+j 2 pi k / n}
        cd t = tw_[k % n_];
        return inv ? std::conj(t) : t;
    }
    // out[0..n) = DFT of in[0], in[s], ..., in[(n-1)s]; recursion over factor list (general n; slow,
    // used only by the self-test and the single-satellite search; acquisition uses FFT2)
    void rec(cd* x, cd* scratch, int n, int stride, int fi, bool inv) {
        if (n == 1) return;
        const int p = fac_[fi], m = n / p;
        // gather sub-sequences: sub r = x[r], x[r+p], ...
        for (int r = 0; r < p; ++r)
            for (int k = 0; k < m; ++k) scratch[r * m + k] = x[(k * p + r) * 1];
        for (int r = 0; r < p; ++r) rec(scratch + r * m, x + r * m, m, stride * p, fi + 1, inv);
        // butterflies
        const long base = static_cast<long>(n_ / n);    // twiddle step for this length
        for (int k = 0; k < m; ++k) {
            for (int q = 0; q < p; ++q) {
                cd acc = 0;
                const int kk = k + q * m;
                for (int r = 0; r < p; ++r)
                    acc += scratch[r * m + k] * w(base * static_cast<long>(r) * kk, inv);
                x[kk] = acc;
            }
        }
    }
};


// iterative radix-2 FFT for a power-of-two length (bit-reversal permutation, precomputed twiddles);
// the acquisition resamples its snapshots to a power-of-two number of samples per code period so
// that it can use this transform (about ten times faster than the general one above)
class FFT2 {
public:
    explicit FFT2(int n) : n_(n), tw_(n / 2), rev_(n) {
        int lg = 0; while ((1 << lg) < n) ++lg;
        for (int k = 0; k < n / 2; ++k) tw_[k] = std::polar(1.0, -TWO_PI * k / n);
        for (int i = 0; i < n; ++i) { int r = 0; for (int b = 0; b < lg; ++b) if (i & (1 << b)) r |= 1 << (lg - 1 - b); rev_[i] = r; }
    }
    int size() const { return n_; }
    static bool isPow2(int n) { return n > 0 && (n & (n - 1)) == 0; }
    // in-place forward or inverse (unscaled) transform
    void transform(std::vector<cd>& x, bool inverse = false) const {
        cd* a = x.data();
        for (int i = 0; i < n_; ++i) if (i < rev_[i]) std::swap(a[i], a[rev_[i]]);
        double* d = reinterpret_cast<double*>(a);          // std::complex<double> is two doubles
        const double* tw = reinterpret_cast<const double*>(tw_.data());
        const double sg = inverse ? -1.0 : 1.0;
        for (int len = 2; len <= n_; len <<= 1) {
            const int half = len >> 1, step = n_ / len;
            for (int i = 0; i < n_; i += len)
                for (int j = 0; j < half; ++j) {
                    const double wr = tw[2 * j * step], wi = sg * tw[2 * j * step + 1];
                    double* p = d + 2 * (i + j);
                    double* q = d + 2 * (i + j + half);
                    const double vr = q[0] * wr - q[1] * wi, vi = q[0] * wi + q[1] * wr;
                    q[0] = p[0] - vr; q[1] = p[1] - vi;
                    p[0] += vr; p[1] += vi;
                }
        }
    }

private:
    int n_;
    std::vector<cd> tw_;
    std::vector<int> rev_;
};

}  // namespace navic
