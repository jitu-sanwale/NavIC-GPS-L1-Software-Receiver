// acquisition.hpp - GPS L1 C/A and SBAS L1: FFT parallel code-phase search (1-ms coherent, L-ms non-coherent),
// followed by a fine Doppler estimate from consecutive 1-ms prompts.
#pragma once
#include "fft.hpp"
#include "ca_code.hpp"
#include <algorithm>
#include <map>

namespace l1 {

struct AcqResult {
    int prn = 0;
    bool found = false;
    double doppler = 0;      // Hz
    double codePhase = 0;    // samples from the block start to the next code start
    double metric = 0;       // peak / grid mean, dB
    double peak2 = 0;        // peak / second peak, dB
};

class Acquisition {
public:
    Acquisition(double fs, double dopMax = 10000, double dopStep = 250, int L = 10, double thrDb = 11.0)
        : fs_(fs), n_(int(std::lround(fs * 1e-3))), fft_(n_), dopMax_(dopMax), dopStep_(dopStep),
          L_(L), thr_(thrDb) {}

    // x: at least (L+1) ms of complex samples starting at an arbitrary sample
    void setCenter(double hz) { center_ = hz; }
    AcqResult search(int prn, const std::vector<cf>& x) {
        AcqResult r; r.prn = prn;
        const auto code = ca_code(prn);
        std::vector<cd> C(n_), X(n_);
        for (int k = 0; k < n_; ++k) C[k] = code[int(std::floor(k * CHIP_RATE / fs_)) % CODE_LEN];
        fft_.transform(C);
        for (auto& v : C) v = std::conj(v);
        const int nd = int(2 * dopMax_ / dopStep_) + 1;
        std::vector<double> grid(static_cast<size_t>(nd) * n_, 0.0);
        for (int d = 0; d < nd; ++d) {
            const double fd = center_ - dopMax_ + d * dopStep_;
            double* row = &grid[static_cast<size_t>(d) * n_];
            for (int l = 0; l < L_; ++l) {
                for (int k = 0; k < n_; ++k) {
                    const double ph = -TWO_PI * fd * (l * n_ + k) / fs_;
                    X[k] = cd(x[l * n_ + k]) * cd(std::cos(ph), std::sin(ph));
                }
                fft_.transform(X);
                for (int k = 0; k < n_; ++k) X[k] *= C[k];
                fft_.transform(X, true);
                for (int k = 0; k < n_; ++k) row[k] += std::norm(X[k]);
            }
        }
        size_t imax = std::max_element(grid.begin(), grid.end()) - grid.begin();
        const int dbest = int(imax / n_), kbest = int(imax % n_);
        double mean = 0; for (double v : grid) mean += v; mean /= grid.size();
        double second = 0;
        const double* row = &grid[static_cast<size_t>(dbest) * n_];
        const int excl = int(std::ceil(fs_ / CHIP_RATE)) + 1;
        for (int k = 0; k < n_; ++k) {
            int dk = std::abs(k - kbest); dk = std::min(dk, n_ - dk);
            if (dk > excl) second = std::max(second, row[k]);
        }
        r.metric = 10 * std::log10(grid[imax] / mean);
        r.peak2 = 10 * std::log10(grid[imax] / std::max(second, 1e-30));
        r.doppler = center_ - dopMax_ + dbest * dopStep_;
        r.codePhase = kbest;          // correlation lag: the code starts kbest samples into the block
        r.found = r.metric >= thr_ && r.peak2 >= 3.0;
        if (r.found) r.doppler = fine_doppler(code, x, kbest, r.doppler);
        return r;
    }
    int samplesPerMs() const { return n_; }

    // Batch search sharing the forward FFTs. The snapshot is resampled (linear interpolation) to
    // NR = 4096 samples per code period (4 per chip), so the fast radix-2 FFT is used whatever the
    // front-end rate. The data FFT for Doppler fd = s + k*1 kHz equals the FFT for the sub-kilohertz
    // offset s circularly shifted by k bins (bin spacing 1 kHz), so each distinct s needs only L
    // forward FFTs for all satellites. jobs: (prn, centre Hz). The code phase is mapped back to the
    // original samples, and the fine Doppler is estimated on the original samples.
    std::vector<AcqResult> searchBatch(const std::vector<std::pair<int, double>>& jobs, const std::vector<cf>& x) {
        const int NR = 4096;
        const double fsr = NR * 1000.0, df = 1000.0;
        FFT2 fft(NR);
        std::vector<cd> xr(size_t(L_) * NR);
        for (size_t m = 0; m < xr.size(); ++m) {
            const double t = double(m) * fs_ / fsr;
            const size_t i = size_t(t); const double f = t - double(i);
            xr[m] = (i + 1 < x.size()) ? cd(x[i]) * (1.0 - f) + cd(x[i + 1]) * f : cd(x[std::min(i, x.size() - 1)]);
        }
        auto subKey = [&](double fd) { double s = std::fmod(fd, df); if (s < 0) s += df; return std::lround(s * 4.0); };
        const int nd = int(2 * dopMax_ / dopStep_) + 1;
        std::map<long, std::vector<std::vector<cd>>> Xs;            // key: sub-offset (quarter Hz) -> L spectra
        for (const auto& j : jobs)
            for (int d = 0; d < nd; ++d) {
                const long key = subKey(j.second - dopMax_ + d * dopStep_);
                if (Xs.count(key)) continue;
                const double s = key / 4.0;
                std::vector<std::vector<cd>> spectra(L_, std::vector<cd>(NR));
                for (int l = 0; l < L_; ++l) {
                    for (int k = 0; k < NR; ++k) {
                        const double ph = -TWO_PI * s * k / fsr;
                        spectra[l][k] = xr[size_t(l) * NR + k] * cd(std::cos(ph), std::sin(ph));
                    }
                    fft.transform(spectra[l]);
                }
                Xs.emplace(key, std::move(spectra));
            }
        std::vector<AcqResult> out;
        std::vector<cd> Y(NR);
        for (const auto& j : jobs) {
            AcqResult r; r.prn = j.first;
            const auto code = ca_code(j.first);
            std::vector<cd> C(NR);
            for (int k = 0; k < NR; ++k) C[k] = code[int(std::floor(k * CHIP_RATE / fsr)) % CODE_LEN];
            fft.transform(C);
            for (auto& v : C) v = std::conj(v);
            std::vector<double> grid(size_t(nd) * NR, 0.0);
            for (int d = 0; d < nd; ++d) {
                const double fd = j.second - dopMax_ + d * dopStep_;
                const long key = subKey(fd);
                const long kshift = std::lround((fd - key / 4.0) / df);   // whole kilohertz
                const auto& sp = Xs.at(key);
                double* row = &grid[size_t(d) * NR];
                for (int l = 0; l < L_; ++l) {
                    long s0 = kshift % NR; if (s0 < 0) s0 += NR;
                    const double* a = reinterpret_cast<const double*>(sp[l].data());
                    const double* c = reinterpret_cast<const double*>(C.data());
                    double* y = reinterpret_cast<double*>(Y.data());
                    for (int k = 0; k < NR; ++k) {
                        long src = k + s0; if (src >= NR) src -= NR;
                        const double ar = a[2 * src], ai = a[2 * src + 1], cr = c[2 * k], ci = c[2 * k + 1];
                        y[2 * k] = ar * cr - ai * ci; y[2 * k + 1] = ar * ci + ai * cr;
                    }
                    fft.transform(Y, true);
                    for (int k = 0; k < NR; ++k) row[k] += y[2 * k] * y[2 * k] + y[2 * k + 1] * y[2 * k + 1];
                }
            }
            size_t imax = std::max_element(grid.begin(), grid.end()) - grid.begin();
            const int dbest = int(imax / NR), kbest = int(imax % NR);
            double mean = 0; for (double v : grid) mean += v; mean /= grid.size();
            double second = 0;
            const double* row = &grid[size_t(dbest) * NR];
            const int excl = int(std::ceil(fsr / CHIP_RATE)) + 1;
            for (int k = 0; k < NR; ++k) { int dk = std::abs(k - kbest); dk = std::min(dk, NR - dk); if (dk > excl) second = std::max(second, row[k]); }
            r.metric = 10 * std::log10(grid[imax] / mean);
            r.peak2 = 10 * std::log10(grid[imax] / std::max(second, 1e-30));
            r.doppler = j.second - dopMax_ + dbest * dopStep_;
            r.codePhase = double(kbest) * fs_ / fsr;      // original samples from the snapshot start to a code start
            r.found = r.metric >= thr_ && r.peak2 >= 3.0;
            if (r.found) r.doppler = fine_doppler(code, x, int(std::lround(r.codePhase)), r.doppler);
            out.push_back(r);
        }
        return out;
    }

private:
    double fs_; int n_; FFT fft_; double dopMax_, dopStep_; int L_; double thr_; double center_ = 0;

    // prompts over L 1-ms blocks at the found code phase; frequency from squared phase
    // increments (insensitive to data-bit flips); unambiguous within +-250 Hz
    double fine_doppler(const std::array<float, CODE_LEN>& code, const std::vector<cf>& x, int k0, double fd) {
        std::vector<cd> p;
        for (int l = 0; l < L_; ++l) {
            cd acc = 0;
            for (int k = 0; k < n_; ++k) {
                const int s = k0 + l * n_ + k;
                if (s >= int(x.size())) break;
                const double ph = -TWO_PI * fd * s / fs_;
                acc += cd(x[s]) * cd(std::cos(ph), std::sin(ph)) * double(code[int(std::floor(k * CHIP_RATE / fs_)) % CODE_LEN]);
            }
            p.push_back(acc);
        }
        cd s2 = 0;
        for (size_t i = 1; i < p.size(); ++i) { cd d = p[i] * std::conj(p[i - 1]); s2 += d * d; }
        return fd + std::arg(s2) / 2.0 / (TWO_PI * 1e-3);
    }
};

}  // namespace l1
