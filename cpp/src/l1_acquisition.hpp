// l1_acquisition.hpp - FFT parallel code-phase search for NavIC L1 / GPS L1C pilots (10-ms codes).
// One code period is resampled (nearest sample) to NR = 65536 points so that the radix-2 FFT2 of
// l5_rx can be used. Doppler by FFT-bin shift: bins are 1/10 ms = 100 Hz; a second grid of the
// signal pre-rotated by 50 Hz gives 50-Hz steps (worst-case loss 0.9 dB). Two consecutive periods
// are added non-coherently. The remaining +-25 Hz (and a possible +-50 Hz lobe from a sign flip
// inside a non-aligned block) is resolved by the channel's half-block FLL.
#pragma once
#include "fft.hpp"
#include "l1_codes.hpp"
#include <algorithm>

namespace navic {

struct L1AcqResult {
    L1Sys sys; int prn = 0;
    bool found = false;
    double doppler = 0;          // Hz
    double codeStartOffset = 0;  // samples from the snapshot start to the first code start
    double metric = 0;           // peak / second peak outside +-1.5 chip
    double snrDb = 0;            // peak / mean grid power
};

class L1Acquisition {
public:
    static constexpr int NR = 65536;
    double dopMax = 6000.0;      // search +-dopMax around center
    double center = 0.0;
    int nonCoh = 2;
    double thrMetric = 2.5, thrSnrDb = 13.0;

    explicit L1Acquisition(double fs) : fs_(fs), fft_(NR) {}

    // samples needed in a snapshot
    int64_t snapshotLen() const { return int64_t(std::ceil(fs_ * 0.01 * nonCoh)) + 16; }

    // iq: complex int8 snapshot of snapshotLen() samples
    L1AcqResult search(L1Sys sys, int prn, const int8_t* iq) {
        L1AcqResult r; r.sys = sys; r.prn = prn;
        const double nPer = fs_ * 0.01;                  // input samples per code period
        // replica spectrum (pilot BOC(1,1)), conjugated
        const L1Codes c = l1_codes(sys, prn);
        std::vector<cd> R(NR);
        for (int i = 0; i < NR; ++i) {
            const double x = double(i) * L1_CODE_LEN / NR;
            const int chip = int(x) % L1_CODE_LEN;
            R[size_t(i)] = double((1 - 2 * c.pilot[size_t(chip)]) * ((x - std::floor(x)) < 0.5 ? 1 : -1));
        }
        fft_.transform(R);
        for (auto& v : R) v = std::conj(v);
        const int nBins = int(std::ceil(dopMax / 100.0));
        const int cBin = int(std::lround(center / 100.0));
        // spectra of each block, plain (h = 0) and pre-rotated by -50 Hz (h = 1); the carrier phase
        // offset between blocks is irrelevant (non-coherent sum)
        std::vector<std::vector<cd>> X(size_t(2 * nonCoh), std::vector<cd>(NR));
        for (int b = 0; b < nonCoh; ++b) {
            for (int i = 0; i < NR; ++i) {
                const int64_t k = int64_t(std::floor(b * nPer + double(i) * nPer / NR));
                const cd s(iq[2 * k], iq[2 * k + 1]);
                X[size_t(2 * b)][size_t(i)] = s;
                X[size_t(2 * b + 1)][size_t(i)] = s * std::polar(1.0, -TWO_PI * 0.5 * i / NR);
            }
            fft_.transform(X[size_t(2 * b)]); fft_.transform(X[size_t(2 * b + 1)]);
        }
        // Doppler outer, blocks inner: one row of the grid at a time
        std::vector<cd> Y(NR);
        std::vector<float> row(NR), bestRow(NR);
        double total = 0, bestVal = -1;
        int bestCol = 0, bestM = 0, bestH = 0;
        for (int m = -nBins; m <= nBins; ++m)
            for (int h = 0; h < 2; ++h) {
                std::fill(row.begin(), row.end(), 0.0f);
                const int sh = m + cBin;
                for (int b = 0; b < nonCoh; ++b) {
                    const std::vector<cd>& Xb = X[size_t(2 * b + h)];
                    for (int k = 0; k < NR; ++k) Y[size_t(k)] = Xb[size_t(((k + sh) % NR + NR) % NR)] * R[size_t(k)];
                    fft_.transform(Y, true);
                    for (int k = 0; k < NR; ++k) row[size_t(k)] += float(std::norm(Y[size_t(k)]));
                }
                for (int k = 0; k < NR; ++k) {
                    total += row[size_t(k)];
                    if (row[size_t(k)] > bestVal) { bestVal = row[size_t(k)]; bestCol = k; bestM = m; bestH = h; }
                }
                if (bestM == m && bestH == h) bestRow = row;
            }
        const double mean = total / (double(2 * (2 * nBins + 1)) * NR);
        const int excl = int(std::ceil(1.5 * NR / L1_CODE_LEN));
        double second = 0;
        for (int k = 0; k < NR; ++k) {
            const int d = std::min(std::abs(k - bestCol), NR - std::abs(k - bestCol));
            if (d > excl) second = std::max(second, double(bestRow[size_t(k)]));
        }
        r.doppler = (bestM + cBin) * 100.0 + bestH * 50.0;
        r.codeStartOffset = double(bestCol) * nPer / NR;
        r.metric = second > 0 ? bestVal / second : 0;
        r.snrDb = 10 * std::log10(bestVal / mean);
        r.found = r.metric >= thrMetric && r.snrDb >= thrSnrDb;
        return r;
    }

private:
    double fs_;
    FFT2 fft_;
};

}  // namespace navic
