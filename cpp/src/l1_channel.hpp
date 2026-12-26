// l1_channel.hpp - one NavIC L1 SPS / GPS L1C tracking channel (pilot-led, 10-ms blocks).
// Ported from the Python reference (python/navic_l1/track.py, validated on synthetic and sky data)
// with the loop structure of l5_rx channel.hpp:
//   - BOC(1,1) pilot correlators VE/E/P/L/VL (E/L +-1/8 chip, VE/VL +-1/2) and data prompt
//   - pull-in: half-block FLL (phase of P2 P1*, +-100 Hz, immune to the 100-Hz sign flips), then the
//     epoch-to-epoch FLL; tracking: Costas PLL (SoftGNSS form, 8 Hz at T = 10 ms), carrier-aided DLL
//   - running +-50-Hz false-lock monitor (mean half-block phase advance over 0.5 s)
//   - overlay sync (pilot prompt signs vs the 1800-chip overlay): resolves the carrier ambiguity and
//     gives the symbol position in the 18-s frame; data symbols then follow (NavIC data in
//     quadrature to the pilot, GPS L1C data in phase)
//   - side-peak monitor (bump-jump): BOC(1,1) has side peaks at +-1/2 chip where the E-L discriminator
//     is also zero. On the main peak VE/P = VL/P ~ 0.5; on a side peak the correlator half a chip
//     towards the main peak is ~2 x P and the other ~0.1 x P. Rule of Pocket SDR (sdr_ch.c): over 0.5 s,
//     if |VE|^2 > 1.3 |P|^2 > 1.3^2 |VL|^2 (or the mirror), move the code phase half a chip towards it
#pragma once
#include "l1_codes.hpp"
#include "l1_correlator.hpp"
#include "sample_source.hpp"
#include <cstdio>
#include <deque>

namespace navic {

struct LoopCoef { double tau1, tau2; };
inline LoopCoef loop_coef(double bw, double zeta, double k) {
    const double wn = bw * 8 * zeta / (4 * zeta * zeta + 1);
    return {k / (wn * wn), 2 * zeta / wn};
}

enum class L1State { PULLIN, TRACK, LOST };

struct L1EpochDump {                 // one 10-ms epoch (binary dump for comparison with Python)
    int64_t pos; double remCode, codeFreq, carrFreq;
    float ve[2], e[2], p[2], l[2], vl[2], d[2];
};

inline bool g_l1SpMonitor = true;  // side-peak monitor on new channels (l1_rx --no-sp: off, for tests)
inline double g_l1DllBw = 0.25;     // L1 (NavIC / L1C) DLL noise bandwidth (Hz), set by l1_rx --dll-bw (was 1 Hz until 2026-12-17)

struct L1ChannelConfig {
    double pllBw = 8.0, dllBw = g_l1DllBw;
    int fllEpochs = 100;
    int ovlSyncEpochs = 500;         // pilot signs used for overlay sync (5 s)
    double ovlSyncMin = 0.9;         // normalized correlation needed for sync
    bool halfFll = true;             // pull-in starts with the half-block FLL (false: 10-ms FLL only; for tests)
    bool flMonitor = true;           // running +-50-Hz false-lock monitor (false: off; for tests)
};

class L1Channel {
public:
    L1Sys sys; int prn; double fs;
    L1State state = L1State::PULLIN;
    int64_t pos;                     // absolute sample index of the next block start (a code epoch)
    double remCode = 0, codeFreq, carrFreq, carrPhase = 0;
    int64_t epoch = 0;               // 10-ms epochs since the start of tracking
    double cn0 = 0, pli = 0;
    // overlay / frame sync
    bool ovlSync = false; int ovlPol = 0;      // pilot prompt sign = ovlPol * overlay chip
    int64_t ovlEpoch0 = 0;                     // epoch whose overlay chip index is 0 (mod 1800)
    int ovlErrRecent = 0;                      // overlay chip mismatches over the last 100 epochs
    std::vector<std::pair<int64_t, float>> symbols;    // (epoch, soft symbol, + = bit 0) after overlay sync, not yet consumed
    std::vector<std::pair<int, double>> falseLockFixes;
    std::vector<std::pair<int, double>> sidePeakFixes;   // (epoch, code shift in chips) of each bump-jump
    bool spMonitor = g_l1SpMonitor;                      // side-peak monitor (false: off; for tests)
    FILE* dump = nullptr;
    // transmit time: TOW at the start of epoch towRefEpoch (from a decoded frame), and the recent
    // code epochs (start sample, code rate)
    bool timeOk = false; double towRef = 0; int64_t towRefEpoch = 0;
    void setTime(double tow, int64_t ep) { towRef = tow; towRefEpoch = ep; timeOk = true; }
    // system transmit time (s of week, before satellite clock correction) of the signal at absolute sample n
    bool transmitTime(double n, double& t) const {
        if (!timeOk || hist_.empty()) return false;
        for (auto it = hist_.rbegin(); it != hist_.rend(); ++it)
            if (it->start <= n) {
                if (n - it->start > 1.5 * 0.01 * fs) return false;
                t = towRef + double(it->epoch - towRefEpoch) * 0.01 + (n - it->start) * it->codeFreq / fs / CHIP_RATE;
                return true;
            }
        return false;
    }
    double adr = 0;                  // accumulated carrier phase (cycles) at pos
    // accumulated carrier phase (cycles) at absolute sample n (as the C/A channel's carrierCycles)
    bool carrierCycles(double n, double& a) const {
        for (auto it = hist_.rbegin(); it != hist_.rend(); ++it)
            if (double(it->pos) <= n) { a = it->adr + it->carrFreq * (n - double(it->pos)) / fs; return true; }
        return false;
    }
    // vector tracking (as the C/A channel): code NCO commanded by the filter
    bool vt = false; double vtCodeFreq = 0;
    bool takeDisc(double& d) { if (nD_ == 0) return false; d = sumD_ / nD_; sumD_ = 0; nD_ = 0; return true; }
    void enterVT() { vt = true; vtCodeFreq = codeFreq; sumD_ = 0; nD_ = 0; }
    void leaveVT() { vt = false; codeNco_ = CHIP_RATE * (1 + carrFreq / F_L1) - codeFreq; oldCodeErr_ = 0; }
    static constexpr double DISC_SCALE_REF = (1.0 - 3.0 * L1_EL) / 3.0;   // chips per unit (|E|-|L|)/(|E|+|L|), BOC(1,1), +-1/8 chip
    static inline double DISC_SCALE = DISC_SCALE_REF;                     // for the spacing in use (set by l1_rx --el)
    bool aidedFromCa = false;        // GPS L1C started from the C/A transmit time
    int expectedOvl0 = -1;           // overlay chip expected at epoch 0 (aided start)
    double aidedTow0 = -1;           // GPS TOW at epoch 0 from the C/A channel (aided start); set as time once the overlay matches

    L1Channel(L1Sys s, int prn_, double fs_, int64_t codeStart, double doppler, L1ChannelConfig cfg = {})
        : sys(s), prn(prn_), fs(fs_), pos(codeStart), codeFreq(CHIP_RATE * (1 + doppler / F_L1)), carrFreq(doppler), cfg_(cfg) {
        codes_ = l1_codes(s, prn_);
        pack_ = pack_boc_l1(codes_.pilot, codes_.data);
        pll_ = loop_coef(cfg_.pllBw, 0.707, 0.25);
        dll_ = loop_coef(cfg_.dllBw, 0.707, 1.0);
        carrBasis_ = carrFreq;
    }
    ~L1Channel() { if (dump) std::fclose(dump); }

    char sysChar() const { return sys == L1Sys::NAVIC ? 'I' : 'G'; }
    int key() const { return int(sys) * 100 + prn; }
    int nextBlock() const { return int(std::ceil((L1_CODE_LEN - remCode) / (codeFreq / fs))); }
    int overlayIndex(int64_t ep) const { return int(((ep - ovlEpoch0) % L1_OVL_LEN + L1_OVL_LEN) % L1_OVL_LEN); }

    // process one code period if the samples are available
    bool step(const SampleSource& src) {
        if (state == L1State::LOST) return false;
        const double cstep = codeFreq / fs;
        if (!std::isfinite(codeFreq) || std::fabs(codeFreq / CHIP_RATE - 1.0) > 1e-4 || remCode < -2.0 || remCode >= L1_CODE_LEN) {
            state = L1State::LOST; return false;
        }
        const int blk = nextBlock();
        const int8_t* iq;
        if (blk < 2 || !src.get(pos, blk, iq)) return false;
        const int h = blk / 2;
        float c1[12], c2[12];
        correlate_l1(iq, h, carrPhase, carrFreq / fs, remCode + 1.0, cstep, pack_.data(), c1);
        correlate_l1(iq + 2 * h, blk - h, carrPhase + carrFreq * h / fs, carrFreq / fs, remCode + 1.0 + h * cstep, cstep, pack_.data(), c2);
        cd C[6];
        for (int j = 0; j < 6; ++j) C[j] = cd(double(c1[2 * j]) + c2[2 * j], double(c1[2 * j + 1]) + c2[2 * j + 1]);
        const cd P1(c1[4], c1[5]), P2(c2[4], c2[5]);
        const cd VE = C[0], E = C[1], P = C[2], L = C[3], VL = C[4], D = C[5];
        if (dump) {
            L1EpochDump r{pos, remCode, codeFreq, carrFreq, {float(VE.real()), float(VE.imag())}, {float(E.real()), float(E.imag())},
                          {float(P.real()), float(P.imag())}, {float(L.real()), float(L.imag())}, {float(VL.real()), float(VL.imag())},
                          {float(D.real()), float(D.imag())}};
            std::fwrite(&r, sizeof r, 1, dump);
        }
        hist_.push_back({epoch, double(pos) - remCode / cstep, codeFreq, pos, adr, carrFreq});
        adr += carrFreq * blk / fs;                      // accumulated carrier phase (cycles)
        if (hist_.size() > 300) hist_.pop_front();
        const double T = blk / fs;
        carrPhase = std::fmod(carrPhase + carrFreq * T, 1.0);
        remCode = remCode + blk * cstep - L1_CODE_LEN;
        pos += blk;
        lastVE_ = std::abs(VE); lastVL_ = std::abs(VL); lastAbsP_ = std::abs(P);

        // carrier loop
        const cd half = P2 * std::conj(P1);              // phase advance over T/2
        if (state == L1State::PULLIN) {
            if (cfg_.halfFll && epoch < int64_t(0.6 * cfg_.fllEpochs)) carrFreq += 0.1 * std::arg(half) / (TWO_PI * T / 2);
            else if (epoch > 0) {
                const cd x = P * std::conj(lastP_);
                if (x.real() != 0) carrFreq += 0.2 * std::atan(x.imag() / x.real()) / (TWO_PI * T);
            }
            if (epoch >= cfg_.fllEpochs) { state = L1State::TRACK; carrBasis_ = carrFreq; carrNco_ = 0; oldCarrErr_ = 0; }
        } else {
            const double err = (P.real() != 0) ? std::atan(P.imag() / P.real()) / TWO_PI : 0.0;
            carrNco_ += pll_.tau2 / pll_.tau1 * (err - oldCarrErr_) + err * (T / pll_.tau1);
            oldCarrErr_ = err;
            flAcc_ += half; ++flN_;
            if (flN_ == 50) {
                const double ferr = std::arg(flAcc_) / (TWO_PI * T / 2);
                if (cfg_.flMonitor && std::fabs(ferr) > 25.0) { carrBasis_ += 50.0 * (ferr > 0 ? 1 : -1); falseLockFixes.push_back({int(epoch), ferr}); }
                flAcc_ = 0; flN_ = 0;
            }
            carrFreq = carrBasis_ + carrNco_;
        }
        // code loop (carrier aided)
        const double aE = std::abs(E), aL = std::abs(L);
        // normalized to the +-1/8-chip slope, so that the loop bandwidth does not depend on the spacing
        const double cerr = (aE + aL > 0) ? (aE - aL) / (aE + aL) * (DISC_SCALE / DISC_SCALE_REF) : 0.0;
        if (vt) {                                         // vector mode: the navigation filter drives the code NCO
            sumD_ += cerr; ++nD_;
            codeFreq = vtCodeFreq;
        } else {
            codeNco_ += dll_.tau2 / dll_.tau1 * (cerr - oldCodeErr_) + cerr * (T / dll_.tau1);
            oldCodeErr_ = cerr;
            codeFreq = CHIP_RATE * (1 + carrFreq / F_L1) - codeNco_;
        }

        // side-peak monitor (bump-jump, decision rule of Pocket SDR sdr_ch.c bump_jump(): powers summed
        // over 0.5 s; jump when the correlator on one side exceeds K x prompt and the prompt exceeds K x the
        // correlator on the other side, K = 1.3)
        if (state == L1State::TRACK && spMonitor) {
            spVE_ += std::norm(VE); spP_ += std::norm(P); spVL_ += std::norm(VL);
            if (++spN_ == SP_EPOCHS) {
                double shift = 0;
                if (spVE_ > SP_K * spP_ && spP_ > SP_K * spVL_) shift = -0.5;        // main peak at the VE offset (-1/2 chip)
                else if (spVL_ > SP_K * spP_ && spP_ > SP_K * spVE_) shift = +0.5;   // main peak at the VL offset (+1/2 chip)
                if (shift != 0) {
                    remCode += shift;                    // code phase of the next block: replica moved onto the main peak
                    oldCodeErr_ = 0;
                    sidePeakFixes.push_back({int(epoch), shift});
                    std::printf("  %c%02d side peak: VE/P %.2f VL/P %.2f (0.5-s amplitude ratios) -> code phase %+.1f chip\n", sysChar(), prn,
                                std::sqrt(spVE_ / spP_), std::sqrt(spVL_ / spP_), shift);
                }
                spVE_ = spP_ = spVL_ = 0; spN_ = 0;
            }
        }

        // lock metrics (moment C/N0 and PLI over 100 epochs)
        Zsum_ += std::norm(P); Z2sum_ += std::norm(P) * std::norm(P);
        pliNum_ += P.real() * P.real() - P.imag() * P.imag(); pliDen_ += std::norm(P);
        if (++nM_ == 100) {
            const double m2 = Zsum_ / nM_, m4 = Z2sum_ / nM_;
            const double pd = std::sqrt(std::max(2 * m2 * m2 - m4, 0.0)), pn = m2 - pd;
            cn0 = (pn > 0 && pd > 0) ? 10 * std::log10(pd / pn / T) : 0.0;
            pli = pliDen_ > 0 ? pliNum_ / pliDen_ : 0.0;
            Zsum_ = Z2sum_ = pliNum_ = pliDen_ = 0; nM_ = 0;
            // loss of lock: C/N0 below 25 dB-Hz for 3 consecutive seconds after pull-in (also ends
            // channels started on satellites that do not transmit the signal, e.g. GPS L1C on pre-GPS III)
            if (state == L1State::TRACK && epoch > 300) {
                lowCn0_ = (cn0 < 25.0) ? lowCn0_ + 1 : 0;
                if (lowCn0_ >= 3) state = L1State::LOST;
            }
        }

        // overlay sync and data symbols
        if (state == L1State::TRACK) {
            const int8_t s = P.real() >= 0 ? 1 : -1;
            if (!ovlSync) {
                signs_.push_back(s);
                if (int(signs_.size()) > cfg_.ovlSyncEpochs) signs_.pop_front();
                if (int(signs_.size()) == cfg_.ovlSyncEpochs && epoch % 100 == 0) trySync();
            } else {
                const int ov = 1 - 2 * codes_.overlay[size_t(overlayIndex(epoch))];
                const bool bad = (s != ovlPol * ov);
                ovlHist_.push_back(bad); ovlErrRecent += bad;
                if (ovlHist_.size() > 100) { ovlErrRecent -= ovlHist_.front(); ovlHist_.pop_front(); }
                if (ovlHist_.size() == 100 && ovlErrRecent > 20) {      // lost the overlay: resync
                    ovlSync = false; signs_.clear(); ovlHist_.clear(); ovlErrRecent = 0;
                } else {
                    // D P* removes the carrier (and its ambiguity), keeps the pilot overlay chip
                    const cd rel = D * std::conj(P);
                    const double v = (sys == L1Sys::NAVIC) ? rel.imag() : rel.real();
                    const double aP = std::abs(P);
                    symbols.push_back({epoch, float(aP > 0 ? v / aP * ov : 0.0)});   // ~ data amplitude, sign = symbol
                }
            }
        }
        lastP_ = P;
        ++epoch;
        return true;
    }

    double veOverP() const { return lastAbsP_ > 0 ? lastVE_ / lastAbsP_ : 0; }
    double vlOverP() const { return lastAbsP_ > 0 ? lastVL_ / lastAbsP_ : 0; }
    const char* stateName() const {
        return state == L1State::LOST ? "LOST" : state == L1State::PULLIN ? "PULL" : ovlSync ? "SYNC" : "TRK";
    }

private:
    L1ChannelConfig cfg_;
    L1Codes codes_;
    std::vector<uint8_t> pack_;
    LoopCoef pll_, dll_;
    double carrBasis_, carrNco_ = 0, oldCarrErr_ = 0, codeNco_ = 0, oldCodeErr_ = 0;
    cd lastP_ = 0, flAcc_ = 0; int flN_ = 0;
    double Zsum_ = 0, Z2sum_ = 0, pliNum_ = 0, pliDen_ = 0; int nM_ = 0;
    double lastVE_ = 0, lastVL_ = 0, lastAbsP_ = 0;
    int lowCn0_ = 0;
    static constexpr double SP_K = 1.3; static constexpr int SP_EPOCHS = 50;   // Pocket SDR BUMP_K, T_CN0
    double spVE_ = 0, spP_ = 0, spVL_ = 0; int spN_ = 0;
    double sumD_ = 0; int nD_ = 0;
    struct EpRec { int64_t epoch; double start, codeFreq; int64_t pos; double adr, carrFreq; };
    std::deque<EpRec> hist_;
    std::deque<int8_t> signs_;
    std::deque<int> ovlHist_;

    void trySync() {
        const int n = int(signs_.size());
        int best = 0, bestK = 0;
        for (int k = 0; k < L1_OVL_LEN; ++k) {           // first stored sign <-> overlay chip k
            int c = 0;
            for (int i = 0; i < n; ++i) c += signs_[size_t(i)] * (1 - 2 * codes_.overlay[size_t((k + i) % L1_OVL_LEN)]);
            if (std::abs(c) > std::abs(best)) { best = c; bestK = k; }
        }
        if (std::abs(best) >= cfg_.ovlSyncMin * n) {
            ovlSync = true; ovlPol = best > 0 ? 1 : -1;
            const int64_t firstEpoch = epoch - (n - 1);  // epoch of signs_[0]
            ovlEpoch0 = firstEpoch - bestK;
            if (expectedOvl0 >= 0)
                std::printf("  %c%02d overlay sync: chip at epoch 0 = %d, expected from C/A time %d -> %s\n", sysChar(), prn,
                            overlayIndex(0), expectedOvl0, overlayIndex(0) == expectedOvl0 ? "MATCH" : "MISMATCH");
            // GPS L1C carries no usable navigation data (null frames): its transmit time comes from the C/A
            // channel, trusted only when the overlay phase confirms the C/A-predicted code epoch
            if (expectedOvl0 >= 0 && aidedTow0 >= 0 && overlayIndex(0) == expectedOvl0 && !timeOk) setTime(aidedTow0, 0);
            signs_.clear(); ovlHist_.clear(); ovlErrRecent = 0;
        }
    }
};

}  // namespace navic
