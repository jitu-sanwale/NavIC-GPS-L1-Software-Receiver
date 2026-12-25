// channel.hpp - one GPS L1 C/A or SBAS L1 (GAGAN) tracking channel, after the NavIC L5 channel of
// the L5 receiver: E/P/L correlators (+-0.5 chip, SIMD correlator.hpp), decision-directed FLL
// pull-in (0.4 s), Costas PLL (20 Hz) and carrier-aided DLL (0.25 Hz default, l1_rx --ca-dll-bw) with SoftGNSS loop filters,
// moment C/N0 estimator and phase-lock indicator, and loss-of-lock detection.
//   GPS:  bit synchronization (histogram of prompt sign changes over 20 ms), 50-bit/s bits,
//         LNAV subframe sync and decoding (lnav.hpp, ported from the CU Boulder SoftGNSS),
//         transmit time from the HOW time of week.
//   SBAS: symbol synchronization (sign changes over 2 ms), 500 symbol/s, message decoding
//         (sbas.hpp); the decoded messages are taken by the receiver loop.
#pragma once
#include "ca_code.hpp"
#include "correlator.hpp"
#include "sbas.hpp"
#include <algorithm>
#include <array>
#include <deque>
#include <map>

namespace l1 {

struct LoopCoef { double tau1, tau2; };
inline LoopCoef loop_coef(double bw, double zeta, double k) {
    const double wn = bw * 8 * zeta / (4 * zeta * zeta + 1);
    return {k / (wn * wn), 2 * zeta / wn};
}

enum class ChState { PULLIN, TRACK, LOST };

// vector tracking: the lowest phase-lock indicator (mean over 0.5 s) at which a channel still has a
// signal (L5 receiver: vector-tracked channels of weak-signal tests stay above 0.5, noise reads 0 +- 0.1)
constexpr double VT_MIN_PLI = 0.3;

struct EpochRec { int64_t epoch; double start; double codeFreq; int64_t pos; double adr; double carrFreq; };

// threshold set, for matched scalar/vector comparisons (l1_rx --thr): 0 = native (each mode its own),
// 1 = scalar thresholds in both modes, 2 = vector thresholds in both modes
inline int g_thrMode = 0;
inline double g_caDllBw = 0.25;     // C/A DLL noise bandwidth (Hz), set by l1_rx --ca-dll-bw (was 2 Hz until 2026-12-17)

class Channel {
public:
    int prn;
    bool sbas;
    ChState state = ChState::PULLIN;
    double fs;
    int64_t pos;                 // absolute sample index of the next block start
    double remCode = 0;          // code phase (chips) at pos
    double codeFreq, carrFreq, carrPhase = 0;
    double cn0 = 0, pli = 0;
    double adr = 0;              // accumulated carrier phase (cycles) at pos
    int64_t epoch = 0;           // 1-ms code epochs since tracking start
    // GPS navigation message
    bool bitSync = false; int bitPhase = 0;
    bool sfLock = false; int sfOk = 0, sfFail = 0;
    double towRef = 0; int64_t towRefEpoch = 0;
    LnavEphemeris eph;           // committed (consistent) ephemeris
    LnavEphemeris ephPrev;       // the one before it: GAGAN long-term corrections can still refer to it
                                 // after a cutover (DO-229D: use the ephemeris whose IODE matches)
    LnavIono iono; LnavUtc utc;
    int ephUpdates = 0;
    std::map<int, int> sfCount;  // subframes decoded by ID
    // vector tracking (as in the L5 receiver): the code NCO is commanded by the navigation filter
    bool vt = false;
    double vtCodeFreq = 0;
    bool aided = false;          // carrier NCO aided by the filter's Doppler prediction
    // mean code discriminator (chips, normalized E-L) since the last call
    bool takeDisc(double& d) { if (nD_ == 0) return false; d = sumD_ / nD_; sumD_ = 0; nD_ = 0; return true; }
    void enterVT() { vt = true; vtCodeFreq = codeFreq; sumD_ = 0; nD_ = 0; }
    // back to the scalar DLL without a jump in code frequency
    void leaveVT() { disableAid(); vt = false; codeNco_ = CHIP_RATE * (1 + carrFreq / F_L1) - codeFreq; oldCodeErr_ = 0; }
    // filter-aided carrier: the NCO runs at the filter's predicted Doppler plus a narrow PLL correction
    void enableAid(double bwHz) {
        if (aided || state != ChState::TRACK) return;
        aided = true; carrBasis_ = carrFreq; carrNco_ = 0; oldCarrErr_ = 0;
        pll_ = loop_coef(bwHz, 0.707, 0.25);
    }
    void setAidDoppler(double hz) { if (aided) carrBasis_ = hz; }
    void disableAid() {
        if (!aided) return;
        aided = false; carrBasis_ = carrFreq; carrNco_ = 0; oldCarrErr_ = 0;
        pll_ = loop_coef(20.0, 0.707, 0.25);
    }
    // usable as a vector-tracking code measurement: some phase lock is needed (PLI >= 0.3), so that a
    // channel left with noise, whose C/N0 estimate can still read 28-31 dB-Hz, is not used
    bool usableVT() const { if (g_thrMode == 1) return usable(); return !sbas && state == ChState::TRACK && sfLock && eph.plausible() && eph.health == 0 && cn0 >= 28.0 && pli >= VT_MIN_PLI; }
    // SBAS
    SbasDecoder sdec;
    double startS;               // stream time at which the channel started

    Channel(int prn_, double fs_, int64_t codeStart, double doppler)
        : prn(prn_), sbas(is_sbas(prn_)), fs(fs_), pos(codeStart), codeFreq(CHIP_RATE * (1 + doppler / F_L1)), carrFreq(doppler),
          code_(ca_code(prn_)) {
        codeExt_.resize(CODE_LEN + 4);
        for (int i = 0; i < CODE_LEN + 4; ++i) codeExt_[i] = code_[(i - 1 + CODE_LEN) % CODE_LEN];
        { const float* t[1] = {codeExt_.data()}; pack_ = pack_epl(t, 1, CODE_LEN); }
        pll_ = loop_coef(20.0, 0.707, 0.25);
        dll_ = loop_coef(g_caDllBw, 0.707, 1.0);
        startS = double(codeStart) / fs;
        eph.prn = prn_;
    }

    char sysChar() const { return sbas ? 'S' : 'G'; }

    int nextBlock() const { return int(std::ceil((CODE_LEN - remCode) / (codeFreq / fs))); }

    // process one code period if the samples are available; returns false otherwise
    bool step(const SampleSource& src) {
        if (state == ChState::LOST) return false;
        const double cstep = codeFreq / fs;
        if (!std::isfinite(codeFreq) || !std::isfinite(remCode) || std::fabs(codeFreq / CHIP_RATE - 1.0) > 0.01 ||
            remCode < -2.0 || remCode >= CODE_LEN) { state = ChState::LOST; return false; }
        const int blk = nextBlock();
        const int8_t* iq;
        if (blk < 1 || !src.get(pos, blk, iq)) return false;
        hist_.push_back({epoch, pos - remCode / cstep, codeFreq, pos, adr, carrFreq});
        if (hist_.size() > 400) hist_.pop_front();
        adr += carrFreq * blk / fs;

        float o[6];
        correlate_epl(iq, blk, carrPhase, carrFreq / fs, remCode + 1.0, cstep, pack_.data(), 1, o);
        const float iE = o[0], qE = o[1], iP = o[2], qP = o[3], iL = o[4], qL = o[5];
        const double T = blk / fs;
        carrPhase = std::fmod(carrPhase + carrFreq * blk / fs, 1.0);
        remCode = remCode + blk * cstep - CODE_LEN;
        pos += blk;

        if (state == ChState::PULLIN) {
            // decision-directed FLL; over 2 ms (SBAS symbols) the cross product can see a symbol
            // change, which atan(cross/dot) tolerates (it ignores a 180-degree flip)
            if (epoch > 0) {
                const double dot = iP * lastI_ + qP * lastQ_, cross = lastI_ * qP - iP * lastQ_;
                if (dot != 0) carrFreq += 0.2 * std::atan(cross / dot) / (TWO_PI * T);
            }
            if (epoch >= 400) { state = ChState::TRACK; carrBasis_ = carrFreq; carrNco_ = 0; oldCarrErr_ = 0; }
        } else {
            const double err = (iP != 0) ? std::atan(qP / iP) / TWO_PI : 0.0;   // Costas
            carrNco_ += pll_.tau2 / pll_.tau1 * (err - oldCarrErr_) + err * (T / pll_.tau1);
            oldCarrErr_ = err;
            carrFreq = carrBasis_ + carrNco_;
        }
        const double aE = std::hypot(iE, qE), aL = std::hypot(iL, qL);
        const double cerr = (aE + aL > 0) ? (aE - aL) / (aE + aL) : 0.0;
        if (vt) {                                         // vector mode: the filter drives the code NCO
            sumD_ += cerr; ++nD_;
            codeFreq = vtCodeFreq;
        } else {                                          // scalar DLL, carrier aided
            codeNco_ += dll_.tau2 / dll_.tau1 * (cerr - oldCodeErr_) + cerr * (T / dll_.tau1);
            oldCodeErr_ = cerr;
            codeFreq = CHIP_RATE * (1 + carrFreq / F_L1) - codeNco_;
        }

        lastI_ = iP; lastQ_ = qP;
        Z_.push_back(double(iP) * iP + double(qP) * qP);
        pliAcc_.push_back((double(iP) * iP - double(qP) * qP) / std::max(double(iP) * iP + double(qP) * qP, 1e-12));
        if (Z_.size() > 500) { Z_.pop_front(); pliAcc_.pop_front(); }
        if (epoch % 100 == 99) update_cn0(T);

        if (sbas) sbas_symbols(iP); else bits(iP);
        ++epoch;
        return true;
    }

    // GPS transmit time of the signal received at absolute sample n (needs subframe sync)
    bool transmitTime(double n, double& t) const {
        if (sbas || !sfLock || hist_.empty()) return false;
        for (auto it = hist_.rbegin(); it != hist_.rend(); ++it) {
            if (it->start <= n) {
                if (n - it->start > 1.5 * fs * 1e-3) return false;
                t = towRef + (it->epoch - towRefEpoch) * 1e-3 + (n - it->start) * it->codeFreq / fs / CHIP_RATE;
                return true;
            }
        }
        return false;
    }
    bool carrierCycles(double n, double& a) const {
        for (auto it = hist_.rbegin(); it != hist_.rend(); ++it)
            if (double(it->pos) <= n) { a = it->adr + it->carrFreq * (n - double(it->pos)) / fs; return true; }
        return false;
    }
    bool usable() const {
        if (g_thrMode == 2) return !sbas && state == ChState::TRACK && sfLock && eph.plausible() && eph.health == 0 && cn0 >= 28.0 && pli >= VT_MIN_PLI;
        return !sbas && state == ChState::TRACK && sfLock && eph.plausible() && eph.health == 0 && cn0 >= 30.0 && pli >= 0.7;
    }
    // looser limits for a satellite already in the solution (hysteresis, see main.cpp)
    bool usableHold() const {
        return !sbas && state == ChState::TRACK && sfLock && eph.plausible() && eph.health == 0 && cn0 >= 28.0 && pli >= 0.5;
    }
    const char* stateName() const {
        if (state == ChState::PULLIN) return "PULL-IN";
        if (state == ChState::LOST) return "LOST";
        if (sbas) return sdec.decoded > 0 ? "MSG" : bitSync ? "SYMSYNC" : "TRACK";
        if (vt) return aided ? "VEC-AID" : "VECTOR";
        if (sfLock && eph.complete() && !eph.plausible()) return "BAD-EPH";
        if (sfLock && eph.complete()) return "NAV";
        if (sfLock) return "DECODE";
        if (bitSync) return "BITSYNC";
        return "TRACK";
    }
    double codePhaseChips() const { return std::fmod(remCode + CODE_LEN, CODE_LEN); }

private:
    std::array<float, CODE_LEN> code_;
    std::vector<float> codeExt_;
    std::vector<uint8_t> pack_;
    LoopCoef pll_, dll_;
    double carrBasis_ = 0, carrNco_ = 0, oldCarrErr_ = 0, codeNco_ = 0, oldCodeErr_ = 0;
    float lastI_ = 0, lastQ_ = 0;
    std::deque<EpochRec> hist_;
    std::deque<double> Z_, pliAcc_;
    int lowCount_ = 0, noLockCount_ = 0;
    double sumD_ = 0; int nD_ = 0;
    // bit / symbol sync
    std::array<int, 20> trans_{};
    float prevP_ = 0;
    double acc_ = 0; int accN_ = 0; int64_t accStart_ = 0;
    // LNAV bits (+-1) and the code epoch of each bit start
    std::vector<int> bits_; std::vector<int64_t> bitEpoch_;
    size_t search_ = 2, nextSf_ = 0;
    int consecFail_ = 0;
    LnavEphemeris ephNew_;

    void update_cn0(double T) {
        if (Z_.size() < 100) return;
        double m = 0; for (double z : Z_) m += z; m /= double(Z_.size());
        double v = 0; for (double z : Z_) v += (z - m) * (z - m); v /= double(Z_.size() - 1);
        const double d = m * m - v;
        double q = 0;
        if (d > 0) { const double a2 = std::sqrt(d), var = 0.5 * (m - a2); if (var > 0) q = a2 / (2 * var * T); }
        cn0 = 10 * std::log10(std::max(q, 1.0));
        double p = 0; for (double x : pliAcc_) p += x; pli = p / double(pliAcc_.size());
        if (state == ChState::TRACK) {
            if (g_thrMode == 0 ? vt : g_thrMode == 2) {
                // vector mode: the filter steers the code, so a weak phase lock alone does not end the
                // channel; lost after 5 s with C/N0 below 25 dB-Hz (the noise level) or 2 s without any
                // phase lock (PLI < 0.3), as in the L5 receiver
                lowCount_ = (cn0 < 25.0) ? lowCount_ + 1 : 0;
                noLockCount_ = (pli < VT_MIN_PLI) ? noLockCount_ + 1 : 0;
                if (lowCount_ >= 50 || noLockCount_ >= 20) state = ChState::LOST;
            } else {
                // loss of lock: phase-lock indicator or C/N0 low for 1.5 s (the moment estimator reads
                // 24-28 dB-Hz on noise alone)
                lowCount_ = (pli < 0.6 || cn0 < 28.0) ? lowCount_ + 1 : 0;
                if (lowCount_ >= 15) state = ChState::LOST;
            }
        }
    }

    // ---- SBAS: 2-ms symbols
    void sbas_symbols(float iP) {
        if (state != ChState::TRACK) { prevP_ = iP; return; }
        const int64_t e = epoch;
        if (!bitSync) {
            if (e > 600 && ((iP > 0) != (prevP_ > 0))) ++trans_[size_t(e % 2)];
            prevP_ = iP;
            if (e >= 1600) {             // 1 s of symbols: transitions happen at symbol starts only
                bitPhase = trans_[0] >= trans_[1] ? 0 : 1;
                bitSync = true; lastDecodeEpoch_ = e;
            }
            return;
        }
        // no message for 4 s (one is broadcast every second): the symbol boundary was chosen wrong
        // (possible from 1 s of sign changes at a low C/N0) and every symbol straddles two code
        // periods; take the other phase and restart the decoder
        if (sdec.decoded != lastDecoded_) { lastDecoded_ = sdec.decoded; lastDecodeEpoch_ = e; }
        if (e - lastDecodeEpoch_ > 4000) {
            bitPhase ^= 1; ++phaseFlips;
            sdec = SbasDecoder(); lastDecoded_ = 0; lastDecodeEpoch_ = e; acc_ = 0; accN_ = 0;
        }
        if (e % 2 == bitPhase) {
            if (accN_ == 2) sdec.push(float(acc_), double(pos) / fs);
            acc_ = 0; accN_ = 0;
        }
        acc_ += iP; ++accN_;
    }
    int lastDecoded_ = 0; int64_t lastDecodeEpoch_ = 0;
public:
    int phaseFlips = 0;          // SBAS symbol-phase corrections
private:

    // ---- GPS: 20-ms bits and LNAV subframes
    void bits(float iP) {
        if (state != ChState::TRACK) { prevP_ = iP; return; }
        const int64_t e = epoch;
        if (!bitSync) {
            if (e > 600 && ((iP > 0) != (prevP_ > 0))) ++trans_[size_t(e % 20)];
            prevP_ = iP;
            if (e >= 2600) {
                bitPhase = int(std::max_element(trans_.begin(), trans_.end()) - trans_.begin());
                bitSync = true;
            }
            return;
        }
        if (e % 20 == bitPhase) {
            if (accN_ == 20) { bits_.push_back(acc_ > 0 ? 1 : -1); bitEpoch_.push_back(accStart_); decode(); }
            acc_ = 0; accN_ = 0; accStart_ = e;
        }
        acc_ += iP; ++accN_;
    }

    // parity of the 10 words of the subframe whose first bit is bits_[k] (needs bits_[k-2], [k-1])
    bool subframe_parity(size_t k) const {
        for (int w = 0; w < 10; ++w) if (lnav_parity(&bits_[k + size_t(30 * w) - 2]) == 0) return false;
        return true;
    }
    // data bits of the subframe at k (CU checkPhase.m: d1..d24 inverted when D30* is 1; a '1' is a
    // positive prompt, so the result does not depend on the carrier phase ambiguity)
    void subframe_bits(size_t k, uint8_t* s) const {
        int d30 = bits_[k - 1];
        for (int w = 0; w < 10; ++w) {
            for (int i = 0; i < 30; ++i) {
                const int raw = bits_[k + size_t(30 * w + i)] > 0 ? 1 : 0;
                s[30 * w + i] = uint8_t((i < 24 && d30 > 0) ? raw ^ 1 : raw);
            }
            d30 = bits_[k + size_t(30 * w + 29)];
        }
    }
    bool preamble_at(size_t k) const {
        static const int PRE[8] = {1, -1, -1, -1, 1, -1, 1, 1};
        int c = 0;
        for (int i = 0; i < 8; ++i) c += bits_[k + size_t(i)] * PRE[i];
        return std::abs(c) == 8;
    }

    bool try_subframe(size_t k) {
        if (!subframe_parity(k)) return false;
        uint8_t s[300];
        subframe_bits(k, s);
        // preamble after the inversion rule: 10001011
        static const uint8_t P8[8] = {1, 0, 0, 0, 1, 0, 1, 1};
        for (int i = 0; i < 8; ++i) if (s[i] != P8[i]) return false;
        const LnavSubframe r = lnav_subframe(s, ephNew_, iono, utc);
        if (!r.ok) return false;
        ++sfCount[r.id];
        towRef = r.tow; towRefEpoch = bitEpoch_[k];
        sfLock = true;
        commit_ephemeris();
        return true;
    }

    void commit_ephemeris() {
        if (!ephNew_.complete()) return;
        if (eph.complete() && eph.iodc == ephNew_.iodc && eph.toe == ephNew_.toe) return;
        if (eph.complete()) ephPrev = eph;
        eph = ephNew_;
        ++ephUpdates;
    }

    void decode() {
        if (!sfLock) {
            // NAVdecoding.m: preamble (either polarity), parity of TLM and HOW; here all ten words
            while (search_ + 300 <= bits_.size()) {
                if (search_ >= 2 && preamble_at(search_) && try_subframe(search_)) { nextSf_ = search_ + 300; ++sfOk; consecFail_ = 0; break; }
                ++search_;
            }
        } else {
            while (nextSf_ + 300 <= bits_.size()) {
                if (try_subframe(nextSf_)) { ++sfOk; consecFail_ = 0; }
                else {
                    ++sfFail;
                    if (++consecFail_ >= 3) { sfLock = false; search_ = nextSf_; consecFail_ = 0; break; }   // lost subframe sync
                }
                nextSf_ += 300;
            }
        }
        const size_t base = sfLock ? (nextSf_ > 300 ? nextSf_ - 300 : 0) : (search_ > 300 ? search_ - 300 : 0);
        if (base > 3000) {
            bits_.erase(bits_.begin(), bits_.begin() + std::ptrdiff_t(base));
            bitEpoch_.erase(bitEpoch_.begin(), bitEpoch_.begin() + std::ptrdiff_t(base));
            if (sfLock) nextSf_ -= base; else search_ -= base;
        }
    }
};

}  // namespace l1
