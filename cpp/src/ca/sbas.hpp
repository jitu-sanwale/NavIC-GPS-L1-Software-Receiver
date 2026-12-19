// sbas.hpp - SBAS L1 (GAGAN) message decoding and corrections, RTCA DO-229D Appendix A.
//
// Signal: 1023-chip C/A-type code (PRN 120-158), 250 bit/s message, rate-1/2 K=7 convolutional
// code (G1 = 171, G2 = 133 octal), so 500 symbols/s (2 ms each). Message (1 s): 8-bit preamble
// (the 24-bit unique word 01010011 10011010 11000110 spread over three messages), 6-bit type,
// 212 data bits, CRC-24Q (parity over the first 226 bits).
//
// Decoding (same scheme as the GPS L5 CNAV decoder of the L5 receiver): hard symbols, free-start
// Viterbi over a window of up to 1500 symbols for both symbol-pair alignments, preamble search
// (either polarity), CRC-24Q check.
//
// Corrections (DO-229D A.4.4): PRN mask (MT 1), fast corrections and UDREI (MT 2-5, 24, 6), fast
// correction degradation (MT 7), degradation parameters (MT 10), long-term corrections (MT 24, 25,
// velocity code 0 and 1), ionospheric grid mask (MT 18) and delays (MT 26), GEO navigation (MT 9).
// MT 63 (null message; GAGAN Message Service payload) is passed to the caller for logging.
// Times: "tS" is receiver stream time (s since the start of the input), used for message receipt
// and time-outs; "tGps" is GPS time of week (s), used for long-term corrections with t0.
#pragma once
#include "lnav.hpp"
#include <algorithm>
#include <array>
#include <deque>
#include <limits>
#include <map>
#include <set>
#include <string>

namespace l1 {

// ---------------------------------------------------------------- coding
inline int parity_bits(unsigned v) { int p = 0; while (v) { p ^= 1; v &= v - 1; } return p; }

// hard-decision Viterbi with unknown start and end states: in = 2n symbols (0/1), out = n bits
// (rate 1/2, K = 7, G1 = 171, G2 = 133; register = (input << 6) | state)
inline void viterbi_free(const uint8_t* in, int n, std::vector<uint8_t>& out) {
    const int NS = 64;
    static int outSym[64][2][2];
    static bool init = false;
    if (!init) {
        for (int s = 0; s < 64; ++s)
            for (int b = 0; b < 2; ++b) {
                const unsigned reg = (unsigned(b) << 6) | unsigned(s);
                outSym[s][b][0] = parity_bits(reg & 0171);
                outSym[s][b][1] = parity_bits(reg & 0133);
            }
        init = true;
    }
    std::vector<int> metric(NS, 0), next(NS);
    std::vector<uint8_t> prevState(size_t(n) * NS), prevBit(size_t(n) * NS);
    for (int t = 0; t < n; ++t) {
        std::fill(next.begin(), next.end(), 1 << 29);
        const int r0 = in[2 * t], r1 = in[2 * t + 1];
        for (int s = 0; s < NS; ++s)
            for (int b = 0; b < 2; ++b) {
                const int ns = ((b << 6) | s) >> 1;
                const int m = metric[s] + (outSym[s][b][0] != r0) + (outSym[s][b][1] != r1);
                if (m < next[ns]) { next[ns] = m; prevState[size_t(t) * NS + ns] = uint8_t(s); prevBit[size_t(t) * NS + ns] = uint8_t(b); }
            }
        metric.swap(next);
    }
    int s = int(std::min_element(metric.begin(), metric.end()) - metric.begin());
    out.assign(size_t(n), 0);
    for (int t = n - 1; t >= 0; --t) { out[size_t(t)] = prevBit[size_t(t) * NS + s]; s = prevState[size_t(t) * NS + s]; }
}

inline void conv_encode(const std::vector<uint8_t>& bits, std::vector<uint8_t>& out, unsigned st = 0) {
    out.clear();
    for (uint8_t b : bits) {
        const unsigned reg = (unsigned(b) << 6) | st;
        out.push_back(uint8_t(parity_bits(reg & 0171)));
        out.push_back(uint8_t(parity_bits(reg & 0133)));
        st = (reg >> 1) & 0x3F;
    }
}

// CRC-24Q (polynomial 0x1864CFB), bits MSB first; 0 = valid over data + CRC
inline uint32_t crc24q(const uint8_t* bits, int n) {
    uint32_t crc = 0;
    for (int i = 0; i < n; ++i) {
        crc ^= uint32_t(bits[i] & 1) << 23;
        crc = (crc & 0x800000u) ? ((crc << 1) ^ 0x1864CFBu) : (crc << 1);
        crc &= 0xFFFFFFu;
    }
    return crc;
}

struct SbasMessage {
    int type = -1;
    double tS = 0;                 // stream time of the end of the message (receipt)
    int64_t startSym = 0;
    int preamble = 0;              // 0x53, 0x9A or 0xC6
    std::array<uint8_t, 250> bits{};
    std::string hex212() const {   // data field (bits 15-226) as 53 hex digits (212 bits)
        std::string h; static const char* d = "0123456789ABCDEF";
        for (int i = 0; i < 212; i += 4) {
            int v = 0;
            for (int k = 0; k < 4; ++k) v = 2 * v + bits[size_t(14 + i + k)];
            h += d[v];
        }
        return h;
    }
};

class SbasDecoder {
public:
    std::vector<SbasMessage> out;  // newly decoded messages (taken by the caller)
    int crcFail = 0, decoded = 0;
    bool g2Inverted = false;       // a G2-inverted encoder was detected (not used by DO-229D; tried as a fallback)

    // one 500-symbol/s soft symbol and the stream time of its end
    void push(float soft, double tS) {
        sym_.push_back(soft < 0 ? 1 : 0);
        tsym_.push_back(tS);
        ++total_;
        if (sym_.size() > 3000) { sym_.pop_front(); tsym_.pop_front(); ++base_; }
        if (total_ - lastDecode_ < 250 || sym_.size() < 600) return;
        lastDecode_ = total_;
        decode();
    }
    int64_t symbolsSeen() const { return total_; }
    // messages expected since the first one decoded (one per 500 symbols) but not decoded
    int missed() const { return firstSym_ < 0 ? 0 : std::max(0, int((lastEnd_ - firstSym_) / 500) + 1 - decoded); }

private:
    std::deque<uint8_t> sym_;
    std::deque<double> tsym_;
    int64_t base_ = 0, total_ = 0, lastDecode_ = 0;
    std::set<int64_t> seen_;

    void decode() {
        static const uint8_t PRE[3] = {0x53, 0x9A, 0xC6};
        const int W = int(std::min<size_t>(sym_.size(), 1500));
        const int64_t w0 = base_ + int64_t(sym_.size()) - W;
        std::vector<uint8_t> s(sym_.end() - W, sym_.end()), bits;
        for (int inv = 0; inv < 2; ++inv) {
            if (inv == 1 && decodedAny_ && !g2Inverted) break;        // the normal encoder works: no need
            for (int off = 0; off < 2; ++off) {
                std::vector<uint8_t> x(s.begin() + off, s.end());
                if (inv) for (size_t i = 1; i < x.size(); i += 2) x[i] ^= 1;   // G2 inverted
                const int n = int(x.size()) / 2;
                viterbi_free(x.data(), n, bits);
                // the first/last ~30 bits of a free-start/free-end window are less reliable
                for (int i = 0; i + 250 <= n; ++i) {
                    int pv = 0;
                    for (int k = 0; k < 8; ++k) pv = 2 * pv + bits[size_t(i + k)];
                    int pol = -1, pre = 0;
                    for (int q = 0; q < 3; ++q) {
                        if (pv == PRE[q]) { pol = 0; pre = PRE[q]; }
                        if ((pv ^ 0xFF) == PRE[q]) { pol = 1; pre = PRE[q]; }
                    }
                    if (pol < 0) continue;
                    const int64_t start = w0 + off + 2 * int64_t(i);
                    if (seen_.count(start)) continue;
                    SbasMessage m;
                    for (int k = 0; k < 250; ++k) m.bits[size_t(k)] = uint8_t(bits[size_t(i + k)] ^ pol);
                    if (crc24q(m.bits.data(), 250) != 0) { ++crcFail; continue; }
                    seen_.insert(start);
                    if (seen_.size() > 400) seen_.erase(seen_.begin());
                    m.type = int(lu(m.bits.data(), 9, 14));
                    m.startSym = start; m.preamble = pre;
                    const int64_t endSym = start + 500 - 1 - base_;
                    m.tS = (endSym >= 0 && endSym < int64_t(tsym_.size())) ? tsym_[size_t(endSym)] : tsym_.back();
                    out.push_back(m);
                    ++decoded; decodedAny_ = true;
                    if (firstSym_ < 0 || start < firstSym_) firstSym_ = start;
                    lastEnd_ = std::max(lastEnd_, start);
                    if (inv) g2Inverted = true;
                }
            }
        }
    }
    bool decodedAny_ = false;
    int64_t firstSym_ = -1, lastEnd_ = 0;
};

// ---------------------------------------------------------------- tables (DO-229D Appendix A)
inline double sig2_udre(int udrei) {          // Table A-6, m^2 (14: not monitored, 15: do not use)
    static const double t[14] = {0.0520, 0.0924, 0.1444, 0.2830, 0.4678, 0.8315, 1.2992, 1.8709, 2.5465, 3.3260,
                                 5.1968, 20.7870, 230.9661, 2078.695};
    return (udrei >= 0 && udrei < 14) ? t[udrei] : -1.0;
}
inline double sig2_give(int givei) {          // Table A-17, m^2 (15: not monitored)
    static const double t[15] = {0.0084, 0.0333, 0.0749, 0.1331, 0.2079, 0.2994, 0.4075, 0.5322, 0.6735, 0.8315,
                                 1.1974, 1.8709, 3.3260, 20.787, 187.0826};
    return (givei >= 0 && givei < 15) ? t[givei] : -1.0;
}
inline double fc_degr_a(int ai) {             // Table A-8, fast correction degradation factor, m/s^2
    static const double t[16] = {0.0, 0.00005, 0.00009, 0.00012, 0.00015, 0.00020, 0.00030, 0.00045,
                                 0.00060, 0.00090, 0.00150, 0.00210, 0.00270, 0.00330, 0.00460, 0.00580};
    return (ai >= 0 && ai < 16) ? t[ai] : 0.00580;
}
inline double fc_timeout(int ai, bool pa) {   // Table A-8, user time-out interval for fast corrections, s
    static const int npa[16] = {180, 180, 153, 135, 135, 117, 99, 81, 63, 45, 45, 27, 27, 27, 18, 18};
    static const int pa_[16] = {120, 120, 102, 90, 90, 78, 66, 54, 42, 30, 30, 18, 18, 18, 12, 12};
    if (ai < 0 || ai > 15) ai = 15;
    return pa ? pa_[ai] : npa[ai];
}

// IGP band (0-8) and index (1-201) -> latitude, longitude in degrees (DO-229D Table A-15).
// Columns of 5 degrees in longitude; column types: x1 = -75 -65 -55..55 65 75 85 (28),
// x2 = -55..55 (23), x3 = -75 -65 -55..55 65 75 (27), x4 = -85 -75 -65 -55..55 65 75 (28).
inline bool igp_latlon(int band, int index, double& lat, double& lon) {
    if (band < 0 || band > 8 || index < 1) return false;
    static const int type[9][8] = {
        {1, 2, 3, 2, 3, 2, 3, 2}, {4, 2, 3, 2, 3, 2, 3, 2}, {3, 2, 1, 2, 3, 2, 3, 2},
        {3, 2, 4, 2, 3, 2, 3, 2}, {3, 2, 3, 2, 1, 2, 3, 2}, {3, 2, 3, 2, 4, 2, 3, 2},
        {3, 2, 3, 2, 3, 2, 1, 2}, {3, 2, 3, 2, 3, 2, 4, 2}, {3, 2, 3, 2, 3, 2, 3, 2}};
    int k = index;
    for (int c = 0; c < 8; ++c) {
        std::vector<int> lats;
        const int t = type[band][c];
        if (t == 4) lats.push_back(-85);
        if (t != 2) { lats.push_back(-75); lats.push_back(-65); }
        for (int l = -55; l <= 55; l += 5) lats.push_back(l);
        if (t != 2) { lats.push_back(65); lats.push_back(75); }
        if (t == 1) lats.push_back(85);
        if (k <= int(lats.size())) {
            lat = lats[size_t(k - 1)];
            lon = -180 + 40 * band + 5 * c;
            return true;
        }
        k -= int(lats.size());
    }
    return false;
}

// ---------------------------------------------------------------- corrections of one GEO
// fast correction mode: 0 = least-squares line through the corrections of the last 60 s (default:
// averages the 0.125-m quantization, which the two-point rate turned into a false range rate and a
// sawtooth with a ~0.27 m snap at every update), 1 = DO-229D two-point RRC, 2 = no RRC
inline int g_rrcMode = 0;

struct FastCorr {
    std::deque<std::pair<double, double>> hist;   // (receipt time, PRC) of the last 60 s
    bool valid = false;
    double prc = 0, tof = -1e9;              // m, receipt time (stream s)
    double prcPrev = 0, tofPrev = -1e9; bool havePrev = false;
    int iodf = 0, udrei = 15; double tUdre = -1e9;
};
struct LongCorr {
    bool valid = false; int iode = -1, vel = 0;
    double dx[3] = {0, 0, 0}, dv[3] = {0, 0, 0}, daf0 = 0, daf1 = 0, t0 = 0;   // m, m/s, s, s/s, s of day
    double tRx = -1e9;
};
struct IgpVal { double givd = 0; int givei = 15; double t = -1e9; int iodi = -1; };
struct GeoNav { bool valid = false; double t0 = 0; int ura = 15; double x[3] = {0, 0, 0}, v[3] = {0, 0, 0}, a[3] = {0, 0, 0}; double af0 = 0, af1 = 0, tRx = -1e9; };
struct Mt10 {
    bool valid = false;
    double brrc = 0, cltcLsb = 0, cltcV1 = 0, iltcV1 = 0, cltcV0 = 0, iltcV0 = 0, cgeoLsb = 0, cgeoV = 0, igeo = 0,
           cer = 0, cionoStep = 0, iiono = 0, cionoRamp = 0; int rssUdre = 0, rssIono = 0; double ccov = 0; double tRx = -1e9;
};

struct SatCorr {
    bool ok = false; const char* why = "";
    double prc = 0;                          // m, added to the measured pseudorange
    double dpos[3] = {0, 0, 0};              // m, added to the broadcast satellite position
    double dclk = 0;                         // s, added to the broadcast satellite clock correction
    double sig2flt = 0;                      // m^2
    int udrei = 15;
};
struct IonoCorr { bool ok = false; double delay = 0, sig2 = 0, latpp = 0, lonpp = 0; int npts = 0; };

class SbasData {
public:
    int geoPrn = 0;
    bool pa = true;                          // precision approach time-outs (APV-I); false: NPA (en route)
    // PRN mask
    int iodp = -1; double tMask = -1e9; std::vector<int> maskPrn;   // slot (0-based) -> PRN
    std::map<int, FastCorr> fc;              // by PRN
    std::map<int, LongCorr> lt;
    // fast correction degradation (MT 7)
    bool have7 = false; int tlat = 0, iodp7 = -1; std::array<int, 51> ai{}; double t7 = -1e9;
    Mt10 m10;
    // ionosphere
    int iodi = -1; double tIgpMask = -1e9;
    std::map<int, std::vector<int>> bandMask;                 // band -> IGP indices set (1-based), in order
    std::map<std::pair<int, int>, IgpVal> grid;               // (lat, lon) degrees -> value
    GeoNav geo;
    std::map<int, int> typeCount;
    int mt0Count = 0; double lastMt0 = -1e9;

    // apply one CRC-checked message; returns false if the type is not used for corrections
    bool apply(const SbasMessage& m) {
        if (!replaying_) {
            ++typeCount[m.type];
            // keep the messages that need a mask (MT 2-7, 24, 25 need MT 1; MT 26 needs MT 18), so that
            // those received before their mask are applied when it arrives (matched by IODP / IODI;
            // their receipt times, and so the time-outs, are unchanged)
            const int ty = m.type;
            if ((ty >= 2 && ty <= 7) || ty == 24 || ty == 25 || ty == 26) {
                hist_.push_back(m);
                while (!hist_.empty() && m.tS - hist_.front().tS > 600.0) hist_.pop_front();
            }
        }
        const int iodpBefore = iodp, iodiBefore = iodi; const size_t bandsBefore = bandMask.size();
        const bool r = applyOne(m);
        if (!replaying_ && ((m.type == 1 && iodp != iodpBefore) || (m.type == 18 && (iodi != iodiBefore || bandMask.size() != bandsBefore)))) {
            replaying_ = true;
            for (const SbasMessage& h : hist_)
                if (m.type == 1 ? h.type != 26 : h.type == 26) applyOne(h);
            replaying_ = false;
        }
        return r;
    }

private:
    std::deque<SbasMessage> hist_;
    bool replaying_ = false;
    bool applyOne(const SbasMessage& m) {
        const uint8_t* b = m.bits.data();
        const double t = m.tS;
        switch (m.type) {
        case 0: ++mt0Count; lastMt0 = t; return true;          // "do not use for safety applications" (logged)
        case 1: {
            maskPrn.clear();
            for (int i = 1; i <= 210; ++i) if (b[14 + i - 1]) maskPrn.push_back(i);
            const int nIodp = int(lu(b, 225, 226));
            if (nIodp != iodp) { fc.clear(); lt.clear(); }    // new mask: old corrections no longer map
            iodp = nIodp; tMask = t;
            return true;
        }
        case 2: case 3: case 4: case 5: {
            const int iodf = int(lu(b, 15, 16)), iodpm = int(lu(b, 17, 18));
            if (iodpm != iodp) return true;
            const int base = (m.type - 2) * 13;
            for (int k = 0; k < 13; ++k) {
                const int slot = base + k;
                if (slot >= int(maskPrn.size())) break;
                setFast(maskPrn[size_t(slot)], ls(b, 19 + 12 * k, 30 + 12 * k) * 0.125, int(lu(b, 175 + 4 * k, 178 + 4 * k)), iodf, t);
            }
            return true;
        }
        case 6: {
            for (int i = 0; i < 51 && i < int(maskPrn.size()); ++i) {
                const int ud = int(lu(b, 23 + 4 * i, 26 + 4 * i));
                auto it = fc.find(maskPrn[size_t(i)]);
                if (it != fc.end()) { it->second.udrei = ud; it->second.tUdre = t; }
            }
            return true;
        }
        case 7: {
            tlat = int(lu(b, 15, 18)); iodp7 = int(lu(b, 19, 20));
            for (int i = 0; i < 51; ++i) ai[size_t(i)] = int(lu(b, 23 + 4 * i, 26 + 4 * i));
            have7 = true; t7 = t;
            return true;
        }
        case 9: {
            geo.t0 = lu(b, 23, 35) * 16.0; geo.ura = int(lu(b, 36, 39));
            geo.x[0] = ls(b, 40, 69) * 0.08; geo.x[1] = ls(b, 70, 99) * 0.08; geo.x[2] = ls(b, 100, 124) * 0.4;
            geo.v[0] = ls(b, 125, 141) * 0.000625; geo.v[1] = ls(b, 142, 158) * 0.000625; geo.v[2] = ls(b, 159, 176) * 0.004;
            geo.a[0] = ls(b, 177, 186) * 0.0000125; geo.a[1] = ls(b, 187, 196) * 0.0000125; geo.a[2] = ls(b, 197, 206) * 0.0000625;
            geo.af0 = ls(b, 207, 218) * std::ldexp(1.0, -31); geo.af1 = ls(b, 219, 226) * std::ldexp(1.0, -40);
            geo.valid = true; geo.tRx = t;
            return true;
        }
        case 10: {
            Mt10& d = m10;
            d.brrc = lu(b, 15, 24) * 0.002; d.cltcLsb = lu(b, 25, 34) * 0.002; d.cltcV1 = lu(b, 35, 44) * 0.00005;
            d.iltcV1 = lu(b, 45, 53); d.cltcV0 = lu(b, 54, 63) * 0.002; d.iltcV0 = lu(b, 64, 72);
            d.cgeoLsb = lu(b, 73, 82) * 0.0005; d.cgeoV = lu(b, 83, 92) * 0.00005; d.igeo = lu(b, 93, 101);
            d.cer = lu(b, 102, 107) * 0.5; d.cionoStep = lu(b, 108, 117) * 0.001; d.iiono = lu(b, 118, 126);
            d.cionoRamp = lu(b, 127, 136) * 0.000005; d.rssUdre = int(lu(b, 137, 137)); d.rssIono = int(lu(b, 138, 138));
            d.ccov = lu(b, 139, 145) * 0.1; d.valid = true; d.tRx = t;
            return true;
        }
        case 18: {
            const int band = int(lu(b, 19, 22)), nIodi = int(lu(b, 23, 24));
            if (nIodi != iodi) { bandMask.clear(); grid.clear(); }
            iodi = nIodi; tIgpMask = t;
            std::vector<int> v;
            for (int i = 1; i <= 201; ++i) if (b[24 + i - 1]) v.push_back(i);
            bandMask[band] = v;
            return true;
        }
        case 24: {
            const int iodpm = int(lu(b, 111, 112)), blk = int(lu(b, 113, 114)), iodf = int(lu(b, 115, 116));
            if (iodpm == iodp)
                for (int k = 0; k < 6; ++k) {
                    const int slot = blk * 13 + k;
                    if (slot >= int(maskPrn.size())) break;
                    setFast(maskPrn[size_t(slot)], ls(b, 15 + 12 * k, 26 + 12 * k) * 0.125, int(lu(b, 87 + 4 * k, 90 + 4 * k)), iodf, t);
                }
            longHalf(b, 121, t);
            return true;
        }
        case 25: longHalf(b, 15, t); longHalf(b, 121, t); return true;
        case 26: {
            const int band = int(lu(b, 15, 18)), blk = int(lu(b, 19, 22)), iodim = int(lu(b, 218, 219));
            if (iodim != iodi || !bandMask.count(band)) return true;
            const auto& mk = bandMask[band];
            for (int k = 0; k < 15; ++k) {
                const size_t n = size_t(blk * 15 + k);
                if (n >= mk.size()) break;
                double lat, lon;
                if (!igp_latlon(band, mk[n], lat, lon)) continue;
                IgpVal& g = grid[{int(lat), int(lon)}];
                g.givd = lu(b, 23 + 13 * k, 31 + 13 * k) * 0.125;
                g.givei = int(lu(b, 32 + 13 * k, 35 + 13 * k));
                g.t = t; g.iodi = iodim;
            }
            return true;
        }
        default: return false;
        }
    }

public:
    // time-outs (DO-229D Table A-25, PA / NPA)
    double toMask() const { return 600.0; }
    double toLong() const { return pa ? 240.0 : 360.0; }
    double toIono() const { return 600.0; }
    double toDeg() const { return pa ? 240.0 : 360.0; }   // MT 7 and MT 10

    bool maskOk(double tS) const { return iodp >= 0 && tS - tMask <= toMask(); }
    int slotOf(int prn) const { for (size_t i = 0; i < maskPrn.size(); ++i) if (maskPrn[i] == prn) return int(i); return -1; }

    // corrections for a GPS satellite with ephemeris issue iode, at stream time tS and GPS time tGps
    SatCorr corr(int prn, int iode, double tS, double tGps) const {
        SatCorr c;
        if (!maskOk(tS)) { c.why = "no PRN mask"; return c; }
        const int slot = slotOf(prn);
        if (slot < 0) { c.why = "not in mask"; return c; }
        auto f = fc.find(prn);
        if (f == fc.end() || !f->second.valid) { c.why = "no fast corr"; return c; }
        const FastCorr& F = f->second;
        const bool deg7 = have7 && tS - t7 <= toDeg();
        const int aiv = deg7 ? ai[size_t(slot)] : 15;
        const double Ifc = fc_timeout(aiv, pa);
        if (tS - F.tof > Ifc) { c.why = "fast corr timed out"; return c; }
        c.udrei = F.udrei;
        const double s2u = sig2_udre(F.udrei);
        if (s2u < 0) { c.why = F.udrei == 15 ? "UDREI 15 (do not use)" : "UDREI 14 (not monitored)"; return c; }
        auto l = lt.find(prn);
        if (l == lt.end() || !l->second.valid || tS - l->second.tRx > toLong()) { c.why = "no long-term corr"; return c; }
        const LongCorr& L = l->second;
        if (L.iode != iode) { c.why = "IODE mismatch"; return c; }
        // fast correction with range-rate correction (A.4.4.3, A.4.4.4)
        double rrc = 0, dtf = 0;
        if (g_rrcMode == 1 && F.havePrev && F.tof - F.tofPrev > 0 && F.tof - F.tofPrev <= Ifc) {
            dtf = F.tof - F.tofPrev;
            rrc = (F.prc - F.prcPrev) / dtf;
        }
        c.prc = F.prc + rrc * (tS - F.tof);
        if (g_rrcMode == 0 && F.hist.size() >= 2) {          // line through the last 60 s of corrections
            double m0 = 0, m1 = 0, m2 = 0, my = 0, mty = 0;
            for (const auto& h : F.hist) { const double x = h.first - F.tof; m0 += 1; m1 += x; m2 += x * x; my += h.second; mty += x * h.second; }
            const double det = m0 * m2 - m1 * m1;
            if (det > 1e-6) {
                const double b = (m0 * mty - m1 * my) / det, a = (my - b * m1) / m0;
                rrc = b; dtf = F.hist.back().first - F.hist.front().first;
                c.prc = a + b * (tS - F.tof);
            }
        }
        // long-term corrections (A.4.4.7)
        if (L.vel == 1) {
            double dt = tGps - L.t0;                       // t0 is in seconds of the GPS day
            dt = std::remainder(dt, 86400.0);
            for (int k = 0; k < 3; ++k) c.dpos[k] = L.dx[k] + L.dv[k] * dt;
            c.dclk = L.daf0 + L.daf1 * dt;
        } else {
            for (int k = 0; k < 3; ++k) c.dpos[k] = L.dx[k];
            c.dclk = L.daf0;
        }
        // sigma_flt^2 (A.4.5.1) with the degradation of MT 7 and MT 10
        const double a = fc_degr_a(aiv);
        const double epsFc = deg7 ? a * std::pow(tS - F.tUdre + tlat, 2) / 2.0 : 0.0;
        double epsRrc = 0, epsLtc = 0, epsEr = 0;
        const bool have10 = m10.valid && tS - m10.tRx <= toDeg();
        if (have10) {
            if (dtf > 0) epsRrc = (a * Ifc / 4.0 + m10.brrc / dtf) * (tS - F.tof);
            if (L.vel == 1) {
                double dt = std::remainder(tGps - L.t0, 86400.0);
                epsLtc = (dt >= 0 && dt <= m10.iltcV1) ? 0.0 : m10.cltcLsb + m10.cltcV1 * std::max(0.0, std::max(-dt, dt - m10.iltcV1));
            } else {
                epsLtc = m10.iltcV0 > 0 ? m10.cltcV0 * std::floor((tS - L.tRx) / m10.iltcV0) : 0.0;
            }
        }
        const double su = std::sqrt(s2u);
        c.sig2flt = (have10 && m10.rssUdre) ? s2u + epsFc * epsFc + epsRrc * epsRrc + epsLtc * epsLtc + epsEr * epsEr
                                            : std::pow(su + epsFc + epsRrc + epsLtc + epsEr, 2);
        c.ok = true;
        return c;
    }

    // ionospheric correction at L1 for a user at lat, lon (rad) to a satellite at az, el (rad)
    IonoCorr iono(double lat, double lon, double az, double el, double tS) const {
        IonoCorr r;
        const double Re = 6378.1363, hI = 350.0;
        const double psi = PI / 2 - el - std::asin(Re / (Re + hI) * std::cos(el));
        const double latpp = std::asin(std::sin(lat) * std::cos(psi) + std::cos(lat) * std::sin(psi) * std::cos(az));
        const double lonpp = lon + std::asin(std::sin(psi) * std::sin(az) / std::cos(latpp));
        const double Fpp = 1.0 / std::sqrt(1.0 - std::pow(Re * std::cos(el) / (Re + hI), 2));
        r.latpp = latpp / DEG; r.lonpp = std::remainder(lonpp / DEG, 360.0);
        if (iodi < 0 || tS - tIgpMask > toIono()) return r;
        for (int sp : {5, 10}) {
            const double la1 = std::floor(r.latpp / sp) * sp, lo1 = std::floor(r.lonpp / sp) * sp;
            const double x = (r.lonpp - lo1) / sp, y = (r.latpp - la1) / sp;
            // corners: NE, NW, SW, SE (DO-229D numbering 1-4) and their (x, y) in the cell
            const double cla[4] = {la1 + sp, la1 + sp, la1, la1}, clo[4] = {lo1 + sp, lo1, lo1, lo1 + sp};
            const double cx[4] = {1, 0, 0, 1}, cy[4] = {1, 1, 0, 0};
            bool have[4]; double v[4] = {0, 0, 0, 0}, s2[4] = {0, 0, 0, 0}; int n = 0;
            for (int k = 0; k < 4; ++k) {
                have[k] = igpValue(int(cla[k]), int(std::remainder(clo[k], 360.0)), tS, v[k], s2[k]);
                n += have[k];
            }
            double w[4] = {0, 0, 0, 0};
            if (n == 4) {
                w[0] = x * y; w[1] = (1 - x) * y; w[2] = (1 - x) * (1 - y); w[3] = x * (1 - y);
            } else if (n == 3) {                                   // triangle of the three (barycentric)
                int idx[3], j = 0; for (int k = 0; k < 4; ++k) if (have[k]) idx[j++] = k;
                const double x1 = cx[idx[0]], y1 = cy[idx[0]], x2 = cx[idx[1]], y2 = cy[idx[1]], x3 = cx[idx[2]], y3 = cy[idx[2]];
                const double det = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3);
                const double l1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / det;
                const double l2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / det;
                const double l3 = 1 - l1 - l2;
                if (l1 < -1e-9 || l2 < -1e-9 || l3 < -1e-9) continue;   // IPP outside the triangle
                w[idx[0]] = l1; w[idx[1]] = l2; w[idx[2]] = l3;
            } else continue;
            double vd = 0, sv = 0;
            for (int k = 0; k < 4; ++k) { vd += w[k] * v[k]; sv += w[k] * s2[k]; }
            r.delay = Fpp * vd; r.sig2 = Fpp * Fpp * sv; r.npts = n; r.ok = true;
            return r;
        }
        return r;
    }

    // GEO position (ECEF, m) at GPS time tGps
    bool geoPos(double tGps, double x[3]) const {
        if (!geo.valid) return false;
        const double dt = std::remainder(tGps - geo.t0, 86400.0);
        for (int k = 0; k < 3; ++k) x[k] = geo.x[k] + geo.v[k] * dt + 0.5 * geo.a[k] * dt * dt;
        return true;
    }

    // summary of what the receiver holds from this GEO (for the console)
    std::string status(double tS) const {
        int nfc = 0, nlt = 0, nig = 0;
        for (auto& kv : fc) if (kv.second.valid && tS - kv.second.tof < 60) ++nfc;
        for (auto& kv : lt) if (kv.second.valid && tS - kv.second.tRx < toLong()) ++nlt;
        for (auto& kv : grid) if (tS - kv.second.t < toIono() && kv.second.givei < 15) ++nig;
        char s[200];
        std::snprintf(s, sizeof s, "mask %s (%zu PRN, IODP %d) | fast %d | long-term %d | IGPs %d (IODI %d) | MT7 %s MT10 %s | MT0 %d",
                      maskOk(tS) ? "ok" : "--", maskPrn.size(), iodp, nfc, nlt, nig, iodi, have7 ? "ok" : "--", m10.valid ? "ok" : "--", mt0Count);
        return s;
    }

private:
    void setFast(int prn, double prc, int udrei, int iodf, double t) {
        FastCorr& F = fc[prn];
        if (F.valid && t <= F.tof) {                       // the same message applied again (replay): no new data
            if (t == F.tof) { F.udrei = udrei; return; }
        }
        if (F.valid) { F.prcPrev = F.prc; F.tofPrev = F.tof; F.havePrev = true; }
        if (!F.hist.empty() && t <= F.hist.back().first) F.hist.clear();   // older message replayed: restart the history
        F.hist.push_back({t, prc});
        while (!F.hist.empty() && t - F.hist.front().first > 60.0) F.hist.pop_front();
        F.prc = prc; F.tof = t; F.udrei = udrei; F.tUdre = t; F.iodf = iodf; F.valid = true;
    }
    // one 106-bit half of MT 24/25 starting at bit s (1-based)
    void longHalf(const uint8_t* b, int s, double t) {
        const int v = int(lu(b, s, s));
        if (v == 0) {
            const int iodpm = int(lu(b, s + 103, s + 104));
            if (iodpm != iodp) return;
            for (int j = 0; j < 2; ++j) {
                const int o = s + 1 + j * 51;
                const int slotNo = int(lu(b, o, o + 5));
                if (slotNo == 0 || slotNo > int(maskPrn.size())) continue;
                LongCorr& L = lt[maskPrn[size_t(slotNo - 1)]];
                L.vel = 0; L.iode = int(lu(b, o + 6, o + 13));
                L.dx[0] = ls(b, o + 14, o + 22) * 0.125; L.dx[1] = ls(b, o + 23, o + 31) * 0.125; L.dx[2] = ls(b, o + 32, o + 40) * 0.125;
                L.daf0 = ls(b, o + 41, o + 50) * std::ldexp(1.0, -31);
                L.dv[0] = L.dv[1] = L.dv[2] = 0; L.daf1 = 0; L.t0 = 0;
                L.tRx = t; L.valid = true;
            }
        } else {
            const int iodpm = int(lu(b, s + 104, s + 105));
            if (iodpm != iodp) return;
            const int slotNo = int(lu(b, s + 1, s + 6));
            if (slotNo == 0 || slotNo > int(maskPrn.size())) return;
            LongCorr& L = lt[maskPrn[size_t(slotNo - 1)]];
            L.vel = 1; L.iode = int(lu(b, s + 7, s + 14));
            L.dx[0] = ls(b, s + 15, s + 25) * 0.125; L.dx[1] = ls(b, s + 26, s + 36) * 0.125; L.dx[2] = ls(b, s + 37, s + 47) * 0.125;
            L.daf0 = ls(b, s + 48, s + 58) * std::ldexp(1.0, -31);
            L.dv[0] = ls(b, s + 59, s + 66) * std::ldexp(1.0, -11); L.dv[1] = ls(b, s + 67, s + 74) * std::ldexp(1.0, -11);
            L.dv[2] = ls(b, s + 75, s + 82) * std::ldexp(1.0, -11);
            L.daf1 = ls(b, s + 83, s + 90) * std::ldexp(1.0, -39);
            L.t0 = lu(b, s + 91, s + 103) * 16.0;
            L.tRx = t; L.valid = true;
        }
    }
    bool igpValue(int lat, int lon, double tS, double& v, double& s2) const {
        if (lon == 180) lon = -180;
        auto it = grid.find({lat, lon});
        if (it == grid.end()) return false;
        const IgpVal& g = it->second;
        if (g.givei >= 15 || tS - g.t > toIono() || g.iodi != iodi) return false;
        double sg = sig2_give(g.givei);
        if (m10.valid && tS - m10.tRx <= toDeg()) {
            const double dt = tS - g.t;
            const double eps = (m10.iiono > 0 ? m10.cionoStep * std::floor(dt / m10.iiono) : 0.0) + m10.cionoRamp * dt;
            sg = m10.rssIono ? sg + eps * eps : std::pow(std::sqrt(sg) + eps, 2);
        }
        v = g.givd; s2 = sg;
        return true;
    }
};

}  // namespace l1
