// bench.cpp - per-module processing cost on the target (Raspberry Pi 5), for the resource table:
// channel step (NavIC L1 BOC, GPS L1C BOC, GPS L1 C/A), acquisition (L1 10-ms FFT per PRN, C/A batch of
// 32 PRNs), navigation frame decoding (BCH + 2 LDPC + CRC), least-squares PVT and vector-filter update.
// Usage: l1_bench [test/nav_frame_I12_toi156.bin]
#include "l1_acquisition.hpp"
#include "l1_channel.hpp"
#include "l1_vt.hpp"
#include "ca/acquisition.hpp"
#include "ca/channel.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>

using namespace navic;
using clk = std::chrono::steady_clock;
static double us(clk::time_point a) { return std::chrono::duration<double, std::micro>(clk::now() - a).count(); }

struct BufSrc : SampleSource {            // returns the same noise buffer for any request
    std::vector<int8_t> b;
    bool get(int64_t, int n, const int8_t*& iq) const override { if (2 * size_t(n) > b.size()) return false; iq = b.data(); return true; }
};
struct CaBufSrc : l1::SampleSource {
    const BufSrc& s;
    explicit CaBufSrc(const BufSrc& s_) : s(s_) {}
    bool get(int64_t f, int n, const int8_t*& iq) const override { return s.get(f, n, iq); }
};

int main(int argc, char** argv) {
    const double fs = 8e6;
    BufSrc src; src.b.resize(size_t(2 * 0.03 * fs));
    std::mt19937 rng(1); std::normal_distribution<double> nd(0, 25);
    for (auto& v : src.b) v = int8_t(std::lround(std::max(-127.0, std::min(127.0, nd(rng)))));
    std::printf("Raspberry Pi 5 per-module cost (fs = %.0f Msps, single thread)\n", fs / 1e6);
    // channel steps
    {
        L1Channel c(L1Sys::NAVIC, 10, fs, 0, 100.0);
        for (int i = 0; i < 20; ++i) c.step(src);
        const auto t = clk::now(); const int N = 500;
        for (int i = 0; i < N; ++i) { c.state = L1State::TRACK; c.step(src); }
        const double u = us(t) / N;
        std::printf("  NavIC L1 channel step (10-ms block, 6 BOC correlators, loops): %7.1f us -> %5.2f %% of a core per channel\n", u, u / 1e4 * 100);
        L1Channel g(L1Sys::GPS, 18, fs, 0, 100.0);
        const auto t2 = clk::now();
        for (int i = 0; i < N; ++i) { g.state = L1State::TRACK; g.step(src); }
        const double u2 = us(t2) / N;
        std::printf("  GPS L1C channel step (10-ms block):                            %7.1f us -> %5.2f %% of a core per channel\n", u2, u2 / 1e4 * 100);
    }
    {
        CaBufSrc cs(src);
        l1::Channel c(10, fs, 0, 100.0);
        const auto t = clk::now(); const int N = 5000;
        for (int i = 0; i < N; ++i) c.step(cs);
        const double u = us(t) / N;
        std::printf("  GPS L1 C/A channel step (1-ms block, 3 correlators, loops):    %7.1f us -> %5.2f %% of a core per channel\n", u, u / 1e3 * 100);
    }
    // acquisition
    {
        L1Acquisition a(fs);
        const auto t = clk::now();
        a.search(L1Sys::NAVIC, 10, src.b.data());
        std::printf("  L1 (NavIC / L1C) FFT acquisition, 1 PRN, +-6 kHz, 2 x 10 ms:   %7.0f ms\n", us(t) / 1e3);
        const int spm = int(fs * 1e-3);
        std::vector<l1::cf> x(size_t(11 * spm));
        for (int i = 0; i < 11 * spm; ++i) x[size_t(i)] = l1::cf(src.b[size_t(2 * i) % src.b.size()], src.b[size_t(2 * i + 1) % src.b.size()]);
        std::vector<std::pair<int, double>> jobs; for (int p = 1; p <= 32; ++p) jobs.push_back({p, 0.0});
        l1::Acquisition ca(fs, 7000, 250, 10, 7.5);
        const auto t2 = clk::now();
        ca.searchBatch(jobs, x);
        std::printf("  GPS C/A batch acquisition, 32 PRN, +-7 kHz, 10 x 1 ms:         %7.0f ms\n", us(t2) / 1e3);
    }
    // navigation decoding
    std::vector<float> sym(1800);
    {
        const char* fn = argc > 1 ? argv[1] : "test/nav_frame_I12_toi156.bin";
        std::ifstream f(fn, std::ios::binary);
        if (f.read(reinterpret_cast<char*>(sym.data()), 1800 * 4)) {
            decode_frame(L1Sys::NAVIC, 12, sym.data());
            const auto t = clk::now(); const int N = 50;
            L1Frame fr;
            for (int i = 0; i < N; ++i) fr = decode_frame(L1Sys::NAVIC, 12, sym.data());
            std::printf("  NavIC L1 frame decode (TOI ML + 2 LDPC + CRC), per 18-s frame: %7.2f ms\n", us(t) / 1e3 / N);
            // PVT and vector filter: 7 GPS satellites with real LNAV ephemerides from a run's ca_ephemeris.csv
            // (argv[2]) plus 2 NavIC measurements from the decoded frame
            std::vector<l1::LnavEphemeris> ge;
            if (argc > 2) {
                std::ifstream ef(argv[2]); std::string line; std::getline(ef, line);
                while (std::getline(ef, line) && ge.size() < 7) {
                    double v[28]; int k = 0; size_t p0 = 0;
                    while (k < 28) { const size_t p1 = line.find(',', p0); v[k++] = std::stod(line.substr(p0, p1 - p0)); if (p1 == std::string::npos) break; p0 = p1 + 1; }
                    if (k < 28) continue;
                    bool dup = false; for (auto& e : ge) if (e.prn == int(v[1])) dup = true;
                    if (dup) continue;
                    l1::LnavEphemeris e; e.got1 = e.got2 = e.got3 = true; e.prn = int(v[1]); e.week = int(v[2]); e.iodc = int(v[3]); e.iode2 = e.iode3 = int(v[4]);
                    e.toe = v[5]; e.toc = v[6]; e.af0 = v[7]; e.af1 = v[8]; e.af2 = v[9]; e.tgd = v[10]; e.sqrta = v[11]; e.ecc = v[12]; e.i0 = v[13];
                    e.omega0 = v[14]; e.w = v[15]; e.m0 = v[16]; e.deltan = v[17]; e.omegadot = v[18]; e.idot = v[19]; e.cuc = v[20]; e.cus = v[21];
                    e.crc = v[22]; e.crs = v[23]; e.cic = v[24]; e.cis = v[25]; e.health = int(v[26]); e.ura = int(v[27]);
                    ge.push_back(e);
                }
            }
            if (ge.size() < 4) { std::printf("  (need a ca_ephemeris.csv with >= 4 GPS satellites as 2nd argument for PVT / VT timing)\n"); return 0; }
            const double x0[3] = {1656372.0, 5758741.0, 2179162.0};
            const double tRx = ge[0].toe;
            // transmit times consistent with the reference position (iterate the light time)
            std::vector<PvtMeas> m;
            for (auto& e : ge) {
                double t = tRx - 0.07;
                for (int it = 0; it < 3; ++it) { const l1::SatState st = l1::sat_state(e, t); double d = 0; for (int k = 0; k < 3; ++k) d += (st.pos[k] - x0[k]) * (st.pos[k] - x0[k]); t = tRx - std::sqrt(d) / C_LIGHT; }
                PvtMeas q; q.sys = 0; q.prn = e.prn; q.tTx = t; q.geph = &e; q.cn0 = 45; m.push_back(q);
            }
            for (int i = 0; i < 2; ++i) { PvtMeas q; q.sys = 1; q.prn = 10 + 2 * i; q.tTx = tRx - 0.125 - 0.002 * i; q.neph = &fr.eph; q.cn0 = 45; m.push_back(q); }
            const auto t2 = clk::now(); const int M = 2000; int ok = 0;
            for (int i = 0; i < M; ++i) { auto mm = m; ok += solve_l1_pvt(mm, tRx, nullptr, nullptr, 349.0, false).iter; }
            std::printf("  least-squares PVT, %zu satellites, cold (from the Earth centre), per epoch: %7.1f us (%.1f iterations)\n", m.size(), us(t2) / M, double(ok) / M);
            const auto t2b = clk::now(); int okb = 0;
            for (int i = 0; i < M; ++i) { auto mm = m; okb += solve_l1_pvt(mm, tRx, x0, nullptr, 349.0, false).iter; }
            std::printf("  least-squares PVT, %zu satellites, warm (previous fix), per 0.1-s epoch: %7.1f us (%.1f iterations)\n", m.size(), us(t2b) / M, double(okb) / M);
            L1VectorTracker vt; PvtSol s; for (int k = 0; k < 3; ++k) s.x[k] = x0[k]; s.pdop = 2; s.hasIsb = true;
            vt.init(s, 0.0, 0.0, tRx);
            std::vector<VtMeas> vm;
            for (auto& q : m) { VtMeas v; v.sys = q.sys; v.prn = q.prn; v.tTxRep = q.tTx; v.geph = q.geph; v.neph = q.neph; v.cn0 = 45; v.hasRate = true;
                                v.discScale = q.sys ? L1Channel::DISC_SCALE : 0.5; vm.push_back(v); }
            const auto t3 = clk::now();
            for (int i = 0; i < M; ++i) { vt.predict(0.1); vt.update(vm, 0.0, 0.1); }
            std::printf("  vector-filter predict + update, %zu channels, per 0.1-s epoch:     %7.1f us\n", vm.size(), us(t3) / M);
        } else std::printf("  (nav frame test vector not found: decode / PVT / VT timing skipped)\n");
    }
    return 0;
}
