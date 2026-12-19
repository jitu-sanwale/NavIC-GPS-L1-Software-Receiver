// selftest.cpp - checks the C++ codes, correlator and acquisition.
//   1. all NavIC L1 (64 x data, pilot, overlay) and GPS L1C (63 x data, pilot, overlay) codes against
//      test/l1_codes_ref.bin (written by tools/gen_cpp_tables.py from the verified Python generators)
//   2. SIMD correlator vs a brute-force double-precision BOC(1,1) correlation on a synthetic block
//   3. acquisition of a synthetic NavIC L1 signal (known Doppler and code start)
#include "l1_acquisition.hpp"
#include "l1_correlator.hpp"
#include "l1_nav.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>

using namespace navic;

static double boc(const std::vector<uint8_t>& c, double x) {
    const double f = std::floor(x);
    const int chip = int(((long long)f % L1_CODE_LEN + L1_CODE_LEN) % L1_CODE_LEN);
    return (1 - 2 * c[size_t(chip)]) * ((x - f) < 0.5 ? 1.0 : -1.0);
}

int main(int argc, char** argv) {
    const char* ref = argc > 1 ? argv[1] : "test/l1_codes_ref.bin";
    int fails = 0;
    // 1. codes
    {
        std::ifstream f(ref, std::ios::binary);
        if (!f) { std::printf("cannot open %s\n", ref); return 2; }
        auto chk = [&](const char* name, L1Sys sys, int n, int which, int len) {
            int bad = 0;
            std::vector<uint8_t> r(static_cast<size_t>(len));
            for (int p = 1; p <= n; ++p) {
                f.read(reinterpret_cast<char*>(r.data()), len);
                const L1Codes c = l1_codes(sys, p);
                const std::vector<uint8_t>& v = which == 0 ? c.data : which == 1 ? c.pilot : c.overlay;
                if (v != r) ++bad;
            }
            std::printf("codes %-14s %2d/%2d match%s\n", name, n - bad, n, bad ? "  FAIL" : "");
            fails += bad;
        };
        chk("NavIC data", L1Sys::NAVIC, 64, 0, L1_CODE_LEN);
        chk("NavIC pilot", L1Sys::NAVIC, 64, 1, L1_CODE_LEN);
        chk("NavIC overlay", L1Sys::NAVIC, 64, 2, L1_OVL_LEN);
        chk("GPS L1C data", L1Sys::GPS, 63, 0, L1_CODE_LEN);
        chk("GPS L1C pilot", L1Sys::GPS, 63, 1, L1_CODE_LEN);
        chk("GPS L1C overlay", L1Sys::GPS, 63, 2, L1_OVL_LEN);
    }
    // 2. correlator
    const double fs = 8e6;
    {
        const L1Codes c = l1_codes(L1Sys::NAVIC, 12);
        const auto pack = pack_boc_l1(c.pilot, c.data);
        std::mt19937 rng(7);
        std::normal_distribution<double> nd(0, 20);
        const int n = 80000;
        const double fd = 1234.5, code0 = 3.37, cstep = CHIP_RATE * (1 + fd / F_L1) / fs;
        std::vector<int8_t> iq(size_t(2 * n));
        for (int k = 0; k < n; ++k) {
            const double x = code0 + 0.03 + k * cstep;             // signal 0.03 chip late of the replica
            const cd s = 10.0 * (boc(c.pilot, x) + cd(0, 0.8) * boc(c.data, x)) * std::polar(1.0, TWO_PI * fd * k / fs + 0.4);
            iq[size_t(2 * k)] = int8_t(std::lround(std::max(-127.0, std::min(127.0, s.real() + nd(rng)))));
            iq[size_t(2 * k + 1)] = int8_t(std::lround(std::max(-127.0, std::min(127.0, s.imag() + nd(rng)))));
        }
        float out[12];
        const double ph0 = 0.1, dph = (fd - 3.0) / fs;
        correlate_l1(iq.data(), n, ph0, dph, code0 + 1.0, cstep, pack.data(), out);
        const double off[6] = {-0.5, -0.125, 0, 0.125, 0.5, 0};
        double maxRel = 0;
        for (int j = 0; j < 6; ++j) {
            cd acc = 0;
            const auto& code = j == 5 ? c.data : c.pilot;
            for (int k = 0; k < n; ++k)
                acc += cd(iq[size_t(2 * k)], iq[size_t(2 * k + 1)]) * std::polar(1.0, -TWO_PI * (ph0 + dph * k)) * boc(code, code0 + k * cstep + off[j]);
            const double e = std::abs(cd(out[2 * j], out[2 * j + 1]) - acc) / std::max(std::abs(acc), 1.0);
            maxRel = std::max(maxRel, e);
            std::printf("corr %-2s |simd| %10.0f |ref| %10.0f rel.err %.2e\n", j == 0 ? "VE" : j == 1 ? "E" : j == 2 ? "P" : j == 3 ? "L" : j == 4 ? "VL" : "DP",
                        std::abs(cd(out[2 * j], out[2 * j + 1])), std::abs(acc), e);
        }
        if (maxRel > 1e-3) { std::printf("correlator FAIL\n"); ++fails; }
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < 200; ++r) correlate_l1(iq.data(), n, ph0, dph, code0 + 1.0, cstep, pack.data(), out);
        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / 200;
        std::printf("correlator: %.0f us per 10-ms block (6 correlators, 8 Msps) -> %.1f channels per core in real time\n", us, 10000.0 / us);
    }
    // 3. acquisition
    {
        const L1Codes c = l1_codes(L1Sys::NAVIC, 10);
        L1Acquisition acq(fs);
        const int64_t n = acq.snapshotLen();
        std::mt19937 rng(3);
        std::normal_distribution<double> nd(0, 20);
        const double fd = -1270.0, c0 = 7000.25;                   // chips at sample 0
        const double rate = CHIP_RATE * (1 + fd / F_L1);
        const double A = std::sqrt(std::pow(10.0, 4.5) * 2 * 400 / fs);   // 45 dB-Hz
        std::vector<int8_t> iq(size_t(2 * n));
        for (int64_t k = 0; k < n; ++k) {
            const double x = c0 + rate * k / fs;
            const int ep = int(std::floor(x / L1_CODE_LEN));
            const double ov = 1 - 2 * c.overlay[size_t(ep % L1_OVL_LEN)];
            const cd s = A * std::sqrt(0.58) * boc(c.pilot, x) * ov * std::polar(1.0, TWO_PI * fd * k / fs);
            iq[size_t(2 * k)] = int8_t(std::lround(s.real() + nd(rng)));
            iq[size_t(2 * k + 1)] = int8_t(std::lround(s.imag() + nd(rng)));
        }
        const auto t0 = std::chrono::steady_clock::now();
        const L1AcqResult r = acq.search(L1Sys::NAVIC, 10, iq.data());
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        const double trueStart = (L1_CODE_LEN - c0) / rate * fs;
        std::printf("acq NavIC 10: found %d doppler %+.0f (true %+.0f) code start %.1f (true %.1f) metric %.1f snr %.1f dB, %.0f ms\n",
                    r.found, r.doppler, fd, r.codeStartOffset, trueStart, r.metric, r.snrDb, ms);
        // an overlay flip inside a non-aligned block splits the peak into lobes near +-50 Hz; the
        // channel's half-block FLL pulls in from +-100 Hz, so that is the acceptance window
        if (!r.found || std::fabs(r.doppler - fd) > 100 || std::fabs(r.codeStartOffset - trueStart) > 2.0) { std::printf("acquisition FAIL\n"); ++fails; }
    }
    // 4. navigation frame: a real NavIC L1 frame (PRN 12, 2026-12-15, TOI 156)
    {
        std::string fn(ref); fn = fn.substr(0, fn.find_last_of('/') + 1) + "nav_frame_I12_toi156.bin";
        std::ifstream f(fn, std::ios::binary);
        std::vector<float> sym(1800);
        if (!f.read(reinterpret_cast<char*>(sym.data()), 1800 * 4)) { std::printf("cannot read %s\n", fn.c_str()); ++fails; }
        else {
            // add symbol errors to exercise the decoders: flip 30 of the 1748 LDPC symbols and 3 TOI symbols
            std::mt19937 rng(11);
            for (int k = 0; k < 30; ++k) { const int i = 52 + int(rng() % 1748); sym[size_t(i)] = -0.3f * sym[size_t(i)]; }
            for (int i : {3, 20, 40}) sym[size_t(i)] = -sym[size_t(i)];
            const auto t0 = std::chrono::steady_clock::now();
            const L1Frame fr = decode_frame(L1Sys::NAVIC, 12, sym.data());
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            std::printf("nav frame I12 (30 + 3 symbol errors): TOI %d corr %+.2f SF2 %s SF3 %s msg %d WN %d ITOW %d PRN-field %d, %.1f ms\n",
                        fr.toi, fr.toiCorr, fr.sf2ok ? "OK" : "FAIL", fr.sf3ok ? "OK" : "FAIL", fr.msgId, fr.eph.WN, fr.eph.ITOW, fr.eph.prnField, ms);
            if (fr.toi != 156 || !fr.sf2ok || !fr.sf3ok || fr.eph.prnField != 12 || fr.eph.WN != 1425) { std::printf("nav decode FAIL\n"); ++fails; }
        }
    }
    std::printf(fails ? "SELFTEST FAILED (%d)\n" : "SELFTEST OK\n", fails);
    return fails ? 1 : 0;
}
