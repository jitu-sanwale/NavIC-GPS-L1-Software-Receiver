// falselock.cpp - false-lock rate of the L1 pull-in at random block alignments, from a sky recording.
// Each trial takes an acquisition snapshot at a random sample (so the 20-ms acquisition block is not
// aligned with the code epoch and may contain an overlay or data transition), runs the receiver's FFT
// acquisition, and starts the same channel three times from that result:
//   A: 10-ms (epoch-to-epoch) FLL only, no false-lock monitor
//   B: half-block FLL pull-in, no false-lock monitor
//   C: the receiver as used (half-block pull-in + running +-50-Hz monitor)
// After `trk` seconds the channel frequency is compared with the reference Doppler of the same satellite
// at that time, taken from the obs.csv of a full l1_rx replay of the same recording. A channel more
// than 25 Hz off (in practice ~50 Hz) is counted as a false lock.
//
// usage: l1_falselock <file.cs8> <ref obs.csv> <out.csv> [trials per PRN] [threads] [seed]
#include "l1_acquisition.hpp"
#include "l1_channel.hpp"
#include <atomic>
#include <cstdio>
#include <fcntl.h>
#include <fstream>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>

using namespace navic;

struct MapSrc : SampleSource {
    const int8_t* p = nullptr; int64_t n = 0;
    bool get(int64_t first, int len, const int8_t*& iq) const override {
        if (first < 0 || first + len > n) return false;
        iq = p + 2 * first; return true;
    }
};

struct Ref { std::vector<double> t, f; };    // reference Doppler track per satellite

static double refAt(const Ref& r, double t) {
    if (r.t.empty() || t < r.t.front() || t > r.t.back()) return NAN;
    size_t k = std::lower_bound(r.t.begin(), r.t.end(), t) - r.t.begin();
    if (k == 0) return r.f[0];
    const double a = (t - r.t[k - 1]) / (r.t[k] - r.t[k - 1]);
    return r.f[k - 1] + a * (r.f[k] - r.f[k - 1]);
}

int main(int argc, char** argv) {
    if (argc < 4) { std::fprintf(stderr, "usage: l1_falselock <file.cs8> <obs.csv> <out.csv> [trials/PRN] [threads] [seed]\n"); return 1; }
    const double fs = 8e6, trk = 3.0;
    const int trials = argc > 4 ? std::atoi(argv[4]) : 100, nth = argc > 5 ? std::atoi(argv[5]) : 4;
    const unsigned seed = argc > 6 ? unsigned(std::atoi(argv[6])) : 1u;

    const int fd = open(argv[1], O_RDONLY);
    if (fd < 0) { std::perror("open"); return 1; }
    struct stat st; fstat(fd, &st);
    MapSrc src; src.n = st.st_size / 2;
    src.p = static_cast<const int8_t*>(mmap(nullptr, size_t(st.st_size), PROT_READ, MAP_PRIVATE, fd, 0));
    if (src.p == MAP_FAILED) { std::perror("mmap"); return 1; }

    // reference Doppler (carrier frequency of the tracked channel) per satellite: NavIC pilot 'P', L1C pilot 'L'
    std::map<std::pair<char, int>, Ref> ref;
    {
        std::ifstream in(argv[2]); std::string line; std::getline(in, line);
        while (std::getline(in, line)) {
            std::stringstream ss(line); std::string f[12];
            for (int i = 0; i < 12 && std::getline(ss, f[i], ','); ++i) {}
            if (f[5] != "P" && f[5] != "L") continue;
            Ref& r = ref[{f[3][0], std::stoi(f[4])}];
            r.t.push_back(std::stod(f[0])); r.f.push_back(std::stod(f[8]));
        }
    }
    struct Job { L1Sys sys; int prn; double t; };
    std::vector<Job> jobs;
    std::mt19937_64 rng(seed);
    for (auto& kv : ref) {
        const Ref& r = kv.second;
        if (r.t.size() < 20) continue;
        std::uniform_real_distribution<double> U(r.t.front() + 1.0, r.t.back() - trk - 1.0);
        for (int i = 0; i < trials; ++i) jobs.push_back({kv.first.first == 'I' ? L1Sys::NAVIC : L1Sys::GPS, kv.first.second, U(rng)});
    }
    std::FILE* out = std::fopen(argv[3], "w");
    std::fprintf(out, "sys,prn,t_snap,found,acq_dop,ref_dop,acq_err,ferr_A,ferr_B,ferr_C,fixes_C\n");
    std::mutex om; std::atomic<size_t> next{0};
    std::vector<std::thread> th;
    for (int w = 0; w < nth; ++w)
        th.emplace_back([&] {
            L1Acquisition acq(fs);
            const int64_t snapLen = acq.snapshotLen();
            for (size_t i; (i = next++) < jobs.size();) {
                const Job& j = jobs[i];
                const int64_t s0 = int64_t(j.t * fs);
                const int8_t* iq;
                if (!src.get(s0, int(snapLen), iq)) continue;
                const L1AcqResult r = acq.search(j.sys, j.prn, iq);
                const char sc = j.sys == L1Sys::NAVIC ? 'I' : 'G';
                const Ref& R = ref[{sc, j.prn}];
                double ferr[3] = {NAN, NAN, NAN}; size_t fixesC = 0; double refStart = refAt(R, j.t);
                if (r.found) {
                    for (int m = 0; m < 3; ++m) {
                        L1ChannelConfig cfg; cfg.halfFll = (m >= 1); cfg.flMonitor = (m == 2);
                        L1Channel c(j.sys, j.prn, fs, int64_t(std::llround(double(s0) + r.codeStartOffset)), r.doppler, cfg);
                        while (c.state != L1State::LOST && double(c.pos) / fs < j.t + trk && c.step(src)) {}
                        const double fr = refAt(R, double(c.pos) / fs);
                        ferr[m] = (c.state == L1State::LOST) ? NAN : c.carrFreq - fr;
                        if (m == 2) fixesC = c.falseLockFixes.size();
                    }
                }
                std::lock_guard<std::mutex> lk(om);
                std::fprintf(out, "%c,%d,%.4f,%d,%.1f,%.2f,%.2f,%.2f,%.2f,%.2f,%zu\n", sc, j.prn, j.t, int(r.found), r.doppler,
                             refStart, r.doppler - refStart, ferr[0], ferr[1], ferr[2], fixesC);
                std::fflush(out);
            }
        });
    for (auto& t : th) t.join();
    std::fclose(out);
    std::printf("%zu trials written to %s\n", jobs.size(), argv[3]);
    return 0;
}
