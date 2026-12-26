// l1_rx.cpp - real-time NavIC L1 SPS + GPS L1C receiver core (HackRF One live, or a recording).
//
//   producer thread (HackRF / file) -> ring buffer -> sliding window (StreamSource, l5_rx)
//   acquisition thread(s): fresh snapshot per PRN, FFT search (l1_acquisition.hpp)
//   main thread: all tracking channels (l1_channel.hpp, NEON correlators), status, logs
//
// Usage:
//   l1_rx --file rec.cs8 [--fs 8e6] [--skip s] [--dur s] [--realtime]
//   l1_rx --live [--fs 8e6] [--lna 32] [--vga 30] [--amp] [--bias] [--dur s]
//   common: [--navic 1-14] [--gps 1-32] [--out dir] [--dump] [--acq-threads 2] [--status 1]
//   tests:  [--no-sp] (side-peak monitor off) [--force-code PRN,chips,t] (move a NavIC channel's code phase at t s)
#include "l1_acquisition.hpp"
#include "l1_channel.hpp"
#include "l1_nav.hpp"
#include "ca/acquisition.hpp"         // GPS L1 C/A (GAGAN-GPS receiver modules, namespace l1)
#include "ca/channel.hpp"
#include "l1_pvt.hpp"
#include "l1_smooth.hpp"
#include "l1_vt.hpp"
#include <future>
#include "stream.hpp"
#include <csignal>
#include <map>
#include <set>
#include <sys/stat.h>

using namespace navic;

static std::atomic<bool> g_stop{false};
static int forcePrn = 0; static double forceChips = 0, forceT = -1;   // --force-code test
static void on_sigint(int) { g_stop = true; }

static std::vector<int> parse_list(const std::string& s) {   // "1-14" or "10,12" or "" (none)
    std::vector<int> v;
    size_t i = 0;
    while (i < s.size()) {
        size_t j = s.find(',', i); if (j == std::string::npos) j = s.size();
        const std::string t = s.substr(i, j - i);
        const size_t d = t.find('-');
        if (d != std::string::npos) { for (int k = std::stoi(t.substr(0, d)); k <= std::stoi(t.substr(d + 1)); ++k) v.push_back(k); }
        else if (!t.empty()) v.push_back(std::stoi(t));
        i = j + 1;
    }
    return v;
}

// per-satellite navigation state (frame assembly, latest decoded data)
struct NavState {
    std::vector<float> buf = std::vector<float>(1800);
    int fill = -1; int64_t frameEpoch = 0;
    int frames = 0, sf2ok = 0, sf3ok = 0;
    bool timeOk = false; double towAtFrame = 0; int64_t towEpoch = 0;   // TOW of the frame start at epoch towEpoch
    L1Eph eph; int lastToi = -1; double lastToiCorr = 0; bool nullData = false;
};

static L1TimeOffset g_navicGps;      // latest NavIC-GPS time offset (message type 17)
static FILE* g_stoLog = nullptr;     // time_offsets.csv: each new message-17 NavIC-GPS offset (for RINEX STO)

static void report_frame(L1Channel& c, const L1Frame& fr, NavState& ns, int64_t frameEpoch, double tStream, FILE* navLog, FILE* ephLog) {
    ns.sf2ok += fr.sf2ok; ns.sf3ok += fr.sf3ok; ns.lastToi = fr.toi; ns.lastToiCorr = fr.toiCorr; ns.nullData = fr.nullData;
    std::fprintf(navLog, "%.2f,%c,%d,%lld,%d,%.3f,%d,%d,%d,%d\n", tStream, c.sysChar(), c.prn, (long long)frameEpoch, fr.toi, fr.toiCorr,
                 int(fr.sf2ok), int(fr.sf3ok), fr.msgId, int(fr.nullData));
    std::fflush(navLog);
    if (fr.nullData) {
        std::printf("[%7.2f s] %c%02d frame: all-zero data (no navigation message broadcast)\n", tStream, c.sysChar(), c.prn);
        return;
    }
    if (fr.gpsOffset.valid && (!g_navicGps.valid || fr.gpsOffset.iodt != g_navicGps.iodt || fr.gpsOffset.A0 != g_navicGps.A0)) {
        g_navicGps = fr.gpsOffset;
        std::printf("[%7.2f s] %c%02d message 17: NavIC-GPS time offset A0 %+.3f ns, A1 %+.3e s/s, tug %.0f s, WNug %d, IODT %d -> ISB %+.2f m\n",
                    tStream, c.sysChar(), c.prn, g_navicGps.A0 * 1e9, g_navicGps.A1, g_navicGps.tug, g_navicGps.WNug, g_navicGps.iodt,
                    -C_LIGHT * g_navicGps.A0);
        if (g_stoLog) {
            std::fprintf(g_stoLog, "%.2f,%c,%d,%.12e,%.12e,%.0f,%d,%d\n", tStream, c.sysChar(), c.prn, g_navicGps.A0, g_navicGps.A1,
                         g_navicGps.tug, g_navicGps.WNug, g_navicGps.iodt);
            std::fflush(g_stoLog);
        }
    }
    std::printf("[%7.2f s] %c%02d frame: TOI %d (corr %+.2f) SF2 %s SF3 %s", tStream, c.sysChar(), c.prn, fr.toi, fr.toiCorr,
                fr.sf2ok ? "OK" : "fail", fr.sf3ok ? "OK" : "fail");
    if (fr.sf3ok) std::printf(" msg %d", fr.msgId);
    if (fr.eph.valid) {
        const L1Eph& e = fr.eph;
        double p[3], clk; l1_sat_state(e, fr.frameTow(), p, clk);
        const double r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        std::printf(" | WN %d TOW %.0f toec %.0f IODEC %d health %d PRN-field %d |r| %.0f km lat %+.1f lon %.1f",
                    e.WN, fr.frameTow(), e.toec, e.IODEC, e.health, e.prnField, r / 1e3, std::asin(p[2] / r) * 180 / PI,
                    std::atan2(p[1], p[0]) * 180 / PI);
        ns.eph = e; ns.timeOk = std::fabs(fr.toiCorr) > 0.8; ns.towAtFrame = fr.frameTow(); ns.towEpoch = frameEpoch;
        if (ns.timeOk) c.setTime(fr.frameTow(), frameEpoch);     // transmit time for the pseudoranges
        std::fprintf(ephLog, "%c,%d,%d,%d,%.0f,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.15g,%.15g,%.15g,%.15g,%.12g,%.15g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%.0f\n",
                     c.sysChar(), c.prn, e.WN, e.ITOW, e.toec, e.IODEC, e.health, e.URAI, e.dA, e.Adot, e.dn0, e.dn0dot, e.M0, e.e,
                     e.omega, e.Omega0, e.OmegaDot, e.i0, e.IDOT, e.Cis, e.Cic, e.Crs, e.Crc, e.Cus, e.Cuc, e.af0, e.af1, e.af2,
                     e.TGD, e.ISC1, e.ISC2, e.Aref, e.rsf, fr.frameTow());
        std::fflush(ephLog);
    }
    std::printf("\n");
}

// the C/A channels (namespace l1) read the same sample window
struct CaSource : l1::SampleSource {
    const StreamSource& s;
    explicit CaSource(const StreamSource& s_) : s(s_) {}
    bool get(int64_t first, int n, const int8_t*& iq) const override { return s.get(first, n, iq); }
};

struct AcqJob { L1Sys sys; int prn; int64_t snapStart = 0; std::vector<int8_t> snap; };

int main(int argc, char** argv) {
    std::string file, outDir = "l1_out";
    double fs = 8e6, skip = 0, dur = 1e9, statusEvery = 1.0;
    bool live = false, realtime = false, dump = false;
    HackrfProducer::Config hc; hc.fs = 8e6; hc.amp = false;
    std::vector<int> navicPrns = parse_list("1-14"), gpsPrns = parse_list("1-32");
    int acqThreads = 2;
    bool useCa = true, l1cSearch = false;        // C/A on; GPS L1C channels started from C/A time (no FFT search)
    std::vector<int> caPrns = parse_list("1-32");
    double caThr = 7.5;
    // reference position (surveyed antenna, CSRS-PPP 6 Dec 2026) for the error statistics
    double refLat = 20.108493703, refLon = 73.953308936, refH = 532.373;
    double smoothS = 100.0;                      // carrier-smoothing window (s); 0 = raw code
    bool vtOn = true;                            // vector tracking (code loops closed by the navigation filter)
    double obsEvery = 1.0;                       // raw-measurement journal obs.csv interval (s); 0 = off (RINEX via tools/to_rinex.py)
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto nx = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
        if (a == "--file") file = nx();
        else if (a == "--live") live = true;
        else if (a == "--fs") fs = std::stod(nx());
        else if (a == "--skip") skip = std::stod(nx());
        else if (a == "--dur") dur = std::stod(nx());
        else if (a == "--realtime") realtime = true;
        else if (a == "--lna") hc.lna = std::stoi(nx());
        else if (a == "--vga") hc.vga = std::stoi(nx());
        else if (a == "--amp") hc.amp = true;
        else if (a == "--bias") hc.bias = true;
        else if (a == "--force-code") { std::sscanf(nx().c_str(), "%d,%lf,%lf", &forcePrn, &forceChips, &forceT); }
        else if (a == "--no-sp") g_l1SpMonitor = false;
        else if (a == "--navic") navicPrns = parse_list(nx());
        else if (a == "--gps") gpsPrns = parse_list(nx());
        else if (a == "--out") outDir = nx();
        else if (a == "--dump") dump = true;
        else if (a == "--acq-threads") acqThreads = std::max(1, std::stoi(nx()));
        else if (a == "--status") statusEvery = std::stod(nx());
        else if (a == "--no-ca") useCa = false;
        else if (a == "--smooth") smoothS = std::stod(nx());
        else if (a == "--no-vt") vtOn = false;
        else if (a == "--el") { navic::g_l1El8 = std::stoi(nx()); L1Channel::DISC_SCALE = (1.0 - 3.0 * navic::g_l1El8 / 8.0) / 3.0; }   // E/L spacing in 1/8 chip (1 or 2)
        else if (a == "--thr") { const std::string v = nx(); l1::g_thrMode = v == "scalar" ? 1 : v == "vector" ? 2 : 0; }   // matched thresholds
        else if (a == "--dll-bw") g_l1DllBw = std::stod(nx());        // NavIC L1 / L1C DLL bandwidth (Hz), default 0.25
        else if (a == "--ca-dll-bw") l1::g_caDllBw = std::stod(nx());  // C/A DLL bandwidth (Hz), default 0.25
        else if (a == "--obs") obsEvery = std::stod(nx());
        else if (a == "--navic-gps-offset") {      // preload message 17: A0_ns,A1,tug_s,WNug (a decoded message 17 replaces it)
            double a0 = 0, a1 = 0, tug = 0; int wn = 0;
            if (std::sscanf(nx().c_str(), "%lf,%lf,%lf,%d", &a0, &a1, &tug, &wn) == 4) {
                g_navicGps.valid = true; g_navicGps.A0 = a0 * 1e-9; g_navicGps.A1 = a1; g_navicGps.tug = tug; g_navicGps.WNug = wn; g_navicGps.iodt = -1;
                std::printf("NavIC-GPS time offset preloaded: A0 %+.3f ns, A1 %+.3e, tug %.0f, WNug %d -> ISB %+.2f m\n", a0, a1, tug, wn, -C_LIGHT * a0 * 1e-9);
            }
        }
        else if (a == "--ref") { const std::string v = nx(); std::sscanf(v.c_str(), "%lf,%lf,%lf", &refLat, &refLon, &refH); }
        else if (a == "--ca-prns") caPrns = parse_list(nx());
        else if (a == "--ca-thr") caThr = std::stod(nx());
        else if (a == "--l1c-search") l1cSearch = true;     // also FFT-search GPS L1C (without C/A aiding)
        else { std::fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
    }
    if (!live && file.empty()) { std::fprintf(stderr, "need --file or --live\n"); return 2; }
    mkdir(outDir.c_str(), 0755);
    std::signal(SIGINT, on_sigint);

    RingBuffer rb(size_t(4.0 * fs) * 2);                 // 4 s of int8 I/Q
    std::unique_ptr<Producer> prod;
    if (live) { hc.fs = fs; hc.freq = 1575420000ULL; prod = std::make_unique<HackrfProducer>(hc); }
    else prod = std::make_unique<FileProducer>(file, fs, skip, dur, realtime);
    if (!prod->start(rb)) { std::fprintf(stderr, "input start failed\n"); return 1; }
    StreamSource src(rb, 0);

    // ---- acquisition worker(s): the main thread fills snapshots, workers search
    std::mutex qm; std::condition_variable qcv;
    std::deque<AcqJob> want, ready, results;                  // want: needs a snapshot; ready: has one
    std::vector<L1AcqResult> done; std::vector<int64_t> doneSnap;
    std::atomic<bool> acqRun{true};
    L1Acquisition probe(fs);
    const int64_t snapLen = probe.snapshotLen();
    std::vector<std::thread> workers;
    for (int w = 0; w < acqThreads; ++w)
        workers.emplace_back([&] {
            L1Acquisition acq(fs);
            while (acqRun) {
                AcqJob j;
                {
                    std::unique_lock<std::mutex> lk(qm);
                    qcv.wait_for(lk, std::chrono::milliseconds(200), [&] { return !ready.empty() || !acqRun; });
                    if (ready.empty()) continue;
                    j = std::move(ready.front()); ready.pop_front();
                }
                const L1AcqResult r = acq.search(j.sys, j.prn, j.snap.data());
                std::lock_guard<std::mutex> lk(qm);
                done.push_back(r); doneSnap.push_back(j.snapStart);
            }
        });

    std::map<int, std::unique_ptr<L1Channel>> ch;             // key: sys*100 + prn
    std::map<int, double> nextTry;                            // stream time (s) of the next attempt
    std::set<int> pending;                                    // queued or being searched
    auto keyOf = [](L1Sys s, int p) { return int(s) * 100 + p; };
    for (int p : navicPrns) nextTry[keyOf(L1Sys::NAVIC, p)] = 0;
    if (!useCa || l1cSearch) for (int p : gpsPrns) nextTry[keyOf(L1Sys::GPS, p)] = 0;
    // ---- GPS L1 C/A: channels, background batch search (as the GAGAN-GPS receiver)
    CaSource caSrc(src);
    std::map<int, std::unique_ptr<l1::Channel>> ca;
    std::map<int, double> caNextTry;
    for (int p : caPrns) caNextTry[p] = 0;
    struct CaJob { bool running = false; int64_t a0 = 0; std::future<std::vector<l1::AcqResult>> fut; } caJob;
    const int spm = int(std::lround(fs * 1e-3));
    std::map<int, int> caEphLogged;
    // ---- position: every 0.1 s at a common sample once all usable channels have passed it
    const char* pvtHdr = "t_s,tow_s,lat_deg,lon_deg,h_m,x_m,y_m,z_m,n_gps,n_navic,isb_m,clk_bias_m,pdop,hdop,vdop,rms_m,err_e_m,err_n_m,err_u_m\n";
    FILE* pvtLog = std::fopen((outDir + "/pvt.csv").c_str(), "w"); std::fputs(pvtHdr, pvtLog);
    FILE* pvtGpsLog = std::fopen((outDir + "/pvt_gps.csv").c_str(), "w"); std::fputs(pvtHdr, pvtGpsLog);
    FILE* pvtRawLog = std::fopen((outDir + "/pvt_raw.csv").c_str(), "w"); std::fputs(pvtHdr, pvtRawLog);
    FILE* pvtEstLog = std::fopen((outDir + "/pvt_isb_est.csv").c_str(), "w"); std::fputs(pvtHdr, pvtEstLog);
    FILE* pvtBcLog = std::fopen((outDir + "/pvt_isb_bcast.csv").c_str(), "w"); std::fputs(pvtHdr, pvtBcLog);
    std::map<int, Smooth> sm;
    const int nSmooth = std::max(1, int(smoothS / 0.1));
    bool haveTime = false; double t0Rx = 0, rxOffset = 0;
    // ---- vector tracking state
    L1VectorTracker vt;
    FILE* pvtVtLog = std::fopen((outDir + "/pvt_vt.csv").c_str(), "w"); std::fputs(pvtHdr, pvtVtLog);
    int goodLs = 0, vtLow = 0, vtGoodRun = 0, vtVeryLow = 0, vtStarts = 0;
    double vtStartT = 0; PvtSol lastVt; double lastVtT = -1;
    std::map<int, double> vtLastAcc, vtPrevAdr;
    std::deque<std::pair<double, double>> bHist;                // (t, clock bias) of recent fixes, for the drift
    FILE* resLog = std::fopen((outDir + "/residuals.csv").c_str(), "w");
    FILE* obsLog = obsEvery > 0 ? std::fopen((outDir + "/obs.csv").c_str(), "w") : nullptr;
    if (obsLog) std::fprintf(obsLog, "t_s,rx_tow,week,sys,prn,sig,pr_m,adr_cyc,dopp_hz,cn0,pli,rx_off_s\n");
    FILE* ionoLog = std::fopen((outDir + "/iono.csv").c_str(), "w");
    std::fprintf(ionoLog, "t_s,week,a0,a1,a2,a3,b0,b1,b2,b3\n");
    bool ionoLogged = false; double lastAlpha0 = 0;
    g_stoLog = std::fopen((outDir + "/time_offsets.csv").c_str(), "w");
    std::fprintf(g_stoLog, "t_s,sys,prn,A0_s,A1,tug_s,WNug,IODT\n");
    std::fprintf(resLog, "t_s,sys,prn,el_deg,az_deg,resid_m,iono_m,tropo_m,cn0\n");
    double refX[3];
    {
        const double la = refLat * PI / 180, lo = refLon * PI / 180, a = 6378137.0, f = 1 / 298.257223563, e2 = f * (2 - f);
        const double Nn = a / std::sqrt(1 - e2 * std::sin(la) * std::sin(la));
        refX[0] = (Nn + refH) * std::cos(la) * std::cos(lo); refX[1] = (Nn + refH) * std::cos(la) * std::sin(lo); refX[2] = (Nn * (1 - e2) + refH) * std::sin(la);
    }
    int64_t nextMeas = 0;
    PvtSol lastSol, lastGps; double lastSolT = -1; double lastX[3] = {0, 0, 0}; bool haveLast = false;
    auto enuErr = [&](const PvtSol& p, double e[3]) {
        const l1::Geodetic g{refLat * PI / 180, refLon * PI / 180, refH};
        double E[3], N[3], U[3]; l1::enu_axes(g, E, N, U);
        const double d[3] = {p.x[0] - refX[0], p.x[1] - refX[1], p.x[2] - refX[2]};
        e[0] = E[0] * d[0] + E[1] * d[1] + E[2] * d[2]; e[1] = N[0] * d[0] + N[1] * d[1] + N[2] * d[2]; e[2] = U[0] * d[0] + U[1] * d[1] + U[2] * d[2];
    };
    auto writePvt = [&](FILE* f, double tS, double tow, const PvtSol& p) {
        double e[3]; enuErr(p, e);
        std::fprintf(f, "%.2f,%.3f,%.9f,%.9f,%.3f,%.3f,%.3f,%.3f,%d,%d,%.3f,%.3f,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f,%.3f\n", tS, tow,
                     p.geo.lat * 180 / PI, p.geo.lon * 180 / PI, p.geo.h, p.x[0], p.x[1], p.x[2], p.nG, p.nI, p.hasIsb ? p.isb : 0.0, p.b,
                     p.pdop, p.hdop, p.vdop, p.rms, e[0], e[1], e[2]);
    };
    FILE* caEphLog = std::fopen((outDir + "/ca_ephemeris.csv").c_str(), "w");
    std::fprintf(caEphLog, "t_s,prn,week,iodc,iode,toe,toc,af0,af1,af2,tgd,sqrta,ecc,i0,omega0,w,m0,deltan,omegadot,idot,cuc,cus,crc,crs,cic,cis,health,ura\n");

    FILE* csv = std::fopen((outDir + "/channels.csv").c_str(), "w");
    std::fprintf(csv, "t_s,sys,prn,state,cn0_dbhz,pli,doppler_hz,code_freq,ovl_sync,ovl_index,ve_p,vl_p,false_lock_fixes,backlog_s,side_peak_fixes\n");
    std::map<int, FILE*> symf;
    std::map<int, NavState> nav;
    FILE* navLog = std::fopen((outDir + "/nav_frames.csv").c_str(), "w");
    std::fprintf(navLog, "t_s,sys,prn,frame_epoch,toi,toi_corr,sf2_crc,sf3_crc,sf3_msg,null_data\n");
    FILE* ephLog = std::fopen((outDir + "/ephemeris.csv").c_str(), "w");
    std::fprintf(ephLog, "sys,prn,WN,ITOW,toec,IODEC,health,URAI,dA,Adot,dn0,dn0dot,M0,e,omega,Omega0,OmegaDot,i0,IDOT,Cis,Cic,Crs,Crc,Cus,Cuc,af0,af1,af2,TGD,ISC1,ISC2,Aref,RSF,tx_tow\n");
    const auto wall0 = std::chrono::steady_clock::now();
    double nextStatus = statusEvery;
    const int64_t chunk = int64_t(0.02 * fs);
    int64_t epochsDone = 0;
    std::printf("l1_rx: %s, fs %.3f MHz, NavIC PRNs %zu, GPS L1C PRNs %zu, %d acquisition thread(s)\n",
                live ? "HackRF One live" : file.c_str(), fs / 1e6, navicPrns.size(), gpsPrns.size(), acqThreads);

    int inFlight = 0;                // searches handed to the workers, not yet returned
    bool hold = false;               // fast file replay: pause the stream while searches are pending
    while (!g_stop) {
        if (hold) std::this_thread::sleep_for(std::chrono::milliseconds(2));
        const int64_t got = hold ? 0 : src.fill(chunk, std::chrono::milliseconds(300));
        if (!hold && got == 0 && src.finished()) break;
        const double tStream = double(src.end()) / fs;
        if (live && tStream > dur) break;

        // track: every channel as far as the window allows
        for (auto& kv : ch) while (kv.second->step(src)) ++epochsDone;
        if (forceT >= 0 && double(src.end()) / fs >= forceT) {   // test: push one NavIC channel's code phase (--force-code PRN,chips,t)
            for (auto& kv : ch) if (kv.second->sys == L1Sys::NAVIC && kv.second->prn == forcePrn) {
                kv.second->remCode += forceChips;
                std::printf("*** test: I%02d code phase moved by %+.2f chip at stream %.1f s ***\n", forcePrn, forceChips, forceT);
            }
            forceT = -1;
        }
        for (auto& kv : ca) while (kv.second->step(caSrc)) ++epochsDone;

        // ---- C/A: lost channels, ephemeris log, batch acquisition, L1C channels started from C/A time
        for (auto it = ca.begin(); it != ca.end();) {
            if (it->second->state == l1::ChState::LOST) {
                std::printf("[%7.2f s] C/A G%02d lost\n", tStream, it->first);
                caNextTry[it->first] = tStream + 5.0; it = ca.erase(it);
            } else ++it;
        }
        for (auto& kv : ca) {
            l1::Channel& c = *kv.second;
            if (c.eph.complete() && caEphLogged[kv.first] != c.ephUpdates + 1) {
                caEphLogged[kv.first] = c.ephUpdates + 1;
                const l1::LnavEphemeris& e = c.eph;
                std::fprintf(caEphLog, "%.2f,%d,%d,%d,%d,%.0f,%.0f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d\n",
                             tStream, kv.first, e.week, e.iodc, e.iode(), e.toe, e.toc, e.af0, e.af1, e.af2, e.tgd, e.sqrta, e.ecc, e.i0,
                             e.omega0, e.w, e.m0, e.deltan, e.omegadot, e.idot, e.cuc, e.cus, e.crc, e.crs, e.cic, e.cis, e.health, e.ura);
                std::fflush(caEphLog);
                std::printf("[%7.2f s] C/A G%02d ephemeris: week %d IODE %d toe %.0f health %d sqrtA %.3f e %.5f\n", tStream, kv.first,
                            e.week, e.iode(), e.toe, e.health, e.sqrta, e.ecc);
            }
            // GPS L1C from C/A: the L1C 10-ms code epochs are at multiples of 10 ms of GPS time, so
            // once the C/A channel knows its transmit time the L1C code phase follows exactly
            const int k = keyOf(L1Sys::GPS, kv.first);
            if (c.sfLock && !ch.count(k) && !pending.count(k) &&
                std::find(gpsPrns.begin(), gpsPrns.end(), kv.first) != gpsPrns.end() && tStream >= nextTry[k]) {
                const double n0 = double(c.pos) - 1.0;
                double t;
                if (c.transmitTime(n0, t)) {
                    const double frac = std::fmod(t, 0.01);
                    const double n = n0 + (0.01 - frac) * CHIP_RATE * fs / c.codeFreq;
                    auto lc = std::make_unique<L1Channel>(L1Sys::GPS, kv.first, fs, int64_t(std::llround(n)), c.carrFreq);
                    lc->aidedFromCa = true;
                    lc->aidedTow0 = t + 0.01 - frac;
                    lc->expectedOvl0 = int(std::lround(std::fmod(t + 0.01 - frac, 18.0) / 0.01)) % 1800;
                    std::printf("[%7.2f s] G%02d L1C started from C/A time (TOW %.3f s, Doppler %+.0f Hz, expected overlay chip %d)\n",
                                tStream, kv.first, t + 0.01 - frac, c.carrFreq, int(std::lround(std::fmod(t + 0.01 - frac, 18.0) / 0.01)) % 1800);
                    ch[k] = std::move(lc);
                }
            }
        }
        if (useCa) {
            if (caJob.running && caJob.fut.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
                std::vector<double> dops;
                for (const l1::AcqResult& r : caJob.fut.get()) {
                    if (!r.found) { caNextTry[r.prn] = tStream + 30.0; continue; }
                    if (ca.count(r.prn)) continue;
                    double start = double(caJob.a0) + r.codePhase;
                    const double nPer = 1023.0 / (CHIP_RATE * (1 + r.doppler / F_L1)) * fs;
                    while (start < double(src.begin())) start += nPer;
                    ca[r.prn] = std::make_unique<l1::Channel>(r.prn, fs, int64_t(std::llround(start)), r.doppler);
                    std::printf("[%7.2f s] C/A G%02d acquired: %.1f dB, Doppler %+.0f Hz\n", tStream, r.prn, r.metric, r.doppler);
                }
                caJob.running = false;
            }
            std::vector<std::pair<int, double>> jobs;
            for (auto& kv : caNextTry) if (!ca.count(kv.first) && tStream >= kv.second) jobs.push_back({kv.first, 0.0});
            if (!caJob.running && !jobs.empty() && src.end() - src.begin() >= 11 * spm) {
                const int64_t a0 = src.end() - 11 * spm;
                const int8_t* iq;
                if (src.get(a0, 11 * spm, iq)) {
                    std::vector<l1::cf> x(size_t(11 * spm));
                    for (int i = 0; i < 11 * spm; ++i) x[size_t(i)] = l1::cf(iq[2 * i], iq[2 * i + 1]);
                    for (auto& j : jobs) caNextTry[j.first] = 1e30;        // until the result arrives
                    caJob.running = true; caJob.a0 = a0;
                    const double thr = caThr;
                    caJob.fut = std::async(std::launch::async, [fs, thr, jobs, x = std::move(x)]() {
                        l1::Acquisition a(fs, 7000, 250, 10, thr);
                        return a.searchBatch(jobs, x);
                    });
                }
            }
        }

        // symbols to files
        for (auto& kv : ch) {
            L1Channel& c = *kv.second;
            if (c.symbols.empty()) continue;
            FILE*& f = symf[kv.first];
            if (!f) {
                char n[64]; std::snprintf(n, sizeof n, "/sym_%c%02d.csv", c.sysChar(), c.prn);
                f = std::fopen((outDir + n).c_str(), "w");
                std::fprintf(f, "epoch,overlay_index,symbol\n");
            }
            NavState& ns = nav[kv.first];
            for (auto& s : c.symbols) {
                const int oi = c.overlayIndex(s.first);
                std::fprintf(f, "%lld,%d,%.4f\n", (long long)s.first, oi, s.second);
                // frame assembly: overlay chip 0 = first symbol of subframe 1
                if (oi == 0) { ns.fill = 0; ns.frameEpoch = s.first; }
                if (ns.fill >= 0 && s.first == ns.frameEpoch + ns.fill) {
                    ns.buf[size_t(ns.fill++)] = s.second;
                    if (ns.fill == 1800) {
                        const L1Frame fr = decode_frame(c.sys, c.prn, ns.buf.data());
                        ns.fill = -1; ++ns.frames;
                        report_frame(c, fr, ns, ns.frameEpoch, tStream, navLog, ephLog);
                    }
                } else ns.fill = -1;                      // gap: wait for the next frame start
            }
            c.symbols.clear();
        }

        // drop lost channels (retry after 5 s)
        for (auto it = ch.begin(); it != ch.end();) {
            if (it->second->state == L1State::LOST) {
                const bool aided = it->second->aidedFromCa;
                std::printf("[%7.2f s] %c%02d lost%s\n", tStream, it->second->sysChar(), it->second->prn,
                            aided ? " (no L1C signal: retry in 10 min)" : "");
                nextTry[it->first] = tStream + (aided ? 600.0 : 5.0); it = ch.erase(it);
            } else ++it;
        }

        // acquisition: queue due PRNs, fill snapshots, start channels from results
        {
            std::lock_guard<std::mutex> lk(qm);
            for (auto& kv : nextTry)
                if (!ch.count(kv.first) && !pending.count(kv.first) && tStream >= kv.second) {
                    want.push_back({L1Sys(kv.first / 100), kv.first % 100});
                    pending.insert(kv.first);
                }
            // one fresh snapshot per idle worker (latest samples)
            while (!want.empty() && int(ready.size()) < acqThreads && src.end() - src.begin() >= snapLen) {
                AcqJob j = std::move(want.front()); want.pop_front();
                j.snapStart = src.end() - snapLen;
                const int8_t* p;
                if (!src.get(j.snapStart, int(snapLen), p)) { want.push_front(std::move(j)); break; }
                j.snap.assign(p, p + 2 * snapLen);
                ready.push_back(std::move(j)); ++inFlight;
            }
            qcv.notify_all();
            for (size_t i = 0; i < done.size(); ++i) {
                const L1AcqResult& r = done[i];
                const int k = keyOf(r.sys, r.prn);
                pending.erase(k); --inFlight;
                if (!r.found) {
                    std::printf("[%7.2f s] %c%02d not found (metric %.1f, SNR %.1f dB, snapshot %.2f s)\n", tStream,
                                r.sys == L1Sys::NAVIC ? 'I' : 'G', r.prn, r.metric, r.snrDb, double(doneSnap[i]) / fs);
                    nextTry[k] = tStream + 20.0; continue;
                }
                const double rate = CHIP_RATE * (1 + r.doppler / F_L1);
                const double nPer = L1_CODE_LEN / rate * fs;
                double start = double(doneSnap[i]) + r.codeStartOffset;
                while (start < double(src.begin())) start += nPer;   // propagate by whole code periods
                auto c = std::make_unique<L1Channel>(r.sys, r.prn, fs, int64_t(std::llround(start)), r.doppler);
                if (dump) {
                    char n[64]; std::snprintf(n, sizeof n, "/dump_%c%02d.bin", c->sysChar(), c->prn);
                    c->dump = std::fopen((outDir + n).c_str(), "wb");
                }
                std::printf("[%7.2f s] acquired %c%02d: Doppler %+6.0f Hz, metric %.1f, SNR %.1f dB, start %.2f s\n",
                            tStream, c->sysChar(), r.prn, r.doppler, r.metric, r.snrDb, start / fs);
                ch[k] = std::move(c);
            }
            done.clear(); doneSnap.clear();
            // a fast replay (not paced, not live) would outrun the searches: hold the stream until
            // the pending ones are done, so that replays are deterministic
            hold = !live && !realtime && (inFlight > 0 || caJob.running);
        }

        // ---- position fix at the next 0.1-s measurement sample. Code is carrier-smoothed as in the
        // GAGAN-GPS receiver: q = c (t_stream - t_tx) is continuous on the sample clock; Smooth averages
        // q + lambda * carrier with a fitted rate (unbiased for the HackRF LO offset and the ionospheric
        // divergence); the smoothed q gives the transmit time used by the solver. The receiver time is
        // t_stream + t0Rx + rxOffset (re-anchored when the clock bias exceeds 1 ms).
        {
            int64_t minPos = INT64_MAX;
            const l1::LnavIono* io = nullptr; int week = 0;
            auto navicOk = [&](const L1Channel& c, const NavState& ns) {
                return c.sys == L1Sys::NAVIC && c.timeOk && c.ovlSync && c.state == L1State::TRACK && ns.eph.valid && ns.eph.health == 0;
            };
            for (auto& kv : ca) {
                const l1::Channel& c = *kv.second;
                if (c.iono.valid) io = &c.iono;
                if (c.eph.complete()) week = c.eph.week;
                if (c.state == l1::ChState::TRACK && c.sfLock) minPos = std::min(minPos, c.pos);
            }
            for (auto& kv : ch) if (navicOk(*kv.second, nav[kv.first])) minPos = std::min(minPos, kv.second->pos);
            const int64_t step = int64_t(0.1 * fs);
            if (nextMeas == 0 && minPos != INT64_MAX) nextMeas = (minPos / step + 1) * step;
            while (minPos != INT64_MAX && nextMeas > 0 && minPos > nextMeas + 1) {
                const double n = double(nextMeas), tS = n / fs;
                nextMeas += step;
                struct Cand { int key; PvtMeas m; double q, a; bool usable; };
                std::vector<Cand> cands;
                for (auto& kv : ca) {
                    const l1::Channel& c = *kv.second;
                    const int key = 1000 + c.prn;
                    double t, a;
                    if (c.state != l1::ChState::TRACK || !c.sfLock || !c.transmitTime(n, t) || !c.carrierCycles(n, a)) { sm[key].init = false; continue; }
                    Cand cd{key, PvtMeas(), C_LIGHT * (tS - t), a, c.usable()};
                    cd.m.sys = 0; cd.m.prn = c.prn; cd.m.geph = &c.eph; cd.m.cn0 = c.cn0;
                    cands.push_back(cd);
                }
                for (auto& kv : ch) {
                    const L1Channel& c = *kv.second;
                    const NavState& ns = nav[kv.first];
                    const int key = 2000 + kv.first;
                    double t, a;
                    if (!navicOk(c, ns) || !c.transmitTime(n, t) || !c.carrierCycles(n, a)) { if (c.sys == L1Sys::NAVIC) sm[key].init = false; continue; }
                    Cand cd{key, PvtMeas(), C_LIGHT * (tS - t), a, l1::g_thrMode == 2 ? (c.cn0 >= 28.0 && c.pli >= 0.3) : c.cn0 >= 30.0};
                    cd.m.sys = 1; cd.m.prn = c.prn; cd.m.neph = &ns.eph; cd.m.cn0 = c.cn0;
                    cands.push_back(cd);
                }
                int nJump = 0;
                std::vector<PvtMeas> raw, smo;
                for (auto& cd : cands) {
                    PvtMeas r = cd.m; r.tTx = tS - cd.q / C_LIGHT;
                    if (cd.usable) raw.push_back(r);
                    if (nSmooth <= 1) continue;
                    Smooth& sf = sm[cd.key];
                    if (!sf.update(tS, cd.q, cd.a, LAMBDA_L1, nSmooth, 30.0)) {
                        ++nJump;
                        std::printf("[%7.2f s] %c%02d: code jumped against the carrier: smoothing restarted\n", tS, cd.m.sys ? 'I' : 'G', cd.m.prn);
                        continue;
                    }
                    if (cd.usable && sf.n >= std::min(100, nSmooth)) { PvtMeas m2 = cd.m; m2.tTx = tS - sf.q / C_LIGHT; smo.push_back(m2); }
                }
                if (nJump >= 2) std::printf("[%7.2f s] *** %d channels jumped at once: input discontinuity ***\n", tS, nJump);
                // fewer than four least-squares-usable measurements: no least-squares fix, but once the
                // vector filter runs it must keep going (it is meant for weak signals, with lower
                // acceptance thresholds), and the raw-measurement journal must keep logging
                const bool vtKeep = vtOn && vt.running && haveTime;
                if (raw.size() < 4 && !vtKeep) continue;
                if (!haveTime) {
                    double tmax = -1e30; for (auto& m : raw) tmax = std::max(tmax, m.tTx);
                    t0Rx = tmax + 0.075 - tS; haveTime = true;
                }
                const double tRx = tS + t0Rx + rxOffset;
                const double doy = week ? l1::gps_doy(week, tRx) : 349.0;
                // ---- raw-measurement journal (obs.csv): every channel with a transmit time, at obsEvery s on
                // the sample clock. pr = c (t_rx - t_tx) on the receiver clock; adr = accumulated carrier phase
                // (cycles, rising for an approaching satellite, includes the front-end LO offset); rx_off = the
                // receiver-time re-anchoring term, so that code and phase can be kept consistent in RINEX.
                if (obsLog && obsEvery > 0 && int64_t(n) % int64_t(obsEvery * fs) < step) {
                    auto jot = [&](char sys, int prn, char sig, double tt, double a, double fd, double cn0, double pli) {
                        std::fprintf(obsLog, "%.2f,%.7f,%d,%c,%d,%c,%.4f,%.4f,%.4f,%.2f,%.3f,%.9f\n", tS, tRx, week, sys, prn, sig,
                                     C_LIGHT * (tRx - tt), a, fd, cn0, pli, rxOffset);
                    };
                    for (auto& kv : ca) {
                        const l1::Channel& c = *kv.second; double tt, a;
                        if (c.state == l1::ChState::TRACK && c.sfLock && c.transmitTime(n, tt) && c.carrierCycles(n, a))
                            jot('G', c.prn, 'C', tt, a, c.carrFreq, c.cn0, c.pli);
                    }
                    for (auto& kv : ch) {
                        const L1Channel& c = *kv.second; double tt, a;
                        if (c.state != L1State::TRACK || !c.timeOk || !c.ovlSync || !c.transmitTime(n, tt) || !c.carrierCycles(n, a)) continue;
                        jot(c.sysChar(), c.prn, c.sys == L1Sys::NAVIC ? 'P' : 'L', tt, a, c.carrFreq, c.cn0, c.pli);
                    }
                    std::fflush(obsLog);
                }
                if (io && ionoLog && (!ionoLogged || io->alpha[0] != lastAlpha0)) {
                    std::fprintf(ionoLog, "%.2f,%d,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n", tS, week, io->alpha[0], io->alpha[1],
                                 io->alpha[2], io->alpha[3], io->beta[0], io->beta[1], io->beta[2], io->beta[3]);
                    std::fflush(ionoLog); ionoLogged = true; lastAlpha0 = io->alpha[0];
                }
                // NavIC gross-error gate (gate_navic): NavIC pseudoranges more than 1 km off a GPS-only fix
                // are dropped from both measurement sets before any combined solution
                {
                    std::vector<PvtMeas> gm = raw;
                    const PvtSol gref = solve_l1_pvt(gm, tRx, haveLast ? lastX : nullptr, io, doy, true);
                    std::vector<int> gated = gate_navic(raw, gref, tRx, io, doy);
                    const std::vector<int> g2 = gate_navic(smo, gref, tRx, io, doy);
                    gated.insert(gated.end(), g2.begin(), g2.end());
                    std::sort(gated.begin(), gated.end()); gated.erase(std::unique(gated.begin(), gated.end()), gated.end());
                    static std::string lastGated;
                    std::string gs;
                    for (int p : gated) gs += std::string(gs.empty() ? "I" : " I") + std::to_string(p);
                    if (gs != lastGated) {
                        std::printf("[%7.2f s] NavIC gate: %s\n", tS, gs.empty() ? "no satellite dropped" : ("dropped (pre-fit residual > 1 km against GPS): " + gs).c_str());
                        lastGated = gs;
                    }
                }
                // raw-code combined solution (reference for the smoothing gain)
                PvtSol r = solve_l1_pvt(raw, tRx, haveLast ? lastX : nullptr, io, doy, false);
                if (r.ok) writePvt(pvtRawLog, tS, tRx, r);
                std::vector<PvtMeas>& use = (nSmooth > 1) ? smo : raw;
                if (use.size() < 4) { if (r.ok) { for (int k = 0; k < 3; ++k) lastX[k] = r.x[k]; haveLast = true; } if (!vtKeep) continue; }
                std::vector<PvtMeas> useG = use;
                PvtSol g = solve_l1_pvt(useG, tRx, haveLast ? lastX : nullptr, io, doy, true);
                // combined solution: ISB from the broadcast NavIC-GPS time offset (message type 17) when
                // known, so that every NavIC satellite counts fully; the estimated-ISB solution is kept too
                int wnN = 0;
                for (auto& kv : nav) if (kv.second.eph.valid) wnN = kv.second.eph.WN;
                const bool haveB = g_navicGps.valid && wnN > 0;
                const double isbB = haveB ? -C_LIGHT * g_navicGps.delta(tRx, wnN) : 0.0;
                std::vector<PvtMeas> useE = use;
                PvtSol cE = solve_l1_pvt(useE, tRx, haveLast ? lastX : nullptr, io, doy, false);
                if (cE.ok) writePvt(pvtEstLog, tS, tRx, cE);
                PvtSol c = cE;
                if (haveB) {
                    c = solve_l1_pvt(use, tRx, haveLast ? lastX : nullptr, io, doy, false, 5.0 * PI / 180.0, &isbB);
                    if (c.ok) writePvt(pvtBcLog, tS, tRx, c);
                } else use = useE;
                if (g.ok) { writePvt(pvtGpsLog, tS, tRx, g); lastGps = g; }
                if (c.ok) {
                    writePvt(pvtLog, tS, tRx, c); lastSol = c; lastSolT = tS;
                    for (int k = 0; k < 3; ++k) lastX[k] = c.x[k];
                    haveLast = true;
                    if (std::fabs(c.b) > 3.0e5) {                  // keep the receiver time within 1 ms
                        rxOffset -= c.b / C_LIGHT; bHist.clear();
                        std::printf("[%7.2f s] receiver time re-anchored by %+.6f ms\n", tS, -c.b / C_LIGHT * 1e3);
                    }
                    if (int64_t(n) % int64_t(fs) < step)            // residuals once per second
                        for (auto& m : use) if (m.used)
                            std::fprintf(resLog, "%.2f,%c,%d,%.2f,%.2f,%.3f,%.3f,%.3f,%.1f\n", tS, m.sys ? 'I' : 'G', m.prn, m.el * 180 / PI,
                                         m.az * 180 / PI, m.resid, m.iono, m.tropo, m.cn0);
                } else if (g.ok) { for (int k = 0; k < 3; ++k) lastX[k] = g.x[k]; haveLast = true; }

                // ---- vector tracking (every 0.1 s): GPS C/A + NavIC L1 code loops closed by the filter
                if (vtOn) {
                    const double Tu = 0.1;
                    auto caOf = [&](int key) -> l1::Channel* { auto it = ca.find(key - 1000); return it == ca.end() ? nullptr : it->second.get(); };
                    auto nvOf = [&](int key) -> L1Channel* { auto it = ch.find(key - 2000); return it == ch.end() ? nullptr : it->second.get(); };
                    if (!vt.running) {
                        if (c.ok) { bHist.push_back({tS, c.b}); if (bHist.size() > 11) bHist.pop_front(); } else bHist.clear();
                        goodLs = (c.ok && c.nI >= 1 && c.nG + c.nI >= 5) ? goodLs + 1 : 0;   // NavIC must be in the fix
                        if (goodLs >= 30 && bHist.size() >= 11) {
                            const double bd = (bHist.back().second - bHist.front().second) / (bHist.back().first - bHist.front().first);
                            vt.iono = io; vt.doy = doy;
                            vt.init(c, bd, tS, tRx);
                            if (haveB) { vt.x[12] = isbB; vt.P[12][12] = 0.3 * 0.3; vt.qIsb = 1e-8; }   // broadcast ISB: held tightly
                            vtLow = vtGoodRun = vtVeryLow = 0; ++vtStarts; vtStartT = tS; vtPrevAdr.clear();
                            for (auto& m : use) {
                                const int key = m.sys ? 2000 + int(L1Sys::NAVIC) * 100 + m.prn : 1000 + m.prn;
                                if (m.sys) { if (L1Channel* p = nvOf(key)) p->enterVT(); } else if (l1::Channel* p = caOf(key)) p->enterVT();
                                vtLastAcc[key] = tS;
                            }
                            std::printf("[%7.2f s] *** vector tracking started (%d GPS + %d NavIC, clock drift %.1f m/s) ***\n", tS, c.nG, c.nI, bd);
                        }
                    } else {
                        vt.iono = io; vt.doy = doy;
                        vt.predict(Tu);
                        std::vector<VtMeas> vm;
                        auto addMeas = [&](int key, int sysv, int prn, bool usableVT, bool& isVt, auto* chp, double scale,
                                           const l1::LnavEphemeris* ge, const L1Eph* ne) {
                            if (!isVt && usableVT) { chp->enterVT(); vtLastAcc[key] = tS; }
                            if (!chp->vt) return;
                            double tt, d = 0, a;
                            if (!chp->transmitTime(n, tt)) { chp->leaveVT(); return; }
                            chp->takeDisc(d);
                            VtMeas q; q.sys = sysv; q.prn = prn; q.key = key; q.tTxRep = tt; q.disc = d; q.discScale = scale;
                            q.doppler = chp->carrFreq; q.cn0 = chp->cn0; q.geph = ge; q.neph = ne; q.useMeas = usableVT;
                            q.sigFloor = sysv ? 3.0 : 0.5;
                            if (chp->carrierCycles(n, a)) {
                                if (vtPrevAdr.count(key)) { q.doppler = (a - vtPrevAdr[key]) / Tu; q.hasRate = true; }
                                vtPrevAdr[key] = a;
                            }
                            vm.push_back(q);
                        };
                        for (auto& kv : ca) {
                            l1::Channel& cc = *kv.second;
                            if (cc.state == l1::ChState::LOST) continue;
                            bool isVt = cc.vt;
                            addMeas(1000 + cc.prn, 0, cc.prn, cc.usableVT(), isVt, &cc, 0.5, &cc.eph, nullptr);
                        }
                        for (auto& kv : ch) {
                            L1Channel& cc = *kv.second;
                            const NavState& ns = nav[kv.first];
                            if (cc.sys != L1Sys::NAVIC || cc.state == L1State::LOST) continue;
                            const bool ok = navicOk(cc, ns) && (l1::g_thrMode == 1 ? cc.cn0 >= 30.0 : (cc.cn0 >= 28.0 && cc.pli >= 0.3));
                            if (!ok && !cc.vt) continue;
                            bool isVt = cc.vt;
                            addMeas(2000 + kv.first, 1, cc.prn, ok, isVt, &cc, L1Channel::DISC_SCALE, nullptr, &ns.eph);
                        }
                        vt.update(vm, tS, Tu);
                        int aG = 0, aI = 0;
                        for (auto& q : vm) {
                            if (q.sys == 0) { if (l1::Channel* p = caOf(q.key)) p->vtCodeFreq = q.codeFreqCmd; }
                            else if (L1Channel* p = nvOf(q.key)) p->vtCodeFreq = q.codeFreqCmd;
                            if (q.accepted) { vtLastAcc[q.key] = tS; (q.sys ? aI : aG)++; }
                            else if (tS - vtLastAcc[q.key] > 10.0) {               // coasted too long: back to the DLL
                                if (q.sys == 0) { if (l1::Channel* p = caOf(q.key)) p->leaveVT(); }
                                else if (L1Channel* p = nvOf(q.key)) p->leaveVT();
                            }
                        }
                        if (vt.nUsed < 4) { ++vtLow; vtGoodRun = 0; } else if (++vtGoodRun >= 10) vtLow = 0;
                        vtVeryLow = (vt.nUsed < 2) ? vtVeryLow + 1 : 0;
                        if (vtVeryLow > 10 || vtLow > 150 || vt.nisAvg > 25.0) {
                            for (auto& kv : ca) if (kv.second->vt) kv.second->leaveVT();
                            for (auto& kv : ch) if (kv.second->vt) kv.second->leaveVT();
                            vt.running = false; goodLs = 0; bHist.clear();
                            std::printf("[%7.2f s] *** vector tracking stopped (%s): scalar loops ***\n", tS,
                                        vt.nisAvg > 25.0 ? "filter inconsistency" : "too few measurements");
                        } else if (tS - vtStartT >= 5.0 && vt.solution().pdop < 10.0) {
                            PvtSol v = vt.solution(); v.nG = aG; v.nI = aI; v.rms = vt.nisAvg;
                            writePvt(pvtVtLog, tS, tS + vt.T0 - v.b / C_LIGHT, v);
                            lastVt = v; lastVtT = tS;
                        }
                    }
                }
            }
        }

        // keep 4 s of samples for new channels (they start at their snapshot and catch up), and
        // everything the slowest channel still needs
        int64_t keep = src.end() - int64_t(4.0 * fs);
        for (auto& kv : ch) keep = std::min(keep, kv.second->pos);
        for (auto& kv : ca) keep = std::min(keep, kv.second->pos);
        // trim erases from the front of the window (a memmove of everything kept): do it only once
        // a full second can be dropped, not every 20-ms chunk
        if (keep - src.begin() > int64_t(fs)) src.trim(keep);

        if (tStream >= nextStatus) {
            nextStatus += statusEvery;
            int64_t minPos = src.end();
            for (auto& kv : ch) minPos = std::min(minPos, kv.second->pos);
            for (auto& kv : ca) minPos = std::min(minPos, kv.second->pos);
            const double backlog = double(src.end() - minPos) / fs;
            const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
            uint64_t ev = 0, lng = 0;
            const bool hasDrops = prod->deviceDrops(ev, lng);
            std::printf("---- t %.1f s (wall %.1f s, x%.2f), backlog %.2f s, ring overflows %ld%s, acq queue %zu\n",
                        tStream, wall, tStream / std::max(wall, 1e-3), backlog, long(rb.overflows),
                        hasDrops ? (", HackRF drops " + std::to_string(ev)).c_str() : "", want.size() + ready.size());
            for (auto& kv : ch) {
                const L1Channel& c = *kv.second;
                const NavState& ns = nav[kv.first];
                char navs[96] = "";
                if (ns.frames) std::snprintf(navs, sizeof navs, " nav %d fr SF2 %d SF3 %d%s%s", ns.frames, ns.sf2ok, ns.sf3ok,
                                             ns.nullData ? " (null data)" : "", ns.timeOk ? " TIME" : "");
                std::printf("  %c%02d %-4s C/N0 %5.1f PLI %5.2f f %+8.1f Hz ovl %4s %4d VE/P %.2f VL/P %.2f FL %zu SP %zu%s\n",
                            c.sysChar(), c.prn, c.stateName(), c.cn0, c.pli, c.carrFreq,
                            c.ovlSync ? "sync" : "-", c.ovlSync ? c.overlayIndex(c.epoch) : -1, c.veOverP(), c.vlOverP(), c.falseLockFixes.size(), c.sidePeakFixes.size(), navs);
                std::fprintf(csv, "%.2f,%c,%d,%s,%.2f,%.3f,%.2f,%.3f,%d,%d,%.3f,%.3f,%zu,%.3f,%zu\n", tStream, c.sysChar(), c.prn, c.stateName(),
                             c.cn0, c.pli, c.carrFreq, c.codeFreq, int(c.ovlSync), c.ovlSync ? c.overlayIndex(c.epoch) : -1,
                             c.veOverP(), c.vlOverP(), c.falseLockFixes.size(), backlog, c.sidePeakFixes.size());
            }
            for (auto& kv : ca) {
                const l1::Channel& c = *kv.second;
                double t = 0;
                const bool tt = c.transmitTime(double(c.pos) - 1.0, t);
                std::printf("  C/A G%02d %-8s C/N0 %5.1f PLI %5.2f f %+8.1f Hz  subframes ok %d fail %d%s%s\n", c.prn, c.stateName(), c.cn0, c.pli,
                            c.carrFreq, c.sfOk, c.sfFail, c.eph.complete() ? "  EPH" : "",
                            tt ? ("  TOW " + std::to_string(t).substr(0, std::to_string(t).find('.') + 4)).c_str() : "");
            }
            if (lastSolT > 0) {
                double e[3], eg[3]; enuErr(lastSol, e); enuErr(lastGps, eg);
                std::printf("  PVT %s%s t %.1f s: %.7f %.7f %.1f m | GPS %d + NavIC %d, ISB %+.1f m, PDOP %.2f, rms %.2f m | err E %+.1f N %+.1f U %+.1f m | GPS-only err E %+.1f N %+.1f U %+.1f m\n",
                            nSmooth > 1 ? "(smoothed)" : "(raw)", g_navicGps.valid ? "[ISB broadcast]" : "[ISB estimated]", lastSolT, lastSol.geo.lat * 180 / PI, lastSol.geo.lon * 180 / PI, lastSol.geo.h, lastSol.nG, lastSol.nI,
                            lastSol.hasIsb ? lastSol.isb : 0.0, lastSol.pdop, lastSol.rms, e[0], e[1], e[2], eg[0], eg[1], eg[2]);
                std::fflush(pvtLog); std::fflush(pvtGpsLog); std::fflush(pvtRawLog); std::fflush(pvtEstLog); std::fflush(pvtBcLog); std::fflush(resLog); std::fflush(pvtVtLog);
                if (vt.running && lastVtT > 0) {
                    double ev[3]; enuErr(lastVt, ev);
                    std::printf("  VT  t %.1f s: GPS %d + NavIC %d accepted, ISB %+.2f m, 1-sigma %.2f m, NIS %.2f, LO d %+.2f m/s | err E %+.2f N %+.2f U %+.2f m\n",
                                lastVtT, lastVt.nG, lastVt.nI, lastVt.isb, lastVt.pdop, vt.nisAvg, vt.x[11], ev[0], ev[1], ev[2]);
                }
            }
            std::fflush(stdout); std::fflush(csv);
        }
    }
    acqRun = false; qcv.notify_all();
    for (auto& w : workers) w.join();
    prod->stop();
    for (auto& kv : symf) std::fclose(kv.second);
    std::fclose(navLog); std::fclose(ephLog); std::fclose(caEphLog);
    std::fclose(pvtLog); std::fclose(pvtGpsLog); std::fclose(pvtRawLog); std::fclose(pvtEstLog); std::fclose(pvtBcLog); std::fclose(resLog); std::fclose(pvtVtLog);
    if (caJob.running) caJob.fut.wait();
    std::fclose(csv);
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    std::printf("done: %.1f s of signal in %.1f s wall, %lld channel-epochs\n", double(src.end()) / fs, wall, (long long)epochsDone);
    return 0;
}
