// stream.hpp - real-time sample streaming: a ring buffer filled by a producer thread (HackRF
// live, or a recorded file replayed at the true sample rate or as fast as possible), and a
// sliding window over the stream that the channels read by absolute sample index.
#pragma once
#include "sample_source.hpp"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <chrono>
#include <condition_variable>
#include <cstring>
#include <cstdio>
#include <fstream>
#include <memory>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#include <pthread.h>
#include <sched.h>
#endif

namespace navic {

// ---------------------------------------------------------------- ring buffer of int8 I/Q bytes
class RingBuffer {
public:
    explicit RingBuffer(size_t bytes) : buf_(bytes) {}
    // producer: returns false (and counts an overflow) if there is no room; never blocks if drop
    bool push(const int8_t* p, size_t n, bool block) {
        std::unique_lock<std::mutex> lk(m_);
        if (block) cvSpace_.wait(lk, [&] { return buf_.size() - used_ >= n || closed_; });
        if (buf_.size() - used_ < n) { ++overflows; return false; }
        const size_t tail = (head_ + used_) % buf_.size(), first = std::min(n, buf_.size() - tail);
        std::memcpy(buf_.data() + tail, p, first);
        std::memcpy(buf_.data(), p + first, n - first);
        used_ += n;
        cvData_.notify_one();
        return true;
    }
    // consumer: up to n bytes, waiting up to timeout for at least one; returns bytes copied
    size_t pop(int8_t* dst, size_t n, std::chrono::milliseconds timeout) {
        std::unique_lock<std::mutex> lk(m_);
        cvData_.wait_for(lk, timeout, [&] { return used_ > 0 || closed_; });
        const size_t k = std::min(n, used_);
        const size_t first = std::min(k, buf_.size() - head_);
        std::memcpy(dst, buf_.data() + head_, first);
        std::memcpy(dst + first, buf_.data(), k - first);
        head_ = (head_ + k) % buf_.size(); used_ -= k;
        cvSpace_.notify_one();
        return k;
    }
    void close() { std::lock_guard<std::mutex> lk(m_); closed_ = true; cvData_.notify_all(); cvSpace_.notify_all(); }
    bool closedAndEmpty() { std::lock_guard<std::mutex> lk(m_); return closed_ && used_ == 0; }
    size_t fill() { std::lock_guard<std::mutex> lk(m_); return used_; }
    std::atomic<long> overflows{0};
private:
    std::vector<int8_t> buf_;
    size_t head_ = 0, used_ = 0;
    bool closed_ = false;
    std::mutex m_;
    std::condition_variable cvData_, cvSpace_;
};

// ---------------------------------------------------------------- producers
class Producer {
public:
    virtual ~Producer() = default;
    virtual bool start(RingBuffer& rb) = 0;
    virtual void stop() = 0;
    // samples lost before they reached the ring buffer (e.g. the HackRF firmware's buffer overran
    // because the USB transfers were not serviced in time): number of such events since the start
    // and the longest in bytes; false if the input cannot tell
    virtual bool deviceDrops(uint64_t& events, uint64_t& longestBytes) { (void)events; (void)longestBytes; return false; }
};

// raise the priority of the calling thread (the USB transfer thread of the radio library), so
// that a busy CPU cannot hold up the transfers; best effort
inline bool boost_current_thread() {
#ifdef _WIN32
    return SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_TIME_CRITICAL) != 0;
#else
    sched_param sp{}; sp.sched_priority = sched_get_priority_min(SCHED_FIFO) + 10;
    return pthread_setschedparam(pthread_self(), SCHED_FIFO, &sp) == 0;
#endif
}

// ---------------------------------------------------------------- input file formats
// The receiver works on complex int8 samples at baseband (the HackRF format). Other recordings are
// converted when they are read: sample type, real or complex (I/Q) samples, and an IF.
enum class SampleType { I8, U8, I16, F32 };

inline const char* sample_type_name(SampleType t) {
    return t == SampleType::I8 ? "int8" : t == SampleType::U8 ? "uint8" : t == SampleType::I16 ? "int16" : "float32";
}
inline bool parse_sample_type(std::string s, SampleType& t) {
    for (auto& ch : s) ch = char(std::tolower(static_cast<unsigned char>(ch)));
    if (s == "int8" || s == "i8" || s == "schar" || s == "1") t = SampleType::I8;
    else if (s == "uint8" || s == "u8" || s == "uchar" || s == "2") t = SampleType::U8;
    else if (s == "int16" || s == "i16" || s == "short" || s == "3") t = SampleType::I16;
    else if (s == "float32" || s == "f32" || s == "float" || s == "4") t = SampleType::F32;
    else return false;
    return true;
}

struct InputFormat {
    SampleType type = SampleType::I8;
    bool complex = true;            // interleaved I/Q; false: real samples
    double fIF = 0.0;               // centre of the L5 band in the file (Hz); 0: baseband
    int valueBytes() const { return type == SampleType::I16 ? 2 : type == SampleType::F32 ? 4 : 1; }
    int sampleBytes() const { return valueBytes() * (complex ? 2 : 1); }
    bool native() const { return type == SampleType::I8 && complex && fIF == 0.0; }   // HackRF: no conversion
    int decim() const { return complex ? 1 : 2; }   // real samples at fs carry the band of complex samples at fs/2
    std::string describe() const {
        char b[160];
        std::snprintf(b, sizeof b, "%s %s, IF %.6g MHz", sample_type_name(type), complex ? "complex (I/Q)" : "real", fIF / 1e6);
        return b;
    }
};

// Converts a recording to complex int8 at baseband. Complex samples at an IF are mixed to zero
// frequency. Real samples at an IF are mixed to zero frequency, low-pass filtered (31-tap
// Hamming-windowed sinc, which removes the mirror image at -2 IF) and decimated by 2, so the
// receiver runs at fs/2. The gain is set once, from the first block, for an rms of 30 counts per
// component (the level recommended for the HackRF), and the result is rounded and clipped to
// +-127. uint8 samples are offset binary (RTL-SDR: 127.5 = 0); int16 and float32 little-endian.
class ToBaseband {
public:
    // fixedGain > 0: use this gain instead of the automatic one (live HackRF: keep the real level)
    ToBaseband(const InputFormat& f, double fsIn, double fixedGain = 0.0) : f_(f), fsIn_(fsIn), gain_(fixedGain) {
        if (!f.complex) {
            const double a = std::fabs(std::fmod(2.0 * f.fIF, fsIn)), sep = std::min(a, fsIn - a);
            const double fc = std::min(0.25 * fsIn, 0.5 * sep);   // cut-off: half-way to the image, at most fs/4
            const int nt = 31;
            taps_.resize(nt);
            double sum = 0;
            for (int k = 0; k < nt; ++k) {
                const double x = k - 0.5 * (nt - 1);
                const double h = (x == 0) ? 2.0 * fc / fsIn : std::sin(TWO_PI * fc * x / fsIn) / (PI * x);
                const double w = 0.54 - 0.46 * std::cos(TWO_PI * k / (nt - 1));
                taps_[k] = float(h * w); sum += h * w;
            }
            for (auto& t : taps_) t = float(t / sum);
            buf_.assign(nt - 1, cf(0, 0));
        }
    }
    double gain() const { return gain_; }
    double ifHz() const { return f_.fIF; }
    // live IF change (complex input): from the next input sample on, mix with newIF; the mixer phase
    // stays continuous, so only the radio's own retuning disturbs the samples
    void setIF(double newIF) {
        phase0_ = mixPhase(nIn_);
        nRef_ = nIn_;
        f_.fIF = newIF;
    }
    // no mixing needed (IF 0 and no phase offset): the caller can pass complex int8 samples through
    bool passThrough() const { return f_.complex && f_.fIF == 0.0 && phase0_ == 0.0 && gain_ == 1.0; }
    // n input samples (raw bytes) -> out: 2 int8 values per output sample
    void convert(const char* raw, size_t n, std::vector<int8_t>& out) {
        const int vb = f_.valueBytes();
        z_.resize(n);
        for (size_t i = 0; i < n; ++i) {
            if (f_.complex) z_[i] = cf(value(raw + 2 * i * vb), value(raw + (2 * i + 1) * vb));
            else z_[i] = cf(value(raw + i * vb), 0.0f);
        }
        if (f_.fIF != 0.0 || phase0_ != 0.0) {   // mix to baseband; rotator restarted from the exact phase
            const double step = -TWO_PI * f_.fIF / fsIn_;
            const cd rot(std::cos(step), std::sin(step));
            for (size_t i0 = 0; i0 < n; i0 += 1000) {
                const double ph = mixPhase(nIn_ + int64_t(i0));
                cd r(std::cos(ph), std::sin(ph));
                for (size_t i = i0; i < std::min(n, i0 + 1000); ++i) { z_[i] = cf(cd(z_[i]) * r); r *= rot; }
            }
        }
        // output samples (complex, float)
        y_.clear();
        if (f_.complex) y_.assign(z_.begin(), z_.end());
        else {                                   // filter and keep every second sample (even absolute index)
            const size_t h = buf_.size();
            buf_.insert(buf_.end(), z_.begin(), z_.end());
            const int nt = int(taps_.size());
            for (size_t i = 0; i < n; ++i) {
                if ((nIn_ + int64_t(i)) % 2 != 0) continue;
                const cf* p = &buf_[i + h];      // newest sample of the window
                float re = 0, im = 0;
                for (int k = 0; k < nt; ++k) { re += taps_[k] * p[-k].real(); im += taps_[k] * p[-k].imag(); }
                y_.push_back(cf(re, im));
            }
            buf_.erase(buf_.begin(), buf_.end() - std::ptrdiff_t(h));
        }
        nIn_ += int64_t(n);
        if (gain_ == 0.0 && !y_.empty()) {       // gain from the first block
            double ss = 0;
            for (const cf& v : y_) ss += double(v.real()) * v.real() + double(v.imag()) * v.imag();
            const double rms = std::sqrt(ss / (2.0 * y_.size()));
            gain_ = rms > 0 ? 30.0 / rms : 1.0;
        }
        out.resize(2 * y_.size());
        const float g = float(gain_);
        for (size_t i = 0; i < y_.size(); ++i) {
            out[2 * i] = int8_t(std::max(-127.0f, std::min(127.0f, std::round(g * y_[i].real()))));
            out[2 * i + 1] = int8_t(std::max(-127.0f, std::min(127.0f, std::round(g * y_[i].imag()))));
        }
    }
private:
    // mixer phase at input sample n: continuous across IF changes (phase0_ at sample nRef_)
    double mixPhase(int64_t n) const {
        return std::remainder(phase0_ - TWO_PI * std::fmod(f_.fIF / fsIn_ * double(n - nRef_), 1.0), TWO_PI);
    }
    float value(const char* p) const {
        switch (f_.type) {
        case SampleType::I8: return float(int8_t(*p));
        case SampleType::U8: return float(uint8_t(*p)) - 127.5f;
        case SampleType::I16: { int16_t v; std::memcpy(&v, p, 2); return float(v); }
        default: { float v; std::memcpy(&v, p, 4); return v; }
        }
    }
    InputFormat f_; double fsIn_;
    std::vector<float> taps_;
    std::vector<cf> buf_, z_, y_;
    int64_t nIn_ = 0, nRef_ = 0;
    double phase0_ = 0.0;
    double gain_ = 0.0;
};

// recorded file: realtime = true paces the stream at fs (drops samples if the receiver lags,
// like the radio); realtime = false replays as fast as the receiver consumes. fs is the file's
// sample rate; the stream runs at fs / fmt.decim()
class FileProducer : public Producer {
public:
    FileProducer(std::string path, double fs, double skipS, double durS, bool realtime, double noiseSigma = 0,
                 InputFormat fmt = InputFormat())
        : path_(std::move(path)), fs_(fs), skip_(skipS), dur_(durS), rt_(realtime), noise_(noiseSigma), fmt_(fmt) {}
    ~FileProducer() override { stop(); }
    double gain = 0.0;                  // conversion gain chosen from the first block (non-native formats)
    bool start(RingBuffer& rb) override {
        std::ifstream test(path_, std::ios::binary);
        if (!test) return false;
        run_ = true;
        th_ = std::thread([this, &rb] {
            std::ifstream f(path_, std::ios::binary);
            const int sb = fmt_.sampleBytes();
            const double fsOut = fs_ / fmt_.decim();
            f.seekg(std::streamoff(int64_t(skip_ * fs_) * sb));
            const size_t nIn = 131072;                         // input samples per read (a HackRF transfer)
            std::vector<char> raw(nIn * size_t(sb));
            std::vector<int8_t> b;
            ToBaseband conv(fmt_, fs_);
            const int64_t total = int64_t(dur_ * fs_);         // input samples
            int64_t readIn = 0, sent = 0;                      // sent: output samples
            // test option: add Gaussian noise (sigma in counts) and re-quantize to 8 bits, to
            // lower the C/N0 of a recording; a fixed table cycled from random offsets is used
            std::vector<float> tab;
            std::mt19937 rng(12345);
            if (noise_ > 0) {
                std::normal_distribution<float> nd(0.0f, float(noise_));
                tab.resize(1 << 20);
                for (auto& v : tab) v = nd(rng);
            }
            const auto t0 = std::chrono::steady_clock::now();
            while (run_ && readIn < total) {
                f.read(raw.data(), std::streamsize(std::min<int64_t>(int64_t(nIn), total - readIn) * sb));
                const size_t gotIn = size_t(f.gcount()) / size_t(sb);
                if (gotIn == 0) break;
                readIn += int64_t(gotIn);
                if (fmt_.native()) b.assign(reinterpret_cast<const int8_t*>(raw.data()), reinterpret_cast<const int8_t*>(raw.data()) + 2 * gotIn);
                else { conv.convert(raw.data(), gotIn, b); gain = conv.gain(); }
                const size_t got = b.size();                   // int8 values (2 per output sample)
                if (got == 0) continue;
                if (iqConj) for (size_t i = 1; i < got; i += 2) b[i] = int8_t(b[i] == -128 ? 127 : -b[i]);   // Q -> -Q
                if (!tab.empty() && sent >= int64_t(noiseStart * fsOut)) {
                    size_t o = rng() % tab.size();
                    for (size_t i = 0; i < got; ++i, ++o) {
                        if (o == tab.size()) o = 0;
                        const float v = float(b[i]) + tab[o];
                        b[i] = int8_t(std::max(-127.0f, std::min(127.0f, std::round(v))));
                    }
                }
                if (rt_) {                                    // wait until these samples would have arrived
                    const auto due = t0 + std::chrono::duration<double>((sent + got / 2) / fsOut);
                    std::this_thread::sleep_until(due);
                }
                rb.push(b.data(), got, !rt_);
                sent += int64_t(got / 2);
            }
            rb.close();
        });
        return true;
    }
    void stop() override { run_ = false; if (th_.joinable()) th_.join(); }
private:
    std::string path_; double fs_, skip_, dur_; bool rt_; double noise_; InputFormat fmt_;
public:
    double noiseStart = 0;          // seconds into the replay at which the added noise starts
    bool iqConj = false;            // conjugate the samples (opposite spectral sign, e.g. the NavIC simulator)
    std::atomic<bool> run_{false};
    std::thread th_;
};

// HackRF One through libhackrf, loaded at run time (libhackrf.dll on Windows,
// libhackrf.so.0 on Linux / Raspberry Pi OS), so no development headers are needed to build
class HackrfProducer : public Producer {
public:
    // fIF: the HackRF is tuned fIF below the L5 carrier (freq - fIF), so the band arrives at +fIF and
    // the HackRF's DC spike (LO leakage at the tuning frequency) lies fIF away from the band centre;
    // the samples are mixed back to baseband as they arrive (level unchanged, gain 1)
    struct Config { double fs = 5e6; uint64_t freq = 1575420000ULL; int lna = 32, vga = 30; bool amp = false, bias = false;
                     std::string libdir; double fIF = 0.0; };   // libdir: folder of libhackrf (and libusb) if not on the search path
    // the mixing stage is always present (IF 0 passes the samples through unchanged), so that the IF
    // can be changed while the receiver runs (retune)
    explicit HackrfProducer(Config c) : c_(c) {
        InputFormat f; f.fIF = c_.fIF;
        conv_ = std::make_unique<ToBaseband>(f, c_.fs, 1.0);
    }
    double ifHz() const { return c_.fIF; }
    // live IF change: retune the HackRF to carrier - newIF while it streams, and switch the mixer to newIF
    // at the first sample delivered after the retune (phase-continuous; the samples the radio
    // produced while its synthesizer settled, at most a few ms, are the only disturbance)
    bool retune(double newIF, std::string& msg) {
        if (!dev_ || !raw_) { msg = "no live HackRF"; return false; }
        if (!(std::fabs(newIF) < 0.4 * c_.fs)) {
            char b[120]; std::snprintf(b, sizeof b, "IF must be below 0.4 fs = %.6g MHz", 0.4 * c_.fs / 1e6); msg = b; return false;
        }
        const uint64_t tune = uint64_t(std::llround(double(c_.freq) - newIF));
        const auto t0 = std::chrono::steady_clock::now();
        const uint64_t before = rxSamples_.load();
        if (setFreq_(dev_, tune) != 0) { msg = "hackrf_set_freq failed"; return false; }
        const uint64_t at = rxSamples_.load();               // first sample delivered after the retune
        {
            std::lock_guard<std::mutex> lk(swM_);
            swIF_ = newIF; swAt_ = at; swPending_ = true;
        }
        const double oldIF = c_.fIF;
        c_.fIF = newIF;
        char b[200];
        std::snprintf(b, sizeof b, "IF %.6g -> %.6g MHz: HackRF tuned to %.6f MHz in %.1f ms, mixer switched at input sample %llu (+%llu during the retune)",
                      oldIF / 1e6, newIF / 1e6, double(tune) / 1e6,
                      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(),
                      static_cast<unsigned long long>(at), static_cast<unsigned long long>(at - before));
        msg = b;
        return true;
    }
    ~HackrfProducer() override { stop(); }
    bool start(RingBuffer& rb) override {
        rb_ = &rb;
        if (!load()) { std::fprintf(stderr, "libhackrf not found\n"); return false; }
        if (init_() != 0) { std::fprintf(stderr, "hackrf_init failed\n"); return false; }
        if (open_(&dev_) != 0) { dev_ = nullptr; std::fprintf(stderr, "HackRF One not found (USB connection, WinUSB driver?)\n"); return false; }
        const uint64_t tune = uint64_t(std::llround(double(c_.freq) - c_.fIF));
        std::printf("HackRF One: tuned to %.6f MHz (carrier %.3f MHz at IF %.6g MHz), fs %.3f MHz, LNA %d dB, VGA %d dB, amp %s, antenna power %s\n",
                    double(tune) / 1e6, double(c_.freq) / 1e6, c_.fIF / 1e6, c_.fs / 1e6, c_.lna, c_.vga, c_.amp ? "on" : "off",
                    c_.bias ? "on" : "off");
        setSr_(dev_, c_.fs);
        setBw_(dev_, computeBw_(uint32_t(0.75 * c_.fs)));
        setFreq_(dev_, tune);
        setAmp_(dev_, c_.amp ? 1 : 0);
        setLna_(dev_, uint32_t(c_.lna));
        setVga_(dev_, uint32_t(c_.vga));
        setAnt_(dev_, c_.bias ? 1 : 0);
        // the samples are mixed to baseband by a separate thread: the USB callback only copies (raw
        // ring of 1 s), so that it returns at once and no transfer waits for the mixing
        raw_ = std::make_unique<RingBuffer>(size_t(2.0 * c_.fs) & ~size_t(1));
        convRun_ = true;
        convTh_ = std::thread([this] { convertLoop(); });
        if (!getM0_) std::printf("libhackrf without hackrf_get_m0_state: samples dropped by the HackRF cannot be detected\n");
        return startRx_(dev_, &HackrfProducer::cb, this) == 0;
    }
    void stop() override {
        if (dev_) { stopRx_(dev_); close_(dev_); exit_(); dev_ = nullptr; }
        if (convTh_.joinable()) { convRun_ = false; raw_->close(); convTh_.join(); }
        if (rb_) rb_->close();
    }
    // the HackRF firmware counts "shortfalls": its sample buffer was full because the host had not
    // taken the previous USB transfers, so samples were dropped (hackrf_get_m0_state, API >= 1.07)
    bool deviceDrops(uint64_t& events, uint64_t& longestBytes) override {
        if (!getM0_ || !dev_) return false;
        M0State s{};
        if (getM0_(dev_, &s) != 0) return false;
        events = s.num_shortfalls; longestBytes = s.longest_shortfall;
        return true;
    }
private:
    struct Transfer { void* device; uint8_t* buffer; int buffer_length; int valid_length; void* rx_ctx; void* tx_ctx; };
    using cb_t = int (*)(Transfer*);
    Config c_; RingBuffer* rb_ = nullptr; void* dev_ = nullptr;
    std::unique_ptr<ToBaseband> conv_; std::vector<int8_t> out_;   // IF -> baseband (fIF != 0)
    int (*init_)() = nullptr; int (*exit_)() = nullptr; int (*open_)(void**) = nullptr; int (*close_)(void*) = nullptr;
    int (*setSr_)(void*, double) = nullptr; int (*setFreq_)(void*, uint64_t) = nullptr;
    int (*setBw_)(void*, uint32_t) = nullptr; uint32_t (*computeBw_)(uint32_t) = nullptr;
    int (*setLna_)(void*, uint32_t) = nullptr; int (*setVga_)(void*, uint32_t) = nullptr;
    int (*setAmp_)(void*, uint8_t) = nullptr; int (*setAnt_)(void*, uint8_t) = nullptr;
    int (*startRx_)(void*, cb_t, void*) = nullptr; int (*stopRx_)(void*) = nullptr;
    // hackrf_m0_state (libhackrf hackrf.h); padded in case a later version appends fields
    struct M0State { uint16_t requested_mode, request_flag; uint32_t active_mode, m0_count, m4_count, num_shortfalls,
                     longest_shortfall, shortfall_limit, threshold, next_mode, error; uint32_t pad[16]; };
    int (*getM0_)(void*, M0State*) = nullptr;
    std::unique_ptr<RingBuffer> raw_; std::thread convTh_; std::atomic<bool> convRun_{false};
    bool boosted_ = false;
    // live IF change: input samples delivered by the radio / mixed so far, and the pending switch
    std::atomic<uint64_t> rxSamples_{0};
    uint64_t convSamples_ = 0;
    std::mutex swM_; bool swPending_ = false; uint64_t swAt_ = 0; double swIF_ = 0.0;

    // USB transfer callback (libhackrf's transfer thread): copy only, never wait
    static int cb(Transfer* t) {
        auto* self = static_cast<HackrfProducer*>(t->rx_ctx);
        if (!self->boosted_) {
            self->boosted_ = true;
            std::printf("HackRF USB thread priority %s\n", boost_current_thread() ? "raised (time critical)" : "unchanged (no permission)");
        }
        RingBuffer* dst = self->raw_ ? self->raw_.get() : self->rb_;
        if (dst->push(reinterpret_cast<const int8_t*>(t->buffer), size_t(t->valid_length), false))
            self->rxSamples_ += uint64_t(t->valid_length / 2);   // samples the mixing thread will see (same count)
        else if (dst != self->rb_)
            ++self->rb_->overflows;              // raw ring full: counted with the main ring's overflows
        return 0;
    }
    // IF -> baseband off the USB thread: raw ring -> mixing -> main ring; a pending IF change takes
    // effect exactly at its input sample (the block is split there)
    void convertLoop() {
        std::vector<int8_t> in(1 << 18);
        while (convRun_ || !raw_->closedAndEmpty()) {
            const size_t n = raw_->pop(in.data(), in.size(), std::chrono::milliseconds(100)) & ~size_t(1);
            if (n == 0) { if (!convRun_) break; continue; }
            size_t done = 0;
            const size_t ns = n / 2;
            while (done < ns) {
                size_t take = ns - done;
                {
                    std::lock_guard<std::mutex> lk(swM_);
                    if (swPending_) {
                        if (swAt_ <= convSamples_) { conv_->setIF(swIF_); swPending_ = false; }
                        else take = size_t(std::min<uint64_t>(take, swAt_ - convSamples_));
                    }
                }
                const int8_t* p = in.data() + 2 * done;
                if (conv_->passThrough()) rb_->push(p, 2 * take, false);
                else {
                    conv_->convert(reinterpret_cast<const char*>(p), take, out_);
                    rb_->push(out_.data(), out_.size(), false);
                }
                convSamples_ += take; done += take;
            }
        }
    }
    template <class F> bool sym(void* h, const char* name, F& f) {
#ifdef _WIN32
        f = reinterpret_cast<F>(GetProcAddress(static_cast<HMODULE>(h), name));
#else
        f = reinterpret_cast<F>(dlsym(h, name));
#endif
        return f != nullptr;
    }
    bool load() {
#ifdef _WIN32
        void* h = nullptr;
        if (!c_.libdir.empty()) {               // dependent DLLs (libusb, winpthread) are found there too
            SetDllDirectoryA(c_.libdir.c_str());
            h = LoadLibraryA((c_.libdir + "\\libhackrf.dll").c_str());
        }
        if (!h) h = LoadLibraryA("libhackrf.dll");
#else
        void* h = c_.libdir.empty() ? nullptr : dlopen((c_.libdir + "/libhackrf.so.0").c_str(), RTLD_NOW);
        if (!h) h = dlopen("libhackrf.so.0", RTLD_NOW);
        if (!h) h = dlopen("libhackrf.so", RTLD_NOW);
#endif
        if (!h) return false;
        sym(h, "hackrf_get_m0_state", getM0_);   // optional (libhackrf 2023.01.1 and later)
        return sym(h, "hackrf_init", init_) && sym(h, "hackrf_exit", exit_) && sym(h, "hackrf_open", open_) &&
               sym(h, "hackrf_close", close_) && sym(h, "hackrf_set_sample_rate", setSr_) && sym(h, "hackrf_set_freq", setFreq_) &&
               sym(h, "hackrf_set_baseband_filter_bandwidth", setBw_) && sym(h, "hackrf_compute_baseband_filter_bw", computeBw_) &&
               sym(h, "hackrf_set_lna_gain", setLna_) && sym(h, "hackrf_set_vga_gain", setVga_) &&
               sym(h, "hackrf_set_amp_enable", setAmp_) && sym(h, "hackrf_set_antenna_enable", setAnt_) &&
               sym(h, "hackrf_start_rx", startRx_) && sym(h, "hackrf_stop_rx", stopRx_);
    }
};

// ---------------------------------------------------------------- sliding window over the stream
class StreamSource : public SampleSource {
public:
    StreamSource(RingBuffer& rb, int64_t firstSample) : rb_(rb), base_(firstSample) {}
    // pull up to n more samples from the ring (waits up to timeout); returns samples added
    int64_t fill(int64_t n, std::chrono::milliseconds timeout) {
        const size_t old = buf_.size();
        buf_.resize(old + size_t(2 * n));
        size_t got = 0;
        const auto until = std::chrono::steady_clock::now() + timeout;
        while (got < size_t(2 * n) && std::chrono::steady_clock::now() < until) {
            got += rb_.pop(buf_.data() + old + got, size_t(2 * n) - got, std::chrono::milliseconds(50));
            if (rb_.closedAndEmpty()) break;
        }
        got &= ~size_t(1);
        buf_.resize(old + got);
        return int64_t(got / 2);
    }
    bool finished() { return rb_.closedAndEmpty(); }
    void trim(int64_t keep) {
        if (keep <= base_) return;
        const int64_t drop = std::min<int64_t>(keep - base_, int64_t(buf_.size() / 2));
        buf_.erase(buf_.begin(), buf_.begin() + size_t(2 * drop));
        base_ += drop;
    }
    int64_t begin() const { return base_; }
    int64_t end() const { return base_ + int64_t(buf_.size() / 2); }
    bool get(int64_t first, int n, const int8_t*& iq) const override {
        if (first < base_ || first + n > end()) return false;
        iq = buf_.data() + size_t(2 * (first - base_));
        return true;
    }
private:
    RingBuffer& rb_;
    std::vector<int8_t> buf_;
    int64_t base_;
};

}  // namespace navic
