// sample_source.hpp - read access to the sample stream by absolute sample index (as in l5_rx).
#pragma once
#include "common.hpp"

namespace navic {

struct SampleSource {
    virtual ~SampleSource() = default;
    virtual bool get(int64_t first, int n, const int8_t*& iq) const = 0;   // pointer to 2n int8 values
};

}  // namespace navic
