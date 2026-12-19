// Extract an ordered subset of MSB-first columns. Plan once per conditioning set.
#pragma once
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <immintrin.h>
#include <stdexcept>
#include <vector>

class ColumnPlan {
    struct Word {
        uint64_t mask = 0;
        unsigned count = 0;
    };
    std::vector<Word> words;
    unsigned bytes, columns;
public:
    ColumnPlan(const unsigned *ids, unsigned n, unsigned row_bytes) :
        words((row_bytes+7)/8), bytes(row_bytes), columns(n) {
        for (unsigned i = 0; i < n; ++i) {
            unsigned k = ids[i];
            if (k/8 >= row_bytes || (i && k <= ids[i-1]))
                throw std::invalid_argument("reference columns must be ordered and unique");
            words[k/64].mask |= uint64_t(1) << (63 - (k & 63));
            ++words[k/64].count;
        }
    }

    // Byteswap for scan order. PEXT preserves the order of included bits.
    // The accumulator holds at most 63 pending bits and one new 64-bit word.
    __attribute__((target("bmi2")))
    void extract(const unsigned char *src, unsigned char *dst) const {
        unsigned __int128 pending = 0;
        unsigned held = 0, off = 0;
        for (unsigned w = 0; w < words.size(); ++w) {
            const auto &plan = words[w];
            uint64_t raw = 0;
            std::memcpy(&raw, src+w*8, std::min(8u, bytes-w*8));
            auto value = _pext_u64(__builtin_bswap64(raw), plan.mask);
            pending = (pending << plan.count) | value;
            held += plan.count;
            if (held >= 64) {
                held -= 64;
                uint64_t result = __builtin_bswap64(uint64_t(pending >> held));
                std::memcpy(dst+off, &result, 8);
                off += 8;
            }
        }
        for (; held >= 8; held -= 8) dst[off++] = uint8_t(pending >> (held-8));
        if (held) {
            const int shift = 8-held;
            dst[off] = (dst[off] & ((1u<<shift)-1)) | uint8_t(pending << shift);
        }
    }
    unsigned width() const { return (columns+7)/8; }
};
