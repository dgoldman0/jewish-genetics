// Write the reference or query operands directly into two mapped HRX buffers.
// The caller checks the row and column indices. The lengths include zero padding.
#include <cstdint>
#include <cstring>

extern "C" void pack_rows(const uint8_t *g, const int64_t *people, const int32_t *sites,
                          int stride, int rows, int width, int padded_rows, int padded_width,
                          int8_t *__restrict mask, int8_t *__restrict code) {
    for (int i = 0; i < rows; ++i) {
        const uint8_t *x = g + people[i] * stride;
        for (int j = 0; j < width; ++j) {
            const int genotype = x[sites[j]];
            const int seen = genotype != 3;
            mask[j] = seen;
            code[j] = (genotype - 1) * seen;
        }
        std::memset(mask + width, 0, padded_width - width);
        std::memset(code + width, 0, padded_width - width);
        mask += padded_width;
        code += padded_width;
    }
    std::memset(mask, 0, (padded_rows - rows) * padded_width);
    std::memset(code, 0, (padded_rows - rows) * padded_width);
}
