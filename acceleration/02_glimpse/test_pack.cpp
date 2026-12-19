// Check the selected-column extractor across byte and word boundaries.
#include "pack.hpp"
#include <algorithm>
#include <iostream>
#include <random>

int main() {
    if (!__builtin_cpu_supports("bmi2")) return 77;
    std::mt19937 random(1337);
    unsigned cases = 0;
    for (unsigned n : {1u, 2u, 7u, 8u, 9u, 16u, 17u, 63u, 64u, 625u, 626u}) {
        for (int t = 0; t < 160; ++t) {
            std::vector<unsigned char> source(n);
            for (auto &x : source) x = random();
            std::vector<unsigned> cols;
            for (unsigned i = 0; i < n * 8; ++i) {
                if (t == 0 || (t == 1 && i % 64 == 63) ||
                    (t > 1 && (random() % 160 < unsigned(t)))) cols.push_back(i);
            }
            ColumnPlan plan(cols.data(), cols.size(), n);
            std::vector<unsigned char> packed(plan.width()+1, 0xA5);
            auto expected = packed;
            for (unsigned i = 0; i < cols.size(); ++i) {
                unsigned k = cols[i];
                auto mask = 128 >> (i%8);
                if (source[k/8] & (128 >> (k%8))) expected[i/8] |= mask;
                else expected[i/8] &= ~mask;
            }
            plan.extract(source.data(), packed.data());
            if (packed != expected) return 1;
            ++cases;
        }
    }
    for (std::vector<unsigned> cols : {std::vector<unsigned>{1,1}, {7,5}, {8}}) {
        try {
            ColumnPlan invalid(cols.data(), cols.size(), 1);
            return 2;
        } catch (const std::invalid_argument &) {
            ++cases;
        }
    }
    std::cout << cases << " selected-column checks passed\n";
}
