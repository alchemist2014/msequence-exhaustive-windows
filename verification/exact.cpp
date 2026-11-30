// Exhaustive window ranges for the polynomial-basis degree statistic of arXiv:2611.15635.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using Integer = std::int64_t;

struct Peak {
    int length, min_offset, max_offset;
    Integer min_scaled, max_scaled;
};

void enumerate(int k, int polynomial) {
    const int period = (1 << k) - 1;
    std::vector<int> degree(2 * period);
    std::vector<bool> seen(period + 1);
    int state = 1;
    for (int i = 0; i < period; ++i) {
        if (!state || seen[state]) throw std::runtime_error("short orbit");
        seen[state] = true;
        degree[i] = degree[i + period] = std::bit_width(unsigned(state)) - 1;
        state <<= 1;
        if (state > period) state ^= polynomial;
    }
    if (state != 1) throw std::runtime_error("orbit did not close");
    std::vector<int> initial(k);
    std::vector<Integer> residual(k);
    Integer best = -1;
    std::vector<Peak> peaks;
    for (int length = 1; length <= period / 2; ++length) {
        ++initial[degree[length - 1]];
        Integer value = 0; // period times the sum of absolute deviations
        for (int j = 0; j < k; ++j) {
            residual[j] = Integer(period) * initial[j] - (Integer(length) << j);
            value += std::abs(residual[j]);
        }
        Peak p{length, 0, 0, value, value};
        for (int start = 1; start < period; ++start) {
            const int out = degree[start - 1], in = degree[start + length - 1];
            if (out == in) continue;
            value -= std::abs(residual[out]) + std::abs(residual[in]);
            residual[out] -= period;
            residual[in] += period;
            value += std::abs(residual[out]) + std::abs(residual[in]);
            if (value < p.min_scaled) { p.min_scaled = value; p.min_offset = start; }
            if (value > p.max_scaled) { p.max_scaled = value; p.max_offset = start; }
        }
        Integer spread = p.max_scaled - p.min_scaled;
        if (spread > best) {
            best = spread;
            peaks.clear();
        }
        if (spread == best) peaks.push_back(p);
    }
    for (const Peak& p : peaks)
        std::cout << k << ',' << polynomial << ',' << period << ',' << p.length
                  << ',' << p.min_offset << ',' << p.max_offset << ','
                  << p.min_scaled << ',' << p.max_scaled << ',' << best << '\n';
}

int main() {
    // Literal bit masks from full_rho_profiles_all.py, commit bd3d193.
    std::cout << "k,polynomial,period,folded_length,min_offset,max_offset,min_2MD,max_2MD,range_2MD\n";
    for (auto [k, polynomial] : std::vector<std::pair<int,int>>{
        {12, 0x1053}, {13, 0x201b}, {14, 0x402b}, {15, 0x8003}, {16, 0x1002d}})
        enumerate(k, polynomial);
}
