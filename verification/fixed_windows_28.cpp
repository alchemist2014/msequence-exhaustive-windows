// Check a fixed cyclic window length at all offsets without storing the period.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

void verify(unsigned degree, unsigned polynomial, unsigned length) {
    const unsigned period = (1U << degree) - 1;
    const auto advance = [=](unsigned state) {
        const unsigned shifted = state << 1;
        return shifted > period ? shifted ^ polynomial : shifted;
    };
    const auto bucket = [](unsigned state) { return std::bit_width(state) - 1; };
    std::array<std::int64_t, 28> residual{};
    for (unsigned j = 0; j < degree; ++j)
        residual[j] = -(std::int64_t(length) << j);
    unsigned start = 1, end = 1;
    for (unsigned i = 0; i < length; ++i) {
        residual[bucket(end)] += period;
        end = advance(end);
    }
    std::int64_t sum = 0;
    for (auto value : residual) sum += std::abs(value);
    auto low = sum, high = sum;
    unsigned low_at = 0, high_at = 0;
    for (unsigned offset = 1; offset < period; ++offset) {
        const unsigned leaving = bucket(start), entering = bucket(end);
        if (leaving != entering) {
            const auto old = std::abs(residual[leaving]) + std::abs(residual[entering]);
            residual[leaving] -= period;
            residual[entering] += period;
            sum += std::abs(residual[leaving]) + std::abs(residual[entering]) - old;
        }
        if (sum < low) { low = sum; low_at = offset; }
        if (sum > high) { high = sum; high_at = offset; }
        start = advance(start);
        end = advance(end);
        if (start == 1 || start == 0) throw std::runtime_error("short register orbit");
    }
    if (advance(start) != 1) throw std::runtime_error("register did not return to one");
    std::cout << degree << ',' << period << ',' << length << ',' << low_at << ','
              << high_at << ',' << low << ',' << high << ',' << high-low << '\n';
}
int main() {
    std::cout << "degree,period,length,min_offset,max_offset,min_2MD,max_2MD,range_2MD\n";
    verify(12, 0x1053, 1);
    verify(28, (1U<<28) | 9U, 21537109);
    verify(28, (1U<<28) | 9U, 246898346);
}
