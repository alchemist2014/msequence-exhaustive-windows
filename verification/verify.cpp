// Recompute the complete set of folded maximizing lengths in Question 4.
// Compile with c++ -std=c++20 -O3 verify.cpp -o verify
// Run with ./verify 12 13 14 15 16 (assertions must remain enabled).
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <queue>
#include <tuple>
#include <vector>

#ifdef NDEBUG
#error This checker requires assertions.
#endif

using Integer = std::int64_t;
using std::vector;

// The source repository supplies these binary polynomial coefficients.
constexpr unsigned polynomial[] = {0x1053, 0x201b, 0x402b, 0x8003, 0x1002d};

vector<int> degree_cycle(int k) {
    const int period = (1 << k) - 1;
    vector<bool> seen(period + 1);
    vector<int> degree;
    unsigned state = 1;
    while (!seen[state]) {
        assert(state != 0);
        seen[state] = true;
        degree.push_back(std::bit_width(state) - 1);
        state <<= 1;
        if (state > unsigned(period)) state ^= polynomial[k-12];
    }
    assert(state == 1 && degree.size() == std::size_t(period));
    return degree;
}

void verify(int k) {
    assert(k >= 12 && k <= 16);
    const auto degree = degree_cycle(k);
    const int m = degree.size();

    // prefix[j][v] - prefix[j][u] is M times the centered count of class j
    // between u (included) and v (excluded) on the doubled orbit.
    vector<vector<int>> prefix(k);
    Integer max_abs_sum = 0;
    for (int j = 0; j < k; ++j) {
        auto& p = prefix[j];
        p.resize(2*m + 1);
        Integer centered_count = 0;
        for (int t = 0; t < 2*m; ++t) {
            centered_count += m*(degree[t%m] == j) - (1 << j);
            assert(std::abs(centered_count) < INT32_MAX/2);
            p[t+1] = int(centered_count);
        }
        assert(p[m] == 0 && p.back() == 0);
        const auto [lo, hi] = std::minmax_element(p.begin(), p.end());
        max_abs_sum += Integer(*hi) - *lo;
    }
    // Every window's integer score fits a signed 32-bit accumulator.
    assert(max_abs_sum < INT32_MAX);

    vector<int> scores(m), cache(m/2 + 1, -1);
    unsigned evaluated = 0;
    auto evaluate = [&](int length) {
        if (cache[length] >= 0) return cache[length];
        ++evaluated;
        std::fill(scores.begin(), scores.end(), 0);
        for (const auto& p : prefix) {
            for (int t = 0; t < m; ++t) {
                // The centered counts sum to zero, so their positive parts
                // sum to one half their L1 norm.
                scores[t] += std::max(0, p[t+length] - p[t]);
            }
        }
        const auto [lo, hi] = std::minmax_element(scores.begin(), scores.end());
        return cache[length] = *hi - *lo;
    };

    int best = 0;
    // Appending a symbol of class j changes a centered count vector by
    // e_j-q. Its TV norm is 1-q_j <= 1-1/M. Hence both best and worst
    // offset scores are (M-1)-Lipschitz after scaling by M, and their
    // difference f(length) = M*Delta(length) is 2(M-1)-Lipschitz.
    const Integer lipschitz = 2*(m-1);
    using Interval = std::tuple<Integer, int, int>;
    std::priority_queue<Interval> candidates;
    auto consider = [&](int a, int b) {
        const int left = evaluate(a), right = evaluate(b);
        best = std::max({best, left, right});
        // For all a <= r <= b sum the two endpoint upper bounds on f(r).
        // Integer division floors the result. Retain equality to catch ties.
        const Integer upper = (Integer(left) + right + lipschitz*(b-a))/2;
        if (upper >= best && b > a+1) candidates.emplace(upper, a, b);
    };
    // Complementary windows have opposite centered counts, hence equal TV.
    consider(0, m/2);
    while (!candidates.empty()) {
        const auto [upper, a, b] = candidates.top();
        candidates.pop();
        if (upper < best) break;
        const int mid = (a+b)/2;
        consider(a, mid);
        consider(mid, b);
    }
    std::cout << "k=" << k << " period=" << m << " numerator=" << best
              << " denominator=" << m << " evaluated=" << evaluated
              << " folded maximizing lengths";
    for (int r = 1; r <= m/2; ++r) {
        if (cache[r] == best) std::cout << " " << r;
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    assert(argc >= 2);
    for (int index = 1; index < argc; ++index) verify(std::stoi(argv[index]));
}
