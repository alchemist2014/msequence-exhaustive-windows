# Exact maximizing windows for degree discrepancy in five binary registers

Jamar Johnson · November 30, 2026 · Version 1.0.0

Question 4 of Joonas Pääkkönen's *An Empirical Square-Root Law for the Degree Discrepancy of Binary m-Sequences* asks for an exhaustive check of the window length, naming degrees 12 and 14. For the author's five consecutive registers from degree 12 through 16, each has exactly two maximizing lengths. The table gives both. At degree 15 the exhaustive normalized peak exceeds one, and the grid's folded maximizing location moves from 0.350 to 0.082.

| Degree | Period M | Maximizing lengths | Shorter length / M | Maximum Δ | Maximum Δ / √(M+1) |
|---:|---:|---:|---:|---:|---:|
|12|4095|739, 3356|0.180464|151997/4095|0.579964|
|13|8191|3193, 4998|0.389818|500188/8191|0.674685|
|14|16383|7617, 8766|0.464933|1568280/16383|0.747860|
|15|32767|2687, 30080|0.082003|6154944/32767|1.037678|
|16|65535|11668, 53867|0.178042|13555777/65535|0.808000|

The author's folded locations at degrees 12, 14 and 16 were about 0.20, 0.50 and 0.14. The short-window maximum at degree 16 survives the exhaustive check. Degree 14 stays close to the midpoint. The asymptotic square-root law and the proposed limit superior remain open. The analysis here uses the author's chosen polynomial at each degree. Changing that polynomial gives a different experiment. [Paper, Sections 3, 6 and 9](https://arxiv.org/abs/2611.15635) · [Register implementation and polynomial masks at commit bd3d193](https://github.com/fv2fm2z7rk-droid/An-Empirical-Square-Root-Law-for-the-Degree-Discrepancy-of-Binary-m-Sequences/blob/bd3d1938a330eb40be39957628c0baaac0c42faa/full_rho_profiles_all.py)

## Proof by exhaustive computation

Start at the field element 1 and successively multiply by x modulo the specified binary polynomial. Both programs check that the register returns to 1 after visiting all M nonzero states. The degree of a state is the position of its highest set bit, starting from zero. Thus class j contains exactly 2^j states.

For each starting offset t and length r, write c_j for the number of states of degree j in the cyclic window. The integer sum of |M c_j − r 2^j| is exactly 2M times the paper's total-variation discrepancy D(t,r). At a fixed length, subtract the minimum from the maximum over all M offsets to obtain 2M Δ(r). Sliding the window changes just the outgoing and incoming classes. Complementary windows have opposite centered counts, so r and M−r have the same range. Length M has range zero. The first program checks every offset for every length 1 through (M−1)/2, retaining ties and a pair of witness offsets. [Enumerator](verification/exact.cpp) · [Integer results and offsets](verification/peaks.csv)

At degree 15 there is also a short certificate for the crossing of one. Take length 2687. At zero-based offsets 0 and 2607 the scaled discrepancies 2M D are 12529888 and 220000, respectively. Half the difference divided by M is 6154944/32767. Squaring positive integers gives 6154944² > 32768 · 32767². These two windows suffice for the strict lower bound.

The independent program takes differences of prefix counts and sums positive parts to obtain M D. Adding one state changes the centered count vector by e_j−q, whose total-variation norm is 1−q_j ≤ 1−1/M. Hence M Δ is 2(M−1)-Lipschitz as a function of r. The verifier uses this bound to exclude intervals that cannot tie the current best. Its peaks and ties agree for all five registers. Both computations use exact integer comparisons. This is a computer-assisted proof of the finite cases without a Lean formalization. [Independent verifier](verification/verify.cpp)

From the project root, compile each source with a C++20 compiler, retaining assertions. Run the enumerator without arguments and the verifier with arguments 12 13 14 15 16. The enumerator outputs the exact CSV above. The verifier reports M Δ and all folded maximizing lengths.

The author's grid data and exact problem definition supplied the inputs. The author directed the project. OpenAI Codex produced the exhaustive enumeration and manuscript. A separate Codex agent wrote the prefix-count verifier. The degree-15 witness also rules out the uniform choice of upper constant one discussed after Conjecture 1 in the source paper. A single finite degree leaves its asymptotic assertion open.

## Reproduction

From the repository root, run the following commands.

    c++ -std=c++20 -O3 verification/exact.cpp -o /tmp/register-exact
    /tmp/register-exact | diff - verification/peaks.csv
    c++ -std=c++20 -O3 verification/verify.cpp -o /tmp/register-verify
    /tmp/register-verify 12 13 14 15 16

The manuscript, verification programs and data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Degree 28 follow-up, December 1, 2026

On November 30, @555tery reported that the global maximum for the degree-28 register is 2683148454825/268435455, attained exactly at lengths 21537109 and 246898346. The contributor described a branch-and-bound proof and a separate exact check of the two lengths. [Original report](https://github.com/lefttosolve2/open-math-agents/pull/155507#issuecomment-7289161654)

We independently swept all 268435455 cyclic starting positions at each reported length. In both sweeps the minimum of 2M D was 272070771836 and the maximum was 5638367681486. Subtracting and dividing by 2M gives precisely the reported fraction. Complementary windows have opposite centered counts, which explains why the two spreads agree. A fresh replay of @555tery’s global certificate has now confirmed the full tie set. The contributor also submitted a candidate asymptotic result for the uniform-over-polynomials interpretation. We documented a direct reduction for its required twisted moments. Full mathematical review remains open. [Certificate replay and mathematical review](verification/register-review.md)

Build the fixed-length verifier with a C++20 compiler and run it without arguments. It streams the register from two offsets, checks that its first return to state 1 occurs at the full period, and prints the offsets attaining the extremes. The first row is a degree-12 one-step sanity check. [Verifier](verification/fixed_windows_28.cpp) · [Exact output](verification/fixed_windows_28.csv)
