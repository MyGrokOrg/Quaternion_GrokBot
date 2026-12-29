# Changelog

Accuracy figures are worst-case errors against mpmath on random exact inputs (300 points per region unless noted), double / x87 long double.

## CI: no from-source Homebrew packages on Intel macOS runners

* **Change.** Homebrew dropped bottles for Intel macOS x86_64 (Tier 3 since September 2026). In [CI run 51254144133](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/51254144133), `brew install llvm` built LLVM from source for about 5 hours and then failed, and 9 other macOS jobs were cancelled. The Intel macOS jobs that install Homebrew LLVM or GCC are removed; the x86_64 bit-identity jobs (`macos-15-intel` and `macos-26-intel`) now run Apple Clang only. Apple Clang coverage on both Intel runners and all Homebrew arm64 jobs remain.
* **Other workflows and timeouts.** The benchmark workflow does not install Homebrew GCC on Intel macOS, and the manual libm check uses only preinstalled MPFR on Intel macOS, otherwise skipping the MPFR shim. All macOS jobs in `ci.yml` and the benchmark workflow's Unix matrix have a 45-minute timeout; the libm check jobs keep their existing timeouts.

## `expint_e1` crossover parabola tightened: fixes `#18` (`expint_n` near `|z| ≈ 2`)

* **Root cause & fix (`include/quaternion/special_functions.hpp`).** `detail::sf::expint_e1` switched from the power series to Legendre's continued fraction at `r <= 2 || r + Re z <= 4` (`r <= 2` was redundant with `r + Re z <= 4`). Just inside that parabola, the power series suffers `exp(r + Re z) ≈ 55×` cancellation, exceeding the 64 ε fuzz bound in two nightly runs (`n = 250`): Nightly #78 (run `48407872505`, 2026-12-09, `clang-19-haswell`, seed `2079703029`, `double` at `z = 1.9829040718485402 + 0.3222702703707994i`, **86 ε**) and Nightly #70 (run `46495619090`, 2026-11-30, `gcc-14-haswell`, seed `2368611245`, `long double` at `z = 1.6575670102451647 + 1.3929178450219613i`, **76.8 ε**). Tightened the crossover to `r + z.real() <= T(2.5)`, capping series cancellation at `exp(2.5) ≈ 12.2` while keeping `|z| <= 1.25` and the negative real axis in the power series.
* **Boundary & fuzz accuracy (local clang 22.1.8, `-O2 -DNDEBUG`).** Along `r + Re z = 2.5` (`Im z ∈ [0, 16]`): series worst **8.2 ε** (`double`) / **10.3 ε** (`long double`); continued fraction worst **19.7 ε** (≤ 77 steps, `double`) / **41.0 ε** (≤ 115 steps, `long double`). Near the negative real axis (`Re z ∈ [-50, -1]`, both sides of `r + Re z = 2.5`): worst **9.9 ε** (≤ 69 CF steps, `double`) / **13.2 ε** (≤ 98 CF steps, `long double`). On `fuzz/fuzz.py --only expint,expint_n --n 2000 --seed 1`: `double expint_n` **54.2 → 23.8 ε**, `long double expint_n` **68.1 (fail) → 30.8 ε**, `double expint` **22.9 → 15.9 ε**, `long double expint` **23.5 → 26.8 ε** (1 failure → 0).
* **Tests.** Added `expint_e1_crossover` in `tests/test_special2.cpp` covering both `#18` failing points and two points straddling `r + Re z = 2.5` near the negative real axis (`-2 + 3.25i`, `-2 + 4.25i`) within 32 ε: `double` worst **86.2 → 16.4 ε**, `long double` worst **76.6 → 12.2 ε** (`test_special2`: 5,487 checks, 2 failures → 0). `test_bitident` unchanged (90/90).

## `log_dd` with one `exp_dd` instead of two: `riemann_zeta` 1.2–1.9× faster, same bits

* **Change.** `detail::sf::log_dd` (the double-length logarithm behind `riemann_zeta`'s Euler–Maclaurin sum, `lgamma_dd` and `clog_dd`) started from `y = log(x.hi)` and took two Newton steps `y += x·exp(−y) − 1`, one `exp_dd` each. The second step only supplies the −u²/2 term, so it is now `log x = y0 + u − u²/2` with `u = x·exp_dd(−y0) − 1` (|u| ≈ ε, the u³ term is below the double-length rounding). One `exp_dd` instead of two. In `riemann_zeta` only primes call `log_dd`, but at |Im s| = 10³ that is still about 85 % of the time (about 5 800 cycles per prime) and about 50 % at 10⁶ (rdtsc, double).
* **Before / after, local figures, not CI** (one run of each build on the same machine, mean of 200, 20, 4 and 2 calls for t ≤ 10³, 10⁴, 10⁵, 10⁶ (half as many in long double), `riemann_zeta(2 + t i)`; clang 22.1.8 from Zig 0.17.0, `-O2 -DNDEBUG`, generic x86-64 without FMA; Intel Xeon 2.4 GHz, a shared box, so ±10 % noise is possible). Double, µs: t = 10: 28 → 16; 10²: 48 → 26; 10³: 192 → 103; 10⁴: 1 345 → 767; 10⁵: 10 569 → 6 194; 10⁶: 123 888 → 91 029. x87 long double, µs: 66 → 44; 129 → 95; 508 → 378; 3 741 → 2 920; 32 660 → 26 385; 300 913 → 250 380. `riemann_zeta(−1.5 + t i)` in double, µs: 122 → 79; 142 → 92; 290 → 175; 1 492 → 843; 10 996 → 6 385; 125 309 → 88 859. That is 1.36–1.85× in double and 1.2–1.5× in long double; the gain falls as t grows because the sum itself (one `exp_split` per term, 135 cycles at small t and 411 at 10⁶ from cache misses on the 4.8 MB log table; about 1 400 cycles per term in long double) takes over. About 0.06–0.09 µs per unit of |Im s| in double now (README: it was 0.1).
* **Accuracy and bits.** Worst error against mpmath over the 18 points (Re s = 2, ½, −3/2 × t = 10…10⁶) is 2.2 ε in double and 4.2 ε in x87 long double, before and after. `log_dd` itself differs in the low bits of `lo` for about 42 % of 700 000 random inputs; on the inputs checked against mpmath the old and new errors are the same size (about 10⁻³² relative), and the larger differences sit where both versions share `exp_dd`'s limits (x near 1, where the absolute error of `exp_dd` is large relative to ln x, and x above 10³⁰⁰, where e^−y underflows in `lo`); on the new test's 14 inputs the new one is within 0.4 ε² in double and 0.7 ε² in long double, but all 36 `riemann_zeta` results (18 points × double and long double, through the quaternion overload) are bit-identical to those of 637a6e5; the new test `riemann_zeta_em_bits` stores them (bit-for-bit with `-DQUATERNION_TEST_EXACT_ZETA_BITS` on the machine that made them, checked locally; CI compares within 16 ε, because the last bits of sin, cos, exp and the C++ library's complex exp differ between libms and libraries, and the libc++ jobs on Ubuntu 24.04 differ from the stored bits) and `log_dd_one_exp_accuracy` keeps `log_dd` within 16 ε² of ln x. `test_bitident` is unchanged with and without `QUATERNION_X87_LIBM` (the x87 build uses its own `log_dd` in `detail/x87_libm.hpp`).
* **Not done here.** A Riemann–Siegel branch for large |Im s|, which would be O(√|Im s|) instead of O(|Im s|), is queued separately.

## MinGW-w64 quaternion division: exact power-of-two scaling instead of mingw-w64's `scalbn` (MinGW-w64 only)

* **Cause.** `detail::div_annexg` makes one `logb` and eight `scalbn` calls per division. mingw-w64's x86_64 `scalbn` is x87 code (`fildl`, `fldl`, `fscale`, two stores; `mingw-w64-crt/math/x86/scalbn.S`): 9.5 ns per call (10.6 in a dependent chain) on an AMD EPYC 7763 runner (EPYC 9V74: 8.6 and 10.0), against 2.1–2.6 ns for the replacement; `logb` is 2.3–2.9 ns. glibc's `scalbn` is 4.4 ns on a local Xeon.
* **Fix.** `detail::scalbn_run`, used by `c_scalbn` at run time when the new macro `QUATERNION_FAST_SCALBN` is 1: for `float` and `double`, when x and the result are normal and 2^n is a normal number, one multiplication by 2^n built from its exponent bits (exact, so the same bits as `std::scalbn`); everything else (zeros, subnormals, infinities, NaNs, overflow, |n| beyond the normal powers) still goes to `std::scalbn`. The function is not inlined. `long double` keeps its library call, and Apple x86_64 its exact helper.
* **Default: on with MinGW-w64 only.** With the macro on, the raw bit-identity jobs (they compare the NaN sign and payload against the pre-constexpr header) failed on the first two pull request runs: the compiler orders the operands of the commutative operations around the call differently, and the sign of some NaN results of division changed. GCC 14 inlined: 6 to 8 of the 45 raw hashes (0 with `noinline`); clang-cl, inlined and not inlined: double `complex` and `scalar_div_q`, and with `/arch:AVX2 -ffp-contract=off` `compound` (the canonical hashes and the golden hashes matched throughout). So the macro is off everywhere else and the code there is unchanged, as with `QUATERNION_X87_LIBM`; two new Linux jobs, `gcc-14 fast-scalbn` and `clang-19-libstdcxx fast-scalbn`, build and test everything with it forced on.
* **Before / after** (one job, both builds alternating, three rounds, median; MinGW-w64 GCC 16.2, `-O3 -DNDEBUG`, AMD EPYC 7763 64-core 2445 MHz; [run 40759197059](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40759197059), branch `diag/mingw-div` commit d0fabfc, the same function as landed): `core/div/double` 71.7 → 33.3 ns, `core/scalar_div/double` 77.0 → 33.2, `core/div/float` 76.8 → 31.1, `core/scalar_div/float` 77.1 → 32.5 ns (long double 229–237 ns, unchanged). With the function inlined (AMD EPYC 9V74, [run 40755960318](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40755960318), commit b1af03f): 83.6 → 29.9 ns, 84.2 → 29.3, 86.9 → 24.0, 86.4 → 25.5. Local Linux GCC 14, Xeon, macro forced on: `core/div/double` 41.6 → 18.7 ns. The 269.7 ns of run 38979985627 was not reproduced (that runner's CPU was not recorded).
* **Bits.** Unchanged: `test_bitident` passes with all golden hashes untouched, with and without `QUATERNION_X87_LIBM`, and with the macro on (GCC 14 and Clang 19), and with the macro off the code is unchanged (the raw hashes equal those of the pre-constexpr header on Linux, clang 22). With it on, the raw hashes of Clang 22 on Linux differ in 4 of 45 (`float`/`double` `complex` and `scalar_div_q`, NaN signs only; the canonical ones match), which is why the default is MinGW-w64 only. New regression test `scalbn_run_edges` in `test_annexg` (compiled when the macro is 1): `scalbn_run` against the exact constexpr `scalbn` and `std::scalbn`, bit for bit, for float, double and long double, over every n from −(2·max_exponent + digits + 8) to +that (every 37th for long double) on 16 edge operands and 60 random ones of both signs (zeros, denorm_min, min, max, infinities, NaN, subnormal and overflowing results), plus n at the largest and smallest normal powers of two and their neighbours. A mutant that lets n = −1023 through fails it (12 checks).

## Fixes for the nightly fuzz failures

Each fix has its own commit and regression test.

* **`asinl` next to ±1 on x86_64 macOS and MinGW-w64 (`QUATERNION_X87_LIBM`).** Apple's `asinl` is off by up to 4.14e3 ulp next to ±1 (`fuzz/libm_check_full.cpp`, seed 12, new range `asin@pm1`: x = ±(1 − d), d ∈ [2⁻⁴¹, 2⁻¹), 300 inputs; median 12.8 ulp, 221 of 300 off by more than 1 ulp; [run 40534324484](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40534324484)). New kernel `detail::lm::asin` for |x| > 1/2: atan2(|x|, √((1 − |x|)(1 + |x|))) with the product in double length; 4.14e3 → 0.468 ulp there (glibc 2.41 on a local Intel Xeon: 0.435), 0.712 → 0.685 on (−1, 1). `acosl` is accurate there (0.931) and stays Apple's. Fuzz in long double on `macos-15-intel`, 250 samples, the nightly seeds 892322074 and 3346008858: 1 and 3 failures before (all quaternion `asin` on the real axis next to ±1, worst 324 and 1.13e3 ε, bound 16; [run 40534297612](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40534297612), [run 40534310904](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40534310904)), 0 after (worst `asin` 1.76 and 1.65 ε, as on Linux; [run 40534324484](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40534324484), [run 40534337990](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/40534337990)). Regression test: `test_x87_libm` checks 492 mpmath references (the 10 inputs of the failing nightly runs, 480 random ones next to ±1 and in (1/2, 1), and ±1) at 1 ulp; with the kernel on (GCC 14 and Clang 19) 467 are correctly rounded and none is off by more than 1 ulp. The README's *Fine* entry `asinl` 0.71 only held away from ±1. `fuzz/libm_check_full.cpp` draws the new range after the old ones (their inputs are unchanged), and its kernel results are still the same bits on macOS and Linux (7,349 of them).
* **`hurwitz_zeta` in the critical strip with a just above an integer.** Hermite's integral was evaluated with Re a shifted into (lo − 1, lo], so a = 1.0076 became 0.0076, where the integrand peaks at about e^6.3 times its value at t = 0 and the integral cancels: 486 ε at s = 0.1640 + 4.6003i, a = 1.00763 (GCC 14, x86-64; clang-cl ARM64 gave 626 ε in the nightly [run 39261302232](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/39261302232), seed 1866713422; bound 295). Now a is shifted up by one more when that lowers the peak by more than it scales the terms a^−s (which for Re s < 0 grow with a; shifting always would cost up to 332 ε in `test_special2`'s hard-region table): 486 → 1.23 ε at that point. Fuzz with `--only hurwitz_zeta --n 1500`, seeds 1, 2 and 3, double and long double (local, GCC 14): the worst errors per seed are unchanged (double 212, 154, 697 ε; long double 333, 747, 2.76e3 ε; all at Re s < 0; the long double 2.76e3 ε of seed 3 exceeds its bound 1593 before and after); a local per-point comparison on the same regions changed 1 to 11 of 1,500 results per seed and left the worst error of each region (Re s < 0, 0 ≤ Re s < 1, Re s ≥ 1) unchanged. Regression test: the point in `test_special2`'s fuzz-regression table (bound 64 ε; before 486 ε in double and 276 ε in long double; the table's worst is now 4.39 and 10.4 ε).
* **Fuzz error measure for `hurwitz_zeta` next to its zeros (`fuzz/fuzz.py`).** MSVC x64 failed s = 0.2255, a = 0.4152 (real axis) with 156 ε > 64 in [run 39261302232](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/39261302232) (seed 1123492188). ζ(s, a) = 0.00238 there is the difference of the leading terms of Hermite's formula, a^−s/2 and a^(1−s)/(s − 1), of size L = max(|a^−s|, |a^(1−s)/(s − 1)|) = 1.22, so an error of a few ε·L is the accuracy limit, not a kernel fault. For Re s ≥ 0 the scale is now max(|ζ|, L/16): it changes only where |ζ| < L/16 (near a zero) and stays |ζ| everywhere else, so no other bound is loosened (Re s < 0 keeps its largest-term rule). That point: 156 → 4.89 ε. Of the samples with Re s ≥ 0 in `--only hurwitz_zeta --n 1500` with seeds 1, 2 and 3, 0 of 825, 0 of 811 and 1 of 816 get the new scale. New `fuzz/fuzz_selftest.py`, run by the nightly Linux jobs before the fuzz: it checks that point (≤ 64 ε) and that the old kernel's 486 ε at s = 0.164 + 4.600i (|ζ| = 0.64 > L/16 = 0.062) still fails.
* **`cyl_neumann` gave an infinite vector part next to overflow.** Y_ν(−0.00118 + 9.8·10⁻⁶ i) with ν = 66.08 is −1.07·10³⁰⁴ − 3.21·10³⁰³ i, but the vector part came out −∞ (nightly [run 39596294670](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/39596294670), GCC 14 `-march=haswell`, seed 1825170956: ∞ ε). The kernel (`bessel_jyh`) is finite there; the overflow was in the lift from the complex result to the quaternion axis (`detail::sf::lift`), which formed Im f / |v| = −3.3·10³⁰⁸ before multiplying by the unit-vector components. When that quotient is not finite and Im f is, the lift now forms (x / |v|) · Im f instead; nothing else takes the new path, so all other results keep their bits (`test_bitident` and every golden hash unchanged). That point: ∞ → 8.37 ε (relative to |Y|, local GCC 14 x86-64). Regression test `neumann_tiny_vector_part_near_overflow` in `test_special2` (i axis and an oblique axis, 10⁻¹² against mpmath; it fails 3 checks without the fix).
* **Fuzz error measure for `airy_bi` next to its complex zeros (`fuzz/fuzz.py`).** Apple Clang arm64 failed `airy_bi(5.4274 + 9.6021i)` with 210 ε > 128 ([run 39122864880](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/39122864880), seed 2852262293, n = 250; the library is unchanged, see below). The point is 0.0209 from the Bi zero 5.41394 + 9.58610i, where Bi (|Bi| = 0.0304) is the difference of terms of the size of Ai (|Ai| = 0.216) and the condition number |z Bi′/Bi| is 526, so an error of a few ε·|Ai| is the accuracy limit. For Re z ≥ 0 the scale is now |Ai| where |Bi| < |Ai|/4 and stays |Bi| everywhere else (Re z < 0 keeps max(|Ai|, |Bi|)): that point 210 → 29.5 ε (bound 128), a result 300 ε·|Ai| off there still fails (2135 ε → 300 ε), and a 1e−13 relative error at z = 3 + 2i still fails (450 ε). Samples that get the new scale in `--only airy_bi --n 1500`, seeds 1, 2 and 3: 0 of 781, 0 of 724 and 0 of 767 with Re z ≥ 0 (the zone is thin; the nightly hit it once in 250). The library, its contraction and the bit-identity hashes are not touched: on this Linux GCC 14 build `--only airy_bi --n 250 --seed 2852262293` gives 49.1 ε (double) and 27.3 ε (long double) before and after. `fuzz/fuzz_selftest.py` checks the three points above (the first fails with the old measure).
* **`log` and `sqrt` with a subnormal vector part returned ∞.** `log(−1 + 1e−310 i)` gave π·i as +∞·i, and `sqrt(−1 + 3e−311 i + 4e−311 j)` gave (∞, ∞, 0) instead of (0.6, 0.8, 0) (the lift `detail::along` formed f = v / |v| with |v| subnormal, which overflows, before multiplying by the unit-vector components). Found while fixing the `cyl_neumann` overflow above (the same quotient in the special-function lift). When v / |v| is not finite but v is, `along` now forms (x / |v|)·v, with |x / |v|| ≤ 1; nothing else takes the new path, so all other results keep their bits (`test_bitident`, 90 checks, passes with and without `QUATERNION_X87_LIBM`; golden hashes unchanged). Before → after (GCC 14, x86-64, float / double / long double alike, |v| = 5·min/256 for the second input, 3 and 4 in units of min/256): `log(−1 + t i)` (0, ∞, 0, 0) → (0, 3.14159, 0, 0); `log(−1 + 3t i + 4t j)` (0, ∞, ∞, 0) → (0, 1.88496, 2.51327, 0) = π(0.6, 0.8); `sqrt` of the same (∞, ∞, 0) → (0.6, 0.8, 0). `acos(−2 + …)` was already correct (π, −0.790175, −1.05357 = −acosh 2·(0.6, 0.8)) and is only a guard in the test. Regression test `subnormal_vector_part` in `test_math` (i axis and the axis (0.6, 0.8, 0), 8 ε against mpmath values): 12 failed checks before, 0 after.
* **Fuzz points logged with the seed (`fuzz/fuzz.py --points`, `--replay`).** A failure line gave p1 and z but not p2 or the axis, so a failing point could only be rerun with the whole seed (the `cyl_neumann` failure above: axis not in the log). Failure lines now end with the exact evaluator input, and `--points FILE` writes every sample (type, function, hex inputs, axis, region, evaluator output, status, error, bound) under a header with the seed; the nightly jobs and the long double fuzz of *libm-check* upload it next to the report. `--replay FILE` reruns the samples of a points file. Locally (GCC 14): seed 1825170956, `--n 250`, double and long double: the report is unchanged, 19.6 s (20.0 s without `--points`), 19,501 lines, 2.9 MB (0.93 MB gzipped); replaying the file of seed 7, `--n 40` gives the same report and the same file. Replaying the nightly `cyl_neumann` point on the i axis: ∞ ε (FAIL) with the library at a86925f, 8.37 ε after the fix above.

## Special values of the special functions (Annex G-style)

Details are in the README section *Special functions: infinities, NaNs and signed zeros*.

* **Policy.** For a non-finite argument each component of the result is the limit of that component along the ray (real axis, horizontal, vertical, diagonal), NaN where it has none; a NaN gives NaN (zeros kept where the function is real on the real axis); on a branch cut the sign of the zero `i` component chooses the side; odd functions give ±0 at ±0; poles follow the real functions (`tgamma(±0) = ±∞`, `digamma(±0) = ∓∞`, …). Implemented as one layer (`detail::sf::lift_s` with a rule per function) around the existing kernels; finite inputs with a nonzero vector part take exactly the old path.
* **New test `test_sf_annexg`** (12 suites now): 144 functions/parameter sets, x, y ∈ {±0, ±½, ±1, ±1.5, ±2, ±∞, NaN}, six axes, float/double/long double; 157,710 checks. Before (header at 0ab188b, `riemann_zeta` left out because it crashed): 30,087 failed checks in float and 28,353 in double (the long double run did not finish in 25 minutes; the old kernels iterate long on infinite input). After: 0.
* **Fix: `riemann_zeta` crashed** on (1.5, ∞, 0, 0), (0, 0, −∞, 0) and (∞, ∞, 0, 0): `zeta_em` built a `std::vector` of ~9·10¹⁸ entries from an infinite term count (segfault at `-O1`, `std::length_error` in a `noexcept` function at `-O0`). 3 crashing inputs → 0; |s| ≥ 10¹⁵ now returns NaN in the kernel.
* **Fixes at finite points:** `erf(−0)`, `sinint(−0)`, `fresnel_s/c(−0)`, `cyl_bessel_j(1, −0)` gave +0 (now −0); `digamma(±0)` and `polygamma(m, ±0)`/(m, −n) gave NaN (now the pole values); `sph_neumann(2, −0)` gave −∞ (now +∞); `legendre(3, −0)` gave −0 (now +0); `cosint(−0)` gave −∞ + i0 (now −∞ + iπ).
* **Signed zero on cuts.** Before, a zero vector part on a branch cut always gave the value above the cut and +0 for the `j`/`k` parts. Now the sign of the `i` component chooses the side (e.g. `cyl_bessel_j(2.25, −801.75 − i0)` is the conjugate of the value at +i0; one `test_special2` reference changed accordingly), and `j`/`k` zeros follow the `lift_sv` rule.
* **Found by CI on the branch** (run 38984935591): MSVC (/arch:AVX2, ARM64) folded `y == 0 ? y : 0` to +0, so `sph_legendre(0, 0, ±∞ − i0)` and `lambert_w(0, ∞ − i0)` lost the −0 (18 failed checks; fixed with a `copysign` helper). The polynomial oracle of the test lost a small component beside a huge one at t = 2⁶⁰, with signs depending on the standard library (libc++, macOS: 220–392 failed checks in `assoc_legendre`); it now evaluates the recurrence exactly as a Laurent series in t. The number of checks depends on the platform (axes whose rounded |v| is not the table point are skipped): 155,118 where `long double` is `double`, 157,710 on x86-64 Linux, 161,166 on x86-64 macOS.
* **Unchanged:** every golden hash (the special functions are not hashed), all finite results with a nonzero vector part, all other tests.

## Wider macOS and Windows testing: sanitizers, GCC on macOS, MinGW-w64, benchmarks

Details are in the README section *Supported toolchains* and under *Benchmarks*.

* **CI.** New jobs (CI now has 55, 41 before): *sanitizers* (ASan + UBSan, Debug) with Apple Clang and Homebrew LLVM clang on macOS arm64 and x86_64 (4); *asan* with MSVC x64 Debug and Release, MSVC ARM64 Release and clang-cl x64 Release (4); *gcc* with Homebrew GCC 16.2 and libstdc++ on macOS arm64 and x86_64, Debug and Release (4); *mingw-w64 gcc* (MSYS2 UCRT64, GCC 16.2) Debug and Release (2). All 11 test suites pass in all of them: 55 of 55 jobs on the pull request at a38041c ([run 38979985620](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38979985620)) and on the push to main at 0ab188b ([run 38981651875](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38981651875)). The existing jobs and every existing golden hash are unchanged.
* **New workflow *Benchmarks (macOS, Windows, Linux)*** (`.github/workflows/bench.yml`): manual, weekly and on pull requests that change it or `bench/`; Linux GCC 14, macOS arm64 and x86_64 Apple Clang, macOS arm64 GCC, Windows x64 MSVC and clang-cl, Windows ARM64 MSVC, MinGW-w64 GCC. Indicative only; never fails on a timing.
* **Fix: `sin`/`cos` with a −0 real part under GCC on macOS** (no other build changes). Darwin's libm has no `sincos`, so GCC 16 turned `std::sin(x)` and `std::cos(x)` of the same `x` into one call of Apple's `cexp(i x)`, which returns +0 for `sin(-0)` (CI probe: signbit 0 for the pair, 1 for a lone `sin`). Before: `test_annexg` failed in GCC Release builds, 156 checks on x86_64 (92 float, 64 double) and 92 on arm64 (float), all Annex G `sin`/`cos` with real part −0. After: 0. `detail::lm::sin`/`cos` keep the two calls apart for GCC on Apple platforms.
* **`QUATERNION_X87_LIBM` on by default on MinGW-w64 x86_64.** mingw-w64's x87 long double functions are inaccurate like Apple's. Before (first MinGW run, [38976794529](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38976794529)): `test_special2` failed 16 long double checks (`riemann_zeta` 11, `tgamma` 3, `cyl_neumann` 1, `cyl_bessel_j` 1; worst `riemann_zeta` 5.76e3 ε). After: all pass; long double accuracy limits worst 257 ε (`cyl_bessel_j`), real axis vs mpmath worst 23.4 ε (`expint`), the same as GCC on macOS x86_64; the kernels' mpmath figures are those of Linux (e.g. `sin` 679 of 680 references correctly rounded, `lgamma` 640 of 640).
* **Fix: benchmark timing on Windows.** `bench/bench.cpp` counted calls in a `long`, 32 bits on Windows, and its limit `1L << 40` overflowed, so every case ran once (all MSVC, clang-cl and MinGW rows had `calls` 1, double `mul` 4200, 300 and 3400 ns; run 38978843263). After (run [38979985627](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38979985627)): double `mul` 11.5 (MSVC x64), 4.8 (clang-cl x64), 5.9 (MSVC ARM64), 6.8 ns (MinGW); Linux GCC 5.9 ns.
* **Fix (tests): undefined behaviour found by UBSan on macOS.** `test_special2` converted negative orders (−1.5) to `unsigned`; negative orders now map to 0 (only the integer-order functions use the value). GCC's UBSan on Linux does not check float-to-integer overflow.
* **Known gaps (recorded in the README).** MinGW-w64 GCC quaternion division took 269.7 ns per call in double, against 49.2 (MSVC x64), 51.4 (clang-cl x64) and 35.4 ns (MSVC ARM64) in the same benchmark run ([run 38979985627](https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38979985627), `core/div/double`); diagnosed and fixed later (see the section on MinGW-w64 division at the top). Not covered on Windows: UBSan, clang-cl ASan on ARM64, LLVM MinGW, MinGW on ARM64, and nightly fuzzing with MinGW.
* **Tests, platform entries.**
  * `QTEST_FP_CONTRACT` now also covers GCC on ARM64, which contracts by default: in GCC Release on macOS arm64, 30 of the 45 golden hashes differed (10 each for float, double and long double, which is double there; the commit message of ebd196d says 20 of 30, which is wrong).
  * MinGW-w64: new golden entries `long_double@mingw` for `abs` and `normalize` (mingw-w64's `hypotl` differs from a correctly rounded one in 33,548 of 200,000 inputs, 373 by more than 1 ulp, which is no longer a failure there); double uses the existing `double@ucrt` entries. `test_special` compares libstdc++'s complex inverse functions (from mingw-w64, off by up to 323 ε near 0) at 1e-12, as on macOS. `test_x87_libm` accepts mingw-w64's early overflow of `tgammal`/`lgammal` and checks the kernels' `tgamma(1755.5)`, `tgamma(-1760.5)` and `lgamma(±denorm_min)` against mpmath on every platform.
  * GCC on arm64 macOS: the 1.01e-3005 reference below the binary64 range is 0 where `LDBL_MAX_EXP` is 1024 (GCC rejected the literal with `-Werror=overflow`).
  * The example links `stdc++exp` with MinGW-w64 GCC (needed for `std::print`).

## CI on macOS 26 x86_64 (`macos-26-intel`) next to `macos-15-intel`

Details are in the README section *Supported toolchains* (*Intel runners and their dates*).

* **CI.** New jobs on `macos-26-intel` (macOS 26.6.1, x86_64, Apple Clang 21.0): *apple-clang x86_64 macos-26* Debug and Release, and *bit-identity (macos x86_64 macos-26)*. CI now has 41 jobs (38 before). `macos-15-intel` keeps all its jobs.
* **Decision and dates.** GitHub has announced `macos-15-intel` until August 2027, after which x86_64 macOS images end. `macos-26-intel` has been GA since 26 February 2026. It has no announced retirement date; the runner-images maintainers estimate deprecation in July 2028 and removal in November 2028 (actions/runner-images#13739). Both run until `macos-15-intel` is retired; its remaining x86_64 jobs (LLVM clang, nightly fuzz, *libm check*) then move to `macos-26-intel`.
* **Results** (run https://github.com/MyGrokOrg/Quaternion_GrokBot/actions/runs/38973938667): all 11 test suites pass in both new builds, including `test_x87_libm` with the kernels on (the default); the bit-identity job matches all 45 Linux golden hashes in its four builds (Apple Clang and LLVM clang 22.1, each plain and `-march=haswell -ffp-contract=off`), and the two builds of each compiler are identical. Apple's `hypot` differs from a correctly rounded one in the same counts as on macOS 15 (27,884 double, 33,178 long double, 370 float of 200,000).
* **Docs.** README and CHANGELOG no longer describe the x87 fix as planned or the 512× widening as current; the README's *What is not tested on macOS* no longer lists long double fuzzing on x86_64, which the nightly job covers.

## macOS x86_64 `long double`: the library's own kernels replace Apple's eight inaccurate functions (on by default there; every other platform unchanged)

Details are in the README sections *Configuration macros* and *Supported toolchains*. Errors in x87 ulps (2⁻⁶³ relative) against mpmath. This fixes the problem measured in the next section.

* **On macOS x86_64 by default.** `QUATERNION_X87_LIBM` defaults to 1 where `__APPLE__`, `__x86_64__` and `__LDBL_MANT_DIG__ == 64`, and to 0 everywhere else, where `quaternion/detail/x87_libm.hpp` is not included: those builds are bit-identical to before (the bit-identity jobs pass unchanged). `-DQUATERNION_X87_LIBM=0` restores Apple's functions. The kernels give the same bits on macOS (Apple Clang 17) and Linux (GCC 14): all 6,900 results of the checker below.
* **Before → after on `macos-15-intel`** (Apple Clang 17; Apple's functions = `-DQUATERNION_X87_LIBM=0`).
  * Long double fuzz (seed 20261015, 250 samples per function): **149 failures → 0** (GCC 14 on `ubuntu-24.04`: 0). Worst errors (GCC 14 in parentheses): `sin` 1.01e9 → 1.26 ε (1.43), `cos` 1.66e8 → 1.17 (1.17), `tan` 1.84e9 → 1.66 (1.66), `sinh` 133 → 1.97 (1.41), `cosh` 116 → 1.15 (1.15), `digamma` 69.4 → 3.06 (3.06), `exp` 7.37 → 0.93 (0.93), `tanh` 12.9 → 1.50 (1.76), `riemann_zeta` 24.4 → 4.09 (3.95), `tgamma_upper` 31.7 → 4.14 (4.14), `cyl_bessel_i` 174 → 10.2 (10.2), `cyl_neumann` 48.3 → 45.8 (46.4) ε. Correctly rounded MPFR replacements (`fuzz/mpfr_libm_shim.cpp`) give the same except `riemann_zeta` 3.63 and `cyl_neumann` 46.4. The nightly fuzz job's macOS x86_64 build now checks long double too (run at the same seed: 0 failures, double and long double).
  * `fuzz/libm_check_full` (seed 12, 300 inputs per function and range), Apple → kernels: `sinl` 137, 2.06e3, 3.05e17 → 0.472, 0.427, 0.451; `cosl` 1.94, 902, 8.35e19 → 0.454, 0.445, 0.446; `tanl` 137, 2.06e3, 8.31e18 → 0.500, 0.484, 0.469; `sinhl` 1.28, 17.4, 4.49e3 → 0.500, 0.455, 0.483; `expm1l` 0.87, 16.2 → 0.471, 0.442; `powl` 16.4, 36.6, 217 → 0.443, 0.490, 0.461; `tgammal` 27.1, 641, 141 → 0.450, 0.442, 0.488; `lgammal` 4.17, 1.33, 15.5 → 0.450, 0.473, 0.494. New `-DLIBM_CHECK_LM` mode calls the eight through `quat::detail::lm`.
  * `test_special2` accuracy limits: the 512× long double widening for macOS x86_64 is removed. With Apple's functions 16 checks fail at the Linux tolerances (`riemann_zeta` 5.76e3, `cyl_neumann` 79.5, `cyl_bessel_j` 38.4, `tgamma` 14.3 ε); with the kernels all pass, worst 257 ε (`cyl_bessel_j`, as on Linux with Clang 19 libc++).
  * Benchmarks (long double; indicative, shared runner): quaternion `sin` 292 → 431 ns, `cos` 292 → 440, `tan` 230 → 426, `sinh` 300 → 428, `cosh` 296 → 483, `tanh` 230 → 461, `exp` 242 → 337, `pow` 585 → 688; special functions mostly within ±10% (`comp_ellint_3` 0.83× to `zeta(1/2+i 1e2)` 1.39×). Compile time of `tests/test_special.cpp` at `-O2` (three runs): 7.11–7.79 s → 7.61–7.92 s.
* **Compile-time checks.** The header `#error`s unless x86_64 with GCC or Clang and a 64-bit `long double` significand, and `static_assert`s the x87 format through `std::numeric_limits`. `test_x87_libm` checks at compile time that the long double overloads exist with their exact signatures (so they, not the forwarders, are what the headers call), and on macOS x86_64 refuses to build with the macro off unless `QUATERNION_TEST_X87_OFF_OK` is defined.

* **Routing layer.** The headers now call `sin`, `cos`, `tan`, `sinh`, `cosh`, `exp`, `expm1`, `pow`, `tgamma`, `lgamma`, `polar` and `sqrt` through `quat::detail::lm`, which forwards to `std::` (no change: the bit-identity jobs pass, and the fuzz evaluator gives the same bits on 12,800 inputs, 64 functions × 200, seed 7, double and long double, GCC 14 and Clang 19 libc++).
* **New macro `QUATERNION_X87_LIBM`** (README, *Configuration macros*): 1 includes the new `quaternion/detail/x87_libm.hpp`, the library's own x87 long double `sin`, `cos`, `tan`, `sinh`, `expm1`, `pow`, `tgamma` and `lgamma`; 0 leaves the header out (the default everywhere until the Linux jobs below were in CI; now 0 except on macOS x86_64). It needs the x87 80-bit `long double` (x86_64, GCC or Clang) and stops with `#error` otherwise. Argument reduction is Cody–Waite for π/4 < |x| < 2²³·π/2 (π/2 in four parts, 232 bits) and Payne–Hanek in integer arithmetic above (256 bits of 2/π from a 16,768-bit table, so every finite argument is reduced to within 2⁻¹⁹⁰ of a quadrant), then double-length Taylor kernels.
* **Accuracy** (Linux x86_64, GCC 14; the same on Clang 19 libc++): against 680 correctly rounded mpmath references per function (new `tests/x87_refs.inc`, `tests/gen/gen_x87_refs.py`, seed 20261016: random significands with |x| from 2⁻⁷⁰ to 2¹⁶³⁸⁴ and points next to multiples of π/2 up to 2¹²⁰), `sin` 679, `cos` 675 and `tan` 678 are correctly rounded and the rest 1 ulp off. On 4,666 random inputs per function (seed 2, by the development script), worst errors `sin` 0.495, `cos` 0.486, `tan` 0.547, against glibc's 0.80, 0.82, 0.73. Apple's for comparison (previous section): 3.05e17, 8.35e19, 8.31e18.
* **`sinh`, `expm1`, `pow`, `tgamma`, `lgamma`.** exp-type reduction x = k ln 2 + r with ln 2 in three parts and a double-length e^r − 1 kernel; `pow(x, y)` = exp(y log x) with a double-length log (also for mixed arguments such as `pow(long double, int)`, which `std::pow` computes in long double too); `lgamma` by Stirling for x ≥ 20, an upward shift below, Taylor series next to its zeros at 1 and 2, and reflection with a double-length sin(πx) for x < 0; `tgamma` = ±exp(`lgamma`), exact for small integers. Against mpmath (`tests/x87_refs.inc`, same seed; 480, 480, 640, 560 and 640 references): 478, 479, 639, 556 and 640 correctly rounded, the rest 1 ulp off (no C library call is left on these paths; an earlier version passed |x| > 2⁶² to `lgammal`, which made 22 of the `lgamma` references 1 ulp off and depended on the runner's CPU). Random inputs (development script, seed 2; 4,000, 4,000, 6,000, 6,000 and 5,998 inputs): worst `sinh` 0.498, `expm1` 0.494, `pow` 0.494, `tgamma` 0.490, `lgamma` 0.492, against glibc's 1.37, 1.21, 0.565, 2.70, 1.91 (Apple's, previous section: 4.49e3, 16.2, 217, 641, 15.5).
* **`std::complex<long double>`.** libc++'s complex `exp`, `sin`, `cos`, `sinh`, `cosh`, `sqrt` and `polar` call `sinl`/`cosl`/`sinhl`, so the macro also adds overloads for the ones the headers call: for finite arguments the libc++ formulas on the new kernels, non-finite arguments passed to `std::` unchanged. Against 200 mpmath references each (240 for `sqrt`; new `tests/x87_crefs.inc`, seed 20261017, including imaginary parts next to multiples of π/2 and `sqrt` next to the negative real axis), worst normwise errors `exp` 0.989, `sin` 0.992, `cos` 0.978, `sinh` 0.994, `cosh` 1.35, `sqrt` 1.04 ulp.
* **Library effect on Linux.** Long double fuzz (seed 20261015, 250 samples per function), `-DQUATERNION_X87_LIBM=1` against the default build: 0 failures in all. Clang 19 libc++: `sin` 1.43 → 1.31, `tanh` 1.76 → 1.50, `cyl_neumann` 46.4 → 45.8, `cyl_hankel_1` 37.0 → 36.3, `riemann_zeta` 4.62 → 6.31 ε, the rest unchanged. GCC 14 (whose complex functions were glibc's `cexpl` etc. and are now the libc++ formulas): the same changes, plus `sph_neumann` 10.7 → 9.36 and `airy_ai` 24.9 → 37.7 ε (bounds 16 and 2048).
* **CI.** New workflow jobs in *libm check (on demand)*: the checker with `-DLIBM_CHECK_LM`, a third fuzz variant (the kernels) next to Apple's libm and the MPFR replacements, and before/after benchmarks and compile times on `macos-15-intel`. New test `tests/test_x87_libm.cpp` (mpmath references, special values, that the library calls the new overloads, and 20,000 seeded random inputs per function against glibc: at most 1 ulp apart for `sin`, `cos` and `pow`, 2 for `tan`, `sinh` and `expm1`, 5 for `tgamma` and 3 for `lgamma`, which reflect glibc's own errors); it reports *skipped* where the macro is 0. New Linux jobs *gcc-14 x87-libm* and *clang-19-libcxx x87-libm*, Debug and Release, build everything with `-DQUATERNION_X87_LIBM=1` and run all the test suites.

## macOS x86_64 `long double`: the C library limit measured in full (documentation and tools; no library change)

Details are in the README section *Supported toolchains*. Errors in x87 ulps (2⁻⁶³ relative) against mpmath.

* **Measured.** New `fuzz/libm_check_full.cpp`/`.py` check every rounded long double C library function the headers call, on several ranges (seed 12, 300 inputs per function and range; the inputs are built without libm, so every platform gets the same ones). On `macos-15-intel` (Apple Clang 17) eight are inaccurate; glibc 2.39 on the same inputs in parentheses (from one `ubuntu-24.04` run; glibc's x87-instruction results differ in the last bit between runner CPUs; on a second run 296 of 13,800 results differed and the worst errors moved by at most 0.32 ulp):
  * `sinl` 137 (|x| ≤ 4, next to π; 0.67), 2.06e3 (|x| ≤ 700; 0.72), 3.05e17 (2¹⁰ ≤ |x| < 2⁶³, all 300 off by more than 1 ulp; 0.69); `cosl` 1.94, 902, 8.35e19 (0.61, 0.52, 0.67); `tanl` 137, 2.06e3, 8.31e18 (0.63, 0.65, 0.65).
  * `sinhl` 17.4 (|x| ≤ 40; 0.91) and 4.49e3 (|x| ≤ 11000; 0.61). `expm1l` 16.2 (|x| ≤ 40; 0.95).
  * `powl` 16.4 (bases [0.5, 3), exponents [−40, 40]; 0.53), 36.6 (integer bases 2…1000, exponents [−60, 0]; 0.54), 217 (bases 2^±20, exponents [−500, 500]; 0.50).
  * `tgammal` 27.1 ([2.5, 15]; 1.81), 641 ((0.01, 170); 1.72), 141 ((−50, 0); 2.29). `lgammal` 4.17 ((0.01, 60); 1.32), 15.5 ((−50, 0); 1.38).
  * Fine (at most 1.74): `sqrtl` and `fmal` give glibc's bits on every input, `exp2l`, `logl`, `log1pl`, `atanl` and `atan2l` on that run; `expl` 0.59, `asinl` 0.71, `acosl` 0.78, `cbrtl` 0.53, `coshl` 1.74, `tanhl` 1.37, `hypotl` 0.67. `fmal` is correctly rounded in all 600 cases (including the `two_prod` pattern).
  * The previous figures (`fuzz/libm_check.cpp`, seed 11, |x| ≤ 700: `sinl` 1.21e4, `cosl` 1.19e3, `tgammal` 37.7, `powl` 18.6, `sinhl` 16.5, `lgammal` 4.5) are reproduced exactly; they understated the trigonometric functions for large arguments and next to multiples of π, and `sinhl`, `powl` and `tgammal` over wider ranges.
* **Effect on the library.** Long double fuzz (seed 20261015, 250 samples per function; not in the nightly job): **149 failures** with Apple Clang on `macos-15-intel`, **0** with GCC 14 on `ubuntu-24.04` (`cos` 54, `sin` 50, `tan` 28, `sinh` 10, `cosh` 6, `digamma` 1). Worst macOS vs Linux: `sin` 1.01e9 vs 1.43 ε (z ≈ 3.1415926536 + 8.1e-12i), `cos` 1.66e8 vs 1.17, `tan` 1.84e9 vs 1.66, `sinh` 133 vs 1.41, `cosh` 116 vs 1.15, `digamma` 69.4 vs 3.06 (bound 64); within bound but worse: `exp` 7.37 vs 0.93, `tanh` 12.9 vs 1.76, `riemann_zeta` 24.4 vs 3.95, `tgamma_upper` 31.7 vs 4.14, `cyl_bessel_i` 174 vs 10.2.
* **These eight are the whole cause.** With only them replaced by correctly rounded MPFR versions linked into the executables (new `fuzz/mpfr_libm_shim.cpp`, a measurement only), the same fuzz run on `macos-15-intel` goes from 149 failures to 0, every worst error within 1.4× of GCC 14's (largest `sinh` 1.97 vs 1.41 ε). `test_special2`'s accuracy-limit test passes at the Linux tolerance, without the 512× (worst 257 ε, `cyl_bessel_j`, as on Linux with Clang 19 and libc++); with Apple's libm it fails 16 checks (`riemann_zeta` up to 5.76e3 ε, `cyl_neumann` 79.5, `cyl_bessel_j` 38.4, `tgamma` 14.3).
* **Fixed by the section above:** the library's own kernels for these eight functions, used only for x87 `long double` on macOS x86_64 (header-only; every other platform bit-identical) and tested on Linux x87 through `QUATERNION_X87_LIBM=1`.
* **CI.** New workflow *libm check (on demand)* (`.github/workflows/libm-check.yml`), manual only (it never runs on push, pull request or schedule): the checker on `macos-15-intel` and `ubuntu-24.04`, long double fuzz on both, and the MPFR substitution on `macos-15-intel`. Its default inputs are the seeds and sample counts above. The 34 CI jobs and the nightly fuzz workflow are unchanged.

## macOS support: Apple Clang and Homebrew LLVM, arm64 and x86_64

Details are in the README section *Supported toolchains*.

* **CI.** New *macos* jobs (7): Apple Clang (Xcode, the SDK's libc++) Debug and Release, and Homebrew LLVM clang (its own libc++) Debug and Release, on `macos-latest` (macOS 26, arm64; Apple Clang 21.0, clang 23.1). On `macos-15-intel` (macOS 15, x86_64; Apple Clang 17.0, clang 22.1) the same, except LLVM clang is Release only. New jobs *bit-identity (macos arm64)* and *bit-identity (macos x86_64)* (`tests/bitident/macos.py`). CI now has 34 jobs (25 before). The nightly fuzz workflow gained *fuzz (apple-clang-arm64)* and *fuzz (apple-clang-x86_64)* (double), so it now has 12 jobs (10 before).
* **Results.** All 10 test suites pass in all seven macOS jobs. Fuzz at seed 20261015, 250 samples per function (double): 0 failures on both macOS builds (and in the other 10 jobs of that run). Every worst error is within 1.27× (arm64, `airy_ai` 36.3 vs 28.5 ε) and 1.40× (x86_64, `riemann_zeta` 6.18 vs 4.43 ε) of GCC 14's. The bit-identity jobs pass: the non-contracting builds match the glibc goldens (45 hashes), and old and new headers agree except for division on x86_64 (below).
* **Fix: vector norm on macOS** (no change on Linux or Windows). Apple's `hypot` is not correctly rounded. It differs from a correctly rounded one in 31,923 of 200,000 double inputs on arm64 and 27,884 on x86_64, in 33,178 of 200,000 long double inputs on x86_64, and in 370 of 200,000 float inputs (`test_constexpr`, seed 42). As on Windows, ‖v‖ is now `detail::vnorm3` (macro `QUATERNION_OWN_VNORM`).
* **Fix: `scalbn` on macOS x86_64.** Apple's `scalbn`/`scalbnl` round subnormal results wrongly (236 of 400,000 double and 76 of 400,000 long double samples). `detail::c_scalbn`, used by division, `vnorm3` and the double-length `ldexp`, now uses the library's exact `cx::scalbn` at run time there. Before, the double and long double hashes of `div`, `scalar_div_q` and the complex operators differed from the glibc goldens; now they match.
  * Before → after for the two fixes, fuzz at seed 20261015, 250 samples per function, double, Apple Clang, headers at fc09a83 vs this version (arm64 / x86_64): failures 2 / 2 → 0 / 0. `cos` 128 / 126 → 1.29 / 1.02 ε (z ≈ 274.6 + 193.9i), `tgamma` 68.5 / 68.5 → 2.0 / 1.66 ε (z ≈ −22.3 + 28.3i), `exp` 4.08 / 4.08 → 1.39 / 1.47 ε. Only `vnorm3` applies on arm64.
* **Known limit: `long double` on macOS x86_64.** Apple's x87 long double libm is far less accurate than glibc's. Against mpmath (`fuzz/libm_check.cpp`/`.py`, 300 inputs per function, seed 11), worst errors in x87 ulps are `sinl` 1.21e4 and `cosl` 1.19e3 (|x| ≈ 666 and 554; `fsin`/`fcos` reduction), `tgammal` 37.7, `powl` 18.6, `sinhl` 16.5 and `lgammal` 4.5, against at most 1.9 for glibc. As a result, `test_special2`'s long double accuracy limits reach 5.76e3 ε (`riemann_zeta`), 79.5 (`cyl_neumann`), 38.4 (`cyl_bessel_j`) and 14.3 ε (`tgamma`), and that test's tolerance was 512× wider there, and the macOS fuzz jobs checked double only. (Fixed since by the library's own kernels: see the first section. The wider tolerance is gone and the x86_64 fuzz job checks long double too.)
* **Found, no change needed.**
  * Apple Clang 17 and 21 compile everything (C++23, `if consteval`, `std::bit_cast`, `<format>`, all `constexpr` tests) with `-Werror`. Homebrew LLVM 22 and 23 with their own libc++ do too.
  * On arm64, `long double` is `double`. Clang contracts by default on arm64 (and on x86_64 with `-march=haswell`), which changes 30 of 45 hashes on arm64 and 20 on x86_64, as on Linux and Windows. All suites still pass and fuzz is clean, and with `-ffp-contract=off` the hashes match the goldens.
* **Tests.**
  * `test_bitident`: macOS `hypot` goldens `double@macos-arm64` (`abs` `b5df26a5b94353df`, `normalize` `f4c6eb01ae980eeb`), `double@macos-x86_64` (`e6ca917fe381e0da`, `2aaa621351e38aa0`) and `long_double@macos-x86_64` (`2a2cdc1ea54797ec`, `5241abcaf2066dd4`).
  * `test_constexpr`: a `constexpr` `abs` differs from the runtime one in 24 (arm64) and 23 (x86_64) of 256 double values, and in 34 long double values on x86_64, one of them by more than 1 ulp. The ≤ 16 bound is not applied on macOS, and the 1-ulp bound is not applied to x86_64 long double.
  * `test_special`: the libc++ `std::complex` inverse functions are references at 1e-12 on macOS; with Apple's `hypot` they are off by up to 387 ε near 0 (`asinh` at 0.001 + 0.002i). On failure the test now prints the error.
  * `test_special2`: the accuracy-limit test prints each failing error and tolerance.
* **Not tested on macOS:** sanitizers, benchmarks, GCC/libstdc++ (so no comparison against `std::` special math functions), older Xcode versions, universal binaries, iOS, fuzzing of long double and of LLVM clang builds.

## MSVC /fp:contract: the headers restore the includer's fp_contract state

* **Fix** (MSVC with `/fp:contract` or `/fp:fast` only; no change elsewhere, and no change to the library's results). The headers ended with `#pragma fp_contract(on)`, so a user's `#pragma fp_contract(off)` before the include was overridden for the rest of the translation unit. They now save the state with `#pragma float_control(push)` before their `fp_contract(off)` and restore it with `#pragma float_control(pop)` at their end. MSVC's `float_control` stack includes the contraction state: verified in CI on x64 (`/arch:AVX2 /fp:contract`) and ARM64 (`/fp:contract`).
  * Before → after, `test_fpcontract`, `a * b + c` defined after the include with `fp_contract(off)` before it: fused → not fused, on both x64 and ARM64. With the command-line state or `fp_contract(on)` before the include it is fused, before and after the include, in both versions.
  * The library's own code is still compiled without contraction: the Windows bit-identity jobs still find MSVC `/fp:contract` bit-identical to plain MSVC.
* **Tests.** New `test_fpcontract` (`tests/test_fpcontract.cpp`, `tests/fpcontract/off.cpp`, `tests/fpcontract/on.cpp`): three translation units (state from the command line, `fp_contract(off)` and `fp_contract(on)` before the include) compare `a * b + c` defined before and after the include, bit for bit, at a = 1 + 2⁻³⁰, b = 1 − 2⁻³⁰, c = −1 (0 unfused, −2⁻⁶⁰ fused). Under MSVC it also checks that the states take effect (`fp_contract(off)` not fused; with `/fp:contract` and an fma instruction the others fused). It runs on every toolchain; there are now 10 test suites.
* **CI.** New *windows* job *msvc ARM64 /fp:contract (Release)*; the *windows* jobs print `test_fpcontract`'s output. CI has 25 jobs (24 before).

## Wider Windows testing: /arch:AVX2, ARM64, Windows bit identity; MSVC /fp:contract fix

Details are in the README section *Supported toolchains*.

* **CI.** The *windows* job gained six builds: on x64 MSVC `/arch:AVX2`, MSVC `/arch:AVX2 /fp:contract` and clang-cl `/arch:AVX2` (Release; the job first checks that the CPU has AVX2), and on ARM64 (`windows-11-arm`, native) MSVC Debug and Release and clang-cl Release. New jobs *bit-identity (windows x64)* and *bit-identity (windows arm64)* (`tests/bitident/windows.py`). CI now has 24 jobs (16 before). The nightly fuzz workflow's MSVC job became a matrix of five Windows builds (double): MSVC (still named *fuzz (msvc)*), MSVC `/arch:AVX2 /fp:contract`, clang-cl `/arch:AVX2`, MSVC ARM64 and clang-cl ARM64; the workflow has 10 jobs (6 before).
* **Results.** All 9 test suites pass in all nine Windows jobs. Fuzz at seed 20261014, 250 samples per function (double): 0 failures in all five Windows builds; every worst error within 1.37× of plain MSVC's (`expint` 9.18 vs 6.68 ε, MSVC `/arch:AVX2 /fp:contract`) and within 1.79× of GCC 14's (`log` 1.62 vs 0.907 ε at z ≈ 1.571 + 0.00057i, in all five Windows builds). This corrects the README's earlier "within 1.5× of GCC 14" for MSVC, which no longer held for `log` after the |z| = 1 change (GCC 14 went to 0.907 there; MSVC stayed at 1.62).
* **Fix: MSVC `/fp:contract`** (no change on GCC, Clang or clang-cl, or on MSVC without `/fp:contract`). MSVC fuses multiply-adds across statements and inlined calls, e.g. the product in `two_prod` with the sum in the `fast_two_sum` that follows, which broke the double-length (`dd`) arithmetic of the special functions. Both headers now compile their own code with `#pragma fp_contract(off)` when `_M_FP_CONTRACT` is defined (MSVC `/fp:contract` and `/fp:fast`) and restore `fp_contract(on)` at their end; template instantiations keep the state of their definition (checked: the suites pass with and without the restore).
  * Before → after, fuzz at seed 20261014, 250 samples per function, double, x64 `/arch:AVX2 /fp:contract` / ARM64 `/fp:contract`: failures 88 / 89 → 0 / 0; `cyl_bessel_j` 1.33e5 / 1.02e5 → 24.7 / 24.7 ε, `sph_bessel` 4.71e4 / 4.71e4 → 8.13 / 8.88, `riemann_zeta` 1.19e3 / 1.19e3 → 4.02 / 4.02, `cyl_bessel_j_int` 1.17e3 / 1.17e3 → 64.1 / 64.1, `cyl_bessel_i` 871 / 968 → 22.8 / 22.8, `tgamma` 60.7 / 60.6 → 2.51 / 2.51, `erfc` 28.8 / 28.8 → 4.39 / 4.39, `airy_bi` 90.4 / 209 → 32.7 / 32.7.
  * Test suites (x64 `/arch:AVX2 /fp:contract`, Release): before, 281 failed checks in 3 suites (`test_special` 24: J_n at 15 for n = 0, 1, 3 and −2; `test_special2` 252: `tgamma`, `erf`, `erfc`, `riemann_zeta`, `cyl_bessel_j` against `std::`, the real-axis mpmath tables, Bessel near zeros; `test_constexpr` 5: the runtime error-free helpers); after, all 9 suites pass.
  * Bit identity: with the pragma, MSVC `/fp:contract` gives the plain MSVC build's bits for the transcendental-free operations (the Linux goldens). Against the pre-constexpr header, which had no pragma, 30 of the 45 hashes differ in that build only; the Windows bit-identity job lists this and does not fail on it.
  * MSVC `/fp:fast` stays unsupported: `test_constexpr`'s `static_assert`s do not compile with it (C2607).
* **Found, no change needed.**
  * MSVC does not contract with `/arch:AVX2` alone: bit-identical to plain MSVC (old and new header, all 45 hashes); with it, `exact_mul` (`log` near |z| = 1) uses `std::fma` (`__AVX2__`).
  * clang-cl contracts by default with `/arch:AVX2` and on ARM64 (30 of 45 hashes differ from the non-contracting builds, as on Linux with `-march=haswell`; identical with `-ffp-contract=off`); old and new header still agree bit for bit, all suites pass, and fuzz is clean.
  * The ARM64 Universal CRT's `hypot` rounds differently from the x64 one: double `abs`/`normalize` hashes `2d7f00354389fa6a`/`64940283057f2787` (new `double@ucrt-arm64` goldens); it differs from a correctly rounded `hypot` in 29,052 of 200,000 double inputs (x64: 32,576) and 370 of 200,000 float inputs (same as x64); a constexpr `abs` differs from the runtime one in 23 of 256 values (x64: 25), 1 ulp each (`test_constexpr`, seed 42). Every other hash matches the glibc goldens on ARM64.
* **Tests.**
  * `QTEST_FP_CONTRACT` (`tests/test_framework.hpp`) decides where the bit-exact runtime checks are skipped: `__FMA__`, or Clang on ARM64/AArch64 (was `__FMA__` only).
  * `test_bitident`: `double@ucrt-arm64` goldens on ARM64; no unreachable code after the FMA skip (MSVC C4702 under `/WX` with `/fp:contract`).
  * `test_constexpr` is built with `-ffp-contract=off` under clang-cl too (`/clang:-ffp-contract=off`), as already under GCC and Clang.
  * The *windows* jobs print `test_constexpr`'s `hypot` statistics after the tests.
* **Not tested on Windows:** sanitizers, benchmarks, MinGW, 32-bit x86, `/arch:AVX512`, ARM64EC.

## log and log10 relatively accurate next to |z| = 1 (changes log, log10 and pow results)

Details are in the README section *log near |z| = 1*.

* **Change.** For a finite q with a nonzero vector part and 0.49 ≤ ‖q‖² ≤ 2.02, ln‖q‖ is now ½·log1p(‖q‖² − 1), with ‖q‖² − 1 summed in double length from the exact squares (`std::fma` where the build has hardware FMA, Dekker's split otherwise and for x87 `long double`) by repeated error-free cascades. Before, it was log(abs(q)), accurate only absolutely there. The same code runs on GCC, Clang, MSVC and clang-cl; elsewhere nothing changed.
* **Results that change** (only for such q; real, zero and non-finite arguments are unchanged):
  * `log`, `log10`: the real part, by at most about ε absolutely; the vector part is bit-identical (200,000 random quaternions with 0.5 ≤ ‖q‖ ≤ 2). 19,980 of the 20,000 `log_unit_check.py` points differ in at least one type.
  * `pow(q, x)`, `pow(q, p)`, `pow(q, complex)`, `pow(complex, p)` with such a base: every component, by about |p|·ε relative (11,373 of 20,000 results differ for p in [−4, 4], 17,986 of 20,000 for |p| from 10 to 1000). `pow(T, p)`, `pow(q, int)` and all other functions are unchanged, and the other rows of the seed-20261014 fuzz report are identical.
  * The bit-identity goldens cover only the transcendental-free operations: unchanged, no hash updated.
* **Accuracy** (worst relative error in ε, before → after):
  * Fuzz, seed 20261014, 250 points per function and type, all four fuzz builds: double `log` 1.47e6 → 0.907, `log10` 6.8e5 → 1.26; long double 1.14e8 → 1.14, 1.78e8 → 1.28. With the new |z|~1 region (real part checked on its own): double 4.5e15 → 0.907 and 4.5e15 → 1.26, long double 9.22e18 → 1.14 and 9.22e18 → 1.36; 137 failures → 0.
  * `fuzz/log_unit_check.py log`, 20,000 points, seed 1, real part: double 3.56e16 → 0.98 (`log`), 3.56e16 → 1.68 (`log10`); long double 9.22e18 → 1.84, 9.22e18 → 2.09; float 8.35e8 → 0.998, 8.35e8 → 1.26. The same with GCC 14 (with and without `-march=haswell`), Clang 19 `-march=haswell` and Clang 18 with libc++.
  * `pow` (`log_unit_check.py pow`, 20,000 points): the normwise worst case is set by the angle p·arg q and stays (p in [−4, 4], seed 5: double 20.3 → 20.3, long double 22.1 → 22.2; |p| from 10 to 1000, seed 6: 5.38e3 → 5.33e3, 4.78e3 → 4.78e3); the error of ‖q^p‖ drops (4.23 → 1.71 and 3.42 → 2.98; 702 → 266 and 713 → 311). Fuzz `pow` stays at 16 (double) and 21.4 ε (long double).
* **Fuzz.** The listed-but-not-failed exemption for `log`/`log10` "complex near 1" is gone (`KNOWN` is empty), so these fail the job again. New region for `log`, `log10` and `pow`: points next to the whole unit circle (|z| = 1 ± 10⁻¹⁷…10⁻², a quarter with x² + y² − 1 cancelling beyond double length), with the real part of `log`/`log10` also checked on its own. Its points come from a generator seeded by the point they replace, so every other function keeps its samples at a given seed. New script `fuzz/log_unit_check.py` with evaluator `fuzz/log_unit_eval.cpp` (not part of CI).
* **Speed** (medians of 5 alternating runs, `-O3`, new/old, GCC 14 / GCC 14 haswell / Clang 19, double): `log` 0.90 / 0.85 / 0.98, `log10` 0.93 / 0.89 / 0.95, `log_unit` 0.97 / 0.85 / 0.88, `log_far` (unchanged path) 0.97 / 1.01 / 1.05, `pow` 0.91 / 0.89 / 0.99, `pow_unit` 1.00 / 0.89 / 0.98; long double 0.85–1.04. The new path skips abs(q) and its three `hypot` calls (GCC 14 double `log` 61.0 → 54.9 ns). Unchanged `exp` read 1.41 with GCC 14 in double, the noise of the shared machine.
* **Tests.** `test_math` checks five points next to ‖q‖ = 1 against mpmath to 4 ε (double, long double); 22 of those checks fail with the old header. New bench cases `log_far`, `log_unit`, `pow_unit`.

## MSVC and clang-cl support (Windows)

Details are in the README section *Supported toolchains*.

* **CI.** New job *windows* on `windows-latest` with CMake's default Visual Studio generator: MSVC 19.51 (toolset v145) in Debug and Release, and clang-cl 22.1 in Release, all with `/std:c++latest`. CI now has 16 jobs (13 before). The nightly fuzz workflow gained a *fuzz (msvc)* job (Release, double).
* **Results.** All 9 test suites (core, math, io, special, special2, annexg, constexpr, bitident, example) pass in all three Windows jobs, including the comparisons with the MSVC STL's `std::` special math functions and every `constexpr` `static_assert`. Fuzz at seed 20261014, 250 samples per function (double): 0 failures; every function within 1.5× of GCC 14's worst error at the same seed (largest ratio `atan`, 1.56 vs 1.07 ε).
* **Source fixes** (no change on GCC or Clang):
  * `two_prod`: the literal `0x1p+16000L` in the x87-only branch is out of range where `long double` is binary64, and MSVC rejects it even in a discarded `if constexpr` branch (C2177, in all 9 targets). It is now `cx::pow2<T>(16000)`.
  * The converting constructor `quaternion<T>(const quaternion<U>&)` decides `explicit` by floating-point conversion rank (`detail::fp_widens`) instead of a requires-expression inside `explicit(...)`. MSVC evaluated that form so that `quaternion<float>` was not constructible from `quaternion<double>` at all (C2607 in `test_core`). Same explicit-ness on every compiler.
  * Vector-part norm on Windows: `detail::vnorm3`, correctly rounded, instead of `hypot(hypot(x, y), z)` from the Universal CRT, whose `hypot` is up to 1 ulp off even when the result is representable. Before → after, MSVC fuzz at seed 20261014: `sinh` at ‖v‖ = 109 63.8 → 1.75 ε (bound 16), `tgamma` at ‖v‖ = 25.6 69.1 → 2.51 ε (bound 64), `riemann_zeta` at ‖v‖ = 237 and 250 482 and 486 → 4.02 ε overall (bound 64), `tgamma_upper` 6.01 → 2.24 ε. The CRT's other functions were not the cause: over 4,000 inputs each (seed 20261014) its worst errors are `sin` 0.66, `cos` 0.74, `sinh` 0.85, `cosh` 0.94, `exp` 0.52, `log` 0.5, `expm1` 2.27 and `log1p` 0.99 ulp (glibc: 0.51, 0.51, 1.26, 0.98, 0.5, 0.5, 0.72, 0.74). `vnorm3` was correctly rounded in all of 3,000 double and 2,979 float test norms (1,000 of them exact oblique-axis norms), at about the speed of the nested glibc `hypot` (1.0–1.35×, noisy). Linux builds keep `std::hypot`.
* **Tests.**
  * `test_bitident`: where `long double` is binary64 its hashes must equal double's; double `abs` and `normalize` (C library `hypot`) have Universal CRT hashes. Before: 16 of 90 checks failed on clang-cl.
  * `test_constexpr`: every difference between a constexpr and a runtime `abs` must be at most 1 ulp (new check); the bound of 16 differences in 256 now applies to glibc only. On the Universal CRT 25 of 256 differ; its `hypot` differs from a correctly rounded one in 370 of 200,000 float and 32,576 of 200,000 double inputs (seed 42).
  * Tests and `fuzz_eval` build with `/W4 /WX` on MSVC. That needed: an `int` cast in `tests/bitident/ops.hpp` (C4805), `if constexpr … else` in two `test_special2` templates (24 × C4702 in Debug), `_CRT_SECURE_NO_WARNINGS` for `fuzz_eval`'s `scanf`, and a `-Wliteral-range` suppression for the x87-only reference 1.01e-3005 under clang-cl.
* **Limits on Windows.** `long double` has double precision. `abs`/`normalize` use the CRT's `hypot` at run time. Sanitizers, benchmarks, `/arch:AVX2` builds, MinGW, 32-bit x86 and ARM64 are not tested. macOS is still on hold.

## FMA audit: near-equal subtractions, elementary-function fuzzing, haswell fuzz builds

After the Hurwitz ζ fix (1adef77), every place that subtracts nearly equal values was checked in FMA and non-FMA builds. Details, the full list of sites and the documented limits are in the README section *FMA audit*.

* **Method.** New script `fuzz/fma_audit.py` runs the same exact inputs through four builds of `fuzz/fuzz_eval.cpp` (GCC 14 and Clang 19 at `-O2`, each without and with `-march=haswell`) and compares each with mpmath. It covers 50 targeted sites (`--sites`) and 64 functions on the fuzz regions. All audit figures: double, worst error in ε, 300 points per site or function, seed 1.
* **Fixed** (before → after):

  | Site | Before | After |
  |---|---|---|
  | `erfc`, 0.4 ≤ \|Re z\| ≤ 1.3 | 19.4 (no FMA), 47.9 (GCC haswell); flagged FMA-sensitive | 8.46, 12.3 (10.6 Clang haswell) |
  | `erf`, tiny vector part | 76.5 | 17.7 |
  | `comp_ellint_1`, k next to ±1 | 7.28e5 | 2.45 |
  | `comp_ellint_3`, real k next to ±1 | 7.6e5 (no FMA), 6.54 / 6.27 (haswell); flagged FMA-sensitive | 6.66 / 6.54 / 6.27 |
  | `ellint_1`, k next to 1, φ next to π/2 | 5.39e11 | 4.68 |
  | `ellint_2`, φ next to π/2 | 8.35 | 7.64 |
  | `ellint_3`, k next to 1, ν sin²φ next to 1 (÷ conditioning in φ) | 1.19e6 | 0.406 |
  | `atanh`, z next to ±1 with \|z\| > 1 | 8.5e4 | 0.471 |

  * `erf`/`erfc`: the double-length Maclaurin series now covers |Re z| < 5/4 with |z| < 4 (was |Re z| < ½), and `erfc` there is 1 − erf from the double-length sum, rounded once. The Laplace continued fraction needed about 700 steps near |z| = ½, and FMA contraction changed how their rounding added up.
  * Elliptic integrals: k′² = (1 − k)(1 + k) instead of 1 − k·k (which is exact only if contracted into `fma(−k, k, 1)`); 1 − k² sin²φ = k′² + (k cos φ)²; the reduced amplitude's sine and cosine are (−1)^m sin φ, (−1)^m cos φ instead of sin, cos of φ − mπ; and in Π(ν, φ, k), 1 − ν sin²φ is (1 − Re ν) + Re ν cos²φ where |cos φ| ≤ |sin φ|, otherwise formed with sin²φ and its product with Re ν carried exactly.
  * `atanh` (and `atan` = −i·atanh(iz)): Kahan's forms ¼·log1p(4x/((1−x)² + y²)) and ½·atan2(2y, (1−x)(1+x) − y²) for |Re z|, |Im z| < 2, instead of (log1p z − log1p(−z))/2 and the detour through 1/z.
  * Over the 64 functions, `erf` (14.6 → 7.66 without FMA, 29.4 → 8.58 with GCC haswell) and `erfc` (22.8 → 7.77, 49.3 → 4.7) were the only ones flagged FMA-sensitive; none is now. Also `comp_ellint_1` 9.46e5 → 3.2, `ellint_1` 5.94e7 → 3.51, `ellint_2` 76 → 56.7, `comp_ellint_2` 38.6 → 36.4, `atanh` 1.05e5 → 1.01.
* **Found by the new elementary-function fuzz regions** (`fuzz/fuzz.py`, 250 points per function and type, seed 20261014), both fixed:
  * Real arguments of `asin`, `acos`, `asinh`, `acosh`, `atanh` and `atan` take the Annex G path, which called the `std::complex` functions through argument-dependent lookup instead of this library's kernels; on libc++ they lost accuracy (50 failures). Clang 18 with libc++, before → after: double `asin` 3.23e3 → 1.87, `asinh` 812 → 1.65, `acosh` 2.29e6 → 1.27, `atanh` 912 → 1.38; long double `asin` 73.7 → 1.68, `asinh` 2.78e3 → 1.56, `acosh` 4.04e7 → 1.4, `atanh` 2.67e3 → 1.42.
  * `atan` with a tiny vector part (every library): double 4.5e15 → 1.07 (1.08 with haswell), long double 9.22e18 → 1.51.
* **Documented limits, not FMA effects:** `log`/`log10` next to |z| = 1 (log(hypot), absolute accuracy: up to 1.47e6 / 6.8e5 ε in double and 1.14e8 / 1.78e8 ε in long double; listed by the fuzz job but not failed); the vector part of `expint`, `cyl_bessel_j` (|z| > 16), `airy_ai` and `polylog` for tiny |v| (absolute, about ε·|f|); `comp_ellint_2` next to k = 1 (46.5 ε before and after, from R_F − (k²/3)R_D).
* **Nightly fuzz.** `fuzz.py` now also samples the 17 elementary functions (16 ε bounds, 64 ε for `pow`), including tiny vector parts and points next to ±1, 0, π/2 and π, and puts a quarter of the points on the oblique axis (2, 3, 6)/7. The workflow gained two FMA builds, GCC 14 and Clang 19 with `-march=haswell` (after a check that the runner has FMA and AVX2), and an informational *fma-audit* job. Locally all four fuzz builds pass with no failures at seed 20261014. A harness bug was fixed on the way: two envelope lines had landed in `reference()`, where they used an undefined variable, so every `expint` point and every Hurwitz ζ point with Re s < 0 raised an exception and was skipped as an mpmath failure. Those points are now checked (the Hurwitz term is |a + n|^−s, with the arguments the right way round).
* **Speed** (medians of 5 alternating runs of the old and new header, `-O3`, new/old, GCC 14 / GCC 14 haswell / Clang 19): `erf` 0.55–0.61, `erf(0.8+1.5i)` 0.28–0.42, `erfc(0.6+0.5i)` 0.08–0.12; `atanh` 0.35–0.45 and `atan` 0.43–0.51; unchanged `erfc` paths 0.97–1.06; the six elliptic cases 0.92–1.11 (shared machine, so within noise).
* **Tests.** All suites pass with GCC 14, Clang 18 and 19 on libstdc++ and libc++ in Debug and Release, with sanitizers, and with GCC 14 and Clang 18 at `-march=haswell`; the haswell bit-identity comparison against 91cad1a is unchanged (45 hashes, `-O2` and `-O3`).
* **New bench cases:** `erf(0.8+1.5i)`, `erfc(0.6+0.5i)`, `erfc(2.5+i)`, `erfc(0.6+5i)`, `comp_ellint_1`, `comp_ellint_2`, `comp_ellint_3(0.6)`, `ellint_1(0.8)`, `ellint_2(0.8)`, `ellint_3(0.6,1.2)`.

## Fix: Hurwitz ζ with FMA contraction (GCC 14 `-march=haswell`)

* **Symptom.** With GCC 14 and `-march=haswell`, `test_special2` failed 13 `hurwitz_zeta` checks:
  * float and double returned `-inf` at s = −1.75 + 120i and −1.25 + 120i (a = 1.25);
  * double errors reached 25–103 |s|ε at |Im s| = 20 and 120.
* **Root cause.** The Hermite-integral path formed (a − it)^{−s} − (a + it)^{−s} as exp(−s·log(a − it)) − exp(−s·log(a + it)) and divided by e^{2πt} − 1 ≈ 2πt. For real `a`, the two logarithms are exact conjugates, and without FMA the products s·log(a ∓ it) round symmetrically, so their difference vanishes like t.
  * GCC contracts the complex product into `fma(si, L, ±sr·θ)`. When si·L lies at or next to a rounding tie, the tiny ±sr·θ (θ ≈ t/a) breaks the tie in opposite directions.
  * The imaginary parts of the two exponents then differ by 1 ulp for every small t (shown with t = 1e-320 … 1e-30: `-0x1.7e9c28928a349p+8` against `…348p+8`).
  * That difference, roughly ε·|a^{−s}|, divided by 2πt overflowed at the double-exponential nodes near t = 1e-320, which gave `-inf`. At larger t it added about ε/t per node, which gave the 25–103 |s|ε errors.
  * Clang contracted differently and happened to pass.
* **Fix (contraction-robust, no flags).** The difference is now e^{−s·c}·(e^{s·d} − e^{−s·d}), with c = log|a + it| and d = i·atan(t/a) for real `a`. For complex `a` (polylog), d = atanh(it/a) = (log1p(w) − log1p(−w))/2, which has no cancellation.
  * It is evaluated as 2·e^X·sinh(Y) when |Re Y| ≤ 1; otherwise the two exponentials are formed separately as before, so nothing can overflow.
  * The small difference is no longer obtained by subtraction, so it no longer depends on how the products are rounded.
* **Errors against mpmath** (161 references in `test_special2`, worst in |s|ε):

  | Build | Before | After |
  |---|---|---|
  | GCC 14 `-march=haswell`, float | inf | 0 |
  | GCC 14 `-march=haswell`, double | inf (2 × `-inf`; others up to 103) | 2.58 |
  | GCC 14 `-march=haswell`, long double | 3.69 | 3.69 |
  | Without FMA, double / long double | 2.58 / 3.69 | 2.58 / 3.69 |

  A random sweep of 150 points (Re s ∈ (−2, 0.5), |Im s| ∈ [8, 150], a ∈ {0.375, …, 4.5}) gives:
  * double: max 1.89 → 1.87 without FMA, and 2.27 → 1.87 with FMA;
  * long double: 2.1 → 1.78.
* **Speed.** The real-`a` path now needs one real log and one atan2 per node instead of two complex logs. Medians of 5 alternating runs, `-O3`:

  | Case | double, new/old | long double, new/old |
  |---|---|---|
  | `hurwitz(−1/2+20i, 2.75)` | 0.88 (GCC), 0.54 (GCC haswell), 0.91 (Clang 19) | 0.91–0.93 |
  | `hurwitz(−7/4+120i, 1.25)` | 0.20–0.23 | 0.14 |
  | `polylog(1/2, −3+i)` (unchanged path) | 0.98–1.03 | 0.88–1.03 |

  The large-|Im s| case was slow before because the cancellation noise made the double-exponential rule refine further.
* **Other checks.**
  * `test_bitident` still passes; the arithmetic is untouched.
  * The haswell CI job no longer skips `special2` for GCC.
  * New bench cases: `hurwitz(...)` ×2 and `polylog(1/2,-3+i)`.

## constexpr without transcendentals (step 1)

* **Now `constexpr` on GCC 14, Clang 18/19, libstdc++ and libc++:**
  * all arithmetic, including the Annex G division (previously `p * inverse(q)` in constant expressions; it now runs the same scaled algorithm as at run time);
  * `abs`, `normalize` and `proj`, joining `norm`, `conj`, `inverse`, `dot`, `cross`, integer `pow` and the comparisons, which already were.
* **New internal helpers** `quat::detail::cx::{isnan, isinf, isfinite, signbit, fabs, copysign, logb, ilogb, scalbn, ldexp, frexp, sqrt, hypot}`.
  * They use `std::bit_cast` for float, double and x87 `long double`, with an exact arithmetic fallback for other formats.
  * They are used only in constant evaluation (`if consteval`); at run time the same `std::` calls as before run.
  * `scalbn`, `logb`, `frexp` and `sqrt` match glibc bit for bit on 200,000 inputs per type.
  * `hypot` is correctly rounded. It differs from glibc's `hypot` in 0.2–0.4% of inputs (1 ulp each), and in all 300 double cases checked with mpmath ours was the closer one.
* **Runtime bit-identity (condition 1).**
  * `test_bitident` compares hashes of 15 operation groups (1,600 input pairs per type, including special values, subnormals and near-overflow values) with golden hashes from commit 91cad1a. It passes on every CI toolchain in Debug, Release and with sanitizers.
  * The new CI job *bit-identity (haswell)* compiles the corpus against the old and the new header with GCC 14 and Clang 18 at `-O2`/`-O3 -march=haswell` and diffs the raw bits; locally all four comparisons are identical.
  * FMA builds have no golden hash, because their contraction pattern changes with the optimization level.
* **No contraction change (condition 2).**
  * No `-ffp-contract=off` or pragma was added to library code. Disabling contraction in the runtime code would itself change results on FMA builds and break condition 1. Only the test target `test_constexpr` is compiled with `-ffp-contract=off`, because it runs the helpers' error-free transformations at run time.
  * Benchmarks: `bench --filter core`, 12 cases × 3 types, median of 5 alternating runs of the old and new header, `-O3`. New/old geometric mean (min–max):

    | Build | Geometric mean | Range |
    |---|---|---|
    | GCC 14 | 0.999 | 0.970–1.047 |
    | GCC 14 `-march=haswell` | 0.990 | 0.911–1.030 |
    | Clang 19 | 0.992 | 0.940–1.048 |
    | Clang 19 `-march=haswell` | 1.010 | 0.957–1.056 |

    The spread is run-to-run noise. Examples, double, ns/call (old → new): `div` 46.9 → 47.4 (GCC) and 43.6 → 44.0 (Clang); `abs` 18.7 → 18.7 (GCC) and 18.9 → 19.0 (Clang); long double `div` 377.7 → 375.6 (GCC).
  * New bench cases: `scalar_div`, `norm`, `normalize`, `proj`, `pow_int`, `pow_neg_int`.
* **Limits.**
  * In FMA builds, a constexpr product or quotient can differ in the last bits from the contracted runtime one.
  * A constexpr `abs` can differ from the runtime one by 1 ulp: the constexpr `hypot` is correctly rounded, glibc's is not always.
  * Operations that would produce a NaN (or, on GCC, overflow) are not constant expressions, so Annex G special-value results are runtime-only.
* **Found while testing (pre-existing, not changed here).** With GCC 14 and `-march=haswell`, `hurwitz_zeta` failed 13 checks in `test_special2`. Fixed since: see "Fix: Hurwitz ζ with FMA contraction" above.
* **Tests.**
  * `test_constexpr`: `static_assert`s for the helpers and the operations.
  * Checks that 256 constexpr quotients per type match the runtime ones on non-FMA builds.
  * The helper sweeps described above.
* **README.** New "constexpr" section with the feasibility study: GCC folding coverage, Clang/libc++ coverage, P0533/P1383 status, special values that never fold, fold-vs-runtime differences of 1,118/16,800 (double) and 1,604/16,800 (long double), 2,047/4,000 contraction differences with `-march=haswell` against 0 with `-ffp-contract=off`, and the 1,500–2,500 line estimate. Also the plan for steps 3 and 4.

## std::format width for the whole quaternion; mixed-precision operators

* **Formatting (behavior change).**
  * Fill, align and width now apply to the whole `(a,b,c,d)` text, not to each component. This matches `operator<<` and the P2197 proposal for `std::complex`. The default alignment is right.
  * Sign, `#`, precision, `L` and type still apply to every component.
  * Nested `{}`/`{n}` width and precision are supported, and so is a multi-byte fill.
  * The `0` flag and non-floating types (`d`, `s`, `x`, …) are rejected with `std::format_error`.
  * Before: `std::format("{:>4}", q)` gave `(   1,   2,   3,   4)`. It now gives `(1,2,3,4)`, because a width of 4 is narrower than the text. Use `{:>20}` to pad the whole quaternion.
* **Mixed-precision operators.**
  * `+ - * /` between `quaternion<T>` and a floating-point `U ≠ T` or `std::complex<U>`, in either order, return `quaternion<common_type_t<T, U>>`, computed in that type. `==` against those types also compares in the common type.
  * Before: `quaternion<float> * 1.0` narrowed `1.0` to `float` silently. It is now a `quaternion<double>`.
  * Integers still convert to `T`.
  * `std::complex` has no mixed operators at all. The promotion follows the floating-point rule of [cmplx.over] (which applies to `pow` and friends). README explains the choice.
* **Fix (found by the manual fuzz run for this change, seed 2871196519):** `cyl_neumann`/`cyl_hankel_1` at large order and tiny |z| returned NaN when H⁽¹⁾_{ν+1} overflowed but the result did not. Example: ν ≈ 75, |z| ≈ 4.4e-3, Y ≈ −1.24e306. J, which is then below the smallest normal number, is now returned as 0, and Y/H⁽¹⁾ are now exact to < 1e-12 (before: NaN). Test `neumann_near_overflow`.
* **Fuzz script:**
  * Results within 2¹² of the largest finite value are skipped. Another Bessel intermediate still overflows there: Y_ν at ν = 84.5, |z| ≈ 0.014 gives −inf for Im Y ≈ −1.87e307 (seed 1304285165, clang-18/libc++). This is a documented limit.
  * Hurwitz ζ(s, a) with Re a < 0 is now measured against the largest term |a + n|^−s, because the terms cancel at its real zeros. One example from seed 1842008100: s = 0.83, a = −5.41, ζ ≈ 5.9e-4 measured 360 ε relative, which is about 1 ε of the largest term.
  * The Airy bound is now 128 ε, because the condition number |z·Ai′(z)/Ai(z)| grows like |z|^{3/2}. The largest error seen was 69.6 ε in long double at z ≈ −18.6 + 5.8i (clang-18/libc++), where mpmath gives a condition number of 86.2 (|z|^{3/2} = 86.3).
  * Over 200 inputs perturbed by up to 10⁻³ around that point, the errors stayed below 1.03 × condition × ε, with a median of 0.3. This held for double and long double, and for libstdc++ and libc++. The same point gives 8.4 ε with gcc-14/libstdc++. The size of the error follows the conditioning rather than any one toolchain.
* **Tests:**
  * `std_format`: 23 new checks across 3 types, including error cases.
  * `mixed_precision`: result types via `static_assert`, values, complex on either side, equality, and `constexpr` use.

## Nightly mpmath fuzz job; fixes for ζ near 0, Li_s near integer s, and W₀

* **Fuzz job.** `.github/workflows/fuzz.yml` runs nightly (cron 06:17 UTC) and on `workflow_dispatch` (optional `seed`, `samples`). It is a separate, non-gating workflow, with GCC 14/libstdc++ and Clang 18/libc++.
  * `fuzz/fuzz.py` samples 22 special functions over several regions: real-axis points, |z| from 10⁻¹² to 400, Bessel orders from −5.5 to 100, ζ near 0 and 1, and Li_s near integer s. Points go on random ±i/±j/±k axes.
  * The evaluator `fuzz/fuzz_eval.cpp` computes the values, and the script compares them with mpmath against per-function bounds. The seed is logged, and the report goes to the job summary and to the `fuzz-report-*` artifact.
  * `quaternion_fuzz_eval` is built with the tests, so the evaluator stays compiling on every CI toolchain.
* **Bugs it found** (before → after; worst error in ε over 400 fuzz samples, seed 11, double / long double):
  * **`riemann_zeta` next to s = 0** (|s| ≲ 10⁻³): the functional equation used ζ(1 − s) with 1 − s rounded, so the error was ε/|s|. Examples: 2.6e6 ulp at s = −10⁻⁷, and 4e11 ulp at s = −10⁻¹². It now uses the Taylor series about 0 for |s| < 0.25. Fuzz: 1.8e11 / 1.4e11 → 11.8 / 9.3.
  * **`polylog(s, z)` for non-integer s next to a positive integer n:**
    * The k = n−1 term ζ(1+δ)μⁿ⁻¹/(n−1)! and Γ(1−s)(−μ)^{s−1} both have 1/δ poles. They are now combined analytically (Stieltjes constants and a series for log(πδ/sin πδ) + log Γ(n) − log Γ(n+δ)).
    * The log-series stopped early at a term next to a trivial zero of ζ(s−k). ζ there now comes from the reflection formula with the exact offset from −2m.
    * Fuzz: 3.5e13 / 7.1e16 → 100 / 109. At s = 3.00000001, z = −0.8: 6.9e13 / 1.2e15 → < 64.
  * **`lambert_w` (branch 0) for 1 < |z| ≤ 3:** the start log z − log log z could send Halley's iteration to W₋₁ or W₁ (e.g. z = 0.9668 + 0.2678i gave −1.59 + 4.65i). On a grid over 1 < |z| ≤ 6, 407 of 27,692 points were affected. It now starts from log(1+z), or from the branch-point series near z = −1, and checks that the result lies in the range of W₀, retrying from other starts if it does not. Fuzz: 3.6e16 / 7.5e19 → 1.0 / 1.1. Grid: 407 wrong → 0 of 32,800.
* **Not library bugs:** the fuzz also flagged three other things:
  * sph_bessel/sph_neumann on the negative real axis;
  * K/J results that under- or overflow `double`;
  * H⁽¹⁾ for Im z ≳ 40, where mpmath's `hankel1` cancels in J + iY and loses digits, so the script now raises the working precision by the digits lost.
  The first case was a reference issue: mpmath's √(π/2z)·J_{n+½} takes the cut, while j_n and y_n are single-valued. The script now uses the parity relations there and skips results outside the normal range of the type.
* **Tests:** `fuzz_regressions_zeta_polylog_lambert` (17 mpmath references).

## Faster Bessel functions at small |z|; relative accuracy next to the zeros of J

* **J_ν, I_ν, j_n and integer-order J_n at |z| ≤ 16** now use the ascending series. The sum S = Σ(∓z²/4)ᵏ/(k!(ν+1)ₖ) is carried in double-length arithmetic, which absorbs its cancellation of up to e^|z|. The prefactor (z/2)^ν/Γ(ν+1) is formed as a double-length integer power times (z/2)^frac(ν). For large order, it is built as exp(ν log(z/2) − log Γ(ν+1)) with a double-length exponent. Negative non-integer ν uses the series directly, and negative integers use J₋ₙ = (−1)ⁿJₙ and I₋ₙ = Iₙ. These functions used to go through K (the double-exponential Laplace integral) and the J/I continued fraction, or, for integer n, Miller's recurrence, which is only absolutely accurate.
* **K_ν at small and moderate |w|.** Temme's series is used for |w| ≤ 2, with 1/Γ(1 ± a) and Temme's γ₁, γ₂ taken from a 33-term Taylor series of 1/Γ(1+x). Steed's CF2 is used for 2 < |w| < 8, and wherever Hankel's expansion does not converge. Half-integer orders use closed forms. All of these start from the base order a = ν − round(ν), |a| ≤ ½, and recur upward. Both sums are compensated. The Laplace integral is kept only as a fallback if CF2 does not converge. Y, H⁽¹⁾, H⁽²⁾, K, the Airy functions and sph_neumann all gain from this.
* **x87 `long double`:** `two_prod` uses Dekker's exact product (Veltkamp split) instead of `std::fma`, which is a slow software routine on x87. This speeds up every double-length kernel in `long double`.
* **Tests:** `bessel_near_zeros_and_small_k` checks 92 mpmath references for J at, and next to, the zeros j_ν,k ≤ 16 (ν = 0, ¼, 1, 2.5, 3, 7). The integer-order kernel is checked to agree with them. It also checks 36 references for K at |w| ≤ 8.
* **Benchmarks:** new cases for J, I, j_n, Y and K at |z| ≈ 0.5–10.

Accuracy, before → after. Errors are against mpmath at 811 random and zero-adjacent exact points with |z| ≤ 16, double / long double:

| | double | long double |
|---|---|---|
| J_ν, ν ∈ {0, 0.3, 1, …, 12, −0.3, −1.5, −2.5} | 13.9 → 4.7 ulp | 9.8 → 3.4 ulp |
| J_n (integer kernel) | 45 → 2.3 ulp | 35 → 4.2 ulp |
| j_n (sph_bessel) | 51 → 4.1 ulp | 11.6 → 3.9 ulp |
| I_ν | 7.7 → 4.4 ulp | 9.7 → 4.3 ulp |
| J at 10⁻⁸ or 10⁻¹² off a real zero | 1.6e13 → 14 ulp | 1.6e13 → 3.6 ulp |
| J at the double nearest a zero, absolute error | 3.6e-16 → 2.9e-28 | 1.7e-19 → 1.4e-34 |
| K_ν, \|w\| ≤ 8 (300 extra points, many near the imaginary axis) | 18.4 → 16.6 ulp | 18.7 → 17.5 ulp |
| Y_ν | 10.8 → 11.2 ulp | 12.1 → 18.3 ulp |

At 8 ≤ |z| ≤ 60, K and Y are unchanged (35 / 33 ulp and 26 / 37 ulp).

Timings, before → after, in ns per call. Measured with GCC 14 -O2 on x86-64 with `bench/bench.cpp`; quaternion arguments:

| case | double | long double |
|---|---|---|
| J_2.5, \|z\| ≈ 0.5 | 24,437 → 806 (30×) | 143,899 → 3,491 (41×) |
| J_2.5, \|z\| ≈ 2 | 24,290 → 1,162 (21×) | 141,365 → 4,803 (29×) |
| J_2.5, \|z\| ≈ 6 | 16,616 → 1,557 (11×) | 94,472 → 6,754 (14×) |
| J_0.3, \|z\| ≈ 10 | 23,783 → 1,765 (13×) | 149,831 → 8,841 (17×) |
| I_1.5, \|z\| ≈ 2 | 26,992 → 1,091 (25×) | 152,893 → 4,708 (32×) |
| I_0.3, \|z\| ≈ 6 | 28,906 → 1,984 (15×) | 146,495 → 6,530 (22×) |
| sph_bessel(2), \|z\| ≈ 2 | 25,143 → 1,321 (19×) | 144,530 → 4,834 (30×) |
| Y_1.5, \|z\| ≈ 2 | 26,329 → 644 (41×) | 147,829 → 2,610 (57×) |
| Y_0.3, \|z\| ≈ 6 | 31,287 → 2,179 (14×) | 147,050 → 10,085 (15×) |
| K_0.3, \|z\| ≈ 2 | 27,864 → 3,015 (9×) | 150,571 → 14,602 (10×) |
| K_0.5, \|z\| ≈ 2 | 24,671 → 256 (96×) | 145,161 → 1,272 (114×) |
| J_3 (integer), \|z\| ≈ 6 | 893 → 1,485 (0.6×; relative accuracy near zeros) | 4,926 → 6,476 (0.8×) |
| large \|z\| / large ν cases | unchanged (±10%) | unchanged |

## Real-axis special-function coverage on libc++; Clang 19 in CI

* `tests/realaxis_refs.inc` holds 366 mpmath references (40 digits), generated by `tests/gen/gen_realaxis.py`. It uses the `std::` conventions: no Condon–Shortley phase in `assoc_legendre`, modulus `k` for the elliptic integrals, and (1 − ν sin²θ) in Π. The inputs are those of the `std::` special-math comparisons, which only run on libstdc++. Inexact decimals are replaced by nearby binary fractions.
  * Coverage: J, Y, I, K of real order; integer-order J and I; spherical Bessel; Hermite, Laguerre, associated Laguerre, Legendre, associated and spherical Legendre; Ei; the incomplete and complete elliptic integrals of all three kinds; ζ; and β.
  * The test `real_axis_mpmath_all_libraries` checks them on every standard library, at 64 ε. Polynomials use absolute error for |value| < 1, and J/Y for x > 1 use error relative to the envelope √(2/(πx)).
  * The worst errors are 22 ε (double) and 32 ε (long double); float results are exact after rounding.
* **Bug fix found by these tables.** Since the previous release, `cyl_bessel_i(ν, x)` for real x ≥ 16 (on the axis, with ν small enough for the asymptotic expansion) returned a wrong value (e.g. `I_0(40)`). `sqrt(π/(2w))` flipped the sign of the zero imaginary part of −w, which took the wrong branch. It is now `sqrt(π/2)/sqrt(w)`.
* **CI.** Clang 19 (from apt.llvm.org) on libstdc++ and libc++, Debug and Release, added to the matrix.

## Benchmarks; faster Bessel (large |z|, large ν) and ζ (large |Im s|)

* **Benchmark suite.** `bench/bench.cpp` (CMake option `QUATERNION_BUILD_BENCHMARKS`, default OFF) is self-contained, with no dependencies. CI runs it in a non-gating job and uploads `benchmark-results` (`bench.json`, `bench.txt`).
* **Bessel functions.**
  * Hankel's asymptotic expansion is used for K, H⁽¹⁾, H⁽²⁾, J, Y and I at |z| ≥ 8–16, wherever its terms reach ε/4 while decreasing.
  * For ν ≥ 2, K is recurred upward from frac(ν) (Temme).
  * Integer-order J uses the expansion for |z| ≥ 16 when n² < |z|.
* **ζ.**
  * The Euler–Maclaurin sum uses N = 0.3|s| + 30 (was 0.6|s| + 20), with up to 80 Bernoulli corrections (B₂ⱼ/(2j)! via ζ(2j) for j > 20).
  * log k comes from a prime sieve in double-length arithmetic, so only primes need a logarithm.
  * Riemann–Siegel was not used: with the few correction terms that are practical for general complex s, it cannot reach ulp accuracy at |Im s| ≲ 10⁶.

Timings, before → after, in ns per call. Measured with GCC 14 -O2 on x86-64, quaternion arguments on a rotated axis:

| case | double | long double |
|---|---|---|
| J_2.5, \|z\| ≈ 30 | 25,071 → 404 (62×) | 141,714 → 2,007 (71×) |
| J_2.5, \|z\| ≈ 3000 | 38,161 → 421 (91×) | 208,242 → 2,710 (77×) |
| J_3 (integer), \|z\| ≈ 3000 | 46,636 → 594 (79×) | 282,786 → 4,016 (70×) |
| Y_1.5, \|z\| ≈ 300 | 30,541 → 422 (72×) | 162,379 → 2,552 (64×) |
| K_0.5, \|z\| ≈ 300 | 17,147 → 231 (74×) | 97,534 → 1,485 (66×) |
| I_1.5, \|z\| ≈ 300 | 33,026 → 243 (136×) | 164,481 → 1,398 (118×) |
| J_50, \|z\| ≈ 30 | 39,134 → 1,489 (26×) | 202,294 → 7,135 (28×) |
| J_200, \|z\| ≈ 300 | 248,090 → 2,959 (84×) | 1,107,100 → 12,283 (90×) |
| K_100, \|z\| ≈ 30 | 58,099 → 1,097 (53×) | 336,964 → 4,683 (72×) |
| J_2.5, \|z\| ≈ 2 (unchanged path) | 25,761 → 25,063 | 147,984 → 140,533 |
| ζ(½ + i·10²) | 151,127 → 43,302 (3.5×) | 3.40 ms → 0.99 ms (3.4×) |
| ζ(½ + i·10³) | 1.23 ms → 0.156 ms (7.9×) | 27.4 ms → 3.5 ms (7.8×) |
| ζ(½ + i·10⁴) | 11.8 ms → 1.01 ms (11.7×) | 215 ms → 23.1 ms (9.3×) |
| ζ(½ + i·10⁵) | 94.6 ms → 8.06 ms (11.7×) | 2108 ms → 138 ms (15×) |

Accuracy against mpmath (worst / p99 / median ulp, before → after, 100–150 random exact inputs per row; double, then long double). The Bessel rows all improve; ζ is unchanged within sampling noise (its long double worst case moves from 10.4 to 11 ulp):

| region | double | long double |
|---|---|---|
| J_ν, \|ν\| ≤ 3, 16 ≤ \|z\| ≤ 3000 | 720/411/5.8 → 7.1/4.5/1.7 | 4920/1170/6.2 → 18/5.6/1.8 |
| J_n, n ≤ 10, 16 ≤ \|z\| ≤ 3000 | 486/393/1.8 → 56/7.5/1.4 | 22300/561/1.7 → 38/8.3/1.4 |
| Y_ν, \|ν\| ≤ 3, large \|z\| | 4940/1990/5.8 → 15/9.3/1.8 | 1350/859/6.7 → 7.7/4.7/1.6 |
| K_ν, ν ≤ 3, large \|z\| | 561/233/2.8 → 6.3/5.8/1.5 | 195/60/2.8 → 5.9/5.5/1.8 |
| I_ν, ν ≤ 3, large \|z\| | 779/757/5.6 → 5.4/3.8/1.5 | 1300/126/4.7 → 16/8.7/1.6 |
| J_ν, 20 ≤ ν ≤ 250, \|z\| ≤ 400 | 1.2e15/4.3e8/376 → 649/272/44 | 4.4e9/5.4e8/419 → 242/201/61 |
| Y_ν, same | 6.5e15/8.9e12/346 → 294/239/41 | 2.4e15/3.6e9/324 → 325/227/35 |
| K_ν, same | 1.7e12/6.5e4/281 → 190/182/27 | 2.1e7/7.2e5/251 → 272/253/47 |
| I_ν, same | 7.5e9/6.4e3/318 → 433/219/33 | 8.8e12/3.2e6/347 → 524/229/50 |
| J_ν, K_ν, \|z\| ≤ 16 | unchanged | unchanged |
| ζ, 2 ≤ \|Im s\| ≤ 10⁵, −2 ≤ Re s ≤ 3 | 16.6/4.3/0.87 → 14.2/4.3/0.91 | 10.4/3.4/0.65 → 11/3.4/0.65 |

## C Annex G infinities, NaNs and signed zeros

The elementary functions, the arithmetic operators, `abs`, `arg`, `proj` and `polar` now follow C11/C23 Annex G. The special values are mapped to quaternions by axis reduction (see the README section "Infinities, NaNs and signed zeros").

* Every Annex G table entry, from `cexp` through `cacos` plus the derived `csin`/`ccos`/`ctan`/`casin`/`catan`, is reproduced on the `i` axis and lifted to arbitrary axes. This is tested for float, double and long double (`tests/test_annexg.cpp`; 1382 table points per type, each on six axes or with both signs of the `j`/`k` zeros).
* The library's own kernels are used, so the results are identical on libstdc++ and libc++. glibc's `cacosh(±0 + iNaN) = NaN + iπ/2` deviates from the table, and the library returns `NaN + iNaN`.
* `*` and `/` recover infinities (C11 G.5.1 `_Cmultd`/`_Cdivd`, generalized to four components). `/` is now `p·conj(q)/‖q‖²` with power-of-two scaling of `q`, so it no longer overflows for huge `q`.
* A −0 `i` component of a real argument now selects the lower side of a branch cut, as `std::complex` does: `log(−1 − 0i) = −πi`, `sqrt(−4 − 0i) = −2i`, `asin(2 − 0i) = π/2 − 1.3169…i`. Before, it was ignored.
* A zero component times an infinite factor gives a signed zero, not NaN. This affects every lifted function, including the special functions at their poles (e.g. `atan(±j)`).
* Finite-input fixes found by the sweep:
  * `sqrt` no longer cancels for `a < 0` with a tiny `|v|`.
  * `tan` and `tanh` use Kahan's complex tanh, so they no longer overflow to NaN for large `|a|` or `‖v‖`.
* A `-ffast-math` caveat is documented.

Finite inputs: the worst error against mpmath, as before → after, over 1000 random exact inputs per function. A fifth of the inputs are on the `i` axis, a fifth are real, and the magnitudes are log-uniform in 1e-3–1e6 (exp/sin/cos/sinh/cosh/pow: 1e-3–300). Figures are float / double / long double in ulp.

| function | before | after |
|---|---|---|
| sqrt | 4.1e6 / 3.2e14 / 1.9e16 | 2.4 / 2.8 / 2.7 |
| tan | NaN / NaN / NaN | 3.5 / 2.7 / 3.6 |
| tanh, \|a\| or ‖v‖ large | NaN / NaN / NaN | ≤ 3.6 (except ill-conditioned tan(‖v‖) for ‖v‖ ≳ 1e5) |
| tanh, median | 1.7e7 / 1.9e4 / 2.0 | ≈ 0 / ≈ 0 / ≈ 0 |
| asinh | 1.9 / 2.9 / 4.6 | 1.9 / 2.0 / 2.4 |
| div | 2.2 / 2.3 / 2.2 | 2.2 / 2.0 / 2.0 |
| exp log log10 sin cos sinh cosh asin acos atan acosh atanh mul pow | — | identical worst case (median within ±0.05 ulp) |

## Riemann zeta at large |Im s| (Euler–Maclaurin)

ζ(s) for |Im s| > 1 now uses Euler–Maclaurin summation in double-length arithmetic, with no cap on |Im s|. It was Borwein's η algorithm, capped at 6000 terms (|Im s| ≲ 6,700).

| region | before | after |
|---|---|---|
| −2 ≤ Re s ≤ 3, 1 ≤ Im s ≤ 1500 (200 pts) | 90 / 41 ulp | 19 / 14 ulp |
| Im s 1,500–5,000 (30 pts) | 240 / 64 ulp | 2.9 / 3.7 ulp |
| Im s 5,000–30,000 (30 pts; 10 pts for before) | 4e15 / 9e18 ulp (wrong) | 3.6 / 3.1 ulp |
| Im s 30,000–120,000 (30 pts) | wrong | 3.3 / 4.0 ulp |
| \|Im s\| ≤ 3, −30 ≤ Re s ≤ 30 (200 pts) | 6.3 ulp | 5.1 ulp |

## 6368066 — incomplete gamma Γ(a, z)

Backward-evaluated continued fraction, double-length z^a e^{−z} prefactor, and an adaptive choice between the series forms.

| region | before | after |
|---|---|---|
| ½ < a < 1 near the negative real axis | 150 / 169 ulp | 8.7 / 6.6 ulp |
| arg z ≈ 0.85π–0.95π | 103 / 130 ulp | 4.3 / 4.3 ulp |
| full plane, −8 ≤ a ≤ 8 | 80 / 91 ulp | 28 / 11 ulp |
| within 0.05π of the negative real axis, \|z\| ≤ 100 | 52 / 56 ulp | 18.5 / 21 ulp |
| a at or near 0, −1, −2, −4, −7 | 87 / 80 ulp | 8.1 / 13 ulp |
| 0.5 ≤ a ≤ 20, all arg z | 370 / 162 ulp | 43 / 15–20 ulp (within input conditioning) |
