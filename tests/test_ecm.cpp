// Unit tests for the ECM arithmetic and the small helpers in ecm.hpp.
//
// The Montgomery x/z routines are checked against an independent oracle:
// ordinary affine elliptic-curve arithmetic with explicit modular
// inversions on a small prime field.  That oracle is far too slow to use in
// the factorizer, but it is easy to trust and to read.

#include "ecm.hpp"

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

using cln::cl_I;
using namespace pf;

namespace {

int failures = 0;

void check(bool ok, const char *what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++failures;
  }
}

cl_I powmod(cl_I base, unsigned long exponent, const cl_I &modulus) {
  cl_I result(1);
  base = cln::mod(base, modulus);
  while (exponent != 0) {
    if (exponent & 1UL)
      result = cln::mod(result * base, modulus);
    base = cln::mod(base * base, modulus);
    exponent >>= 1;
  }
  return result;
}

cl_I inv_mod(const cl_I &a, const cl_I &p) {
  cl_I u, v;
  const cl_I g = cln::xgcd(cln::mod(a, p), p, &u, &v);
  check(g == 1, "argument of inv_mod is invertible");
  return cln::mod(u, p);
}

struct Affine {
  cl_I x, y;
  bool infinity;
};

// Affine doubling on the Montgomery curve y^2 = x^3 + A*x^2 + x.
Affine affine_double(const Affine &p, const cl_I &A, const cl_I &modulus) {
  if (p.infinity || p.y == 0)
    return {cl_I(0), cl_I(0), true};
  const cl_I slope =
      cln::mod(cln::mod(3 * p.x * p.x + 2 * A * p.x + 1, modulus) *
                   inv_mod(2 * p.y, modulus),
               modulus);
  const cl_I x3 = cln::mod(slope * slope - A - 2 * p.x, modulus);
  const cl_I y3 = cln::mod(slope * (p.x - x3) - p.y, modulus);
  return {x3, y3, false};
}

// Affine addition (and doubling when both points coincide).
Affine affine_add(const Affine &p, const Affine &q, const cl_I &A,
                  const cl_I &modulus) {
  if (p.infinity)
    return q;
  if (q.infinity)
    return p;
  if (p.x == q.x) {
    if (cln::mod(p.y + q.y, modulus) == 0)
      return {cl_I(0), cl_I(0), true}; // opposite points
    return affine_double(p, A, modulus);
  }
  const cl_I slope = cln::mod(
      cln::mod(q.y - p.y, modulus) * inv_mod(q.x - p.x, modulus), modulus);
  const cl_I x3 = cln::mod(slope * slope - A - p.x - q.x, modulus);
  const cl_I y3 = cln::mod(slope * (p.x - x3) - p.y, modulus);
  return {x3, y3, false};
}

// Textbook double-and-add scalar multiplication using affine arithmetic.
Affine affine_mul(unsigned long k, const Affine &p, const cl_I &A,
                  const cl_I &modulus) {
  Affine result{cl_I(0), cl_I(0), true};
  Affine addend = p;
  while (k != 0) {
    if (k & 1UL)
      result = affine_add(result, addend, A, modulus);
    addend = affine_double(addend, A, modulus);
    k >>= 1;
  }
  return result;
}

void test_modular_helpers() {
  const cl_I n("1000003");
  const cl_I values[] = {cl_I(0), cl_I(1), cl_I(2), cl_I(999999),
                         cl_I(1000002)};
  for (const cl_I &a : values) {
    for (const cl_I &b : values) {
      check(addmod(a, b, n) == cln::mod(a + b, n), "addmod matches mod");
      check(submod(a, b, n) == cln::mod(a - b, n), "submod matches mod");
      check(mulmod(a, b, n) == cln::mod(a * b, n), "mulmod matches mod");
    }
    check(sqmod(a, n) == cln::mod(a * a, n), "sqmod matches mod");
  }
}

void test_sieves() {
  const std::vector<unsigned long> primes = primes_up_to(100);
  const std::vector<unsigned long> expected = {
      2,  3,  5,  7,  11, 13, 17, 19, 23, 29, 31, 37, 41,
      43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97};
  check(primes == expected, "primes_up_to(100)");

  const std::vector<unsigned long> up_to = primes_up_to(200);
  const std::vector<bool> window = sieve_interval(100, 200);
  check(window.size() == 100, "sieve_interval size");
  for (unsigned long q = 101; q <= 200; ++q) {
    bool expected_prime = false;
    for (unsigned long p : up_to)
      if (p == q)
        expected_prime = true;
    if (window[q - 101] != expected_prime) {
      check(false, "sieve_interval agrees with primes_up_to");
      break;
    }
  }
}

void test_group_law() {
  const cl_I modulus("1000003"); // prime, and 3 mod 4
  const cl_I A(7);
  const cl_I four_inv = inv_mod(cl_I(4), modulus);
  const cl_I A24 = cln::mod((A + 2) * four_inv, modulus);

  // Find a point on y^2 = x^3 + A*x^2 + x by trying x values.  Since
  // modulus = 3 (mod 4), a square root of r is r^((modulus+1)/4).
  //
  // The first few points can have tiny order (for example 4), which would
  // make k*P infinite for some small k and confuse the comparison.  Require
  // the point to have order greater than the largest k we test.
  cl_I x(1), y;
  Affine base{cl_I(0), cl_I(0), true};
  for (;; ++x) {
    const cl_I x2 = cln::mod(x * x, modulus);
    const cl_I rhs = cln::mod(x * x2 + A * x2 + x, modulus);
    if (rhs == 0)
      continue;
    y = powmod(rhs, (1000003UL + 1) / 4, modulus);
    if (cln::mod(y * y, modulus) != rhs)
      continue;
    const Affine candidate{x, y, false};
    bool large_order = true;
    for (unsigned long k = 1; k <= 40; ++k) {
      if (affine_mul(k, candidate, A, modulus).infinity) {
        large_order = false;
        break;
      }
    }
    if (large_order) {
      base = candidate;
      break;
    }
  }
  const Point montgomery_base{x, cl_I(1)};

  // ladder(k) must agree with affine k*P for a range of k.
  for (unsigned long k = 1; k <= 40; ++k) {
    const Affine expected = affine_mul(k, base, A, modulus);
    check(!expected.infinity, "affine multiple is finite");
    const Point got = ladder(k, montgomery_base, A24, modulus);
    check(got.z != 0, "ladder result is finite");
    check(cln::mod(got.x - expected.x * got.z, modulus) == 0,
          "ladder matches affine scalar multiplication");
  }

  // xdbl must agree with affine doubling.
  for (unsigned long k = 1; k <= 10; ++k) {
    const Affine p = affine_mul(k, base, A, modulus);
    const Affine expected = affine_double(p, A, modulus);
    const Point got =
        xdbl(ladder(k, montgomery_base, A24, modulus), A24, modulus);
    check(cln::mod(got.x - expected.x * got.z, modulus) == 0,
          "xdbl matches affine doubling");
  }

  // xadd(P_i, P_j, P_{i-j}) must agree with affine (i+j)*P.
  const unsigned long pairs[][3] = {
      {3, 5, 2}, {7, 11, 4}, {13, 29, 16}, {6, 15, 9}, {20, 17, 3}};
  for (const auto &pair : pairs) {
    const unsigned long i = pair[0], j = pair[1], d = pair[2];
    const Point pi = ladder(i, montgomery_base, A24, modulus);
    const Point pj = ladder(j, montgomery_base, A24, modulus);
    const Point pd = ladder(d, montgomery_base, A24, modulus);
    const Affine expected = affine_mul(i + j, base, A, modulus);
    const Point got = xadd(pi, pj, pd, modulus);
    check(cln::mod(got.x - expected.x * got.z, modulus) == 0,
          "xadd matches affine addition");
  }
}

void test_ecm_on_composite() {
  // 499979 and 1000003 are both prime.  Small parameters and a handful of
  // deterministic seeds are enough for ECM to find one of them.
  const cl_I p(499979UL);
  const cl_I q(1000003UL);
  const cl_I n = p * q;
  const unsigned long b1 = 100;
  const unsigned long b2 = 1000;
  const std::vector<unsigned long> primes = primes_up_to(b1);
  const std::vector<bool> flags = sieve_interval(b1, b2);

  int found = 0;
  for (std::uint64_t seed = 1; seed <= 200; ++seed) {
    const cl_I f = ecm_curve(n, b1, b2, primes, flags, seed);
    if (f == 1)
      continue;
    ++found;
    check(f != n, "ECM returns a proper factor");
    check(cln::mod(n, f) == 0, "ECM factor divides n");
  }
  check(found > 0, "ECM finds at least one factor of a small semiprime");
}

} // namespace

int main() {
  test_modular_helpers();
  test_sieves();
  test_group_law();
  test_ecm_on_composite();

  if (failures == 0) {
    std::printf("all ECM unit tests passed\n");
    return 0;
  }
  std::fprintf(stderr, "%d test(s) failed\n", failures);
  return 1;
}
