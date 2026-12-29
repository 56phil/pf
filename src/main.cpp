// pf - prime factorization of arbitrary-precision integers, built on CLN.
//
// WHAT THIS PROGRAM DOES
// ----------------------
// Given an integer n, it prints the prime numbers whose product is n, for
// example  360 = 2^3 * 3^2 * 5.  "Arbitrary precision" means n may have
// thousands of digits: it is stored in a cl_I (CLN's integer type), not in
// a machine word.
//
// THE PIPELINE
// ------------
//   1. Trial division by the primes up to 10,000.  Cheap, removes small
//      factors and leaves a smaller cofactor.
//   2. A probable-prime test (CLN's isprobprime).  If the cofactor is
//      prime we are done; the test is also what tells us when to stop.
//   3. Pollard-Brent rho, under an iteration budget.  Good for factors up
//      to roughly 10-12 digits; see the long comment at pollard_brent.
//   4. ECM (elliptic-curve method), stages 1 and 2, for the factors that
//      rho cannot reach.  See src/ecm.hpp for the mathematics.
//   5. Recursion: every factor found is factored again, so we end up with
//      a list of primes (with repetition).
//
// There is no known algorithm that factors every number quickly; the
// methods above are chosen by the *size of the smallest factor*, which is
// what makes a number hard, not the size of the number itself.
//
// Input is read as decimal from argv, or whitespace-separated from stdin
// when no arguments are given.

#include "ecm.hpp"

#include <cln/integer.h>
#include <cln/integer_io.h>
#include <cln/numtheory.h>

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

using cln::cl_I;

namespace {

// Primes used for trial division.  10,000 is a tuning choice: larger values
// remove a few more factors but make every call do more divisions.
constexpr std::size_t kSieveLimit = 10000;

// Sieve of Eratosthenes, computed once on first use.
//
// The array "composite[i]" means "i has already been proven composite".
// When we reach an i that is not marked, i is prime, so we record it and
// cross out all multiples starting at i*i.  (Starting at i*i is enough:
// smaller multiples i*2, i*3, ... were crossed out by smaller primes.)
// The lambda runs once because it initialises a function-local static.
const std::vector<cl_I> &small_primes() {
  static const std::vector<cl_I> primes = [] {
    std::vector<bool> composite(kSieveLimit + 1, false);
    std::vector<cl_I> out;
    for (std::size_t i = 2; i <= kSieveLimit; ++i) {
      if (composite[i])
        continue;
      out.push_back(cl_I(static_cast<unsigned long>(i)));
      for (std::size_t j = i * i; j <= kSieveLimit; j += i)
        composite[j] = true;
    }
    return out;
  }();
  return primes;
}

// Probable-prime test.
//
// CLN's isprobprime runs probabilistic primality tests (Miller-Rabin and
// friends).  A "false" answer is certain (the number is composite); a
// "true" answer is not a mathematical proof but is wrong with negligible
// probability.  For a factorization tool that is the standard trade-off:
// proven primality of huge numbers is expensive, while a wrong "prime" is
// astronomically rare.
bool is_prime(const cl_I &n) {
  if (n < 2)
    return false;
  return cln::isprobprime(n);
}

// How many squarings we may do between two gcd calls inside rho.  A gcd is
// much more expensive than one multiplication, so we accumulate the product
// of several differences and take one gcd of the product instead; this
// keeps the number of gcds (and hence the cost) down.
constexpr unsigned long long kBatch = 128; // gcd batch size

// POLLARD-BRENT RHO
// -----------------
// Pick the polynomial f(x) = x^2 + c and iterate it modulo n:
//
//     x0, x1 = f(x0), x2 = f(x1), ...
//
// Modulo a prime factor p of n, this sequence lives in a finite set of p
// values, so it eventually repeats (the "rho" shape).  If xi == xj (mod p)
// then xi - xj is divisible by p, so gcd(|xi - xj|, n) reveals p.
//
// The birthday paradox says a repeat appears after about sqrt(p) steps, so
// the running time grows like sqrt(smallest factor).  That is fine for a
// 10-digit factor and hopeless for a 25-digit one -- hence ECM later.
//
// Brent's variant stores checkpoints and multiplies differences in batches;
// this avoids doing one gcd per step and roughly halves the work.
//
// Returns a non-trivial factor, or n if the budget ran out or this attempt
// failed.  The budget is essential: without it, rho would spin essentially
// forever on a hard cofactor.
cl_I pollard_brent(const cl_I &n, unsigned long c, unsigned long long budget) {
  const cl_I cc(c);
  const cl_I one(1);

  // y walks the sequence, x is a checkpoint, ys is used to backtrack if the
  // batched gcd returns the whole of n instead of a proper factor.
  cl_I y = 2 + cc;
  cl_I x = y;
  cl_I ys = y;
  cl_I q = one;
  cl_I g = one;

  unsigned long long ops = 0;
  unsigned long long r = 1; // length of the current "block"
  while (g == 1) {
    // Advance the checkpoint x to y, then run y forward r steps.
    x = y;
    for (unsigned long long i = 0; i < r; ++i) {
      y = cln::mod(y * y + cc, n);
      if (++ops > budget)
        return n;
    }

    // Compare x with each of the next r values of y.  Batch the
    // differences into q and do one gcd per batch.
    unsigned long long k = 0;
    while (k < r && g == 1) {
      ys = y;
      const unsigned long long lim =
          std::min<unsigned long long>(kBatch, r - k);
      for (unsigned long long i = 0; i < lim; ++i) {
        y = cln::mod(y * y + cc, n);
        q = cln::mod(q * cln::abs(x - y), n);
        if (++ops > budget)
          return n;
      }
      g = cln::gcd(q, n);
      k += lim;
    }
    r <<= 1; // double the block length, as in Brent's algorithm
  }

  if (g == n) {
    // The batch contained differences sharing both factors of n, so the
    // gcd swallowed everything.  Retry one difference at a time from the
    // last checkpoint until a proper factor appears.
    do {
      ys = cln::mod(ys * ys + cc, n);
      g = cln::gcd(cln::abs(x - ys), n);
    } while (g == 1);
  }
  return g;
}

// Try the cheap methods first, then hand the problem to ECM.
//
// The order matters.  Trial division and short rho runs cost microseconds;
// an ECM curve costs hundreds of milliseconds.  Running the cheap methods
// first is what keeps small inputs instant.
cl_I find_factor(const cl_I &n) {
  if (cln::evenp(n))
    return cl_I(2);

  // Trial division.  Once p*p > n, the remaining n has no factor <= sqrt(n)
  // and is therefore prime (this branch is only a safety net; callers test
  // primality before calling find_factor).
  for (const cl_I &p : small_primes()) {
    if (p * p > n)
      break;
    if (cln::mod(n, p) == 0)
      return p;
  }

  // Two short rho attempts.  The constant c changes the polynomial, so a
  // failed attempt is retried with a different one.  The budget limits the
  // work if the smallest factor is too large for rho.
  for (unsigned long c = 1; c <= 2; ++c) {
    const cl_I d = pollard_brent(n, c, 1ULL << 20);
    if (d != 1 && d != n)
      return d;
  }

  // Expensive but able to find much larger factors.
  return pf::ecm_find_factor(n);
}

// RECURSION
// ---------
// Factor n completely.  If n is prime we emit it.  Otherwise find one
// divisor d, factor d and n/d separately, and concatenate the two lists.
// Because each recursive call is on a strictly smaller number, the
// recursion terminates; repeated prime factors appear as repeated entries
// in the output vector.
void factor_into(const cl_I &n, std::vector<cl_I> &out) {
  if (n == 1)
    return;
  if (is_prime(n)) {
    out.push_back(n);
    return;
  }
  const cl_I d = find_factor(n);
  factor_into(d, out);
  // exquo is exact division: it throws if d does not divide n.  Since d
  // comes from a gcd or a trial division, this can only fail on a bug.
  factor_into(cln::exquo(n, d), out);
}

// Human-readable form: "2^3 * 3^2 * 5".
//
// Factor abs(n) (the sign is handled separately), sort the primes, then
// group equal neighbours and print an exponent when a prime repeats.
std::string format(const cl_I &n) {
  if (n == 0)
    return "0";

  std::vector<cl_I> factors;
  factor_into(cln::abs(n), factors);
  std::sort(factors.begin(), factors.end());

  std::string s;
  if (n < 0)
    s += "-1";
  for (std::size_t i = 0; i < factors.size();) {
    std::size_t j = i;
    while (j < factors.size() && factors[j] == factors[i])
      ++j;
    if (!s.empty())
      s += " * ";
    s += pf::decimal(factors[i]);
    const std::size_t count = j - i;
    if (count > 1) {
      s += "^";
      s += std::to_string(count);
    }
    i = j;
  }
  // n == 1 (or n == -1) has an empty factor list; print "1" then.
  if (s.empty())
    s += "1";
  return s;
}

} // namespace

int main(int argc, char **argv) {
  std::ios::sync_with_stdio(false);

  // Collect numbers from the command line, or from stdin if none were given.
  std::vector<std::string> inputs;
  if (argc > 1) {
    for (int i = 1; i < argc; ++i)
      inputs.emplace_back(argv[i]);
  } else {
    std::string token;
    while (std::cin >> token)
      inputs.push_back(std::move(token));
  }

  for (const std::string &token : inputs) {
    cl_I n;
    try {
      // CLN parses decimal (and a few other syntaxes) from a C string and
      // throws if the text is not a number.
      n = cl_I(token.c_str());
    } catch (const std::exception &) {
      std::cerr << "pf: not a valid integer: " << token << "\n";
      return 1;
    }

    // Check primality immediately after parsing.  This is a fast path: a
    // prime needs no factoring, and the test is cheap compared with running
    // the factorizer.  (0, 1 and negatives are not prime and fall through.)
    if (is_prime(n)) {
      std::cout << token << " = " << pf::decimal(n) << "\n";
      continue;
    }
    std::cout << token << " = " << format(n) << "\n";
  }
  return 0;
}
