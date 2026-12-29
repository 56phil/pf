// ECM -- the Lenstra elliptic-curve method -- stages 1 and 2.
//
// WHY ELLIPTIC CURVES?
// --------------------
// Pollard rho (in main.cpp) needs about sqrt(p) steps to find a factor p,
// which is hopeless once p has more than ~12 digits.  ECM is different: it
// builds an algebraic group whose size modulo p is a random number near p,
// and it succeeds when that size happens to be "smooth" -- a product of
// small primes.  The probability of smoothness depends on the *size* of the
// factor, but the running time grows much more slowly than sqrt(p), roughly
// exp(sqrt(ln p * ln ln p)).  That is what makes 20- to 30-digit factors
// reachable.
//
// THE IDEA IN ONE PARAGRAPH
// -------------------------
// Choose an elliptic curve E and a point P on it, both modulo n (the number
// we are factoring).  Let k be the product of all prime powers <= B1.  If,
// modulo a prime factor p of n, the order of P divides k, then [k]P is the
// point at infinity modulo p.  In the coordinates used below, "infinity"
// has Z = 0, so p divides the Z-coordinate we compute; a gcd with n then
// reveals p.  Stage 2 covers the case where the order has one prime factor
// q with B1 < q <= B2: it checks [q]Q for primes q in that range.
//
// CURVE AND COORDINATES
// ---------------------
// Montgomery curve:  B*y^2 = x^3 + A*x^2 + x.
// Only the x-coordinate matters for scalar multiplication, and storing it
// projectively as (X : Z) with x = X/Z avoids division: the point at
// infinity is Z = 0, and formulas exist that need only multiplications.
// The constant A24 below is (A+2)/4; it is the only curve parameter the
// doubling formula needs.
//
// THREADS
// -------
// CLN's cl_I reference count is a plain int, not an atomic, so cl_I objects
// must not be shared between threads.  Curves are independent, so instead
// of threads we fork worker processes.  Each worker parses its own copy of
// n from a decimal string; the only shared memory is an mmap'd stop flag.

#ifndef PF_ECM_HPP
#define PF_ECM_HPP

#include <cln/integer.h>
#include <cln/integer_io.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include <poll.h>
#include <signal.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

namespace pf {

using cln::cl_I;

// Convert a cl_I to a decimal string (used to hand factors between
// processes and to print results).
inline std::string decimal(const cl_I &x) {
  std::ostringstream oss;
  cln::fprintdecimal(oss, x);
  return oss.str();
}

// MODULAR ARITHMETIC
// ------------------
// All values below are kept in the range [0, n).  Addition and subtraction
// need a correction step: plain + or - can land outside [0, n), but one
// conditional add/subtract fixes it.  Multiplication needs a full mod.
inline cl_I addmod(const cl_I &a, const cl_I &b, const cl_I &n) {
  cl_I s = a + b;
  return s >= n ? s - n : s;
}

inline cl_I submod(const cl_I &a, const cl_I &b, const cl_I &n) {
  return a >= b ? a - b : a - b + n;
}

inline cl_I mulmod(const cl_I &a, const cl_I &b, const cl_I &n) {
  return cln::mod(a * b, n);
}

inline cl_I sqmod(const cl_I &a, const cl_I &n) { return cln::mod(a * a, n); }

// A point on the curve in projective coordinates: the affine x-coordinate
// is x/z.  z == 0 represents the point at infinity (the identity element
// of the group).
struct Point {
  cl_I x, z;
};

// DOUBLING: compute [2]P = P + P.
//
// With A24 = (A+2)/4 the standard Montgomery formulas are
//
//   t1 = X+Z,  t2 = X-Z
//   X2 = t1^2 * t2^2
//   Z2 = (t1^2 - t2^2) * (t2^2 + A24*(t1^2 - t2^2))
//
// Note that t1^2 - t2^2 = 4XZ, so Z2 = 4XZ * (t2^2 + A24*4XZ), as in the
// usual derivation.  Cost: four modular squarings/multiplications, no
// inversion.
inline Point xdbl(const Point &p, const cl_I &A24, const cl_I &n) {
  const cl_I t1 = addmod(p.x, p.z, n);
  const cl_I t2 = submod(p.x, p.z, n);
  const cl_I t1s = sqmod(t1, n);
  const cl_I t2s = sqmod(t2, n);
  const cl_I d = submod(t1s, t2s, n);
  return {mulmod(t1s, t2s, n), mulmod(d, addmod(t2s, mulmod(A24, d, n), n), n)};
}

// DIFFERENTIAL ADDITION: compute P+Q from P, Q and P-Q.
//
// On a Montgomery curve the sum's x-coordinate is determined by the three
// x-coordinates x(P), x(Q), x(P-Q).  That is why the extra "diff" argument
// is needed -- and why scalar multiplication can avoid inversions:
//
//   u = (Xp-Zp)(Xq+Zq)
//   v = (Xp+Zp)(Xq-Zq)
//   X(P+Q) = Zdiff * (u+v)^2
//   Z(P+Q) = Xdiff * (u-v)^2
inline Point xadd(const Point &p, const Point &q, const Point &diff,
                  const cl_I &n) {
  const cl_I u = mulmod(submod(p.x, p.z, n), addmod(q.x, q.z, n), n);
  const cl_I v = mulmod(addmod(p.x, p.z, n), submod(q.x, q.z, n), n);
  const cl_I s = addmod(u, v, n);
  const cl_I t = submod(u, v, n);
  return {mulmod(diff.z, sqmod(s, n), n), mulmod(diff.x, sqmod(t, n), n)};
}

// MONTGOMERY LADDER: compute [k]P for k >= 1.
//
// We process the bits of k from the most significant to the least.  The
// invariant is that r1 = r0 + P, so xadd can always be called with P as the
// difference.  For each bit, one doubling and one addition are performed,
// whichever of the two points needs them.  This is the standard way to do
// scalar multiplication with x-only coordinates.
inline Point ladder(unsigned long k, const Point &p, const cl_I &A24,
                    const cl_I &n) {
  if (k == 1)
    return p;
  Point r0 = p;
  Point r1 = xdbl(p, A24, n);
  int bits = 0;
  for (unsigned long t = k; t; t >>= 1)
    ++bits;
  for (int i = bits - 2; i >= 0; --i) {
    if ((k >> i) & 1UL) {
      r0 = xadd(r0, r1, p, n); // r0 += P
      r1 = xdbl(r1, A24, n);   // r1 = 2*r1
    } else {
      r1 = xadd(r0, r1, p, n); // r1 += P
      r0 = xdbl(r0, A24, n);   // r0 = 2*r0
    }
  }
  return r0;
}

// SplitMix64: a tiny deterministic pseudo-random generator.  ECM needs
// many unrelated curves; a fixed algorithm with a fixed seed keeps runs
// reproducible, which makes debugging and testing possible.
inline std::uint64_t splitmix64(std::uint64_t &state) {
  state += 0x9e3779b97f4a7c15ULL;
  std::uint64_t z = state;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Sieve of Eratosthenes returning every prime <= bound.
// composite[i] is set when i is found to be composite; the inner loop
// starts at i*i because smaller multiples have smaller prime factors and
// were already crossed out.
inline std::vector<unsigned long> primes_up_to(unsigned long bound) {
  std::vector<bool> composite(bound + 1, false);
  std::vector<unsigned long> primes;
  for (unsigned long i = 2; i <= bound; ++i) {
    if (composite[i])
      continue;
    primes.push_back(i);
    if (i * i <= bound)
      for (unsigned long j = i * i; j <= bound; j += i)
        composite[j] = true;
  }
  return primes;
}

// SEGMENTED SIEVE of the interval (low, high].
//
// We only need primality for numbers in one window, not for everything up
// to high, so we allocate one bit per number in the window.  As in the
// ordinary sieve, a prime p crosses out multiples; the first multiple
// inside the window is ceil((low+1)/p)*p, and we never need p beyond
// sqrt(high) because a larger p would have a small cofactor.
//
// Result index mapping: result[q - low - 1] is true iff q is prime.
inline std::vector<bool> sieve_interval(unsigned long low, unsigned long high) {
  std::vector<bool> is_prime(high - low, true);
  if (high <= low + 1)
    return is_prime;
  const unsigned long root =
      static_cast<unsigned long>(std::sqrt(static_cast<long double>(high))) + 1;
  for (unsigned long p : primes_up_to(root)) {
    if (p * p > high)
      break;
    unsigned long start = ((low + 1 + p - 1) / p) * p;
    if (start < p * p)
      start = p * p;
    for (unsigned long j = start; j <= high; j += p)
      if (j > low)
        is_prime[j - low - 1] = false;
  }
  return is_prime;
}

// ECM STAGE 2 -- standard continuation.
//
// After stage 1 we have Q = [k]P, where k contains every prime power <= B1.
// If a factor p of n was not found, the order of Q modulo p has no prime
// factor <= B1 (otherwise stage 1 would already have produced infinity).
// It may, however, have one prime factor q with B1 < q <= B2: then
// [q]Q = infinity mod p and we can find p.
//
// Checking every q separately would need a scalar multiplication each.
// Instead note that the odd numbers are consecutive, so the points
//
//     [q0]Q, [q0+2]Q, [q0+4]Q, ...
//
// form an arithmetic progression with difference [2]Q.  We can step through
// them with one differential addition per number: the difference needed for
// the step from [q]Q to [q+2]Q is the previous point [q-2]Q.  That is the
// whole trick.
//
// For every prime q encountered, multiply the Z-coordinate of [q]Q into an
// accumulator.  If p divides one of those Z's, then p divides the
// accumulator, and a gcd with n gives it.  Gcds are relatively expensive,
// so we batch 64 factors between gcd calls; the accumulator is reduced mod
// n each time, so it cannot grow without bound.
inline cl_I ecm_stage2(const cl_I &n, const Point &Q, const cl_I &A24,
                       unsigned long b1, unsigned long b2,
                       const std::vector<bool> &prime_flags) {
  if (b2 <= b1 + 2)
    return cl_I(1);

  // Smallest odd number strictly greater than b1.
  unsigned long q0 = b1 + 1;
  if ((q0 & 1UL) == 0)
    ++q0; // first odd > b1
  if (q0 <= b1)
    q0 += 2;
  if (q0 > b2)
    return cl_I(1);

  // Three starting points for the walk.
  const Point step = xdbl(Q, A24, n);     // [2]Q
  Point prev = ladder(q0 - 2, Q, A24, n); // [q0-2]Q
  Point cur = ladder(q0, Q, A24, n);      // [q0]Q

  cl_I acc(1);
  unsigned batch = 0;
  for (unsigned long q = q0;; q += 2) {
    // prime_flags[q - b1 - 1] tells whether q is prime.
    if (prime_flags[q - b1 - 1]) {
      acc = mulmod(acc, cur.z, n);
      if (++batch == 64) {
        const cl_I g = cln::gcd(acc, n);
        if (g != 1)
          return g != n ? g : cl_I(1);
        acc = cl_I(1);
        batch = 0;
      }
    }
    if (q + 2 > b2)
      break;
    // [q+2]Q = [q]Q + [2]Q, and the difference is [q-2]Q = prev.
    const Point next = xadd(cur, step, prev, n);
    prev = cur;
    cur = next;
  }
  if (batch != 0) {
    const cl_I g = cln::gcd(acc, n);
    if (g != 1)
      return g != n ? g : cl_I(1);
  }
  return cl_I(1);
}

// SUYAMA PARAMETRISATION.
//
// We need a curve and a point without searching: pick a small integer sigma,
// set u = sigma^2 - 5, v = 4*sigma, and use the point (u^3 : v^3) on the
// curve whose A24 is
//
//     A24 = (v-u)^3 * (3u+v) / (16 * u^3 * v)   (mod n).
//
// This produces a valid Montgomery curve automatically.  The division is a
// modular inverse.  If the denominator shares a factor with n, the inverse
// does not exist -- but that "failure" already hands us a factor of n, so
// we return it.  Otherwise we return 0 and fill P and A24.
inline cl_I curve_setup(const cl_I &n, std::uint64_t seed, Point &P,
                        cl_I &A24) {
  // sigma must not be 0, 1, or 5; shifting small seeds avoids those cases.
  cl_I sigma = cln::mod(cl_I(seed), n);
  if (sigma < 6)
    sigma = sigma + 6;

  const cl_I u = submod(sqmod(sigma, n), cl_I(5), n);
  const cl_I v = cln::mod(cl_I(4) * sigma, n);
  const cl_I u3 = mulmod(u, sqmod(u, n), n);
  const cl_I v3 = mulmod(v, sqmod(v, n), n);

  // A24 = (v-u)^3 (3u+v) / (16 u^3 v)   [Suyama parametrisation]
  const cl_I den = mulmod(cl_I(16), mulmod(u3, v, n), n);
  cl_I inv, unused;
  cl_I g = cln::xgcd(den, n, &inv, &unused);
  if (g != 1)
    return g; // gcd(den, n) is a factor of n (possibly n itself)
  inv = cln::mod(inv, n);

  const cl_I three_u = addmod(addmod(u, u, n), addmod(u, v, n), n); // 3u + v
  const cl_I diff = submod(v, u, n);
  const cl_I num = mulmod(mulmod(diff, sqmod(diff, n), n), three_u, n);
  A24 = mulmod(num, inv, n);
  P = {u3, v3};
  return cl_I(0);
}

// ONE ECM CURVE: stage 1, then stage 2 if stage 1 did not already succeed.
//
// Stage 1 multiplies P by the product of all prime powers <= b1.  Doing it
// prime by prime, with a ladder for p^a, is cheaper than building the
// enormous product k first and then doing one huge scalar multiplication:
// the total number of ladder steps is the same, but we never store a
// gigabyte-sized integer.
inline cl_I ecm_curve(const cl_I &n, unsigned long b1, unsigned long b2,
                      const std::vector<unsigned long> &primes,
                      const std::vector<bool> &prime_flags,
                      std::uint64_t seed) {
  Point p;
  cl_I A24;
  cl_I g = curve_setup(n, seed, p, A24);
  if (g != 0)
    return g != n ? g : cl_I(1);

  for (unsigned long prime : primes) {
    // Largest power of prime that is <= b1.
    unsigned long power = prime;
    while (power <= b1 / prime)
      power *= prime;
    p = ladder(power, p, A24, n);
  }

  // Infinity modulo a factor p means the Z-coordinate is divisible by p.
  g = cln::gcd(p.z, n);
  if (g != 1)
    return g != n ? g : cl_I(1);
  return ecm_stage2(n, p, A24, b1, b2, prime_flags);
}

// Escalating ECM: start with cheap parameters and grow B1 when a level
// fails.  A small factor is usually found by the first level; a large one
// needs larger B1 (more smoothness) and more curves (more random group
// orders to try).
//
// Curves are independent, so they are distributed over forked workers.  The
// parent starts all workers and waits for the first one to report a factor;
// the others see the shared stop flag and exit.
inline cl_I ecm_find_factor(const cl_I &n) {
  // Workers cannot share cl_I objects, so the number travels as a string.
  const std::string ns = decimal(n);

  // (B1, number of curves) levels.  B2 is chosen as 10*B1 below.
  static const struct {
    unsigned long b1;
    unsigned curves;
  } levels[] = {
      {11000, 128},
      {50000, 384},
      {250000, 1024},
      {1000000, 1536},
  };
  constexpr unsigned num_levels = sizeof(levels) / sizeof(levels[0]);

  for (unsigned level = 0;; ++level) {
    const unsigned idx = std::min(level, num_levels - 1);
    const unsigned long b1 = levels[idx].b1;
    // After the table is exhausted, keep the last B1 but try more curves.
    const unsigned curves =
        levels[idx].curves *
        (level < num_levels ? 1u : 1u + (level - num_levels + 1));

    // Stage 1 primes and the stage 2 sieve are shared read-only by all
    // workers; they contain no cl_I, so this is safe.
    const std::vector<unsigned long> primes = primes_up_to(b1);
    const unsigned long b2 = b1 * 10;
    const std::vector<bool> prime_flags = sieve_interval(b1, b2);

    unsigned hw = 8;
    const long online = sysconf(_SC_NPROCESSORS_ONLN);
    if (online > 0)
      hw = static_cast<unsigned>(online);
    if (const char *env = std::getenv("PF_THREADS")) {
      const int value = std::atoi(env);
      hw = value > 0 ? static_cast<unsigned>(value) : 1u;
    }
    const unsigned workers =
        std::max(1u, std::min<unsigned>(curves, std::min<unsigned>(hw, 16)));

    // Shared stop flag.  It lives in MAP_SHARED memory so a write by one
    // process is visible to the others.  It is a plain int (not std::atomic)
    // because atomic operations are not guaranteed across processes on all
    // platforms; a plain shared int is what POSIX gives us here.
    int *stop =
        static_cast<int *>(mmap(nullptr, sizeof(int), PROT_READ | PROT_WRITE,
                                MAP_SHARED | MAP_ANONYMOUS, -1, 0));
    if (stop == MAP_FAILED)
      continue;
    *stop = 0;

    std::vector<int> read_fds(workers, -1);
    std::vector<pid_t> pids(workers, -1);
    bool fork_ok = true;

    // Create one pipe and one child per worker.
    for (unsigned w = 0; w < workers; ++w) {
      int fds[2];
      if (pipe(fds) != 0) {
        fork_ok = false;
        break;
      }
      const pid_t pid = fork();
      if (pid < 0) {
        close(fds[0]);
        close(fds[1]);
        fork_ok = false;
        break;
      }
      if (pid == 0) {
        // CHILD: owns only its own write end.  Close the parent's ends so
        // that the parent sees EOF when the child exits.
        close(fds[0]);
        for (unsigned i = 0; i < workers; ++i)
          if (read_fds[i] >= 0)
            close(read_fds[i]);
        cl_I local = cl_I(ns.c_str()); // private copy: no cl_I sharing
        std::uint64_t seed = 0x243f6a8885a308d3ULL ^
                             (static_cast<std::uint64_t>(level + 1) << 32) ^
                             (static_cast<std::uint64_t>(w) << 16);
        // Worker w handles curves w, w+workers, w+2*workers, ...
        for (unsigned curve = w; curve < curves; curve += workers) {
          if (*stop)
            _exit(0);
          splitmix64(seed);
          const cl_I f = ecm_curve(local, b1, b2, primes, prime_flags, seed);
          if (f != 1 && f != local) {
            std::string line = decimal(f);
            line.push_back('\n');
            ssize_t ignored = write(fds[1], line.data(), line.size());
            (void)ignored;
            *stop = 1;
            _exit(0);
          }
        }
        _exit(0); // _exit, not exit: do not flush the parent's buffers
      }
      pids[w] = pid;
      read_fds[w] = fds[0];
      close(fds[1]);
    }

    if (!fork_ok) {
      // Fork/pipe failure: run the level serially in this process.  Slower,
      // but keeps the program correct in constrained environments.
      for (unsigned w = 0; w < workers; ++w) {
        if (pids[w] > 0)
          kill(pids[w], SIGTERM);
        if (read_fds[w] >= 0)
          close(read_fds[w]);
        if (pids[w] > 0)
          waitpid(pids[w], nullptr, 0);
      }
      munmap(stop, sizeof(int));
      cl_I local = cl_I(ns.c_str());
      std::uint64_t seed = 0x243f6a8885a308d3ULL ^ (level + 1);
      for (unsigned curve = 0; curve < curves; ++curve) {
        splitmix64(seed);
        const cl_I f = ecm_curve(local, b1, b2, primes, prime_flags, seed);
        if (f != 1 && f != local)
          return f;
      }
      continue;
    }

    // PARENT: wait until any worker reports a factor.  poll() blocks until
    // one of the pipes has data (a worker found a factor) or reaches EOF
    // (that worker finished without one).
    std::string found;
    std::vector<struct pollfd> fds;
    for (int fd : read_fds)
      if (fd >= 0)
        fds.push_back({fd, POLLIN, 0});

    while (!fds.empty() && found.empty()) {
      const int ready = poll(fds.data(), fds.size(), -1);
      if (ready < 0) {
        if (errno == EINTR)
          continue; // interrupted by a signal; just poll again
        break;
      }
      for (std::size_t i = 0; i < fds.size();) {
        if (fds[i].revents & (POLLIN | POLLHUP)) {
          char buffer[512];
          const ssize_t got = read(fds[i].fd, buffer, sizeof buffer);
          if (got > 0) {
            found.append(buffer, static_cast<std::size_t>(got));
            if (found.find('\n') != std::string::npos) {
              // The child sends one line: the factor and a newline.
              found.resize(found.find('\n'));
              *stop = 1; // tell the other workers to stop
              break;
            }
          } else {
            // EOF: this worker finished without a factor.  Forget its fd.
            close(fds[i].fd);
            for (int &fd : read_fds)
              if (fd == fds[i].fd)
                fd = -1;
            fds.erase(fds.begin() + static_cast<std::ptrdiff_t>(i));
            continue;
          }
        }
        ++i;
      }
    }

    // Clean up: stop the workers, reap them, close pipes, release memory.
    if (!found.empty())
      *stop = 1;
    for (unsigned w = 0; w < workers; ++w) {
      if (pids[w] > 0)
        kill(pids[w], SIGTERM);
    }
    for (unsigned w = 0; w < workers; ++w) {
      if (pids[w] > 0)
        waitpid(pids[w], nullptr, 0);
    }
    for (unsigned w = 0; w < workers; ++w)
      if (read_fds[w] >= 0)
        close(read_fds[w]);
    munmap(stop, sizeof(int));

    if (!found.empty())
      return cl_I(found.c_str());
    // No factor at this level: fall through to the next, larger B1.
  }
}

} // namespace pf

#endif // PF_ECM_HPP
