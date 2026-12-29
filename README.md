# pf

[![CI](https://github.com/56phil/pf/actions/workflows/ci.yml/badge.svg)](https://github.com/56phil/pf/actions/workflows/ci.yml)

`pf` factors arbitrary-precision integers into primes. It is a small C++23
command-line program built on [CLN](https://www.ginac.de/CLN/), so inputs
are limited only by memory, not by machine word size.

```text
$ ./pf 360
360 = 2^3 * 3^2 * 5

$ ./pf 18446744073709551617
18446744073709551617 = 274177 * 67280421310721
```

## Requirements

- A C++23 compiler (Clang or GCC)
- CLN 1.3 or newer, plus `pkg-config`
- GNU Make, or CMake 3.20 or newer

Install the dependencies:

```sh
# macOS (Homebrew)
brew install cln pkg-config

# Debian / Ubuntu
sudo apt install libcln-dev pkg-config g++ make cmake

# Arch Linux
sudo pacman -S cln pkgconf gcc make cmake
```

## Build

With Make:

```sh
make            # produces ./pf
make clean      # removes ./pf and the generated compile_commands.json
```

With CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/pf 360
```

The CMake build exports `build/compile_commands.json` automatically. For the
Make build, generate one at the repository root for clangd/editor tooling:

```sh
make compdb
```

## Usage

Pass one or more integers as arguments, or send whitespace-separated
integers on standard input:

```sh
./pf 2 97 360 -60 0 1
printf '12345678901234567890\n-97\n' | ./pf
```

Output is one line per input:

```text
<token> = <factorization>
```

Each prime factor is printed with `^` and an exponent when it repeats.
Values are read as decimal with an optional sign:

- `0 = 0`
- `1 = 1`, `-1 = -1`
- Negative inputs print `-1 * ...`, for example `-60 = -1 * 2^2 * 3 * 5`
- Leading zeros and a leading `+` are accepted; the parsed value is printed
  in the factorization (`0007 = 7`)

Invalid input is reported on standard error and the program exits with
status 1 without processing the remaining arguments.

### Worker processes

ECM curves run in parallel. By default `pf` uses the number of online CPUs,
capped at 16. Override the number of worker processes with `PF_THREADS`:

```sh
PF_THREADS=4 ./pf 655367777777777777777777777777777777777377777777777777777777773
```

## Releases

Pushing a `v*` tag runs `.github/workflows/release.yml`, which builds and
tests Linux binaries (x86_64 and arm64) and publishes
`pf-<tag>-<os>-<arch>.tar.gz` archives (binary, README, LICENSE) on a GitHub
Release. macOS builds are best-effort: when a macOS runner is available the
binary is attached to the same release, but capacity-constrained macOS
runners never block the Linux release. The archives link against CLN at
runtime, so install CLN with `brew install cln` or your distribution's
package before running them.

The workflow can also be started manually; that builds the binaries without
publishing a release.

## Tests

With Make:

```sh
make test
```

This builds and runs the unit tests, then the CLI integration tests. With
CMake, the same tests are registered with CTest:

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

- `tests/test_ecm.cpp` checks the modular helpers, both sieves, the
  Montgomery group law (against independent affine arithmetic on a small
  prime field), and ECM on a small semiprime.
- `tests/cli.sh` checks exact output for primes, composites, negative values,
  leading zeros, stdin input, multiple arguments, and the invalid-input exit
  status.

Formatting is enforced with `.clang-format` in CI. Locally:

```sh
make format        # rewrite sources in place
make format-check  # fail if sources are not formatted
```

## How it works

`pf` picks the cheapest method that can make progress, then recurses on every
factor it finds:

1. **Trial division** by primes up to 10,000.
2. **Probable-prime test** via `cln::isprobprime`. A prime input needs no
   factoring and takes the fast path.
3. **Pollard–Brent rho**, with a bounded iteration budget, for small and
   medium factors. Its cost grows like the square root of the smallest
   factor.
4. **ECM** (Lenstra's elliptic-curve method), stages 1 and 2, for factors
   that rho cannot reach. Curves are distributed over forked worker
   processes; each parses its own copy of the number because CLN's `cl_I`
   reference counts are not thread-safe.
5. **Recursion** until every remaining piece is prime.

The mathematics behind ECM is documented in `src/ecm.hpp`; the pipeline and
rho are documented in `src/main.cpp`.

## Limitations

- Primality is *probable*, not proven: `cln::isprobprime` is wrong with
  negligible probability on composite inputs, and a reported "prime" is not a
  certificate.
- ECM is probabilistic and can be slow on balanced semiprimes with two large
  factors. Factorization is not known to have a polynomial-time algorithm;
  no implementation can guarantee a fast answer for every input.
- Trial division and rho are deterministic; ECM's curve sequence is
  deterministic for a given input and level, so runs are reproducible.

## License

MIT — see [LICENSE](LICENSE).

## Layout

```text
.
├── .clang-format         code style, checked in CI
├── CMakeLists.txt      CMake build, exports compile database
├── Makefile            Make build and `make compdb`
├── src/
│   ├── main.cpp        CLI, trial division, rho, recursion, formatting
│   └── ecm.hpp         ECM stages 1 and 2, sieve, forked workers
├── tests/
│   ├── test_ecm.cpp    unit tests for ECM arithmetic
│   └── cli.sh          end-to-end CLI tests
└── README.md
```

Generated artifacts (`pf`, `test_ecm`, `build/`, `compile_commands.json`) are
ignored by Git.
