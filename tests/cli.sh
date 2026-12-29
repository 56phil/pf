#!/bin/sh
# End-to-end tests for the pf command-line interface.
# Usage: tests/cli.sh [path-to-pf]

set -u

bin=${1:-./pf}
failures=0

fail() {
  echo "FAIL: $1"
  failures=$((failures + 1))
}

# check DESCRIPTION EXPECTED ARGS...
check() {
  desc=$1
  expected=$2
  shift 2
  got=$("$bin" "$@") || { fail "$desc (nonzero exit)"; return; }
  if [ "$got" != "$expected" ]; then
    fail "$desc"
    printf '  expected: %s\n  got:      %s\n' "$expected" "$got"
  fi
}

check "zero" "0 = 0" 0
check "one" "1 = 1" 1
check "minus one" "-1 = -1" -1
check "small composite" "360 = 2^3 * 3^2 * 5" 360
check "negative composite" "-60 = -1 * 2^2 * 3 * 5" -60
check "prime" "97 = 97" 97
check "negative prime" "-97 = -1 * 97" -97
check "leading zeros" "0007 = 7" 0007
check "explicit plus" "+7 = 7" +7
check "prime square" "1000000014000000049 = 1000000007^2" 1000000014000000049
check "Fermat factor" "18446744073709551617 = 274177 * 67280421310721" \
  18446744073709551617
check "Mersenne prime" \
  "170141183460469231731687303715884105727 = 170141183460469231731687303715884105727" \
  170141183460469231731687303715884105727
check "ECM semiprime" \
  "1000000000000278000000000008917 = 1000000000000037 * 1000000000000241" \
  1000000000000278000000000008917

# Several arguments are processed in order.
expected=$(printf '2 = 2\n360 = 2^3 * 3^2 * 5')
got=$("$bin" 2 360) || fail "multiple arguments (nonzero exit)"
[ "$got" = "$expected" ] || { fail "multiple arguments"; \
  printf '  expected: %s\n  got:      %s\n' "$expected" "$got"; }

# Input from stdin, one number per line.
expected=$(printf '360 = 2^3 * 3^2 * 5\n-97 = -1 * 97')
got=$(printf '360\n-97\n' | "$bin") || fail "stdin (nonzero exit)"
[ "$got" = "$expected" ] || { fail "stdin"; \
  printf '  expected: %s\n  got:      %s\n' "$expected" "$got"; }

# Invalid input: message on stderr, nothing on stdout, exit status 1.
got=$("$bin" abc 2>/dev/null)
status=$?
[ "$status" -eq 1 ] || fail "invalid input exits with status 1 (got $status)"
[ -z "$got" ] || fail "invalid input produces no stdout"

if [ "$failures" -eq 0 ]; then
  echo "all CLI tests passed"
  exit 0
fi
echo "$failures CLI test(s) failed"
exit 1
