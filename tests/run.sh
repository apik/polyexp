#!/bin/sh
set -eu

fail() {
    echo "tests: $*" >&2
    exit 1
}

run_success() {
    name="$1"
    flags="${2:-}"
    input="tests/fixtures/$name.input"
    expected="tests/fixtures/$name.expected"
    actual="/tmp/polyexp-$name.out"
    ./polyexp -q $flags "$input" > "$actual" 2> "/tmp/polyexp-$name.err" || fail "$name failed unexpectedly"
    cmp -s "$expected" "$actual" || {
        echo "expected:" >&2
        cat "$expected" >&2
        echo "actual:" >&2
        cat "$actual" >&2
        fail "$name stdout mismatch"
    }
}

run_failure() {
    name="$1"
    input="tests/fixtures/$name.input"
    expected="tests/fixtures/$name.stderr"
    actual="/tmp/polyexp-$name.err"
    if ./polyexp -q "$input" > "/tmp/polyexp-$name.out" 2> "$actual"; then
        fail "$name succeeded unexpectedly"
    fi
    grep -F -q "$(cat "$expected")" "$actual" || {
        echo "expected stderr substring:" >&2
        cat "$expected" >&2
        echo "actual stderr:" >&2
        cat "$actual" >&2
        fail "$name stderr mismatch"
    }
}

run_success one_loop
run_success scaleless
run_success asy_large_momentum_equal_masses
run_success asy_large_momentum_massless
run_success asy_large_momentum_equal_masses_asy "--asy"
run_success asy_large_momentum_massless_asy "--asy"
run_success hard_os_3_asy "--asy"
run_success hard_os_asy "--asy"

./polyexp -q - < tests/fixtures/one_loop.input > /tmp/polyexp-stdin.out 2> /tmp/polyexp-stdin.err || fail "stdin failed unexpectedly"
cmp -s tests/fixtures/one_loop.expected /tmp/polyexp-stdin.out || fail "stdin stdout mismatch"

run_failure unknown_symbol
run_failure bad_arity

echo "tests: ok"
