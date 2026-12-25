#!/bin/sh
# needs python3 with numpy, sympy, mpmath, python-flint, and rustc; about one minute
export OMP_NUM_THREADS=1
rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o rounding_fuzz rounding_fuzz.rs; rustc --edition 2021 -C opt-level=3 -o tensor_tests tensor_tests.rs
for f in e6_constant r3_constant endpoints taylor_bound taylor_bound_test overflow_test shift_formula ranks; do echo "## $f"; python3 $f.py & wait $!; done
echo "## rounding_fuzz"; ./rounding_fuzz; echo "## tensor_tests"; ./tensor_tests; echo "## half_test"; python3 half_test.py 500 4
