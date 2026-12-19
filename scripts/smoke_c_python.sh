#!/usr/bin/env bash
# Smoke test for Krisite C11 ABI shared library (libkrisite_c) and Python bindings/CLI.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${1:-/tmp/krisite_c_api_smoke}"

cmake -S "${ROOT_DIR}" -B "${BUILD_DIR}" \
  -DCMAKE_BUILD_TYPE=Release \
  -DKRISITE_BUILD_TESTS=OFF \
  -DKRISITE_BUILD_C_API=ON
cmake --build "${BUILD_DIR}" --target krisite_c -j"$(nproc 2>/dev/null || echo 4)"

cc -std=c11 -O2 -Wall -Wextra -Werror -pedantic \
  -I"${ROOT_DIR}/include" "${ROOT_DIR}/tests/c_api/test_c_api.c" \
  -L"${BUILD_DIR}" -Wl,-rpath,"${BUILD_DIR}" -lkrisite_c -lm \
  -o "${BUILD_DIR}/test_c_api"
"${BUILD_DIR}/test_c_api"

PYTHONPATH="${ROOT_DIR}/python" \
KRISITE_C_LIB="${BUILD_DIR}/libkrisite_c.so" \
  python3 -m krisite --version

PYTHONPATH="${ROOT_DIR}/python" \
KRISITE_C_LIB="${BUILD_DIR}/libkrisite_c.so" \
  python3 "${ROOT_DIR}/tests/c_api/test_python_api.py"

echo "smoke_c_python.sh: ALL PASS"
