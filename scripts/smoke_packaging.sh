#!/usr/bin/env bash
# Krisite packaging smoke test: cmake --install + find_package(Krisite) + FetchContent
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

echo "=== 1. Install + find_package(Krisite) ==="
cmake -S "$ROOT_DIR" -B "$TMP_DIR/build-inst" -DCMAKE_BUILD_TYPE=Release \
  -DKRISITE_BUILD_TESTS=OFF -DKRISITE_INSTALL=ON
cmake --install "$TMP_DIR/build-inst" --prefix "$TMP_DIR/prefix"
cmake -S "$ROOT_DIR/examples" -B "$TMP_DIR/build-find" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$TMP_DIR/prefix"
cmake --build "$TMP_DIR/build-find" -j
"$TMP_DIR/build-find/krisite_example_basic_boolean"

echo "=== 2. FetchContent consumer ==="
mkdir -p "$TMP_DIR/fc-src"
cat > "$TMP_DIR/fc-src/CMakeLists.txt" << 'EOF'
cmake_minimum_required(VERSION 3.20)
project(KrisiteFetchContentSmoke LANGUAGES CXX)
include(FetchContent)
FetchContent_Declare(Krisite SOURCE_DIR "${KRISITE_SRC_DIR}")
set(KRISITE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(KRISITE_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(Krisite)
add_executable(fc_smoke "${KRISITE_SRC_DIR}/examples/basic_boolean.cpp")
target_link_libraries(fc_smoke PRIVATE Krisite::krisite)
target_compile_features(fc_smoke PRIVATE cxx_std_20)
EOF
cmake -S "$TMP_DIR/fc-src" -B "$TMP_DIR/fc-build" -DCMAKE_BUILD_TYPE=Release \
  -DKRISITE_SRC_DIR="$ROOT_DIR"
cmake --build "$TMP_DIR/fc-build" -j
"$TMP_DIR/fc-build/fc_smoke"
echo "=== Packaging smoke PASSED ==="
