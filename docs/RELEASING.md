# Releasing Krisite & Publishing Binary Python Wheels

Krisite ships a pure C11 ABI shared library (`libkrisite_c.{so,dylib,dll}`) wrapped by a zero-dependency Python `ctypes` module (`python/krisite/`). Because the wheel embeds only the C11 ABI library (no CPython C-API symbols), `setup.py` tags each build as **`py3-none-<platform>`** — a single wheel per OS/architecture works across **all Python 3.8–3.14 versions**.

## Local Build & Isolated Verification

Build and smoke-test a self-contained wheel locally:

```bash
python scripts/build_wheel.py
```

If you already compiled `libkrisite_c.so` (or `.dylib`/`.dll`) separately:

```bash
python scripts/build_wheel.py --prebuilt /path/to/libkrisite_c.so
```

`scripts/build_wheel.py` creates a fresh temporary virtual environment with `KRISITE_C_LIB` unset, installs the generated `krisite-*-py3-none-*.whl`, and verifies exact CSG (`assume_nsi=True`), variable-radius CAD fillet, and `.krs` compression end-to-end.

## Automated PyPI Publishing via GitHub Actions (`cibuildwheel` + Trusted Publishers)

`pyproject.toml` already defines `[tool.cibuildwheel]` targeting Linux (`manylinux_2_28` x86_64), macOS (`arm64` + `x86_64`), and Windows (`AMD64`).

To enable automated tag-triggered PyPI releases:
1. Configure a **Trusted Publisher** on PyPI (`https://pypi.org/manage/account/publishing/`) for `cetusk/Krisite` pointing to workflow `release-wheels.yml` and environment `pypi`.
2. Add `.github/workflows/release-wheels.yml` using `pypa/cibuildwheel` and `pypa/gh-action-pypi-publish`:

```yaml
name: Build & Publish Wheels
on:
  release:
    types: [published]
  workflow_dispatch:

jobs:
  build_wheels:
    runs-on: ${{ matrix.os }}
    strategy:
      fail-fast: false
      matrix:
        os: [ubuntu-24.04, macos-14, windows-2022]
    steps:
      - uses: actions/checkout@v4
      - uses: pypa/cibuildwheel@v2.22
      - uses: actions/upload-artifact@v4
        with:
          name: wheels-${{ matrix.os }}
          path: ./wheelhouse/*.whl

  publish:
    needs: build_wheels
    if: github.event_name == 'release'
    runs-on: ubuntu-24.04
    environment: pypi
    permissions:
      id-token: write
    steps:
      - uses: actions/download-artifact@v4
        with:
          pattern: wheels-*
          merge-multiple: true
          path: dist/
      - uses: pypa/gh-action-pypi-publish@release/v1
```
