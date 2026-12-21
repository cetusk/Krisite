"""CMake-backed setuptools build for Krisite (bundles libkrisite_c inside krisite/_lib/).

Because the Python binding uses stdlib ctypes over the pure C11 ABI (`libkrisite_c`),
a single compiled binary wheel per OS/arch is tagged `py3-none-<platform>` and works
across all Python 3.8+ interpreters without recompiling per Python minor version.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

from setuptools import Extension, find_packages, setup
from setuptools.command.build_ext import build_ext

try:
    from setuptools.command.bdist_wheel import bdist_wheel as _bdist_wheel
except ImportError:
    try:
        from wheel.bdist_wheel import bdist_wheel as _bdist_wheel
    except ImportError:
        _bdist_wheel = None


class CMakeExtension(Extension):
    def __init__(self, name: str) -> None:
        super().__init__(name, sources=[])


class CMakeBuild(build_ext):
    def build_extension(self, ext: Extension) -> None:
        if os.environ.get("KRISITE_SKIP_CMAKE") == "1":
            return

        root_dir = Path(__file__).resolve().parent
        lib_name = (
            "krisite_c.dll"
            if sys.platform == "win32"
            else ("libkrisite_c.dylib" if sys.platform == "darwin" else "libkrisite_c.so")
        )
        ext_out_dir = Path(self.get_ext_fullpath(ext.name)).resolve().parent / "_lib"
        ext_out_dir.mkdir(parents=True, exist_ok=True)

        # Allow reusing a prebuilt libkrisite_c when building wheels without CMake
        prebuilt = os.environ.get("KRISITE_PREBUILT_C_LIB")
        if prebuilt and Path(prebuilt).is_file():
            shutil.copy2(prebuilt, ext_out_dir / lib_name)
            return

        build_tmp = Path(self.build_temp).resolve() / "krisite_cmake"
        build_tmp.mkdir(parents=True, exist_ok=True)

        cfg = "Debug" if self.debug else "Release"
        coord_bits = os.environ.get("KRISITE_COORD_BITS", "26")
        cmake_args = [
            f"-DCMAKE_BUILD_TYPE={cfg}",
            f"-DKRISITE_COORD_BITS={coord_bits}",
            "-DKRISITE_BUILD_TESTS=OFF",
            "-DKRISITE_BUILD_BENCH=OFF",
            "-DKRISITE_BUILD_EXAMPLES=OFF",
            "-DKRISITE_BUILD_C_API=ON",
        ]
        if shutil.which("ninja") and sys.platform != "win32":
            cmake_args.extend(["-G", "Ninja"])

        subprocess.run(["cmake", str(root_dir), *cmake_args], cwd=build_tmp, check=True)
        build_cmd = ["cmake", "--build", ".", "--target", "krisite_c", "--config", cfg]
        if os.cpu_count():
            build_cmd.extend(["-j", str(os.cpu_count())])
        subprocess.run(build_cmd, cwd=build_tmp, check=True)

        found = list(build_tmp.rglob(lib_name))
        if not found:
            raise RuntimeError(f"Built library {lib_name} not found under {build_tmp}")
        shutil.copy2(found[0], ext_out_dir / lib_name)


cmdclass: dict[str, type] = {"build_ext": CMakeBuild}
if _bdist_wheel is not None:

    class CTypesBdistWheel(_bdist_wheel):  # type: ignore[misc]
        def finalize_options(self) -> None:
            super().finalize_options()
            self.root_is_pure = False

        def get_tag(self) -> tuple[str, str, str]:
            _, _, plat = super().get_tag()
            return ("py3", "none", plat)

    cmdclass["bdist_wheel"] = CTypesBdistWheel


setup(
    package_dir={"": "python"},
    packages=find_packages(where="python"),
    ext_modules=(
        []
        if os.environ.get("KRISITE_SKIP_CMAKE") == "1"
        else [CMakeExtension("krisite._krisite_c_build")]
    ),
    cmdclass=cmdclass,
    include_package_data=True,
    zip_safe=False,
)
