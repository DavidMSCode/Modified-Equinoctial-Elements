# Modified-Equinoctial-Elements
Functions for computing and converting between modified equinoctial elements, inertial cartesian coordinates, and radial transverse normal coordinates.

## Build

Use CMake 3.18 or later and a C++17 compiler. CMake uses an installed Eigen package
if it finds one and downloads Eigen 5.0.1 otherwise. For a custom installation,
set `Eigen3_DIR` to the directory containing `Eigen3Config.cmake`.

```sh
cmake -S . -B build
cmake --build build
```

From the build directory, run `ctest --output-on-failure` to check the library's version output.
