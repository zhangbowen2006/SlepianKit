# Third-party notices

SlepianKit's original MoonBit, scripts and user interface are provided under the root MIT license. The numerical algorithms have published literature; their use does not imply approval by SciPy, NOAA or MoonBit.

The compiled standalone Wasm, Wasm viewer and JavaScript-based offline lab include compiled portions of [moonbitlang/core](https://github.com/moonbitlang/core). The project does not modify or redistribute the compiler. The installed core library's [Apache 2.0 license](licenses/MoonBit-Core-LICENSE.txt) and [third-party notices](licenses/MoonBit-Core-NOTICE.txt) are included. Both offline page builders include these notices in the single-file distribution.

The historical hourly gauge series is provided by NOAA/NOS/CO-OPS. The source, transformations and terms for the included CSV are recorded in [the data note](docs/noaa.md). It is independent of the MIT license on the project.

NumPy and SciPy are **test dependencies** installed by the reviewer and are not redistributed here. The recording compatibility check reads eight WAVE fixtures from the installed SciPy release and records their names and comparison results. These files are not copied into the project. See [the algorithm and reference inventory](docs/ORIGIN.md).
