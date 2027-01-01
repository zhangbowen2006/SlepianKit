# Third-party notices

SlepianKit's original MoonBit code, scripts and user interface are provided under the [MIT license](LICENSE). See the [algorithm and reference inventory](docs/ORIGIN.md) for published methods and the project's implementation work.

## Compiled software

The 0.3.0 build uses [MoonBit 1.0.0-rc3+59b6157b9](tools/toolchain.lock.json). The standalone Wasm module and the three offline pages include compiled portions of [moonbitlang/core](https://github.com/moonbitlang/core). The compiler itself is not distributed. The [Apache 2.0 license](licenses/MoonBit-Core-LICENSE.txt) and [NOTICE](licenses/MoonBit-Core-NOTICE.txt) are copies from that version of Core. The latter includes the terms for code adapted by Core from other projects.

The builders for [viewer.html](tools/build_viewer.py) (Wasm), [lab.html](tools/build_lab.py) (JavaScript) and [stream.html](tools/build_stream.py) (JavaScript worker) embed the project license and both Core documents in each standalone file. The pages use browser APIs for controls, graphics and local execution.

## NOAA observations

The source observations are U.S. Government material. The agencies identify their information as public domain unless otherwise marked. SlepianKit claims no copyright over these observations. The format conversions, analyses, plots and reports are SlepianKit's work. They carry no official status or endorsement by NOAA or its agencies.

| Source and terms | Included material and transformations |
|---|---|
| NOAA/NOS/CO-OPS, San Francisco station 9414290 · [CO-OPS terms](https://tidesandcurrents.noaa.gov/disclaimers.html) | The [API snapshot](examples/noaa-9414290-hourly.json) and [CSV](examples/noaa-9414290-hourly.csv) cover 384 hourly water levels in January 2023. The CSV retains UTC times and heights in metres. The viewer and lab embed observations from this CSV. See the [gauge data note](docs/noaa.md). |
| NOAA/NWS/National Data Buoy Center, [East Hatteras station 41001](https://www.ndbc.noaa.gov/station_realtime.php?station=41001) · [NWS terms](https://www.weather.gov/disclaimer) | The [quarterly CSV](examples/ndbc-41001-2023-q2.csv) and streaming page use 13,031 records from April through June in the [2023 meteorological archive](https://www.ndbc.noaa.gov/data/historical/stdmet/41001h2023.txt.gz). The [converter](tools/ndbc_sample.py) retains wind speed, sea level pressure and air temperature, expresses UTC times as Unix seconds, leaves absent timestamps absent and replaces missing-value codes with empty fields. The [buoy data note](docs/stream-observations.md) gives source and CSV checksums and distinguishes synthetic replay from measured data. |

## Verification software

NumPy and SciPy are installed separately for independent numerical checks. The recording compatibility check reads eight WAVE fixtures from the installed SciPy release and records their names and comparison results. Playwright and Chromium are installed separately for browser checks. These tools and SciPy's fixture files are not bundled with SlepianKit.
