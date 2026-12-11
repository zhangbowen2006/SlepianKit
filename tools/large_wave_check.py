"""Exercise actual 64-bit file seeks through Node and MoonBit using sparse WAV.

Only run on a filesystem with sparse-file support. A small allocation probe
must pass before the test attempts to seek across the 4 GiB boundary.
"""
import argparse
import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
LIMIT = 1 << 32
RATE = 48000
STRIDE = 4
FRAMES = LIMIT // STRIDE + 256
MIB = 1 << 20


def enable_sparse(stream):
    if os.name == "nt":
        import ctypes as ct
        from ctypes import wintypes as w
        import msvcrt
        io = ct.WinDLL("kernel32", use_last_error=True).DeviceIoControl
        io.argtypes = [w.HANDLE, w.DWORD, w.LPVOID, w.DWORD, w.LPVOID, w.DWORD,
                       ct.POINTER(w.DWORD), w.LPVOID]
        io.restype = w.BOOL
        returned = w.DWORD()
        # FSCTL_SET_SPARSE with null input marks just this new file as sparse.
        if not io(msvcrt.get_osfhandle(stream.fileno()), 0x900C4, None, 0,
                  None, 0, ct.byref(returned), None):
            raise ct.WinError(ct.get_last_error())
    elif not hasattr(os.fstat(stream.fileno()), "st_blocks"):
        raise RuntimeError("No on-disk allocation information. Refusing large seek.")


def allocated(path):
    if os.name != "nt":
        return path.stat().st_blocks * 512
    import ctypes as ct
    from ctypes import wintypes as w
    size = ct.WinDLL("kernel32", use_last_error=True).GetCompressedFileSizeW
    size.argtypes = [w.LPCWSTR, ct.POINTER(w.DWORD)]
    size.restype = w.DWORD
    high = w.DWORD()
    ct.set_last_error(0)
    low = size(str(path), ct.byref(high))
    if low == 0xffffffff and ct.get_last_error():
        raise ct.WinError(ct.get_last_error())
    return low + (high.value << 32)


def make_file(path, tag):
    audio = STRIDE * FRAMES
    header = (tag + b"\xff" * 4 + b"WAVEds64" +
              struct.pack("<IQQQI", 28, audio + 72, audio, FRAMES if tag == b"RF64" else 0, 0) +
              b"fmt " + struct.pack("<IHHIIHH", 16, 1, 2, RATE, STRIDE * RATE, STRIDE, 16) +
              b"data" + b"\xff" * 4)
    assert len(header) == 80
    # Distinct left and right samples on both sides of the *file* offset 2^32.
    signal = [(n * 31 - 15001, 11002 - n * 17) for n in range(512)]
    samples = b"".join(struct.pack("<hh", *row) for row in signal)
    offset = len(header) + audio - len(samples)
    with path.open("xb") as stream:
        enable_sparse(stream)
        stream.write(header)
        stream.seek(8 * MIB)
        stream.write(b"\0")
        stream.flush()
        os.fsync(stream.fileno())
        if allocated(path) > MIB:
            raise RuntimeError("Sparse allocation probe failed. Refusing large seek.")
        stream.seek(offset)
        stream.write(samples)
    if path.stat().st_size != audio + len(header) or allocated(path) > MIB:
        raise RuntimeError("Unexpected sparse-file allocation or logical length")
    return offset, signal, samples


def run(path, *args, refuse=False):
    result = subprocess.run(["node", "tools/recording_cli.mjs", str(path), *map(str, args)],
                            cwd=ROOT, encoding="utf-8", capture_output=True, timeout=30)
    if refuse:
        if result.returncode == 0 or "frame range" not in result.stderr:
            raise RuntimeError("Expected explicit range rejection at the end of the file")
        return None
    if result.returncode:
        raise RuntimeError(result.stderr)
    return json.loads(result.stdout)


def exercise(folder, tag):
    path = folder / (tag.decode() + ".wav")
    clip = folder / (tag.decode() + "-clip.wav")
    offset, rows, raw = make_file(path, tag)
    assert offset < LIMIT < offset + len(raw)
    first = FRAMES - len(rows)
    for ch in (0, 1):
        result = run(path, first, len(rows), ch)
        assert result["frames"] == FRAMES and result["container"] == tag.decode()
        assert result["rate"] == RATE and result["channels"] == 2
        assert result["samples"] == [row[ch] / 32768.0 for row in rows]
    # Exercise a range starting beyond 4 GiB, as well as one spanning it.
    tail = run(path, FRAMES - 32, 32, 1, clip)
    assert tail["samples"] == [row[1] / 32768.0 for row in rows[-32:]]
    encoded = clip.read_bytes()
    assert encoded[:4] == tag and len(encoded) == 80 + 32 * STRIDE
    assert struct.unpack_from("<QQQ", encoded, 20) == (len(encoded)-8, 128, 32 if tag == b"RF64" else 0)
    assert encoded[80:] == raw[-128:]
    assert run(path, first - 8, 8, 0)["samples"] == [0.0] * 8
    run(path, FRAMES - 1, 2, 0, refuse=True)
    return dict(container=tag.decode(), frames=FRAMES, logical_bytes=path.stat().st_size,
                allocated_bytes=allocated(path), first_checked_offset=offset,
                excerpt_offset=path.stat().st_size - 128, checked_stereo_frames=len(rows),
                bit_exact_excerpt_frames=32, overrun_rejected=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--report", type=Path)
    opts = cli.parse_args()
    subprocess.run(["moon", "build", "--release", "--deny-warn", "--target", "js",
                    "tools/recording_host"], cwd=ROOT, check=True)
    with tempfile.TemporaryDirectory(dir=ROOT / "_build", prefix="large-wave-") as tmp:
        cases = [exercise(Path(tmp), tag) for tag in (b"RF64", b"BW64")]
    result = dict(source="generated sparse files, stereo signed PCM16 at 48000 Hz",
                  reader="Node fs.readSync and compiled MoonBit recording package", cases=cases)
    result["pass"] = True
    output = json.dumps(result, indent=2) + "\n"
    if opts.report:
        opts.report.write_text(output, encoding="utf-8", newline="\n")
    print(output, end="")


if __name__ == "__main__":
    main()
