"""OpenFOAM 14 binary fields (native DP, 32-bit labels, no compression)."""

import re
import numpy as np


def field(f, part=None):
    data = f.read_bytes()
    if part:
        data = (
            data.split(b"boundaryField", 1)[1]
            .split(b"    " + part.encode() + b"\n", 1)[1]
            .split(b"\n    }", 1)[0]
        )
    m = re.search(
        rb"(?:internalField|value)\s+(?:nonuniform List<(vector|scalar)>\s+(\d+)\s*\(|uniform ([-0-9e+.]+);)",
        data,
    )
    if m is None:
        vec = re.search(rb"(?:internalField|value)\s+uniform \(([-0-9e+. ]+)\);", data)
        if vec:
            return np.fromstring(vec[1].decode(), sep=" ")
        raise ValueError(f)
    if m[3]:
        return np.array(float(m[3]))
    return np.frombuffer(data, "3d" if m[1] == b"vector" else "d", int(m[2]), m.end())


def block(b, kind, start=0):
    m = re.compile(rb"\n(\d+)\n\(").search(b, start)
    a = np.frombuffer(b, kind, int(m[1]), m.end())
    return a, m.end() + a.nbytes


def foam(a):
    a = np.ascontiguousarray(a, dtype="float64")
    return (
        b"nonuniform List<"
        + (b"scalar" if a.ndim == 1 else b"vector")
        + b">\n"
        + str(len(a)).encode()
        + b"\n("
        + a.tobytes()
        + b");"
    )
