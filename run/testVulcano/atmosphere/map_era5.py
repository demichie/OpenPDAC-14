"""Interpolate the Vulcano ERA5 snapshot onto the deformed serial mesh."""

from pathlib import Path
import math
import re
import numpy as np
from pyproj import Transformer
from fields import field, block, foam
from collections import defaultdict

CENTRES = Path("0/C")


def ground(mesh, xyz):
    pts, _ = block((mesh / "points").read_bytes(), "3d")
    fb = (mesh / "faces").read_bytes()
    offsets, k = block(fb, "i4")
    ids, _ = block(fb, "i4", k)
    bc = (mesh / "boundary").read_text()
    triangles = []
    for patch in ("terrain_in", "terrain_out"):
        n, start = map(
            int,
            re.search(
                patch + r"\s*\{.*?nFaces\s+(\d+);.*?startFace\s+(\d+);", bc, re.S
            ).groups(),
        )
        centres = field(CENTRES, patch)
        assert len(centres) == n
        for i, c in enumerate(centres, start):
            ring = pts[ids[offsets[i] : offsets[i + 1]]]
            triangles.extend((c, ring[j - 1], r) for j, r in enumerate(ring))
    tr = np.asarray(triangles)
    a = tr[:, 0]
    e = tr[:, 1] - a
    f = tr[:, 2] - a
    den = e[:, 0] * f[:, 1] - e[:, 1] * f[:, 0]
    bins = defaultdict(list)
    step = 50
    for i, (lo, hi) in enumerate(
        zip(
            np.floor((tr.min(1)[:, :2] - 1e-6) / step).astype(int),
            np.floor((tr.max(1)[:, :2] + 1e-6) / step).astype(int),
        )
    ):
        if abs(den[i]) < 1e-10:
            continue
        for x in range(lo[0], hi[0] + 1):
            for y in range(lo[1], hi[1] + 1):
                bins[x, y].append(i)
    groups = defaultdict(list)
    for i, k in enumerate(np.floor(xyz[:, :2] / step).astype(int)):
        groups[tuple(k)].append(i)
    h = np.full(len(xyz), -np.inf)
    for key, ix in groups.items():
        jj = bins[key]
        if not jj:
            continue
        for ii in np.array_split(ix, 1 + len(ix) * len(jj) // 200000):
            r = xyz[ii, None, :2] - a[jj, :2]
            u = (r[:, :, 0] * f[jj, 1] - r[:, :, 1] * f[jj, 0]) / den[jj]
            v = (r[:, :, 1] * e[jj, 0] - r[:, :, 0] * e[jj, 1]) / den[jj]
            height = a[jj, 2] + u * e[jj, 2] + v * f[jj, 2]
            ok = (
                (u >= -1e-7)
                & (v >= -1e-7)
                & (u + v <= 1.0000001)
                & (height <= xyz[ii, None, 2] + 1e-5)
            )
            h[ii] = np.max(np.where(ok, height, -np.inf), axis=1)
    # Slightly nonvertical outer sides. Project onto nearest wall edge in XY.
    missing = np.where(~np.isfinite(h))[0]
    if np.any(missing < len(field(CENTRES))):
        raise ValueError("Could not project internal cells onto the terrain")
    b = tr[:, 1]
    s = tr[:, 2] - b
    l = np.maximum(1e-14, np.sum(s[:, :2] ** 2, axis=1))
    dist = []
    for i in missing:
        dx = xyz[i, 0] - b[:, 0]
        dy = xyz[i, 1] - b[:, 1]
        r = np.clip((dx * s[:, 0] + dy * s[:, 1]) / l, 0, 1)
        d = (dx - r * s[:, 0]) ** 2 + (dy - r * s[:, 1]) ** 2
        j = np.argmin(d)
        dist.append(np.sqrt(d[j]))
        h[i] = b[j, 2] + r[j] * s[j, 2]
    print("boundary edge fallback", len(dist), "max offset m", max(dist, default=0))
    if max(dist, default=0) >= 1 or not np.all(xyz[:, 2] >= h - 1e-5):
        raise ValueError("Check terrain projection near the domain boundary")
    return h


def east_north_basis(tx, lat, lon):
    d = 1e-5
    x1, y1 = tx.transform(lon - d, lat)
    x2, y2 = tx.transform(lon + d, lat)
    x3, y3 = tx.transform(lon, lat - d)
    x4, y4 = tx.transform(lon, lat + d)
    ex, ey = x2 - x1, y2 - y1
    nx, ny = x4 - x3, y4 - y3
    en = math.hypot(ex, ey)
    nn = math.hypot(nx, ny)
    return (ex / en, ey / en), (nx / nn, ny / nn)


def rotate(tx, lat, lon, u, v):
    e, n = east_north_basis(tx, lat, lon)
    return u * e[0] + v * n[0], u * e[1] + v * n[1]


def columns(data):
    tx = Transformer.from_crs(4326, 32633, always_xy=True)
    topo = Path("system/topoGridDict").read_text()
    origin = [float(re.search(axis + r"Vent\s+([^;]+);", topo)[1]) for axis in "xy"]
    lon, lat = tx.transform(*origin, direction="INVERSE")
    x, y = data["lon"], data["lat"]
    i = np.searchsorted(x, lon) - 1
    j = np.searchsorted(-y, -lat) - 1
    if not (0 <= i < len(x) - 1 and 0 <= j < len(y) - 1):
        raise ValueError("Vent outside ERA5 grid")
    dx = (lon - x[i]) / (x[i + 1] - x[i])
    dy = (lat - y[j]) / (y[j + 1] - y[j])
    # A single thermodynamic sounding avoids horizontal density jumps.
    sounding = [
        np.einsum(
            "ijk,j,k->i",
            data[key][::-1, j : j + 2, i : i + 2],
            [1 - dy, dy],
            [1 - dx, dx],
        )
        for key in ("z", "p", "t", "q")
    ]
    pts = []
    profiles = []
    for j in np.argsort(y):
        for i in np.argsort(x):
            pts.append(np.subtract(tx.transform(x[i], y[j]), origin))
            z, u, v = [data[key][::-1, j, i] for key in ("z", "u", "v")]
            profiles.append((z, *rotate(tx, y[j], x[i], u, v)))
    return sounding, (np.array(pts), np.array(profiles), len(x))


# Invert each projected ERA5 quadrilateral, interpolating the four columns
# at the target elevation before combining their horizontal winds.
def wind(xyz, grid):
    points, profiles, nx = grid
    out = np.full((len(xyz), 3), np.nan)
    covered = np.zeros(len(xyz), bool)
    worst = 0
    for i in range(len(points) - nx):
        if (i + 1) % nx == 0:
            continue
        cols = [i, i + 1, i + nx, i + nx + 1]
        box = points[cols]
        idx = np.where(
            (~covered)
            & np.all(
                (xyz[:, :2] >= box.min(0) - 1e-6) & (xyz[:, :2] <= box.max(0) + 1e-6),
                axis=1,
            )
        )[0]
        if not len(idx):
            continue
        a, b, c, d = box
        e = b - a
        f = c - a
        g = d - c - e
        x = np.full(len(idx), 0.5)
        y = x.copy()

        def delta():
            return (
                xyz[idx, :2]
                - a
                - x[:, None] * e
                - y[:, None] * f
                - (x * y)[:, None] * g
            )

        for _ in range(5):
            r = delta()
            u = e + y[:, None] * g
            v = f + x[:, None] * g
            det = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
            assert min(abs(det)) > 1e-10
            x += (r[:, 0] * v[:, 1] - r[:, 1] * v[:, 0]) / det
            y += (r[:, 1] * u[:, 0] - r[:, 0] * u[:, 1]) / det
        ok = (x >= -1e-9) & (x <= 1 + 1e-9) & (y >= -1e-9) & (y <= 1 + 1e-9)
        if not ok.any():
            continue
        worst = max(worst, abs(delta()[ok]).max())
        idx = idx[ok]
        x = x[ok]
        y = y[ok]
        covered[idx] = True
        out[idx] = 0
        for k, w in zip(cols, [(1 - x) * (1 - y), x * (1 - y), (1 - x) * y, x * y]):
            z, u, v = profiles[k]
            for j, comp in enumerate((u, v)):
                out[idx, j] += w * np.interp(xyz[idx, 2], z, comp)
    if not covered.all() or not np.isfinite(out).all() or worst >= 1e-6:
        raise ValueError("Wind interpolation failed. Check ERA5 coverage.")
    print("mapped", len(out), "max horizontal inverse error m", worst)
    return out


def map_fields():
    with np.load("meteo.npz") as data:
        print("ERA5 analysis", data["utc"])
        (z, p, T, q), grid = columns(data)
    zfiles = [None, "atm", "top", "terrain_in", "terrain_out"]
    coords = [field(CENTRES, b) for b in zfiles]
    Z = {b: a[:, 2] for b, a in zip(zfiles, coords)}
    zTop = Z["top"].mean()
    if np.ptp(Z["top"]) > 1e-6 or not z[0] < zTop < z[-1]:
        raise ValueError("Expected a level roof within the sounding")
    xyz = np.vstack(coords[:3])
    h = ground(Path("constant/polyMesh"), xyz)
    agl = np.maximum(0, xyz[:, 2] - h)
    H, z0 = 100.0, 0.1
    xyz[:, 2] = np.maximum(xyz[:, 2], h + H)
    winds = wind(xyz, grid)
    winds *= np.minimum(1, np.log1p(agl / z0) / np.log1p(H / z0))[:, None]
    winds = np.vstack([winds, np.zeros_like(coords[3]), np.zeros_like(coords[4])])
    q = np.clip(q, 0, 1)
    U = dict(zip(zfiles, np.split(winds, np.cumsum(list(map(len, Z.values())))[:-1])))

    def vals(k, b):
        def interp(y):
            return np.interp(Z[b], z, y)

        if k == "T.gas":
            return interp(T)
        if k == "H2O.gas":
            return interp(q)
        if k == "air.gas":
            return 1 - interp(q)
        return U[b]

    for name in ("T.gas", "H2O.gas", "air.gas", "Umet", "U.gas"):
        vector = name.startswith("U")
        dims = "0 1 -1" if vector else "0 0 0"
        kind = "Vector" if vector else "Scalar"
        header = (
            f"FoamFile\n{{\n format binary; class vol{kind}Field; object {name};\n}}\n"
            f"dimensions [{dims} {int(name == 'T.gas')} 0 0 0];\ninternalField "
        )
        with Path("0", name).open("wb") as stream:
            write = stream.write
            write(header.encode())
            write(b"uniform (0 0 0);" if name == "U.gas" else foam(vals(name, None)))
            write(b"\nboundaryField\n{\n")
            for patch in zfiles[1:]:
                write(patch.encode() + b"\n{\n")
                if name == "Umet" or (patch == "top" and not vector):
                    write(b"type fixedValue; value " + foam(vals(name, patch)))
                elif patch == "atm":
                    value = foam(vals(name, patch))
                    write(b"type inletOutlet; phi phi.gas; inletValue " + value)
                    write(b"\nvalue " + (b"uniform (0 0 0);" if vector else value))
                elif patch == "top":
                    write(b"type slip;")
                elif vector:
                    write(b"type fixedValue; value uniform (0 0 0);")
                else:
                    write(b"type zeroGradient;")
                write(b"\n}\n")
            write(b"}\n")
    pt = np.exp(np.interp(zTop, z, np.log(p)))
    print("ERA5 roof z", zTop, "p", pt)
    pressure = Path("0/p")
    text, count = re.subn(r"uniform\s+[0-9.]+;", f"uniform {pt};", pressure.read_text())
    if count != 2:
        raise ValueError("Check internal and roof pressure entries in p.orig")
    pressure.write_text(text)
