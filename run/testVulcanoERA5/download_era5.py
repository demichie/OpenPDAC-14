"""Fetch one UTC analysis over Vulcano and decode ERA5 hybrid model levels."""

import argparse
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def retrieve(day, hour, directory):
    import cdsapi

    client = cdsapi.Client()
    for part, levels, parameters in (
        ("surface", "1", "129/152"),
        ("levels", "1/to/137", "130/131/132/133"),
    ):
        request = dict(
            date=day,
            time=f"{hour:02d}:00",
            levtype="ml",
            levelist=levels,
            param=parameters,
            stream="oper",
            type="an",
            expver="1",
            area="39/14.5/38/15.5",
            grid="0.25/0.25",
        )
        client.retrieve(
            "reanalysis-era5-complete", request, str(directory / (part + ".grib"))
        )


def hybrid(t, q, lnsp, zs, pv):
    a, b = np.asarray(pv, dtype=float).reshape(2, 138)
    half = a[:, None, None] + b[:, None, None] * np.exp(lnsp)
    if not (np.all(half[0] == 0) and np.all(np.diff(half, axis=0) > 0)):
        raise ValueError("Invalid hybrid interfaces")
    pressure = (half[:-1] + half[1:]) * 0.5
    phi = np.empty_like(t, dtype=float)
    base = zs.copy()
    for i in reversed(range(137)):
        lower, upper = half[i + 1], half[i]
        dl = np.log(lower / (upper if i else 0.1))
        alpha = 1 - upper * dl / (lower - upper) if i else np.log(2.0)
        rt = 287.06 * t[i] * (1 + 0.609133 * q[i])
        phi[i] = base + rt * alpha
        base = base + rt * dl
    if not np.all(np.diff(phi, axis=0) < 0):
        raise ValueError("Non-monotone height")
    return pressure, phi


def decode(directory, day, hour):
    import eccodes as ec

    lat = np.arange(39, 37.99, -0.25)
    lon = np.arange(14.5, 15.51, 0.25)
    shape = (len(lat), len(lon))
    fields = {k: np.full((137, *shape), np.nan) for k in ("t", "q", "u", "v")}
    surface = {}
    pv = None
    for part in ("surface", "levels"):
        with (directory / (part + ".grib")).open("rb") as stream:
            while (g := ec.codes_grib_new_from_file(stream)) is not None:
                try:
                    if (
                        ec.codes_get(g, "validityDate") != int(day.replace("-", ""))
                        or ec.codes_get(g, "validityTime") != hour * 100
                        or ec.codes_get(g, "numberOfMissing")
                    ):
                        raise ValueError("Unexpected time or missing values")
                    np.testing.assert_allclose(
                        ec.codes_get_array(g, "latitudes"), lat.repeat(len(lon))
                    )
                    np.testing.assert_allclose(
                        ec.codes_get_array(g, "longitudes"), np.tile(lon, len(lat))
                    )
                    if ec.codes_get(g, "NV"):
                        pv = ec.codes_get_array(g, "pv")
                    name = ec.codes_get(g, "shortName")
                    values = ec.codes_get_values(g).reshape(shape)
                    if part == "surface":
                        surface[name] = values
                    else:
                        fields[name][ec.codes_get(g, "level") - 1] = values
                finally:
                    ec.codes_release(g)
    if pv is None or not all(np.isfinite(v).all() for v in fields.values()):
        raise ValueError("Incomplete ERA5 analysis")
    pressure, phi = hybrid(fields["t"], fields["q"], surface["lnsp"], surface["z"], pv)
    return dict(
        **fields,
        lat=lat,
        lon=lon,
        p=pressure,
        z=phi / 9.80665,
        utc=f"{day}T{hour:02d}:00Z",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("date", type=date.fromisoformat, metavar="YYYY-MM-DD")
    parser.add_argument("hour", type=int, choices=range(24), metavar="UTC_HOUR")
    args = parser.parse_args()
    day = args.date.isoformat()
    dest = Path(__file__).resolve().with_name("meteo.npz")
    with TemporaryDirectory(dir=dest.parent, prefix=".era5-") as tmp:
        directory = Path(tmp)
        retrieve(day, args.hour, directory)
        data = decode(directory, day, args.hour)
        np.savez_compressed(directory / dest.name, **data)
        (directory / dest.name).replace(dest)
        print("Saved", data["utc"], "to", dest)


if __name__ == "__main__":
    main()
