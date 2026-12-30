"""Transfer the initialized state to open boundaries before setting the crater."""

from pathlib import Path
import numpy as np
import re
from fields import field, block, foam

zero = Path("0")
mesh = Path("constant/polyMesh")
pts, _ = block((mesh / "points").read_bytes(), "3d")
faces = (mesh / "faces").read_bytes()
offsets, end = block(faces, "i4")
ids, _ = block(faces, "i4", end)


def change(name, body):
    p = zero / name
    data = p.read_bytes()
    marker = b"    " + patch.encode() + b"\n    {"
    start = data.index(marker, data.index(b"boundaryField")) + len(marker)
    stop = data.index(b"\n    }", start)
    p.write_bytes(data[:start] + b"\n        " + body + data[stop:])


for patch in ["atm", "top"]:

    def read(k):
        return field(zero / k, patch)

    n, start = map(
        int,
        re.search(
            patch + r"\s*\{.*?nFaces\s+(\d+);.*?startFace\s+(\d+);",
            (mesh / "boundary").read_text(),
            re.S,
        ).groups(),
    )
    Sf = []
    for i in range(start, start + n):
        ptsf = pts[ids[offsets[i] : offsets[i + 1]]]
        ptsf = ptsf - ptsf.mean(0)
        Sf.append(np.cross(ptsf, np.roll(ptsf, -1, axis=0)).sum(0) * 0.5)
    Sf = np.array(Sf)
    normal = Sf / np.linalg.norm(Sf, axis=1)[:, None]
    # In the pure gas precursor U equals U.gas and stores values even on the slip roof.
    u = np.broadcast_to(read("U"), (n, 3))
    un = (u * normal).sum(1)
    tang = u - un[:, None] * normal
    phi = np.broadcast_to(read("phi.gas"), (n,))
    print(patch, "max |U.n-phi/A|", abs(un - phi / np.linalg.norm(Sf, axis=1)).max())
    change(
        "U.gas",
        b"type pressureInletOutletVelocity; phi phi.gas; tangentialVelocity "
        + foam(tang)
        + b" value "
        + foam(u),
    )
    q = np.broadcast_to(read("p_rgh"), (n,))
    # Static pressure on the open roof, initialized total normal head on sides.
    if patch == "top":
        change(
            "p_rgh",
            b"type prghPressure; rho rho; p "
            + foam(np.broadcast_to(read("p"), (n,)))
            + b" value "
            + foam(q),
        )
    else:
        ref = read("p") + 0.5 * read("rho") * (phi < 0) * un**2
        change(
            "p_rgh",
            b"type prghTotalPressure; U U.gas; phi phi.gas; rho rho; p0 "
            + foam(ref)
            + b" value "
            + foam(q),
        )
    for k in ("T.gas", "air.gas", "H2O.gas", "T.particles"):
        value = foam(np.broadcast_to(read("T.gas" if k == "T.particles" else k), (n,)))
        flux = b"phi.particles" if k == "T.particles" else b"phi.gas"
        change(
            k,
            b"type inletOutlet; phi "
            + flux
            + b"; inletValue "
            + value
            + b" value "
            + value,
        )
    change(
        "alpha.particles",
        b"type inletOutlet; phi phi.particles; inletValue uniform 0; value uniform 0;",
    )
    change(
        "U.particles",
        b"type pressureInletOutletVelocity; phi phi.particles; tangentialVelocity "
        + foam(tang)
        + b" value uniform (0 0 0);",
    )
    if patch == "top":
        for k in ("phi.gas", "alphaRhoPhi.gas"):
            change(k, b"type calculated; value uniform 0;")

# The precursor never evolves parcels. Inject at the first physical step
# using the original distributions together with the transient force models.
cloud = Path("constant/cloudProperties")


def injection(text):
    return text[text.index("    injectionModels") : text.index("    dispersionModel")]


run = Path("constant/cloudProperties.run").read_text()
init = Path("constant/cloudProperties.init").read_text()
cloud.write_text(run.replace(injection(run), injection(init)))
