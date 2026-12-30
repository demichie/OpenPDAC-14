"""Configure the gas precursor and the subsequent Vulcano explosion."""

from pathlib import Path
import re


def replace(path, pattern, replacement):
    path = Path(path)
    text, count = re.subn(pattern, replacement, path.read_text(), flags=re.S)
    if count != 1:
        raise ValueError(f"{path}: expected one occurrence of {pattern}")
    path.write_text(text)


wind = Path("download_era5.py").exists()
settings = Path("atmosphereDict").read_text()
if not re.search(r"\btype\s+" + ("wind" if wind else "static") + ";", settings):
    raise ValueError("Check type in atmosphereDict")
for stage in ("init", "run"):
    solution = Path("system/fvSolution." + stage)
    block = (
        "    atmosphericInitialisation\n    {\n"
        + "".join("        " + line + "\n" for line in settings.splitlines())
        + "    }"
    )
    replace(
        solution,
        r"    nHydrostaticCorrectors\s+\d+;",
        ("    nHydrostaticCorrectors 28;\n" if stage == "init" else "") + block,
    )
    if stage == "run":
        replace(
            solution,
            "    minOuterCorrectors  4;",
            """    minOuterCorrectors  4;
    residualRatioPressure 0.99;
    residualRatioMass 0.99;""",
        )

# Use pure gas until setFields changes the crater zone only.
for name, old, new in (
    ("alpha.gas", "0.9999999999", "1"),
    ("alpha.particles", "1e-10", "0"),
):
    path = Path("0", name)
    path.write_text(
        path.read_text().replace("uniform " + old + ";", "uniform " + new + ";")
    )
replace(
    "0/p_rgh",
    r'"\(top\|atm\)"\s*\{.*?\}',
    """top { type fixedFluxPressure; value uniform 0; }
    atm { type fixedValue; value uniform 0; }""",
)
replace("system/setFieldsDict", r"defaultValues\s*\{.*?\}", "defaultValues {}")
replace(
    "system/setFieldsDict",
    r"alpha.gas 0.6;",
    """alpha.gas 0.6;
            U.gas (0 0 0);""",
)

if wind:
    from map_era5 import map_fields

    map_fields()
    for name in ("windLambda", "windPi"):
        Path("0", name).write_text(Path(__file__).with_name(name).read_text())
    replace(
        "system/fvSolution.init",
        "    ph_rgh\n",
        """    windLambda { $p_rgh; tolerance 1e-9; }
    windPi { $p_rgh; tolerance 1e-9; }
    windQ { $p_rgh; tolerance 1e-9; }
    ph_rgh
""",
    )
    replace(
        "system/fvSchemes",
        "divSchemes\n{",
        "divSchemes\n{\n    div(windMass,U.gas) Gauss upwind;",
    )

Path("system/fvSolution").write_text(Path("system/fvSolution.init").read_text())
