"""Replay the three-point exclusion certificate using exact integer arithmetic."""
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
model = runpy.run_path(str(ROOT / "model.py"))


def enumerate_faces():
    with TemporaryDirectory() as temp:
        program = str(Path(temp) / "faces")
        subprocess.run(["c++", "-std=c++20", "-O3", str(ROOT / "faces.cpp"),
                        "-o", program], check=True)
        output = subprocess.check_output([program], text=True)
    profiles = [tuple(map(int, line.split())) for line in output.splitlines()]
    assert len(set(profiles)) == len(profiles) == 20205
    assert all(len(profile) == len(model["F"]) for profile in profiles)
    return profiles


def verify():
    certificate = json.loads((ROOT / "certificate.json").read_text())
    size = certificate["m"]
    assert size == 247
    rows = model["base_rows"](size)
    coefficients = dict.fromkeys(model["KEYS"], 0)
    rhs = 0
    for cut in certificate["cuts"]:
        name = cut["name"]
        weight = cut["weight"]
        if isinstance(name, list):
            sector, complement, *vector = name
            inequality, row, bound = model["sos_row"](sector, complement, vector)
        else:
            inequality, row, bound = rows[name]
        assert type(weight) is int
        assert not inequality or weight >= 0
        for key, value in row.items():
            coefficients[key] += value * weight
        rhs += bound * weight

    profiles = enumerate_faces()
    face_weights = [coefficients[key] for key in model["F"]]
    min_face = coefficients["fc"] + min(
        sum(weight * entry for weight, entry in zip(face_weights, profile))
        for profile in profiles
    )
    lower = min(0, min_face) * 2016
    for group, total_bound in [("Y", 512 - size), ("D", size**2), ("T", size**3)]:
        lower += min(0, min(coefficients[key] for key in model[group])) * total_bound

    assert lower == certificate["lower"]
    assert rhs == certificate["rhs"]
    assert lower > rhs
    print(f"{len(profiles):,} profiles and {len(certificate['cuts'])} integer multipliers.")
    print(f"The combined left side is at least {lower:,} and at most {rhs:,}.")
    print("247 vertices are impossible. The upper bound is 245 edges.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verification.")
    verify()
