"""Write each SRM 660c measured pattern in SOURCE as a 2theta/intensity/sigma file in OUT."""

import math
import pathlib
import sys
import zipfile

TAGS = ["_pd_proc_2theta_corrected", "_pd_proc_intensity_total", "_pd_proc_ls_weight"]


def measured(text):
    lines = iter(text.splitlines())
    for line in lines:
        if line.startswith("data_") and line.rstrip().endswith("_meas"):
            break
    tags = []
    for line in lines:
        word = line.strip()
        if word in TAGS:
            tags.append(word)
            if tags == TAGS:
                break
    if tags != TAGS:
        raise SystemExit("measured loop not found")
    rows = []
    for line in lines:
        fields = line.split()
        if len(fields) != 3:
            break
        two_theta, intensity, weight = map(float, fields)
        rows.append(f"{two_theta:.3f} {intensity:.4f} {1.0 / math.sqrt(weight):.6f}")
    return rows


def main(source, out):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(source) as archive:
        for member in archive.namelist():
            name = pathlib.PurePosixPath(member).name
            if not name.endswith(".cif") or member.startswith("__MACOSX/"):
                continue
            rows = measured(archive.read(member).decode("utf-8", "replace"))
            target = out / (name.removesuffix(".cif").rsplit("_", 1)[1] + ".xye")
            target.write_text("\n".join(rows) + "\n")
            print(target, len(rows))


main(sys.argv[1], sys.argv[2])
