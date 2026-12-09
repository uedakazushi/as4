"""Compare regenerated S4_12 and S4_22 reports with the pinned CY inputs."""

import argparse
import hashlib
import json
import math
from pathlib import Path

CERTIFICATES = Path(__file__).resolve().parents[1] / "certificates"
PREFIX = "cy_one_commutator_"
TIMED = {
    "double_split_triple_volume_reduction",
    "double_split_full_decomposable_complete",
    "double_split_full_decomposable_g_exclusion",
    "double_split_full_decomposable_open_regular",
    "double_split_full_decomposable_reduction",
    "double_split_full_decomposable_regular_extension",
    "double_split_full_general_reduction",
    "double_split_full_nondecomposable_eighth",
    "double_split_full_nondecomposable_regular",
    "double_split_full_one_external_reduction",
    "double_split_full_symmetric_candidates",
    "double_split_full_volume_reduction",
}


def contents(raw, name):
    report = json.loads(raw)
    if report["status"] != "PASS":
        raise ValueError(f"{name}: missing PASS")
    clock = None
    if name in TIMED:
        clock = report
    elif name == "double_split_full_one_external":
        clock = report["all_boundary_exclusions"]
    if clock is not None:
        value = clock.pop("elapsed_seconds")
        if type(value) not in (float, int) or not math.isfinite(value) or value < 0:
            raise ValueError(f"{name}: invalid elapsed_seconds")
    return json.dumps(report, ensure_ascii=False, sort_keys=True, allow_nan=False)


def compare(reference_dir, replay_dir):
    index = json.loads((reference_dir / "cy_complete_certificate.json").read_bytes())
    totals = {"square_split": 0, "double_split": 0}
    seen = set()
    identical = 0
    for entry in index["dependency_certificates"]:
        filename = Path(entry["path"]).name
        name = filename.removeprefix(PREFIX).removesuffix("_certificate.json")
        group = next((key for key in totals if name.startswith(key + "_")), None)
        if not filename.startswith(PREFIX) or group is None:
            continue
        if filename in seen:
            raise ValueError(f"duplicate reference: {filename}")
        seen.add(filename)
        original = (reference_dir / filename).read_bytes()
        replay = (replay_dir / filename).read_bytes()
        if hashlib.sha256(original).hexdigest() != entry["sha256"]:
            raise ValueError(f"{filename}: reference SHA-256 mismatch")
        if contents(original, name) != contents(replay, name):
            raise ValueError(f"{filename}: regenerated certificate differs")
        totals[group] += 1
        identical += original == replay
    if totals != {"square_split": 9, "double_split": 32}:
        raise ValueError(f"unexpected split-projection coverage: {totals}")
    print(f"PASS: 9 + 32 pinned reports agree in content; {identical}/41 byte-identical")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_dir", type=Path, help="directory containing regenerated JSON files")
    parser.add_argument("--reference-dir", type=Path, default=CERTIFICATES,
                        help="unaltered certificate directory with the CY coverage index")
    args = parser.parse_args()
    compare(args.reference_dir, args.replay_dir)
