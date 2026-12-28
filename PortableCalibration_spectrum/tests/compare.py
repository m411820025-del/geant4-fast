"""Reproducible independent checks for a specified model (Python 3.9+)."""
import argparse
import csv
import math
from pathlib import Path
import subprocess

project = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("executable", type=Path)
parser.add_argument("--model", type=Path, default=project / "config/model.txt")
parser.add_argument("--events", type=int, default=100000)
parser.add_argument("--threads", type=int, default=4)
parser.add_argument("--out", type=Path, default=project / "results-check")
parser.add_argument("--repeats", type=int, default=3)
args = parser.parse_args()
if min(args.threads, args.events, args.repeats) < 1:
    parser.error("threads, events and repeats must be positive")
exe = args.executable.resolve()
out = args.out.resolve()
model = args.model.resolve()


def simulate(mode, seed, n, threads, case, *extra):
    path = out / case
    subprocess.run([str(exe), "--threads", str(threads), "--model", str(model),
                    "--events", str(n), "--mode", mode, "--seed", str(seed),
                    "--out", str(path), *extra], cwd=project, check=True)
    with (path / "peaks.csv").open() as f:
        peaks = list(csv.DictReader(f))
    assert sum(int(row["events"]) for row in peaks) == n
    with (path / "spectrum.csv").open() as f:
        spec = list(csv.DictReader(f))
    ideal = [float(row["ideal_per_primary"]) for row in spec]
    measured = [float(row["measured_per_primary"]) for row in spec]
    assert math.isclose(sum(ideal), sum(measured), rel_tol=1e-10)
    assert math.isclose(sum(ideal), sum(float(r["detection"])*int(r["events"])/n
                                        for r in peaks), rel_tol=1e-10)
    return peaks, ideal, measured


out.mkdir(parents=True, exist_ok=True)
params = (project / "config/czt.txt").read_text(encoding="utf-8-sig").splitlines()
zero = out / "no-resolution.txt"
zero.write_text("\n".join(line.split()[0]+" 0" if line and line.split() and
                          line.split()[0] in ("a", "b", "c") else line
                          for line in params), encoding="utf-8")
_, one, raw = simulate("hybrid", 31, 5000, 1, "one", "--czt", str(zero))
_, many, _ = simulate("hybrid", 31, 5000, args.threads, "many")
assert one == raw
assert all(math.isclose(x, y, rel_tol=1e-10) for x, y in zip(one, many))

with (out / "comparison.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["repeat", "particle", "energy_keV", "window", "hybrid", "hybrid_se",
                     "guided", "guided_se", "difference_in_combined_se"])
    for j in range(args.repeats):
        hybrid, _, _ = simulate("hybrid", 1001+2*j, args.events, args.threads, f"hybrid-{j}")
        guided, _, _ = simulate("guided", 1002+2*j, args.events, args.threads, f"guided-{j}")
        for h, g in zip(hybrid, guided):
            for kind in ["ideal", "measured"]:
                x, y = (float(row[kind+"_window"]) for row in (h, g))
                sx, sy = (float(row[kind+"_se"]) for row in (h, g))
                s = math.hypot(sx, sy)
                writer.writerow([j, h["particle"], h["energy_keV"], kind, x, sx, y, sy,
                                 (x-y)/s if s > 0 else "insufficient"])
print(out / "comparison.csv")
