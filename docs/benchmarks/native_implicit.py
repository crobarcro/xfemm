"""Check paired L7/L8 logs and export cumulative and per-point measurements."""

import csv
from pathlib import Path
from statistics import median
import sys

from native_reuse import read_points


def collect(root, divisor, partition, sweep, reverse, gamg=False):
    points, domains, elapsed, peak = read_points(
        root, divisor, partition, sweep, gamg, "implicit_check")
    explicit = implicit = 0.
    rows = []
    for i, p in enumerate(points):
        d = {k: float(v) for k, v in p.items() if k not in ("sweep", "partition")}
        if (d["implicit_first"] != (reverse ^ bool(i % 2))
                or d["factor_builds"] + d["factor_hits"] != domains
                or d["explicit_builds"] + d["explicit_hits"] != domains
                or (i and (d["factor_builds"] or d["explicit_builds"] or d["delta_A"] < 1e-7))
                or d["pc_solves"] != d["iterations"]
                or d["applications"] != d["iterations"] + 1
                or d["local_solves"] != domains * d["applications"]
                or d["implicit_schur_B"] or not d["explicit_schur_B"]
                or not 0 < d["apply_s"] <= d["implicit_solve_s"]):
            raise ValueError(f"{root}/{divisor}-{partition}-{sweep} inconsistent at point {i}")
        explicit += d["explicit_s"]
        implicit += d["implicit_s"]
        # Every machine block has both interior and trace rows. Add one
        # projection and one recovery per domain to the measured action count.
        rows.append(dict(control="gamg" if gamg else "packed", run=1 + reverse, **p,
                         all_local_solves=int(d["local_solves"]) + 2 * domains,
                         explicit_total_s=explicit, implicit_total_s=implicit,
                         process_s=elapsed, peak_KiB=peak))
    return rows


def main(root):
    writer = None
    schedules = {}
    for divisor in (6, 1):
        for sweep in ("loads", "positions"):
            for partition in ("tiles", "triples"):
                for reverse in (False, True):
                    rows = collect(root / "repeat" if reverse else root, divisor, partition, sweep, reverse)
                    schedule = [tuple(p[k] for k in ("angle_deg", "A", "B", "C", "slot0")) for p in rows]
                    if schedules.setdefault((divisor, sweep), schedule) != schedule:
                        raise ValueError("inconsistent sweep schedule")
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(rows)
                    print(rows[0]["nodes"], sweep, partition, rows[0]["run"],
                          f'explicit={rows[-1]["explicit_total_s"]:.2f} implicit={rows[-1]["implicit_total_s"]:.2f}',
                          f'later={median(float(p["implicit_s"]) for p in rows[1:]):.3f}',
                          f'local solves={sum(p["all_local_solves"] for p in rows)}', file=sys.stderr)

    if (root / "gamg-loads.log").exists():
        for sweep, partition in (("loads", "tiles"), ("positions", "triples")):
            writer.writerows(collect(root, 6, partition, sweep, False, gamg=True))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
