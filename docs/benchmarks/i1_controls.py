"""Extract field, circuit and physical controls from verbose CTest logs."""
import csv
from pathlib import Path
import re
import sys

out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["run", "test", "metric_group", "values"])
for name in sys.argv[1:]:
    path = Path(name)
    tests = {}
    for line in path.read_text().splitlines():
        start = re.search(r"Start\s+(\d+): (\S+)", line)
        if start:
            tests[start[1]] = start[2]
        match = re.match(r"(\d+): (G5\.[5678]b?|C6|SOLVED|native-warm-start) (.*)", line)
        if not match:
            continue
        group, details = match[2], match[3]
        if details.startswith("gap diagnostic"):
            continue
        prefix = re.split(r"\b[\w]+=", details, maxsplit=1)[0]
        out.writerow([path.stem, tests[match[1]], (group + " " + prefix).strip(),
                      details[len(prefix):]])

    resources = path.with_suffix(".time")
    if resources.is_file() and resources.stat().st_size:
        seconds, kib = resources.read_text().split()
        out.writerow([path.stem, path.stem, "CTest resources",
                      f"wall_s={seconds} peak_KiB={kib}"])
