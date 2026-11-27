"""Verify all candidate intersection arrays in data/candidates.txt."""

import os
import re
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from verify_candidates import full_feasibility_and_zero_eig  # noqa: E402


def main():
    cand_path = os.path.join(SCRIPT_DIR, "..", "data", "candidates.txt")
    total = 0
    passed = []
    with open(cand_path, encoding="utf-8") as f:
        for line in f:
            m = re.search(r"\{([^;]+); ([^}]+)\}", line)
            if not m:
                if line.strip():
                    print(line.strip())
                continue
            total += 1
            b = [int(x) for x in m.group(1).split(",")]
            c = [int(x) for x in m.group(2).split(",")]
            res = full_feasibility_and_zero_eig(b, c)
            if res is not None:
                passed.append(res)
                print("FEASIBLE HIT:", res)

    print(f"Verified {total} candidates -> feasible hits: {len(passed)}")


if __name__ == "__main__":
    main()
