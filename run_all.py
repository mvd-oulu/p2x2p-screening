#!/usr/bin/env python3
"""
Reproduce all results and figures of the manuscript in one command.

    python run_all.py                       # parameters.yaml -> results/
    python run_all.py --params my.yaml --out results_my_case
    python run_all.py --compare             # also compare with reference_results/

Steps:
  1. screening.py          screening, 243 scenarios, switching values,
                           robustness checks, size analysis, stress cases
  2. design_conditions.py  buffer and receiver sizes, H2/O2 mass balance
  3. figures.py            figures (results/figures/)
  4. compare_results.py    optional check against reference_results/
"""
import argparse
import time

import screening
import design_conditions
import figures
import compare_results


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--params", default="parameters.yaml", help="parameter file")
    ap.add_argument("--out", default="results", help="output directory")
    ap.add_argument("--compare", action="store_true",
                    help="compare the outputs with reference_results/")
    a = ap.parse_args()

    t0 = time.time()
    print("1/3 Screening and sensitivity analysis (about 2-3 min) ...")
    screening.main(a.params, a.out)
    print("2/3 Design conditions and mass balance ...")
    design_conditions.main(a.params, a.out)
    print("3/3 Figures ...")
    figures.main(a.out)
    print(f"Done in {time.time() - t0:.0f} s. Outputs in '{a.out}/'.")
    if a.compare:
        compare_results.compare(a.out, "reference_results")


if __name__ == "__main__":
    main()
