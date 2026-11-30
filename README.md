# Requirement-traced screening of Power-to-X-to-Power configurations

Code and data to reproduce the results and figures of

> A. Hölsä, I. Banagar, D. Walica, J. Archier, A. Andwari, J. Könnö, M. Mikulski,
> *Requirement-traced screening of Power-to-X-to-Power design spaces for electricity-market eligibility*,
> submitted to *Applied Energy* (2026).

The code was written by Aapo Hölsä; the study it supports is by Hölsä et al. (see [Citation](#citation)).
It was developed with the assistance of a generative AI tool and checked by the author; running
`python run_all.py --compare` reproduces the reference results in `reference_results/`.

The code screens hydrogen-based P2x2P plant configurations, made up of four electrolyzers, four hydrogen-storage variants and a
hydrogen–argon power-cycle (H-APC) engine, against the requirements of the Finnish day-ahead and
frequency-reserve markets. Each configuration and product direction is classified as feasible (1),
conditionally feasible (0.5) or excluded (0). The code also computes the robustness of these
decisions and their dependence on plant size.

---

## Quick start

Requires Python ≥ 3.9.

```bash
git clone <repository-url>
cd p2x2p-screening
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_all.py --compare
```

`run_all.py` writes all tables to `results/` and all figures to `results/figures/`. It takes about
2–3 minutes on a laptop; most of the time goes to the switching-value scan and the
Latin-hypercube check. With `--compare`, it checks every CSV file against `reference_results/`,
which holds the outputs reported in the manuscript.

Single steps can also be run on their own:

```bash
python screening.py parameters.yaml results          # screening and sensitivity analysis
python design_conditions.py parameters.yaml results  # buffer and receiver sizes, H2/O2 balance
python figures.py results                            # figures
python compare_results.py results reference_results  # comparison with the reference
```

---

## Repository contents

| File | Content |
|---|---|
| `parameters.yaml` | **All inputs**: plant size, thresholds, market requirements, electrolyzer, H-APC and storage attributes, evidence classes, scenario grid, design-condition and size-analysis settings |
| `screening.py` | Screening rules, scenario enumeration, switching values, robustness checks, size analysis, H-APC stress cases, SOE external-heat case |
| `design_conditions.py` | Time-stepped mass balances of the gaseous buffer and the receivers; H₂/O₂ mass balance |
| `figures.py` | Retention heat map and plant-size maps |
| `run_all.py` | Runs everything in order |
| `compare_results.py` | Compares a results directory with `reference_results/` |
| `reference_results/` | Outputs used in the manuscript (CSV and figures) |
| `requirements.txt` | Python package requirements |

---

## Where to change the inputs

All inputs are in `parameters.yaml`; no code changes are needed. Ranges are written as `[lo, hi]` and
are evaluated with the range rule of the manuscript. Point values get a plausible interval from their
evidence class. Fractions may be written as quoted ratios, e.g. `"100/600"`. The value `1000` marks an
attribute that does not limit (no ramp or flow limit).

| To change | Section of `parameters.yaml` |
|---|---|
| Plant size (P2X and X2P power, storage capacity) | `plant` |
| Required readiness, loss limit, holding period, minimum utilization, activation and lead times | `thresholds` |
| Threshold values combined in the 81 scenarios | `scenarios` |
| Ramp requirements, minimum bids and endurance times of the market products | `markets` |
| Electrolyzer attributes (TRL, minimum load, start times, ramp rates, efficiency) | `electrolyzers.<name>` |
| H-APC attributes and stress cases | `hapc`, `hapc_stress_cases` |
| Storage attributes (TRL, loss, cycling, flow limits, charging and discharging paths) | `storages.<name>` |
| Size scaling of boil-off; compressor minimum-load range | `boil_off_reference_MWh`, `compressor_min_load_range` |
| Oxygen store | `oxygen_storage` |
| Which variants are combined into configurations and their numbering | `configurations` |
| Plausible-interval factors of the evidence classes | `evidence_classes` |
| Buffer and receiver sizing assumptions | `design_conditions` |
| Size-analysis grid and power ratios; Latin-hypercube samples | `size_analysis`, `lhs` |

### Adding a variant

- **New electrolyzer:** add a block under `electrolyzers` with the same keys as the existing ones, then add
  its name to `configurations.electrolyzer_order`.
- **New storage variant:** add a block under `storages`, then add its name to
  `configurations.storage_order`. Set the flags as follows:
  - `decoupled_by_receiver: true` if a receiver or buffer decouples a compressor-based charging path.
  - `boil_off_scaled: true` if the loss scales with tank size.
  - `discharge_dynamics_quantified: false` if the ramp rate and minimum load of the discharging path are unknown. This treats them as an unbounded range, so the online X2P decisions become conditional.
- **Evidence classes for point values:** each point-valued attribute needs an evidence class, so that its plausible interval is
  defined. For electrolyzers, list the classes of the ramp rates in `ramp_evidence`. For storage variants, list
  them in `point_evidence`.

Configurations are numbered storage-major in the order of `configurations`. The default order gives
the numbering of the manuscript (1–4 LH₂ direct, 5–8 GH₂, 9–12 lined-rock cavern, 13–16 LH₂ with
buffer).

---

## Outputs and where they appear in the manuscript

| Output (`results/`) | Content | Manuscript |
|---|---|---|
| `summary.txt` | Per-configuration counts, retention frequencies, Gate B outcome, combination totals, scenario summary, LHS result | Section 4.1 |
| `retention_configuration.csv` | Baseline technical decision, feasible and conditional product directions, ρ_c, ρ_c^full, Gate B | Table `tab:configuration_retention` |
| `baseline_decisions.csv` | All individual decisions of the baseline (readiness, storage service, market, combined) | Sections 4.1–4.2 |
| `baseline_counts.csv` | Feasible, conditional and excluded configuration–product-set combinations | Supplementary Table S4 |
| `retention_product_direction.csv` | ρ and ρ^full of each product direction | Fig. `fig:retention_heatmap` |
| `scenarios.csv` | Retained configurations in each of the 243 scenarios | Section 4.1 |
| `switching_values_all.csv`, `decision_critical.csv` | Switching values and decision-critical inputs (κ = 1) | Table `tab:decision_critical_inputs` |
| `closest_noncritical.csv` | Non-critical inputs with the smallest margin | Section 4.3 |
| `operating_conditions.csv` | Time to full output from a cold state; hot-standby condition | Table `tab:configuration_retention`, note a |
| `hapc_stress.csv` | X2P decisions in the H-APC stress cases | Section 4.3; Supplementary S5 |
| `non_monotone.csv`, `lhs_outside_bounds.csv` | Monotonicity check and Latin-hypercube check of the bounding states | Supplementary S5 |
| `size_switching_values.csv` | Switching values in installed power and storage capacity | Tables `tab:size_power`, `tab:size_duration` |
| `size_duration_windows.csv` | Cycle-duration windows of the storage-service rules | Section 4.4 |
| `size_map_ratio{1,2,4}.csv` | Configuration status over power and storage-to-power ratio | Fig. `fig:size_map`; Supplementary Fig. S1 |
| `*_soe_external_heat.csv` | SOE with external heat (efficiency 65–80 %) | Supplementary S5 |
| `design_conditions.csv`, `h2_o2_mass_balance.csv` | Buffer and receiver inventories; H₂/O₂ balance | Table `tab:storage_requirements`; Supplementary S2.5 |
| `figures/retention_heatmap.*` | Retention and feasibility frequencies | Fig. `fig:retention_heatmap` |
| `figures/size_map.*`, `figures/size_map_ratio{1,4}.*` | Size maps | Fig. `fig:size_map`; Supplementary Fig. S1 |

The framework diagram (Fig. 1) and the graphical abstract were drawn by hand and are not generated
by this code.

---

## Code structure (`screening.py`)

| Function | Manuscript |
|---|---|
| `load_parameters` | Reads `parameters.yaml`; `efficiency_external_heat` is used with `soe_external_heat=True` |
| `le_rule`, `ge_rule`, `bid_rule` | Eqs. `range_rule`, `bid_rule` |
| `flows`, `scaled_loss`, `storage_service` | Eqs. `storage_flows`–`storage-service-feasibility` (loss, cycling, flow limits, oxygen store) |
| `p2x_market`, `x2p_market`, `_endurance`, `_path_start` | Eqs. `mfrr_standby`–`market_decision` (standby start rule, online capacity, bid rule, endurance) |
| `screen` | All decisions of all configurations (Eq. `p2x-combined-feasibility`) and retention (Eq. `configuration-retention-case-study`) |
| `portfolio_counts` | Configuration–product-set combinations (Supplementary S4) |
| `apply_state`, `bounded_screen`, `run_scenarios` | Favourable and unfavourable attribute states, efficiency corners, 243 scenarios |
| `build_inputs`, `switching_values` | Switching values and κ (Eqs. `switching_values`, `decision_critical`) |
| `duration_windows`, `size_map`, `size_switching_table` | Plant-size analysis (Eqs. `cycle_duration`, `duration_switching`) |
| `operating_conditions` | Day-ahead operating condition (Eq. `spot_start`) |
| `monotonicity`, `lhs_check` | Robustness checks of the bounding states |
| `summarise`, `main` | Output tables |

---

## Notes on reproducibility

- The Latin-hypercube check uses a fixed seed (`lhs.seed`), so all outputs are deterministic.
- The H-APC is shared by all configurations and is evaluated at concept level. Its provisional
  attributes are examined in the stress cases rather than in the 243 scenarios.
- Frequencies ρ depend on the enumerated scenario set and are not probabilities.
- Earlier versions of the analysis read their inputs from a spreadsheet. All inputs are now in
  `parameters.yaml`, which gives the same decisions.

## Citation

If you use the code, please cite the article above; citation details will be updated on
publication. GitHub's "Cite this repository" button uses `CITATION.cff`.

## License

MIT License, copyright (c) 2026 University of Oulu; see `LICENSE`.

## Funding

Integrated Hydrogen–Argon Power Cycle (iHAPC) project, co-funded by Business Finland
(ref. 10309/31/2023).

## Contact

Aapo Hölsä, University of Oulu, Aapo.Holsa@oulu.fi
