#!/usr/bin/env python3
"""
Sizing of the design conditions by time-stepped mass balance (manuscript
Section 3.5.3, Eqs. buffer_size and receiver_size; Supplementary Material,
Section S2.5) and the hydrogen-oxygen mass balance of the central case.

A design condition decouples a slow supporting process (liquefier, vaporizer,
compressor, pressure reduction) from the market-facing flow of a conversion
subsystem. Its working inventory is the largest cumulative mismatch between
the market-facing flow and the flow that the slow process can follow over the
representative activation profiles:
  P1 scheduled full-range step of the electrolyzer; the pre-started liquefier
     follows from its minimum flow at its ramp rate (charging side of the
     buffer of liquid storage);
  P2 unscheduled full upward X2P activation over the mFRR endurance time
     while the vaporizer starts (discharging side of the buffer);
  P3 compressor start-up and ramp after an increase of electrolyzer
     production, plus one minimum-load batch for on-off operation below the
     compressor minimum load (low-pressure H2 and O2 receivers).
The physical inventory follows from the usable fraction of the pressure window.

All inputs are read from parameters.yaml (sections plant, electrolyzers,
hapc, oxygen_storage, design_conditions).

Usage:
    python design_conditions.py [parameters.yaml] [output_directory]
"""
import os
import sys

import numpy as np
import pandas as pd

import screening as S

DT_H = 6.0 / 3600.0   # time step of the mass balance: 6 s


def mismatch_mass(m_full, t_start_h, ramp_per_h, f_min, horizon_h, dt=DT_H):
    """Largest cumulative surplus (kg) when the market-facing flow steps to
    m_full at t = 0 and the slow process starts after t_start_h from f_min of
    full flow and ramps at ramp_per_h (fraction of full flow per hour)."""
    t = np.arange(0.0, horizon_h + dt, dt)
    f = np.where(t < t_start_h, 0.0,
                 np.minimum(1.0, f_min + ramp_per_h * (t - t_start_h)))
    surplus = np.cumsum(m_full * (1.0 - f) * dt)
    return float(surplus.max())


def rho_h2(p_bar):
    """H2 density (kg/m3) at 288 K with Z = 1 + 0.00062 p (screening estimate)."""
    return p_bar * 1e5 * 2.016e-3 / (8.314 * 288.0 * (1 + 0.00062 * p_bar))


def rho_o2(p_bar):
    """O2 density (kg/m3) at 288 K, ideal gas with Z = 0.95."""
    return p_bar * 1e5 * 32e-3 / (8.314 * 288.0 * 0.95)


def size_all(p, dc):
    pl, LHV, k_o2 = p["plant"], p["plant"]["LHV"], p["o2"]["ratio"]
    eta_e_max = max(el["eta"][1] for el in p["elec"].values()) / 100.0
    m_in = pl["P_p2x"] * 1000 * eta_e_max / LHV                   # largest injection flow (kg/h)
    m_out = pl["P_x2p"] * 1000 / (pl["etax"][0] / 100.0 * LHV)    # largest withdrawal flow (kg/h)
    n = S.num
    rows = []
    # --- gaseous buffer of liquid storage (Eq. buffer_size) ---------------
    ch = [mismatch_mass(m_in, 0.0, n(r), n(dc["liquefier_min_flow"]), 24.0)
          for r in dc["liquefier_ramp_per_h"]]
    dis = m_out * min(n(dc["vaporizer_start_h"]), n(dc["upward_endurance_h"]))
    bp = [n(x) for x in dc["buffer_pressure_bar"]]
    u = (bp[0] - bp[1]) / bp[0]
    for r, c in zip(dc["liquefier_ramp_per_h"], ch):
        w = c + dis
        rows.append(dict(element="H2 buffer of liquid storage",
                         case=f"liquefier {n(r) * 100:.0f} %/h",
                         charging_kg=c, discharging_kg=dis, working_kg=w,
                         physical_kg=w / u, volume_m3=w / u / rho_h2(bp[0]),
                         pressure=f"{bp[0]:.0f}->{bp[1]:.0f} bar"))
    # --- compressor receivers, H2 and O2 (Eq. receiver_size) --------------
    m_comp = mismatch_mass(m_in, n(dc["compressor_start_h"]),
                           1.0 / n(dc["compressor_ramp_h"]), 0.0, 2.0)
    batch = n(dc["compressor_min_load"]) * m_in * n(dc["compressor_min_load_batch_h"])
    rp = [n(x) for x in dc["receiver_pressure_bar"]]
    ur = (rp[0] - rp[1]) / rp[0]
    for gas, k, rho in (("H2", 1.0, rho_h2), ("O2", k_o2, rho_o2)):
        w = k * (m_comp + batch)
        rows.append(dict(element=f"{gas} compressor receiver",
                         case="start + ramp + min-load batch",
                         charging_kg=k * m_comp, discharging_kg=0.0,
                         working_kg=w, physical_kg=w / ur,
                         volume_m3=w / ur / rho(rp[0]),
                         pressure=f"{rp[0]:.0f}->{rp[1]:.0f} bar"))
    # --- fuel-supply receivers, H2 and O2 ---------------------------------
    for gas, k, rho in (("H2", 1.0, rho_h2), ("O2", k_o2, rho_o2)):
        w = k * m_out * n(dc["pressure_reduction_response_h"])
        rows.append(dict(element=f"{gas} fuel-supply receiver",
                         case="pressure-reduction response",
                         charging_kg=0.0, discharging_kg=w, working_kg=w,
                         physical_kg=w / ur, volume_m3=w / ur / rho(rp[0]),
                         pressure=f"{rp[0]:.0f}->{rp[1]:.0f} bar"))
    return pd.DataFrame(rows), m_in, m_out


def mass_balance(p):
    pl, LHV, k = p["plant"], p["plant"]["LHV"], p["o2"]["ratio"]
    M = pl["E_use"] * 1000 / LHV
    eta_e = [min(el["eta"][0] for el in p["elec"].values()),
             max(el["eta"][1] for el in p["elec"].values())]
    m_in = [pl["P_p2x"] * 1000 * e / 100 / LHV for e in eta_e]
    m_out = [pl["P_x2p"] * 1000 / (e / 100 * LHV) for e in (pl["etax"][1], pl["etax"][0])]
    return pd.DataFrame([
        dict(quantity="H2 usable inventory (kg)", value=f"{M:,.0f}"),
        dict(quantity="H2 injection flow (kg/h)", value=f"{m_in[0]:.0f}-{m_in[1]:.0f}"),
        dict(quantity="H2 withdrawal flow (kg/h)", value=f"{m_out[0]:.0f}-{m_out[1]:.0f}"),
        dict(quantity="O2 inventory, stoichiometric (t)", value=f"{k * M / 1000:,.0f}"),
        dict(quantity="O2 production by electrolysis (t/h)",
             value=f"{k * m_in[0] / 1000:.2f}-{k * m_in[1] / 1000:.2f}"),
        dict(quantity="O2 consumption by H-APC (t/h)",
             value=f"{k * m_out[0] / 1000:.1f}-{k * m_out[1] / 1000:.1f}"),
        dict(quantity="O2 storage volume at 200 bar (m3, ideal gas)",
             value=f"{k * M / (200e5 * 32e-3 / (8.314 * 288)):,.0f}"),
        dict(quantity="H2 storage volume at 200 bar (m3)", value=f"{M / rho_h2(200):,.0f}"),
    ])


def main(path="parameters.yaml", outdir="results"):
    os.makedirs(outdir, exist_ok=True)
    p = S.load_parameters(path)
    df, m_in, m_out = size_all(p, S.SETTINGS["design_conditions"])
    df.to_csv(os.path.join(outdir, "design_conditions.csv"), index=False)
    mb = mass_balance(p)
    mb.to_csv(os.path.join(outdir, "h2_o2_mass_balance.csv"), index=False)
    pd.set_option("display.width", 200)
    print(f"largest injection flow {m_in:.0f} kg/h, largest withdrawal flow {m_out:.0f} kg/h")
    print(df.round(1).to_string(index=False))
    print(mb.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "parameters.yaml",
         sys.argv[2] if len(sys.argv) > 2 else "results")
