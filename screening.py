#!/usr/bin/env python3
"""
Requirement-traced screening of P2x2P configurations: rule engine, scenario
enumeration, switching values, robustness checks, and plant-size analysis.

Reproduces the screening results of the manuscript
  "Requirement-traced screening of Power-to-X-to-Power design spaces for
   electricity-market eligibility" (Applied Energy, submitted).

All inputs are read from parameters.yaml. Equation and table labels in the
comments refer to the manuscript.

Usage:
    python screening.py [parameters.yaml] [output_directory]
"""
import copy
import itertools
import math
import os
import sys

import numpy as np
import pandas as pd
import yaml

TOL = 1e-9

# Product directions (Table tab:market_requirements)
PRODUCTS = ["spot", "mFRR_up", "mFRR_down", "aFRR_up", "aFRR_down",
            "FCR-N", "FCR-D_up", "FCR-D_down", "FFR_up"]
# Standby-based product direction of each pathway (Eq. mfrr_standby)
STANDBY = {"P2X": "mFRR_down", "X2P": "mFRR_up"}

# ---------------------------------------------------------------------------
# Settings filled from parameters.yaml by load_parameters()
# ---------------------------------------------------------------------------
K = {}                       # evidence classes -> (k_L, k_U)
ELEC_RAMP_CLASS = {}         # electrolyzer -> (class of increase, class of reduction)
STOR_POINT_CLASS = {}        # (storage, attribute key) -> evidence class
COMPRESSOR_LAM_RANGE = (25.0, 50.0)
COMPRESSOR_STORAGES = ()     # storages whose charging path has a compressor
RECEIVER_DECOUPLED = ()      # storages decoupled by a receiver (design condition)
BOILOFF_SCALED = ()          # storages whose loss scales with tank size
UNQUANTIFIED_DISCHARGE = ()  # storages with unquantified discharging dynamics
E_REF = 350.0                # reference capacity of the boil-off range (MWh)
T_END = {}                   # endurance time per product direction (h)
THRESHOLDS = {}              # threshold scenarios (full factorial)
BASE_THR = {}                # baseline thresholds
HAPC_STRESS = {}             # H-APC stress cases
SETTINGS = {}                # remaining raw settings (design conditions, size analysis, LHS)

# map of YAML point-evidence keys to internal storage attribute keys
_POINT_KEYS = {"loss_percent_per_day": "loss", "cycles_per_a": "efc",
               "charging_ramp": "r_ch", "charging_min_load": "lam_ch",
               "charging_start_up": "t_ch", "discharging_start_up": "t_dis"}


def num(x):
    """Number or a quoted ratio such as "100/600"."""
    if isinstance(x, str):
        a, b = x.split("/")
        return float(a) / float(b)
    return float(x)


def pair(x):
    return (num(x[0]), num(x[1])) if isinstance(x, (list, tuple)) else (num(x), num(x))


def load_parameters(path="parameters.yaml", soe_external_heat=False):
    """Read parameters.yaml, set the module settings, and return the
    parameter dictionary p used by all rules."""
    global K, ELEC_RAMP_CLASS, STOR_POINT_CLASS, COMPRESSOR_LAM_RANGE, \
        COMPRESSOR_STORAGES, RECEIVER_DECOUPLED, BOILOFF_SCALED, \
        UNQUANTIFIED_DISCHARGE, E_REF, T_END, THRESHOLDS, BASE_THR, \
        HAPC_STRESS, SETTINGS
    with open(path, encoding="utf-8") as f:
        y = yaml.safe_load(f)

    K = {k: pair(v) for k, v in y["evidence_classes"].items()}
    pl, th, mk = y["plant"], y["thresholds"], y["markets"]
    p = {}
    p["plant"] = dict(P_p2x=num(pl["P_p2x_MW"]), P_x2p=num(pl["P_x2p_MW"]),
                      E_use=num(pl["E_use_MWh"]), LHV=num(pl["LHV_kWh_per_kg"]),
                      etax=pair(y["hapc"]["net_efficiency_percent"]))
    p["thr"] = dict(TRL_req=num(th["TRL_req"]), T_mFRR=num(th["T_mFRR_min"]),
                    T_DA_min=num(th["T_DA_min"]), t_hold_h=num(th["t_hold_h"]),
                    eps=num(th["eps_percent"]), N_EFC_min=num(th["N_EFC_min_per_a"]))
    p["mkt"] = dict(r_req={k: num(mk[k]["r_req"]) for k in PRODUCTS},
                    bid={k: num(mk[k]["bid_min"]) for k in PRODUCTS})
    T_END = {k: num(mk[k]["endurance_h"]) for k in PRODUCTS if k != "spot"}

    p["elec"], ELEC_RAMP_CLASS = {}, {}
    for e, d in y["electrolyzers"].items():
        eta = d["efficiency_external_heat"] if (soe_external_heat and
                                               "efficiency_external_heat" in d) \
            else d["efficiency_LHV_percent"]
        p["elec"][e] = dict(TRL=pair(d["TRL"]), lam=pair(d["min_load_percent"]),
                            r_inc=num(d["ramp_increase"]), r_red=num(d["ramp_reduction"]),
                            t_hot=pair(d["hot_start_min"]), t_cold=pair(d["cold_start_min"]),
                            eta=pair(eta))
        ELEC_RAMP_CLASS[e] = tuple(d["ramp_evidence"])

    h = y["hapc"]
    p["hapc"] = dict(t_hot=num(h["hot_start_min"]), t_cold=num(h["cold_start_min"]),
                     TRL=pair(h["TRL"]), r=num(h["ramp"]), lam=pair(h["min_load_percent"]))
    HAPC_STRESS = {c: dict(t_hot=num(v["hot_start_min"]), r=num(v["ramp"]),
                           lam=pair(v["min_load_percent"]))
                   for c, v in y["hapc_stress_cases"].items()}

    p["stor"], STOR_POINT_CLASS = {}, {}
    comp, dec, boil, unq = [], [], [], []
    for s, d in y["storages"].items():
        ch, di = d["charging"], d["discharging"]
        p["stor"][s] = dict(TRL=pair(d["TRL"]), loss=pair(d["loss_percent_per_day"]),
                            efc=pair(d["cycles_per_a"]), qin=pair(d["flow_in"]),
                            qout=pair(d["flow_out"]), r_ch=num(ch["ramp"]),
                            r_dis=num(di["ramp"]), lam_ch=num(ch["min_load"]),
                            lam_dis=num(di["min_load"]), t_ch=num(ch["start_up"]),
                            t_dis=num(di["start_up"]))
        for k, cls in (d.get("point_evidence") or {}).items():
            STOR_POINT_CLASS[(s, _POINT_KEYS[k])] = cls
        if d.get("decoupled_by_receiver"):
            comp.append(s); dec.append(s)
        if d.get("boil_off_scaled"):
            boil.append(s)
        if not d.get("discharge_dynamics_quantified", True):
            unq.append(s)
    COMPRESSOR_STORAGES, RECEIVER_DECOUPLED = tuple(comp), tuple(dec)
    BOILOFF_SCALED, UNQUANTIFIED_DISCHARGE = tuple(boil), tuple(unq)
    E_REF = num(y["boil_off_reference_MWh"])
    COMPRESSOR_LAM_RANGE = pair(y["compressor_min_load_range"])

    o2 = y["oxygen_storage"]
    p["o2"] = dict(efc=pair(o2["cycles_per_a"]), loss=pair(o2["loss_percent_per_day"]),
                   ratio=num(o2["kg_O2_per_kg_H2"]))

    c = y["configurations"]
    p["configs"] = [(e, s) for s in c["storage_order"] for e in c["electrolyzer_order"]]

    sc = y["scenarios"]
    THRESHOLDS = {"TRL_req": [num(x) for x in sc["TRL_req"]],
                  "t_hold_h": [num(x) for x in sc["t_hold_h"]],
                  "N_EFC_min": [num(x) for x in sc["N_EFC_min_per_a"]],
                  "eps": [num(x) for x in sc["eps_percent"]]}
    BASE_THR = {k: p["thr"][k] for k in ("TRL_req", "t_hold_h", "N_EFC_min", "eps", "T_DA_min")}
    SETTINGS = dict(design_conditions=y["design_conditions"],
                    size_analysis=y["size_analysis"], lhs=y["lhs"])
    return p


# ============================================================================
# Range rule and bid rule (Eqs. range_rule, bid_rule)
# ============================================================================
def le_rule(lo, hi, T):          # requirement a <= T, Eq. range_rule
    return 1.0 if hi <= T + TOL else (0.5 if lo <= T + TOL else 0.0)


def ge_rule(lo, hi, T):          # requirement a >= T
    return 1.0 if lo >= T - TOL else (0.5 if hi >= T - TOL else 0.0)


def bid_rule(c_lo, c_hi, P, bid):  # Eq. bid_rule
    return 1.0 if c_lo * P >= bid - TOL else (0.5 if c_hi * P >= bid - TOL else 0.0)


# ============================================================================
# Storage service and market rules (Sections 2.5.1-2.5.2)
# ============================================================================
def flows(p, e):
    pl, el = p["plant"], p["elec"][e]
    M = pl["E_use"] * 1000.0 / pl["LHV"]
    m_in = tuple(pl["P_p2x"] * 1000.0 * x / 100.0 / pl["LHV"] for x in el["eta"])
    m_out = (pl["P_x2p"] * 1000.0 / (pl["etax"][1] / 100.0 * pl["LHV"]),
             pl["P_x2p"] * 1000.0 / (pl["etax"][0] / 100.0 * pl["LHV"]))
    return M, m_in, m_out


def scaled_loss(p, s):
    lo, hi = p["stor"][s]["loss"]
    if s in BOILOFF_SCALED:
        f = (p["plant"]["E_use"] / E_REF) ** (-1.0 / 3.0)
        return lo * f, hi * f
    return lo, hi


def _loss_rule(loss, tau_lo, tau_hi, eps):
    if loss[1] * tau_hi / 24.0 <= eps + TOL:
        return 1.0
    if loss[0] * tau_lo / 24.0 <= eps + TOL:
        return 0.5
    return 0.0


def _efc_rule(efc, nphys_hi, nmin):
    if efc[0] >= nphys_hi - TOL:
        return 1.0
    if efc[1] < nmin - TOL:
        return 0.0
    return 0.5


def storage_service(p, e, s):
    th, st = p["thr"], p["stor"][s]
    M, m_in, m_out = flows(p, e)
    tf_min, tf_max = M / m_in[1], M / m_in[0]
    te_min, te_max = M / m_out[1], M / m_out[0]
    tau_lo = tf_min + te_min + th["t_hold_h"]
    tau_hi = tf_max + te_max + th["t_hold_h"]
    nphys_hi = 8760.0 / (tf_min + te_min)
    loss = _loss_rule(scaled_loss(p, s), tau_lo, tau_hi, th["eps"])
    efc = _efc_rule(st["efc"], nphys_hi, th["N_EFC_min"])
    qin_lo, qin_hi = m_in[0] / M, m_in[1] / M
    qout_lo, qout_hi = m_out[0] / M, m_out[1] / M
    qin = 1.0 if st["qin"][0] >= qin_hi else (0.0 if st["qin"][1] < qin_lo else 0.5)
    qout = 1.0 if st["qout"][0] >= qout_hi else (0.0 if st["qout"][1] < qout_lo else 0.5)
    # O2 storage (same cycle as H2, mass ratio cancels in tau and N_phys)
    o2 = min(_loss_rule(p["o2"]["loss"], tau_lo, tau_hi, th["eps"]),
             _efc_rule(p["o2"]["efc"], nphys_hi, th["N_EFC_min"]))
    return dict(loss=loss, efc=efc, qin=qin, qout=qout, o2=o2,
                service=min(loss, efc, qin, qout, o2))


def _endurance(p, e, k, pathway):
    """Inventory (X2P upward) or headroom (P2X downward) for the minimum bid
    over the endurance time; the whole usable inventory is the reference."""
    if k == "spot":
        return 1.0
    up = k.endswith("_up") or k == "FFR_up"
    down = k.endswith("_down")
    sym = k == "FCR-N"
    if pathway == "X2P" and not (up or sym):
        return 1.0
    if pathway == "P2X" and not (down or sym):
        return 1.0
    M, m_in, m_out = flows(p, e)
    bid = p["mkt"]["bid"][k]
    pl = p["plant"]
    if pathway == "X2P":
        need = bid * 1000.0 / (pl["etax"][0] / 100.0 * pl["LHV"]) * T_END[k]
    else:
        need = bid * 1000.0 * p["elec"][e]["eta"][1] / 100.0 / pl["LHV"] * T_END[k]
    if sym:
        need *= 2.0   # up and down reservations held simultaneously
    return 1.0 if M >= need - TOL else 0.0


def _path_start(st, s, which):
    """Start-up time (min) of a storage path that is not decoupled: start-up
    plus full-range ramp time."""
    if s in RECEIVER_DECOUPLED:
        return 0.0
    t = st["t_ch"] if which == "ch" else st["t_dis"]
    r = st["r_ch"] if which == "ch" else st["r_dis"]
    ramp = 100.0 / r / 60.0 if r < 999 else 0.0
    return t + ramp


def p2x_market(p, e, s):
    el, st, mk, th = p["elec"][e], p["stor"][s], p["mkt"], p["thr"]
    P = p["plant"]["P_p2x"]
    rq, bid = mk["r_req"], mk["bid"]
    out = {"spot": 1.0}
    # standby mFRR down: start-up to full output within T_act, capacity 1
    t_path = _path_start(st, s, "ch")
    out["mFRR_down"] = min(le_rule(*el["t_hot"], th["T_mFRR"]),
                           1.0 if t_path <= th["T_mFRR"] + TOL else 0.0,
                           1.0 if P >= bid["mFRR_down"] - TOL else 0.0)
    lam_lo, lam_hi = el["lam"][0] / 100.0, el["lam"][1] / 100.0
    lch = st["lam_ch"] / 100.0
    online = {"mFRR_up": "red", "aFRR_up": "red", "aFRR_down": "inc",
              "FCR-D_up": "red", "FCR-D_down": "inc", "FFR_up": "red"}
    for k, d in online.items():
        r_e = el["r_red"] if d == "red" else el["r_inc"]
        base = min(1.0, r_e / rq[k], st["r_ch"] / rq[k], 1.0 - lch)
        out[k] = bid_rule(min(base, 1.0 - lam_hi), min(base, 1.0 - lam_lo), P, bid[k])
    k = "FCR-N"
    base = min(1.0, el["r_inc"] / rq[k], el["r_red"] / rq[k],
               st["r_ch"] / rq[k], (1.0 - lch) / 2.0)
    out[k] = bid_rule(min(base, (1.0 - lam_hi) / 2.0),
                      min(base, (1.0 - lam_lo) / 2.0), P, bid[k])
    for k in PRODUCTS:
        out[k] = min(out[k], _endurance(p, e, k, "P2X"))
    return out


def x2p_market(p, s, e=None):
    hx, st, mk, th = p["hapc"], p["stor"][s], p["mkt"], p["thr"]
    P = p["plant"]["P_x2p"]
    rq, bid = mk["r_req"], mk["bid"]
    out = {"spot": 1.0}
    t_path = _path_start(st, s, "dis")
    out["mFRR_up"] = min(1.0 if hx["t_hot"] <= th["T_mFRR"] + TOL else 0.0,
                         1.0 if t_path <= th["T_mFRR"] + TOL else 0.0,
                         1.0 if P >= bid["mFRR_up"] - TOL else 0.0)
    lam_lo, lam_hi = hx["lam"][0] / 100.0, hx["lam"][1] / 100.0
    ldis = st["lam_dis"] / 100.0
    for k in ["mFRR_down", "aFRR_up", "aFRR_down", "FCR-D_up", "FCR-D_down", "FFR_up"]:
        base = min(1.0, hx["r"] / rq[k], st["r_dis"] / rq[k], 1.0 - ldis)
        out[k] = bid_rule(min(base, 1.0 - lam_hi), min(base, 1.0 - lam_lo), P, bid[k])
    k = "FCR-N"
    base = min(1.0, hx["r"] / rq[k], st["r_dis"] / rq[k], (1.0 - ldis) / 2.0)
    out[k] = bid_rule(min(base, (1.0 - lam_hi) / 2.0),
                      min(base, (1.0 - lam_lo) / 2.0), P, bid[k])
    if s in UNQUANTIFIED_DISCHARGE:
        # vaporizer ramp and minimum load not quantified: evidence range
        # unbounded, so online decisions cannot be feasible (range rule)
        for k in ["mFRR_down", "aFRR_up", "aFRR_down", "FCR-N", "FCR-D_up",
                  "FCR-D_down", "FFR_up"]:
            out[k] = min(out[k], 0.5)
    e = e or p["configs"][0][0]
    for k in PRODUCTS:
        out[k] = min(out[k], _endurance(p, e, k, "X2P"))
    return out


DEC_NAMES = (["TRL_e", "TRL_s", "loss", "efc", "qin", "qout", "o2", "service",
              "technical"] + [f"P2X|{k}|market" for k in PRODUCTS]
             + [f"X2P|{k}|market" for k in PRODUCTS]
             + [f"P2X|{k}" for k in PRODUCTS] + [f"X2P|{k}" for k in PRODUCTS]
             + ["retained"])
DEC_IDX = {n: i for i, n in enumerate(DEC_NAMES)}


def screen(p):
    th = p["thr"]
    out = np.zeros((len(p["configs"]), len(DEC_NAMES)))
    for i, (e, s) in enumerate(p["configs"]):
        trl_e = ge_rule(*p["elec"][e]["TRL"], th["TRL_req"])
        trl_s = ge_rule(*p["stor"][s]["TRL"], th["TRL_req"])
        sv = storage_service(p, e, s)
        tech = min(trl_e, trl_s, sv["service"])
        pm = p2x_market(p, e, s)
        xm = x2p_market(p, s, e)
        row = [trl_e, trl_s, sv["loss"], sv["efc"], sv["qin"], sv["qout"],
               sv["o2"], sv["service"], tech]
        row += [pm[k] for k in PRODUCTS] + [xm[k] for k in PRODUCTS]
        row += [min(trl_e, trl_s, sv["service"], pm[k]) for k in PRODUCTS]
        row += [min(trl_s, sv["service"], xm[k]) for k in PRODUCTS]
        row += [1.0 if min(tech, pm["spot"], xm["spot"]) > 0 else 0.0]
        out[i] = row
    return out


# ============================================================================
# Combination counts (Supplementary Material, Section S4)
# ============================================================================
def portfolio_counts(dec):
    rows = []
    for i in range(dec.shape[0]):
        tech = dec[i, DEC_IDX["technical"]]
        n = {}
        for k in ("P2X", "X2P"):
            vals = np.minimum(tech, np.array(
                [dec[i, DEC_IDX[f"{k}|{m}|market"]] for m in PRODUCTS]))
            spot, others = vals[0], vals[1:]
            n1 = int(np.sum(others == 1.0))
            nr = int(np.sum(others > 0))
            n[k] = ((2 ** n1) if spot == 1.0 else 0,
                    (2 ** nr) if spot > 0 else 0)
        feas = n["P2X"][0] * n["X2P"][0]
        ret = n["P2X"][1] * n["X2P"][1]
        total = 2 ** 8 * 2 ** 8
        rows.append(dict(feasible=feas, conditional=ret - feas,
                         excluded=total - ret))
    return pd.DataFrame(rows)


# ============================================================================
# Attribute states and threshold scenarios (Section 2.6)
# ============================================================================
def scaled(x, cls, direction, favourable):
    kL, kU = K[cls]
    if direction > 0:
        return x * (kU if favourable else kL)
    return x * (kL if favourable else kU)


def apply_state(p0, state):
    """state in {'baseline', 'favourable', 'unfavourable'}.
    Ranged attributes are set to the favourable/unfavourable bound; point
    attributes with an evidence class to the bound of their plausible
    interval. H-APC attributes, efficiencies and placeholders are unchanged."""
    if state == "baseline":
        return p0
    fav = state == "favourable"
    p = copy.deepcopy(p0)
    pick = lambda rng, d: ((rng[1] if fav else rng[0]) if d > 0
                           else (rng[0] if fav else rng[1]))
    for e, el in p["elec"].items():
        b = pick(el["TRL"], +1); el["TRL"] = (b, b)
        b = pick(el["lam"], -1); el["lam"] = (b, b)
        b = pick(el["t_hot"], -1); el["t_hot"] = (b, b)
        b = pick(el["t_cold"], -1); el["t_cold"] = (b, b)
        ci, cr = ELEC_RAMP_CLASS[e]
        el["r_inc"] = scaled(el["r_inc"], ci, +1, fav)
        el["r_red"] = scaled(el["r_red"], cr, +1, fav)
    for s, st in p["stor"].items():
        b = pick(st["TRL"], +1); st["TRL"] = (b, b)
        if (s, "loss") in STOR_POINT_CLASS:
            x = scaled(st["loss"][0], STOR_POINT_CLASS[(s, "loss")], -1, fav)
            st["loss"] = (x, x)
        else:
            b = pick(st["loss"], -1); st["loss"] = (b, b)
        if (s, "efc") in STOR_POINT_CLASS:
            x = scaled(st["efc"][0], STOR_POINT_CLASS[(s, "efc")], +1, fav)
            st["efc"] = (x, x)
        else:
            b = pick(st["efc"], +1); st["efc"] = (b, b)
        for key, d in (("r_ch", +1), ("lam_ch", -1), ("t_ch", -1),
                       ("t_dis", -1)):
            if (s, key) in STOR_POINT_CLASS:
                st[key] = scaled(st[key], STOR_POINT_CLASS[(s, key)], d, fav)
        if s in COMPRESSOR_STORAGES:
            st["lam_ch"] = COMPRESSOR_LAM_RANGE[0] if fav else COMPRESSOR_LAM_RANGE[1]
    return p


def with_thresholds(p0, thr):
    p = copy.deepcopy(p0)
    p["thr"].update(thr)
    return p
# ---------------------------------------------------------------------------
# Bounding attribute states. Efficiencies act in opposite directions on the
# loss rule (longer cycle) and the cycling rule (shorter cycle), so the
# bounding states evaluate both efficiency bounds and keep, per decision,
# the least (unfavourable) or most (favourable) favourable outcome.
# ---------------------------------------------------------------------------
def _eta_corners(p):
    out = []
    for ie in (0, 1):
        for ix in (0, 1):
            q = copy.deepcopy(p)
            for e, el in q["elec"].items():
                el["eta"] = (el["eta"][ie],) * 2
            q["plant"]["etax"] = (q["plant"]["etax"][ix],) * 2
            out.append(q)
    return out


def bounded_screen(p0, state):
    if state == "baseline":
        return screen(p0)
    d = np.stack([screen(q) for q in _eta_corners(apply_state(p0, state))])
    return d.max(axis=0) if state == "favourable" else d.min(axis=0)


def run_scenarios(p0):
    keys = list(THRESHOLDS)
    recs, decs = [], []
    base = screen(with_thresholds(p0, BASE_THR))
    pw = [i for i, n in enumerate(DEC_NAMES) if n.count("|") == 1]
    for combo in itertools.product(*[THRESHOLDS[k] for k in keys]):
        thr = dict(zip(keys, combo))
        for state in ("baseline", "favourable", "unfavourable"):
            d = bounded_screen(with_thresholds(p0, thr), state)
            decs.append(d)
            recs.append(dict(**thr, state=state,
                             delta_N=int(np.sum(d[:, pw] != base[:, pw])),
                             n_retained=int(d[:, DEC_IDX["retained"]].sum())))
    return pd.DataFrame(recs), np.stack(decs), base


# ============================================================================
# Switching values (Eqs. switching_values, decision_critical)
# ============================================================================
class Input:
    def __init__(self, name, group, x0, plaus, setter, domain, scale="log",
                 integer=False, configs=None, kind="point"):
        self.name, self.group, self.x0, self.plaus = name, group, x0, plaus
        self.setter, self.domain, self.scale = setter, domain, scale
        self.integer, self.configs, self.kind = integer, configs, kind


def _rng(key):
    return (min(THRESHOLDS[key]), max(THRESHOLDS[key]))


def build_inputs(p0):
    ins = []
    cfg = p0["configs"]
    idx_e = lambda e: [i for i, (a, _) in enumerate(cfg) if a == e]
    idx_s = lambda s: [i for i, (_, b) in enumerate(cfg) if b == s]

    def set_path(path, pair=False):
        def f(p, x):
            d = p
            for k in path[:-1]:
                d = d[k]
            d[path[-1]] = (x, x) if pair else x
        return f

    for e, el in p0["elec"].items():
        ci, cr = ELEC_RAMP_CLASS[e]
        ins += [
            Input(f"{e} TRL", "electrolyzer", None, el["TRL"],
                  set_path(["elec", e, "TRL"], True), (1, 9), "lin", True,
                  idx_e(e), "ranged"),
            Input(f"{e} minimum load (%)", "electrolyzer", None, el["lam"],
                  set_path(["elec", e, "lam"], True), (0.0, 99.9), "lin",
                  configs=idx_e(e), kind="ranged"),
            Input(f"{e} hot start (min)", "electrolyzer", None, el["t_hot"],
                  set_path(["elec", e, "t_hot"], True), (0.01, 1e3),
                  configs=idx_e(e), kind="ranged"),
            Input(f"{e} cold start (min)", "electrolyzer", None, el["t_cold"],
                  set_path(["elec", e, "t_cold"], True), (0.1, 1e4),
                  configs=idx_e(e), kind="ranged"),
            Input(f"{e} efficiency LHV (%)", "electrolyzer", None, el["eta"],
                  set_path(["elec", e, "eta"], True), (20.0, 99.0), "lin",
                  configs=idx_e(e), kind="ranged"),
            Input(f"{e} ramp, consumption increase (%/s)", "electrolyzer",
                  el["r_inc"], tuple(el["r_inc"] * k for k in K[ci]),
                  set_path(["elec", e, "r_inc"]), (1e-4, 1e4),
                  configs=idx_e(e)),
            Input(f"{e} ramp, consumption reduction (%/s)", "electrolyzer",
                  el["r_red"], tuple(el["r_red"] * k for k in K[cr]),
                  set_path(["elec", e, "r_red"]), (1e-4, 1e4),
                  configs=idx_e(e)),
        ]
    for s, st in p0["stor"].items():
        ins.append(Input(f"{s}: TRL", "storage", None, st["TRL"],
                         set_path(["stor", s, "TRL"], True), (1, 9), "lin",
                         True, idx_s(s), "ranged"))
        if (s, "loss") in STOR_POINT_CLASS:
            x0 = st["loss"][0]
            ins.append(Input(f"{s}: daily loss (%/d)", "storage", x0,
                             tuple(x0 * k for k in K[STOR_POINT_CLASS[(s, 'loss')]]),
                             set_path(["stor", s, "loss"], True), (1e-5, 10.0),
                             configs=idx_s(s)))
        else:
            ins.append(Input(f"{s}: daily loss (%/d)", "storage", None,
                             st["loss"], set_path(["stor", s, "loss"], True),
                             (1e-5, 10.0), configs=idx_s(s), kind="ranged"))
        if (s, "efc") in STOR_POINT_CLASS:
            x0 = st["efc"][0]
            ins.append(Input(f"{s}: cycling capability (1/a)", "storage", x0,
                             tuple(x0 * k for k in K[STOR_POINT_CLASS[(s, 'efc')]]),
                             set_path(["stor", s, "efc"], True), (0.1, 1e5),
                             configs=idx_s(s)))
        else:
            ins.append(Input(f"{s}: cycling capability (1/a)", "storage", None,
                             st["efc"], set_path(["stor", s, "efc"], True),
                             (0.1, 1e5), configs=idx_s(s), kind="ranged"))
        for key, lab, dom, sc in (("r_ch", "charging-path ramp (%/s)", (1e-6, 1e4), "log"),
                                  ("lam_ch", "charging-path minimum load (%)", (0.0, 99.9), "lin"),
                                  ("t_ch", "charging-path start-up (min)", (0.01, 1e4), "log"),
                                  ("t_dis", "discharging-path start-up (min)", (0.01, 1e4), "log")):
            if (s, key) in STOR_POINT_CLASS:
                x0 = st[key]
                ins.append(Input(f"{s}: {lab}", "storage", x0,
                                 tuple(x0 * k for k in K[STOR_POINT_CLASS[(s, key)]]),
                                 set_path(["stor", s, key]), dom, sc,
                                 configs=idx_s(s)))
            elif key == "lam_ch" and s in COMPRESSOR_STORAGES:
                ins.append(Input(f"{s}: compressor minimum load (%)", "storage",
                                 st[key], COMPRESSOR_LAM_RANGE,
                                 set_path(["stor", s, key]), dom, sc,
                                 configs=idx_s(s)))
    th = p0["thr"]
    allc = list(range(len(cfg)))
    ins += [
        Input("Threshold: TRL_req", "threshold", th["TRL_req"], _rng("TRL_req"),
              set_path(["thr", "TRL_req"]), (1, 9), "lin", True, allc),
        Input("Threshold: t_hold (h)", "threshold", th["t_hold_h"], _rng("t_hold_h"),
              set_path(["thr", "t_hold_h"]), (0.0, 2000.0), "lin", configs=allc),
        Input("Threshold: N_EFC,min (1/a)", "threshold", th["N_EFC_min"],
              _rng("N_EFC_min"), set_path(["thr", "N_EFC_min"]), (1.0, 1e4),
              configs=allc),
        Input("Threshold: T_DA (min)", "threshold", th["T_DA_min"], (480, 720),
              set_path(["thr", "T_DA_min"]), (1.0, 1e4), configs=allc),
        Input("Threshold: loss limit epsilon (%)", "threshold", th["eps"], _rng("eps"),
              set_path(["thr", "eps"]), (1e-3, 100.0), configs=allc),
        Input("Installed P2X power (MW)", "plant", p0["plant"]["P_p2x"], None,
              set_path(["plant", "P_p2x"]), (0.01, 1e3), configs=allc),
        Input("Installed X2P power (MW)", "plant", p0["plant"]["P_x2p"], None,
              set_path(["plant", "P_x2p"]), (0.01, 1e3), configs=allc),
        Input("Usable storage capacity (MWh)", "plant", p0["plant"]["E_use"],
              None, set_path(["plant", "E_use"]), (1.0, 1e6), configs=allc),
        Input("H-APC hot start (min)", "H-APC (stress)", p0["hapc"]["t_hot"],
              (1.0, 15.0), set_path(["hapc", "t_hot"]), (0.01, 1e3), configs=allc),
        Input("H-APC ramp (%/s)", "H-APC (stress)", p0["hapc"]["r"],
              (1.0, 100.0), set_path(["hapc", "r"]), (1e-4, 1e4), configs=allc),
        Input("H-APC minimum load (%)", "H-APC (stress)", None, p0["hapc"]["lam"],
              set_path(["hapc", "lam"], True), (0.0, 99.9), "lin",
              configs=allc, kind="ranged"),
        Input("H-APC net efficiency (%)", "H-APC (stress)", None,
              p0["plant"]["etax"], set_path(["plant", "etax"], True),
              (10.0, 99.0), "lin", configs=allc, kind="ranged"),
    ]
    return ins


def _grid(inp, n=241):
    lo, hi = inp.domain
    if inp.integer:
        return np.arange(int(lo), int(hi) + 1, dtype=float)
    g = (np.geomspace(lo, hi, n) if inp.scale == "log"
         else np.linspace(lo, hi, n))
    extra = [x for x in ([inp.x0] if inp.x0 is not None else [])
             + list(inp.plaus or []) if lo <= x <= hi]
    return np.unique(np.concatenate([g, extra]))


def _eval(p0, inp, x, cols):
    p = copy.deepcopy(p0)
    inp.setter(p, x)
    return screen(p)[np.ix_(inp.configs, cols)]


def switching_values(p0, inputs, iters=60):
    """For each input and each tracked decision, find all class changes in
    the scan domain (grid + bisection). For point inputs the baseline
    decision is evaluated at x0; for ranged inputs the input is collapsed to
    a point value x and compared with the literature range."""
    cols = [DEC_IDX[n] for n in DEC_NAMES if n.count("|") == 1] + \
           [DEC_IDX["technical"], DEC_IDX["retained"]]
    names = [DEC_NAMES[c] for c in cols]
    base = screen(p0)
    out = []
    for inp in inputs:
        g = _grid(inp)
        vals = np.stack([_eval(p0, inp, x, cols) for x in g])  # (G, C, D)
        for ci_local, ci in enumerate(inp.configs):
            for di, dname in enumerate(names):
                series = vals[:, ci_local, di]
                change = np.where(np.diff(series) != 0)[0]
                if len(change) == 0:
                    continue
                switches = []
                for j in change:
                    a, b = g[j], g[j + 1]
                    va = series[j]
                    if inp.integer:
                        switches.append((b, va, series[j + 1]))
                        continue
                    for _ in range(iters):
                        mid = math.sqrt(a * b) if (inp.scale == "log" and a > 0) else 0.5 * (a + b)
                        vm = _eval(p0, inp, mid, [cols[di]])[ci_local, 0]
                        if vm == va:
                            a = mid
                        else:
                            b = mid
                    switches.append((b, va, series[j + 1]))
                pl = inp.plaus
                for xs, before, after in switches:
                    # ranged attributes: kappa = 1 exactly when the
                    # literature range straddles the requirement, i.e. the
                    # range rule returns 0.5 (L < x* <= U); point inputs and
                    # thresholds: switching value within the closed interval
                    if pl is None:
                        inside = False
                    elif inp.kind == "ranged":
                        inside = min(pl) < xs <= max(pl)
                    else:
                        inside = min(pl) <= xs <= max(pl)
                    rec = dict(input=inp.name, group=inp.group, kind=inp.kind,
                               config=ci + 1,
                               electrolyzer=p0["configs"][ci][0],
                               storage=p0["configs"][ci][1],
                               decision=dname,
                               baseline=base[ci, cols[di]],
                               x0=inp.x0,
                               plausible_lo=None if pl is None else min(pl),
                               plausible_hi=None if pl is None else max(pl),
                               switch_value=xs, class_below=before,
                               class_above=after,
                               kappa=int(inside) if pl is not None else None)
                    if inp.x0 not in (None, 0) and xs > 0:
                        rec["switch_over_x0"] = xs / inp.x0
                    out.append(rec)
    df = pd.DataFrame(out)
    if not df.empty and "switch_over_x0" not in df:
        df["switch_over_x0"] = np.nan
    return df


# ============================================================================
# Plant-size analysis (Section 4.4)
# ============================================================================
def cycle_duration(p, e, s):
    """Lower and upper cycle duration D = t_fill + t_empty (h) of configuration
    (e, s): D = E/(eta_e P_P2X) + eta_x E / P_X2P."""
    pl, el = p["plant"], p["elec"][e]
    E = pl["E_use"]
    D_lo = E / (el["eta"][1] / 100 * pl["P_p2x"]) + pl["etax"][0] / 100 * E / pl["P_x2p"]
    D_hi = E / (el["eta"][0] / 100 * pl["P_p2x"]) + pl["etax"][1] / 100 * E / pl["P_x2p"]
    return D_lo, D_hi


def duration_windows(p):
    """Closed-form switching values of the storage-service rules in terms of
    the cycle duration D (Eq. storage-loss-feasibility, storage-efc-feasibility)."""
    th = p["thr"]
    rows = []
    for s, st in p["stor"].items():
        lam_lo, lam_hi = st["loss"]
        f = lambda lam: (24 * th["eps"] / lam - th["t_hold_h"]) if lam > 0 else np.inf
        rows.append(dict(
            storage=s,
            D_loss_feasible_max=f(lam_hi),     # feasible if D_hi <= this
            D_loss_excluded_min=f(lam_lo),     # excluded if D_lo > this
            D_efc_feasible_min=8760.0 / st["efc"][0],  # feasible if D_lo >= this
            efc_excluded=bool(st["efc"][1] < th["N_EFC_min"]),
        ))
    return pd.DataFrame(rows)


def size_map(p0, P_grid, ratio_grid, x2p_ratio=2.0):
    """Configuration status over P2X power and storage-to-P2X ratio E/P_P2X (h),
    with P_X2P = x2p_ratio * P_P2X."""
    rows = []
    for P in P_grid:
        for rr in ratio_grid:
            p = copy.deepcopy(p0)
            p["plant"]["P_p2x"] = P
            p["plant"]["P_x2p"] = x2p_ratio * P
            p["plant"]["E_use"] = rr * P
            d = screen(p)
            for i, (e, s) in enumerate(p["configs"]):
                full = min(d[i, DEC_IDX["technical"]], d[i, DEC_IDX["P2X|spot|market"]],
                           d[i, DEC_IDX["X2P|spot|market"]])
                status = ("feasible" if full == 1 else "conditional"
                          if d[i, DEC_IDX["retained"]] == 1 else "excluded")
                n_p2x = int(sum(d[i, DEC_IDX[f"P2X|{m}"]] > 0 for m in PRODUCTS))
                n_x2p = int(sum(d[i, DEC_IDX[f"X2P|{m}"]] > 0 for m in PRODUCTS))
                D_lo, D_hi = cycle_duration(p, e, s)
                rows.append(dict(config=i + 1, electrolyzer=e, storage=s,
                                 P_p2x=P, P_x2p=x2p_ratio * P, E_use=rr * P,
                                 E_over_P=rr, D_lo=D_lo, D_hi=D_hi,
                                 technical=d[i, DEC_IDX["technical"]],
                                 status=status, n_p2x_retained=n_p2x,
                                 n_x2p_retained=n_x2p))
    return pd.DataFrame(rows)


def size_switching_table(sw, p0):
    """Condense the switching values of the plant-size inputs: for each
    configuration and decision, the nearest switching value below and above
    the central size, labelled with the responsible rule."""
    p = sw[sw.group == "plant"].copy()
    out = []
    for (inp, c, dec), d in p.groupby(["input", "config", "decision"]):
        x0 = d.x0.iloc[0]
        for side, sel in (("below", d[d.switch_value <= x0].sort_values("switch_value", kind="mergesort").tail(1)),
                          ("above", d[d.switch_value > x0].sort_values("switch_value", kind="mergesort").head(1))):
            if not len(sel):
                continue
            r = sel.iloc[0]
            rule = ("storage service" if dec in ("technical",) or
                    (dec.split("|")[-1] in PRODUCTS and r.class_below != r.class_above
                     and inp == "Usable storage capacity (MWh)") else "bid rule")
            out.append(dict(input=inp, config=c, electrolyzer=r.electrolyzer,
                            storage=r.storage, decision=dec, side=side,
                            x0=x0, switch_value=r.switch_value,
                            transition=f"{r.class_below:g}->{r.class_above:g}"))
    return pd.DataFrame(out)



# ---------------------------------------------------------------------------
# Operating conditions (day-ahead): time to reach full output from cold
# ---------------------------------------------------------------------------
def operating_conditions(p):
    """1: set-point reachable from cold within T_DA; 0.5: depends on the
    attribute range; 0: requires hot standby or pre-start before scheduled
    periods. Time = max(conversion start, storage-path start) + full-range
    ramp time of the slower element."""
    T = p["thr"]["T_DA_min"]
    rows = []
    for i, (e, s) in enumerate(p["configs"]):
        el, st, hx = p["elec"][e], p["stor"][s], p["hapc"]
        dec = s in RECEIVER_DECOUPLED
        r_ch = 1e9 if dec else st["r_ch"]
        t_ch = 0.0 if dec else st["t_ch"]
        ramp = 100.0 / min(el["r_inc"], r_ch) / 60.0
        lo = max(el["t_cold"][0], t_ch) + ramp
        hi = max(el["t_cold"][1], t_ch) + ramp
        p2x = le_rule(lo, hi, T)
        r_dis = 1e9 if (dec or st["r_dis"] >= 999) else st["r_dis"]
        t_dis = 0.0 if dec else st["t_dis"]
        tx = max(hx["t_cold"], t_dis) + 100.0 / min(hx["r"], r_dis) / 60.0
        x2p = 1.0 if tx <= T + TOL else 0.0
        rows.append(dict(config=i + 1, electrolyzer=e, storage=s,
                         P2X_time_to_full_min_lo=lo, P2X_time_to_full_min_hi=hi,
                         P2X_without_hot_standby=p2x,
                         X2P_time_to_full_min=tx, X2P_without_hot_standby=x2p))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Robustness check of the bounding attribute states
# ---------------------------------------------------------------------------
def monotonicity(sw):
    """An (input, configuration, decision) triple is non-monotone when its
    scan shows both increasing and decreasing class changes."""
    if sw.empty:
        return pd.DataFrame()
    sw = sw.copy()
    sw["up"] = sw.class_above > sw.class_below
    g = sw.groupby(["input", "config", "decision"]).up.agg(["any", "all"])
    nm = g[(g["any"]) & (~g["all"])].reset_index()[["input", "config", "decision"]]
    return nm


def lhs_check(p0, inputs, n=4000, seed=1):
    """Sample all uncertain attributes independently within their plausible
    intervals (thresholds at baseline) and test whether any pathway decision
    falls outside the range spanned by the favourable and unfavourable
    bounding states."""
    rng = np.random.default_rng(seed)
    attr = [i for i in inputs if i.plaus is not None and i.group not in
            ("threshold", "plant", "H-APC (stress)")]
    cols = [DEC_IDX[n] for n in DEC_NAMES if n.count("|") == 1] + \
           [DEC_IDX["technical"], DEC_IDX["retained"]]
    fav = bounded_screen(p0, "favourable")[:, cols]
    unf = bounded_screen(p0, "unfavourable")[:, cols]
    lo_b, hi_b = np.minimum(fav, unf), np.maximum(fav, unf)
    U = (rng.permuted(np.tile(np.arange(n), (len(attr), 1)), axis=1).T
         + rng.random((n, len(attr)))) / n
    viol = np.zeros_like(lo_b)
    dmin, dmax = np.full(lo_b.shape, 9.0), np.full(lo_b.shape, -9.0)
    for j in range(n):
        p = copy.deepcopy(p0)
        for a, inp in enumerate(attr):
            lo, hi = min(inp.plaus), max(inp.plaus)
            u = U[j, a]
            if inp.integer:
                x = float(round(lo + u * (hi - lo)))
            elif inp.scale == "log" and lo > 0:
                x = lo * (hi / lo) ** u
            else:
                x = lo + u * (hi - lo)
            inp.setter(p, x)
        d = screen(p)[:, cols]
        viol += (d < lo_b - TOL) | (d > hi_b + TOL)
        dmin, dmax = np.minimum(dmin, d), np.maximum(dmax, d)
    names = [DEC_NAMES[c] for c in cols]
    rows = []
    for i in range(viol.shape[0]):
        for k, nme in enumerate(names):
            if viol[i, k] > 0:
                rows.append(dict(config=i + 1, decision=nme,
                                 bound_lo=lo_b[i, k], bound_hi=hi_b[i, k],
                                 sample_min=dmin[i, k], sample_max=dmax[i, k],
                                 n_outside=int(viol[i, k])))
    return pd.DataFrame(rows), n, len(attr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def summarise(p0, base, decs, outdir, tag=""):
    cfg = pd.DataFrame(p0["configs"], columns=["electrolyzer", "storage"])
    cfg.index = cfg.index + 1
    pd.concat([cfg, pd.DataFrame(base, columns=DEC_NAMES, index=cfg.index)],
              axis=1).to_csv(os.path.join(outdir, f"baseline_decisions{tag}.csv"),
                             index_label="config")
    cnt = portfolio_counts(base)
    cnt.index = cfg.index
    pd.concat([cfg, cnt], axis=1).to_csv(
        os.path.join(outdir, f"baseline_counts{tag}.csv"), index_label="config")
    pw = [n for n in DEC_NAMES if n.count("|") == 1]
    dirs = []
    for i in cfg.index:
        r = dict(config=i)
        for k in ("P2X", "X2P"):
            v = np.array([base[i - 1, DEC_IDX[f"{k}|{m}"]] for m in PRODUCTS])
            r[f"{k}_feasible"] = int((v == 1).sum())
            r[f"{k}_conditional"] = int((v == 0.5).sum())
        dirs.append(r)
    dirs = pd.DataFrame(dirs).set_index("config")
    if decs is None:
        return pd.concat([cfg, dirs, cnt], axis=1)
    rc = decs[:, :, DEC_IDX["retained"]].mean(axis=0)
    full = np.array([[1.0 if min(d[i, DEC_IDX["technical"]],
                                 d[i, DEC_IDX["P2X|spot"]],
                                 d[i, DEC_IDX["X2P|spot"]]) == 1 else 0.0
                      for i in range(d.shape[0])] for d in decs]).mean(axis=0)
    conf = pd.concat([cfg, dirs, cnt], axis=1)
    conf["technical"] = base[:, DEC_IDX["technical"]]
    conf["retained"] = base[:, DEC_IDX["retained"]]
    conf["rho_c"], conf["rho_c_full"] = rc, full
    conf["gateB"] = ["Retain" if f == 1 else "Conditionally retain" if r == 1
                     else "Investigate further" if r > 0 else "Exclude"
                     for r, f in zip(rc, full)]
    conf.to_csv(os.path.join(outdir, f"retention_configuration{tag}.csv"),
                index_label="config")
    rows = []
    for i in range(len(p0["configs"])):
        for n in pw:
            k, m = n.split("|")
            r_ = (decs[:, i, DEC_IDX[n]] > 0).mean()
            rf = (decs[:, i, DEC_IDX[n]] == 1).mean()
            rows.append(dict(config=i + 1, electrolyzer=p0["configs"][i][0],
                             storage=p0["configs"][i][1], pathway=k, product=m,
                             baseline=base[i, DEC_IDX[n]], rho=r_, rho_full=rf))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, f"retention_product_direction{tag}.csv"),
                              index=False)
    return conf


def main(path="parameters.yaml", outdir="results"):
    os.makedirs(outdir, exist_ok=True)
    p0 = load_parameters(path)
    p0["thr"].update(BASE_THR)
    base = screen(p0)

    scen, decs, _ = run_scenarios(p0)
    scen.to_csv(os.path.join(outdir, "scenarios.csv"), index=False)
    conf = summarise(p0, base, decs, outdir)
    operating_conditions(p0).to_csv(os.path.join(outdir, "operating_conditions.csv"),
                                    index=False)

    inputs = build_inputs(p0)
    sw = switching_values(p0, inputs)
    sw.to_csv(os.path.join(outdir, "switching_values_all.csv"), index=False)
    crit = sw[sw["kappa"] == 1]
    crit.to_csv(os.path.join(outdir, "decision_critical.csv"), index=False)
    pt = sw[(sw["kind"] == "point") & (sw["kappa"] == 0)].copy()
    if not pt.empty:
        pt["log_margin"] = np.abs(np.log10(pt["switch_over_x0"])).round(9)
        # stable sort with explicit tie-breakers: several configurations share
        # the same margin, and the row kept must not depend on the platform
        pt = pt.sort_values(["input", "log_margin", "config", "decision", "switch_value"],
                            kind="mergesort")
        pt.groupby("input", sort=True).head(1).to_csv(
            os.path.join(outdir, "closest_noncritical.csv"), index=False)
    monotonicity(sw).to_csv(os.path.join(outdir, "non_monotone.csv"), index=False)
    lhs, n, na = lhs_check(p0, inputs, SETTINGS["lhs"]["samples"], SETTINGS["lhs"]["seed"])
    lhs.to_csv(os.path.join(outdir, "lhs_outside_bounds.csv"), index=False)

    # size analysis: validity range 1-100 MW, power ratios 1, 2, 4
    duration_windows(p0).to_csv(os.path.join(outdir, "size_duration_windows.csv"), index=False)
    sa = SETTINGS["size_analysis"]
    P_grid = np.geomspace(*map(num, sa["P_p2x_range_MW"]), int(sa["grid_points"][0]))
    r_grid = np.geomspace(*map(num, sa["storage_to_power_range_h"]), int(sa["grid_points"][1]))
    for ratio in map(num, sa["x2p_to_p2x_power_ratios"]):
        size_map(p0, P_grid, r_grid, x2p_ratio=ratio).to_csv(
            os.path.join(outdir, f"size_map_ratio{ratio:g}.csv"), index=False)
    size_switching_table(sw, p0).to_csv(os.path.join(outdir, "size_switching_values.csv"),
                                          index=False)

    # H-APC stress cases
    srows = []
    for case, val in HAPC_STRESS.items():
        p = copy.deepcopy(p0)
        p["hapc"].update(t_hot=val["t_hot"], r=val["r"], lam=val["lam"])
        d = screen(p)
        for i in range(d.shape[0]):
            for m in PRODUCTS:
                srows.append(dict(case=case, config=i + 1, product=m,
                                  X2P=d[i, DEC_IDX[f"X2P|{m}"]],
                                  baseline=base[i, DEC_IDX[f"X2P|{m}"]]))
    pd.DataFrame(srows).to_csv(os.path.join(outdir, "hapc_stress.csv"), index=False)

    # SOE with external heat (sensitivity case)
    ph = load_parameters(path, soe_external_heat=True)
    ph["thr"].update(BASE_THR)
    summarise(ph, screen(ph), None, outdir, tag="_soe_external_heat")

    with open(os.path.join(outdir, "summary.txt"), "w") as f:
        f.write(conf.to_string() + "\n\n")
        cnt = portfolio_counts(base).sum()
        f.write(f"Combinations: {cnt.to_dict()}\n")
        f.write(f"Retained in baseline: {int(base[:, DEC_IDX['retained']].sum())}\n")
        f.write(scen.groupby("state").n_retained.agg(["min", "max", "mean"]).to_string() + "\n")
        f.write(f"LHS: {n} samples, {na} attributes, {len(lhs)} decisions outside bounds\n")
    print(open(os.path.join(outdir, "summary.txt")).read())

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "parameters.yaml",
         sys.argv[2] if len(sys.argv) > 2 else "results")
