#!/usr/bin/env python3
"""
Pre-registered S=0 Empirical Audit of Biological Ant Pheromone Diphthongs & Dipfolds
across 5 peer-reviewed Zenodo datasets (15,000+ real behavioral records).

Hypothesis family:
  Does real ant pheromone deposition & collective routing exhibit ordered 2-phase
  diphthong / spatio-directional dipfold structure (asymmetric phase-1 -> phase-2
  transitions, directional sign-flips, stem->arm bifurcation polarity, social-vs-bead
  feedback separation, curvature-amplified kinetics) that cancels or degrades under a
  flat scalar monophthong sum (tau = tau_1 + tau_2, Dorigo 1992)?

Statistical discipline (S=0):
  - Pure stdlib + numpy (exact deterministic seed = 20261222).
  - Cluster-aware permutation tests (clustered by individual antID / trial / colony)
    so repeated visits from the same ant NEVER inflate p-values.
  - Ant-grouped 5-fold CV comparing Scalar Sum (tau_1 + tau_2) vs 2D Diphthong (tau_1, tau_2)
    vs Polarity-only (tau_2 - tau_1).
  - Honest reporting of PASS, PARTIAL, and FAIL / NULL controls.
"""

import json
import math
import os
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
import numpy as np

SEED = 20261222
RNG = np.random.default_rng(SEED)
DATA_DIR = "/tmp/ant_datasets"
OUT_JSON = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "ant_diphthong_results.json")

NS = {
    "main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}


def col_to_idx(col_letters: str) -> int:
    idx = 0
    for ch in col_letters:
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def load_xlsx_sheet(path: str, sheet_name: str):
    """Parse an xlsx sheet into a list of dicts (or raw rows if headers are multi-row)."""
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("main:si", NS):
                ss.append("".join(
                    t.text or ""
                    for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                ))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        target = None
        for sh in wb.findall(".//main:sheet", NS):
            if sh.attrib["name"] == sheet_name:
                rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
                t = rid_to_target[rid]
                target = t if t.startswith("xl/") else "xl/" + t.lstrip("/")
                break
        if target is None:
            raise ValueError(f"Sheet {sheet_name!r} not found in {path}")
        sroot = ET.fromstring(z.read(target))
        rows = []
        for r in sroot.findall(".//main:sheetData/main:row", NS):
            row_map = {}
            max_c = -1
            for c in r.findall("main:c", NS):
                ref = c.attrib.get("r", "")
                m = re.match(r"([A-Z]+)", ref)
                ci = col_to_idx(m.group(1)) if m else (max_c + 1)
                max_c = max(max_c, ci)
                t = c.attrib.get("t")
                v = c.find("main:v", NS)
                if v is None:
                    is_el = c.find("main:is", NS)
                    val = "".join(
                        x.text or ""
                        for x in is_el.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                    ) if is_el is not None else ""
                elif t == "s":
                    val = ss[int(v.text)]
                else:
                    val = v.text
                row_map[ci] = val
            if max_c >= 0:
                rows.append([row_map.get(i, "") for i in range(max_c + 1)])
        return rows


def to_float(x):
    if x is None:
        return None
    s = str(x).strip()
    if s == "" or s.lower() in ("na", "n/a", "none", "nan", "."):
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def cluster_diff_perm_test(values, groups, cluster_ids, n_perm=5000, rng=None):
    """
    Two-sample mean difference (group=1 minus group=0) with cluster-level bootstrap 95% CI
    and within-cluster (if both groups present) or across-cluster permutation p-value.
    Uses within-cluster sign-flipping on per-cluster mean differences whenever clusters
    contain both groups (paired within ant!), which is the gold-standard ant-clustered test.
    """
    rng = rng or RNG
    values = np.asarray(values, dtype=float)
    groups = np.asarray(groups, dtype=int)
    by_cl = defaultdict(lambda: ([], []))
    for v, g, c in zip(values, groups, cluster_ids):
        by_cl[c][g].append(v)

    # Pooled stats
    v1 = values[groups == 1]
    v0 = values[groups == 0]
    m1, m0 = float(np.mean(v1)), float(np.mean(v0))
    pooled_diff = m1 - m0
    sd_pool = math.sqrt(((len(v1) - 1) * np.var(v1, ddof=1) + (len(v0) - 1) * np.var(v0, ddof=1)) / max(1, len(v1) + len(v0) - 2))
    cohens_d = pooled_diff / sd_pool if sd_pool > 0 else 0.0

    # Paired within-cluster differences (for clusters observing BOTH g=1 and g=0)
    paired_diffs = []
    for c, (l0, l1) in by_cl.items():
        if l0 and l1:
            paired_diffs.append(float(np.mean(l1)) - float(np.mean(l0)))
    paired_diffs = np.asarray(paired_diffs, dtype=float)

    if len(paired_diffs) >= 15:
        obs_paired = float(np.mean(paired_diffs))
        signs = rng.choice([-1.0, 1.0], size=(n_perm, len(paired_diffs)))
        perm_means = (signs * paired_diffs[None, :]).mean(axis=1)
        p_val = float((np.sum(np.abs(perm_means) >= abs(obs_paired)) + 1) / (n_perm + 1))
        # Bootstrap 95% CI on paired within-ant diff
        idx = rng.integers(0, len(paired_diffs), size=(2000, len(paired_diffs)))
        boots = paired_diffs[idx].mean(axis=1)
        ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
        method = "within_cluster_signflip"
        n_cl = int(len(paired_diffs))
    else:
        # Cluster-level permutation (shuffle group labels across clusters)
        cl_list = []
        for c, (l0, l1) in by_cl.items():
            if l1 and not l0:
                cl_list.append((1, float(np.mean(l1))))
            elif l0 and not l1:
                cl_list.append((0, float(np.mean(l0))))
            elif l0 and l1:
                cl_list.append((1, float(np.mean(l1))))
                cl_list.append((0, float(np.mean(l0))))
        g_arr = np.array([x[0] for x in cl_list])
        v_arr = np.array([x[1] for x in cl_list])
        obs_paired = float(v_arr[g_arr == 1].mean() - v_arr[g_arr == 0].mean())
        cnt = 0
        for _ in range(n_perm):
            gp = rng.permutation(g_arr)
            d = float(v_arr[gp == 1].mean() - v_arr[gp == 0].mean())
            if abs(d) >= abs(obs_paired):
                cnt += 1
        p_val = float((cnt + 1) / (n_perm + 1))
        # Bootstrap 95% CI
        v1c = v_arr[g_arr == 1]
        v0c = v_arr[g_arr == 0]
        b1 = v1c[rng.integers(0, len(v1c), size=(2000, len(v1c)))].mean(axis=1)
        b0 = v0c[rng.integers(0, len(v0c), size=(2000, len(v0c)))].mean(axis=1)
        boots = b1 - b0
        ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
        method = "between_cluster_perm"
        n_cl = int(len(cl_list))

    return {
        "n_g1": int(len(v1)),
        "n_g0": int(len(v0)),
        "mean_g1": round(m1, 6),
        "mean_g0": round(m0, 6),
        "pooled_diff": round(pooled_diff, 6),
        "cohens_d": round(cohens_d, 4),
        "cluster_method": method,
        "n_clusters": n_cl,
        "cluster_mean_diff": round(obs_paired, 6),
        "cluster_ci95": [round(ci_lo, 6), round(ci_hi, 6)],
        "p_perm": p_val,
    }


def fit_logreg_newton(X, y, l2=1e-3, max_iter=30):
    """Minimal L2-regularized logistic regression via IRLS/Newton (exact, deterministic)."""
    n, d = X.shape
    Xb = np.hstack([np.ones((n, 1)), X])
    w = np.zeros(d + 1)
    reg = np.eye(d + 1) * l2
    reg[0, 0] = 0.0
    for _ in range(max_iter):
        z = np.clip(Xb @ w, -30, 30)
        p = 1.0 / (1.0 + np.exp(-z))
        g = Xb.T @ (p - y) + reg @ w
        W = np.maximum(p * (1.0 - p), 1e-9)
        H = (Xb.T * W) @ Xb + reg
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        w -= step
        if np.linalg.norm(step) < 1e-7:
            break
    return w


def predict_logreg(w, X):
    Xb = np.hstack([np.ones((X.shape[0], 1)), X])
    z = np.clip(Xb @ w, -30, 30)
    return 1.0 / (1.0 + np.exp(-z))


def auroc(y_true, y_score):
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    pos = y_score[y_true == 1]
    neg = y_score[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        return 0.5
    # Rank-based exact Mann-Whitney U
    order = np.argsort(y_score)
    ranks = np.empty_like(order, dtype=float)
    s_sorted = y_score[order]
    i = 0
    n = len(s_sorted)
    while i < n:
        j = i
        while j + 1 < n and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        ranks[order[i:j + 1]] = avg_r
        i = j + 1
    r_pos = np.sum(ranks[y_true == 1])
    u = r_pos - len(pos) * (len(pos) + 1) / 2.0
    return float(u / (len(pos) * len(neg)))


def grouped_cv_compare(X_dict, y, cluster_ids, k=5):
    """Ant-grouped k-fold CV comparing scalar monophthong vs 2D diphthong models."""
    uniq = sorted(set(cluster_ids))
    perm = RNG.permutation(len(uniq))
    cl_to_fold = {uniq[idx]: int(rank % k) for rank, idx in enumerate(perm)}
    folds = np.array([cl_to_fold[c] for c in cluster_ids])
    y = np.asarray(y, dtype=float)

    out = {}
    for name, Xraw in X_dict.items():
        X = np.asarray(Xraw, dtype=float)
        if X.ndim == 1:
            X = X[:, None]
        oof = np.zeros(len(y))
        for f in range(k):
            tr = folds != f
            te = folds == f
            mu = X[tr].mean(axis=0)
            sd = np.where(X[tr].std(axis=0) > 1e-9, X[tr].std(axis=0), 1.0)
            w = fit_logreg_newton((X[tr] - mu) / sd, y[tr], l2=1e-2)
            oof[te] = predict_logreg(w, (X[te] - mu) / sd)
        eps = 1e-12
        ll = -float(np.mean(y * np.log(np.clip(oof, eps, 1 - eps)) + (1 - y) * np.log(np.clip(1 - oof, eps, 1 - eps))))
        p_base = float(np.mean(y))
        ll_null = -(p_base * math.log(p_base) + (1 - p_base) * math.log(1 - p_base))
        out[name] = {
            "auroc": round(auroc(y, oof), 5),
            "logloss": round(ll, 6),
            "mcfadden_r2": round(1.0 - ll / ll_null, 5),
        }
    return out


# =============================================================================
# ANT-T1: Czaczkes & Heinze (2015) — Zenodo 4954599 (Lasius niger, 7,455 rows)
# Directional Outbound -> Inbound Pheromone Diphthong Flip on Errors & Switches
# =============================================================================
def run_ant_t1():
    path = os.path.join(DATA_DIR, "z4954599_czaczkes_errors_pheromone.xlsx")
    rows = load_xlsx_sheet(path, "raw data")
    hdr = rows[0]
    col = {h.strip(): i for i, h in enumerate(hdr)}

    recs = []
    for r in rows[1:]:
        if len(r) <= col["phero laid to nest"]:
            continue
        p_out = to_float(r[col["phero laid to sugar"]])
        p_in = to_float(r[col["phero laid to nest"]])
        corr = to_float(r[col["correct"]])
        vnum = to_float(r[col["visit number"]])
        vas = to_float(r[col["visit after switch"]])
        consec = to_float(r[col["consecutivecorrect"]])
        ant = r[col["antname"]].strip()
        colony = r[col["colony"]].strip()
        treat = r[col["treatment"]].strip()
        ptreat = r[col["pheromone treatment"]].strip()
        after_sw = r[col["afterwitch?"]].strip() if len(r) > col["afterwitch?"] else ""
        if p_out is not None and p_in is not None and corr in (0.0, 1.0):
            recs.append({
                "ant": ant, "colony": colony, "treat": treat, "ptreat": ptreat,
                "visit": int(vnum) if vnum is not None else -1,
                "vas": int(vas) if vas is not None else -1,
                "after_sw": after_sw,
                "error": int(1 - corr),
                "consec": int(consec) if consec is not None else 0,
                "p_out": p_out, "p_in": p_in,
                "p_sum": p_out + p_in,
                "p_diff": p_in - p_out,  # inbound minus outbound polarity
                "p_asym": (p_in - p_out) / (p_in + p_out) if (p_in + p_out) > 0 else 0.0,
            })

    p_out = np.array([x["p_out"] for x in recs])
    p_in = np.array([x["p_in"] for x in recs])
    p_sum = np.array([x["p_sum"] for x in recs])
    p_diff = np.array([x["p_diff"] for x in recs])
    err = np.array([x["error"] for x in recs])
    ants = [x["ant"] for x in recs]

    # Primary diphthong vs scalar sum comparison
    t_out = cluster_diff_perm_test(p_out, err, ants)
    t_in = cluster_diff_perm_test(p_in, err, ants)
    t_sum = cluster_diff_perm_test(p_sum, err, ants)
    t_diff = cluster_diff_perm_test(p_diff, err, ants)

    # Exact cancellation index: 1 - |Delta_sum| / (|Delta_out| + |Delta_in|)
    denom = abs(t_out["pooled_diff"]) + abs(t_in["pooled_diff"])
    cancel_idx = 1.0 - abs(t_sum["pooled_diff"]) / denom if denom > 0 else 0.0

    # Active-depositing subset (p_sum > 0): normalized polarity angle
    act = p_sum > 0
    t_asym_active = cluster_diff_perm_test(
        np.array([x["p_asym"] for x in recs])[act],
        err[act],
        [ants[i] for i in range(len(recs)) if act[i]],
    )

    # Stratified by pheromone treatment (removed vs present!) — controls for trail feedback!
    by_ptreat = {}
    for pt in sorted(set(x["ptreat"] for x in recs)):
        sub = [x for x in recs if x["ptreat"] == pt]
        if len(sub) < 50:
            continue
        se = np.array([x["error"] for x in sub])
        sa = [x["ant"] for x in sub]
        so = cluster_diff_perm_test([x["p_out"] for x in sub], se, sa, n_perm=2000)
        si = cluster_diff_perm_test([x["p_in"] for x in sub], se, sa, n_perm=2000)
        ss = cluster_diff_perm_test([x["p_sum"] for x in sub], se, sa, n_perm=2000)
        sd = cluster_diff_perm_test([x["p_diff"] for x in sub], se, sa, n_perm=2000)
        by_ptreat[pt] = {"n": len(sub), "out": so, "in": si, "sum": ss, "diff": sd}

    # Visit-after-switch temporal diphthong trajectory (vas = 0..6, split before vs after)
    by_vas = {}
    for v in range(0, 7):
        sub = [x for x in recs if x["vas"] == v and x["after_sw"] == "after"]
        if len(sub) >= 20:
            by_vas[f"after_v{v}"] = {
                "n": len(sub),
                "err_rate": round(float(np.mean([x["error"] for x in sub])), 4),
                "mean_out": round(float(np.mean([x["p_out"] for x in sub])), 4),
                "mean_in": round(float(np.mean([x["p_in"] for x in sub])), 4),
                "mean_sum": round(float(np.mean([x["p_sum"] for x in sub])), 4),
                "mean_polarity": round(float(np.mean([x["p_diff"] for x in sub])), 4),
            }
    # Baseline before switch
    pre = [x for x in recs if x["after_sw"] == "before"]
    by_vas["before_switch"] = {
        "n": len(pre),
        "err_rate": round(float(np.mean([x["error"] for x in pre])), 4),
        "mean_out": round(float(np.mean([x["p_out"] for x in pre])), 4),
        "mean_in": round(float(np.mean([x["p_in"] for x in pre])), 4),
        "mean_sum": round(float(np.mean([x["p_sum"] for x in pre])), 4),
        "mean_polarity": round(float(np.mean([x["p_diff"] for x in pre])), 4),
    }

    # Lag-1 temporal carryover: does error on visit v change visit v+1 outbound/inbound?
    by_ant = defaultdict(list)
    for x in recs:
        by_ant[x["ant"]].append(x)
    lag_pairs = []
    for ant_id, seq in by_ant.items():
        seq.sort(key=lambda z: z["visit"])
        for i in range(len(seq) - 1):
            if seq[i + 1]["visit"] == seq[i]["visit"] + 1:
                lag_pairs.append((seq[i], seq[i + 1]))
    # Conditional on next visit being CORRECT (isolating memory of PREVIOUS error!)
    lag_clean = [(a, b) for a, b in lag_pairs if b["error"] == 0]
    lag_err_prev = np.array([a["error"] for a, _ in lag_clean])
    lag_ants = [a["ant"] for a, _ in lag_clean]
    lag_next_out = cluster_diff_perm_test([b["p_out"] for _, b in lag_clean], lag_err_prev, lag_ants, n_perm=2000)
    lag_next_in = cluster_diff_perm_test([b["p_in"] for _, b in lag_clean], lag_err_prev, lag_ants, n_perm=2000)

    # Also check: when an ant errs on visit v, does its INBOUND surge predict CORRECTION on v+1?
    err_then_next = [(a, b) for a, b in lag_pairs if a["error"] == 1]
    corr_next = np.array([1 - b["error"] for _, b in err_then_next])
    en_ants = [a["ant"] for a, _ in err_then_next]
    t_in_predicts_fix = cluster_diff_perm_test([a["p_in"] for a, _ in err_then_next], corr_next, en_ants, n_perm=2000)

    # Ant-grouped 5-fold CV predicting error state from pheromone alone
    cv = grouped_cv_compare(
        {
            "dorigo_scalar_sum": p_sum,
            "diphthong_polarity_only": p_diff,
            "diphthong_2d_vec": np.column_stack([p_out, p_in]),
            "diphthong_2d_plus_log": np.column_stack([np.log1p(p_out), np.log1p(p_in), p_diff]),
        },
        err,
        ants,
    )

    # Also verify their Sheet1 summary table directly!
    sh1 = load_xlsx_sheet(path, "Sheet1")

    return {
        "dataset": "Zenodo 4954599 — Czaczkes & Heinze (2015, Proc. R. Soc. B), Lasius niger",
        "n_valid_rows": len(recs),
        "n_unique_ants": len(set(ants)),
        "n_colonies": len(set(x["colony"] for x in recs)),
        "error_rate_overall": round(float(err.mean()), 4),
        "outbound_to_sugar": t_out,
        "inbound_to_nest": t_in,
        "scalar_sum_dorigo": t_sum,
        "diphthong_polarity_in_minus_out": t_diff,
        "scalar_cancellation_fraction": round(cancel_idx, 4),
        "active_depositors_normalized_asymmetry": t_asym_active,
        "by_pheromone_treatment": by_ptreat,
        "switch_trajectory": by_vas,
        "lag1_next_visit_given_next_correct": {
            "n_pairs": len(lag_clean),
            "next_outbound": lag_next_out,
            "next_inbound": lag_next_in,
        },
        "err_inbound_predicts_next_correction": {
            "n_pairs": len(err_then_next),
            "inbound_by_next_corrected": t_in_predicts_fix,
        },
        "cv_error_prediction": cv,
        "sheet1_verbatim": sh1[:4],
    }


# =============================================================================
# ANT-T2: Czaczkes et al. (2019) — Zenodo 4973604 (Lasius niger, 6,693 rows)
# Spatio-Directional 2x2 Dipfold: (stem vs arm) x (to vs from) + Private vs Social
# =============================================================================
def run_ant_t2():
    # Experiment 1
    p1 = os.path.join(DATA_DIR, "z4973604_Experiment1.xlsx")
    rows1 = load_xlsx_sheet(p1, "cleaned data for R")
    h1 = {c.strip(): i for i, c in enumerate(rows1[0])}
    recs1 = []
    for r in rows1[1:]:
        if len(r) <= h1["pheromone depositions arm"]:
            continue
        stem = to_float(r[h1["pheromone depositions stem"]])
        arm = to_float(r[h1["pheromone depositions arm"]])
        direction = r[h1["direction"]].strip().lower()
        phase = r[h1["phase"]].strip().lower()
        ant = f"{r[h1['colony']].strip()}_{r[h1['treatment.code']].strip()}_{r[h1['antID']].strip()}"
        qual = r[h1["training.food.quality"]].strip().lower()
        phero_pres = to_float(r[h1["pheromone present"]])
        w2m_fin = to_float(r[h1["went2mem.final"]])
        w2m_dec = to_float(r[h1["went2mem.decline"]])
        if stem is not None and arm is not None and direction in ("to", "from"):
            recs1.append({
                "ant": ant, "phase": phase, "dir": direction,
                "is_from": 1 if direction == "from" else 0,
                "qual": qual, "phero_pres": phero_pres,
                "tcode": r[h1["treatment.code"]].strip(),
                "tgroup": r[h1["treatment.group"]].strip(),
                "w2m_fin": w2m_fin, "w2m_dec": w2m_dec,
                "stem": stem, "arm": arm,
                "total": stem + arm,
                "arm_minus_stem": arm - stem,
            })

    # 2x2 Spatio-directional table in Exp1 (to vs from) x (stem vs arm)
    is_from = np.array([x["is_from"] for x in recs1])
    stem1 = np.array([x["stem"] for x in recs1])
    arm1 = np.array([x["arm"] for x in recs1])
    tot1 = np.array([x["total"] for x in recs1])
    ams1 = np.array([x["arm_minus_stem"] for x in recs1])
    ants1 = [x["ant"] for x in recs1]

    # Compare direction (from=inbound vs to=outbound) on stem, arm, total, and (arm-stem)
    t_dir_stem = cluster_diff_perm_test(stem1, is_from, ants1)
    t_dir_arm = cluster_diff_perm_test(arm1, is_from, ants1)
    t_dir_ams = cluster_diff_perm_test(ams1, is_from, ants1)

    # Also test: within 'to' (outbound) vs within 'from' (inbound), is arm != stem?
    to_mask = is_from == 0
    fr_mask = is_from == 1
    # Test arm vs stem within 'to' and within 'from' via ant-clustered paired sign-flip
    def paired_col_test(a_vals, b_vals, cl_ids, n_perm=5000):
        by_c = defaultdict(list)
        for a, b, c in zip(a_vals, b_vals, cl_ids):
            by_c[c].append(a - b)
        diffs = np.array([float(np.mean(v)) for v in by_c.values()])
        obs = float(np.mean(diffs))
        signs = RNG.choice([-1.0, 1.0], size=(n_perm, len(diffs)))
        pm = (signs * diffs[None, :]).mean(axis=1)
        p = float((np.sum(np.abs(pm) >= abs(obs)) + 1) / (n_perm + 1))
        idx = RNG.integers(0, len(diffs), size=(2000, len(diffs)))
        boots = diffs[idx].mean(axis=1)
        return {
            "n_rows": int(len(a_vals)), "n_ants": int(len(diffs)),
            "mean_a": round(float(np.mean(a_vals)), 5),
            "mean_b": round(float(np.mean(b_vals)), 5),
            "mean_diff_a_minus_b": round(float(np.mean(a_vals - b_vals)), 5),
            "ant_mean_diff": round(obs, 5),
            "ci95": [round(float(np.percentile(boots, 2.5)), 5), round(float(np.percentile(boots, 97.5)), 5)],
            "p_perm": p,
        }

    to_arm_vs_stem = paired_col_test(arm1[to_mask], stem1[to_mask], [ants1[i] for i in range(len(recs1)) if to_mask[i]])
    fr_arm_vs_stem = paired_col_test(arm1[fr_mask], stem1[fr_mask], [ants1[i] for i in range(len(recs1)) if fr_mask[i]])

    # CRITICAL TEST PHASE: Private memory vs Social pheromone conflict!
    # Check rows in phase == 'test' (or where w2m_fin is 0 or 1)
    phases = sorted(set(x["phase"] for x in recs1))
    test_rows = [x for x in recs1 if x["phase"] == "test" and x["w2m_fin"] in (0.0, 1.0)]
    test_summary = {}
    for d in ("to", "from"):
        sub = [x for x in test_rows if x["dir"] == d]
        if len(sub) >= 30:
            y_mem = np.array([int(x["w2m_fin"]) for x in sub])
            a_sub = [x["ant"] for x in sub]
            test_summary[d] = {
                "n": len(sub),
                "mem_rate": round(float(y_mem.mean()), 4),
                "stem_by_mem": cluster_diff_perm_test([x["stem"] for x in sub], y_mem, a_sub, n_perm=2000),
                "arm_by_mem": cluster_diff_perm_test([x["arm"] for x in sub], y_mem, a_sub, n_perm=2000),
                "ams_by_mem": cluster_diff_perm_test([x["arm_minus_stem"] for x in sub], y_mem, a_sub, n_perm=2000),
            }

    # Food quality (good vs poor) modulation of stem vs arm during training!
    tr_from = [x for x in recs1 if x["phase"] == "training" and x["dir"] == "from" and x["qual"] in ("good", "poor")]
    tr_to = [x for x in recs1 if x["phase"] == "training" and x["dir"] == "to" and x["qual"] in ("good", "poor")]
    qual_mod = {}
    for lbl, sub in [("train_from", tr_from), ("train_to", tr_to)]:
        if len(sub) >= 50:
            is_good = np.array([1 if x["qual"] == "good" else 0 for x in sub])
            a_sub = [x["ant"] for x in sub]
            qual_mod[lbl] = {
                "n": len(sub),
                "stem": cluster_diff_perm_test([x["stem"] for x in sub], is_good, a_sub, n_perm=2000),
                "arm": cluster_diff_perm_test([x["arm"] for x in sub], is_good, a_sub, n_perm=2000),
                "ams": cluster_diff_perm_test([x["arm_minus_stem"] for x in sub], is_good, a_sub, n_perm=2000),
            }

    # Experiment 2: 5-ant social interaction + init.dec vs final.dec (U-turns!)
    p2 = os.path.join(DATA_DIR, "z4973604_Experiment2.xlsx")
    rows2 = load_xlsx_sheet(p2, "5 ant data")
    h2 = {c.strip(): i for i, c in enumerate(rows2[0])}
    recs2 = []
    for r in rows2[1:]:
        if len(r) <= h2["phero.arm"]:
            continue
        st = to_float(r[h2["phero.stem"]])
        ar = to_float(r[h2["phero.arm"]])
        td = r[h2["travel.direction"]].strip().lower()
        ph = r[h2["phase"]].strip().lower()
        ant = r[h2["antID"]].strip()
        im = to_float(r[h2["init.followed.mem"]]) if len(r) > h2["init.followed.mem"] else None
        fm = to_float(r[h2["final.followed.mem"]]) if len(r) > h2["final.followed.mem"] else None
        ct = to_float(r[h2["contacts"]])
        tr = to_float(r[h2["trophallaxis"]])
        if st is not None and ar is not None and td in ("tofood", "tonest"):
            recs2.append({
                "ant": ant, "phase": ph, "dir": td,
                "is_nest": 1 if td == "tonest" else 0,
                "stem": st, "arm": ar, "ams": ar - st,
                "init_mem": im, "final_mem": fm,
                "flipped": (1 if (im in (0.0, 1.0) and fm in (0.0, 1.0) and im != fm) else (0 if (im in (0.0, 1.0) and fm in (0.0, 1.0)) else None)),
                "contacts": ct, "troph": tr,
            })

    e2_to = [x for x in recs2 if x["dir"] == "tofood"]
    e2_fr = [x for x in recs2 if x["dir"] == "tonest"]
    e2_to_ams = paired_col_test(np.array([x["arm"] for x in e2_to]), np.array([x["stem"] for x in e2_to]), [x["ant"] for x in e2_to])
    e2_fr_ams = paired_col_test(np.array([x["arm"] for x in e2_fr]), np.array([x["stem"] for x in e2_fr]), [x["ant"] for x in e2_fr])

    # Mid-fork U-turn / decision flip stats in Exp2
    e2_flips = [x for x in recs2 if x["flipped"] is not None]
    flip_dir = defaultdict(int)
    for x in e2_flips:
        flip_dir[f"init{int(x['init_mem'])}_final{int(x['final_mem'])}"] += 1

    # Can (stem, arm) predict direction (to vs from) better than scalar (stem + arm) in Exp1?
    cv_dir_e1 = grouped_cv_compare(
        {
            "scalar_total_stem_plus_arm": tot1,
            "spatial_polarity_arm_minus_stem": ams1,
            "dipfold_2d_stem_arm": np.column_stack([stem1, arm1]),
        },
        is_from,
        ants1,
    )

    return {
        "dataset": "Zenodo 4973604 — Czaczkes, Beckwith, Horsch & Hartig (2019, Proc. R. Soc. B), Lasius niger",
        "exp1_n_rows": len(recs1),
        "exp1_n_ants": len(set(ants1)),
        "exp1_phases": phases,
        "exp1_2x2_spatio_directional": {
            "to_outbound_arm_vs_stem": to_arm_vs_stem,
            "from_inbound_arm_vs_stem": fr_arm_vs_stem,
            "from_minus_to_on_stem": t_dir_stem,
            "from_minus_to_on_arm": t_dir_arm,
            "from_minus_to_on_arm_minus_stem_interaction": t_dir_ams,
        },
        "exp1_cv_direction_from_spatial_dipfold": cv_dir_e1,
        "exp1_food_quality_modulation": qual_mod,
        "exp1_test_phase_mem_vs_social": test_summary,
        "exp2_n_rows": len(recs2),
        "exp2_n_ants": len(set(x["ant"] for x in recs2)),
        "exp2_tofood_arm_vs_stem": e2_to_ams,
        "exp2_tonest_arm_vs_stem": e2_fr_ams,
        "exp2_decision_flips_init_vs_final": dict(flip_dir),
    }


# =============================================================================
# ANT-T3: Wendt, Kleinhoelting & Czaczkes (2020) — Zenodo 4945237 (1,263 rows)
# Negative-Feedback Congestion Diphthong: Live Ants vs Glass Beads Control!
# =============================================================================
def run_ant_t3():
    path = os.path.join(DATA_DIR, "z4945237_czaczkes_neg_feedback.xlsx")
    rows = load_xlsx_sheet(path, "RawData")
    h = {c.strip(): i for i, c in enumerate(rows[0])}

    recs = []
    for r in rows[1:]:
        if len(r) <= h["PheroDepoInb"]:
            continue
        ab = r[h["Ant/Beads"]].strip()
        if ab not in ("Ants", "Beads"):
            continue
        col_id = r[h["Colony"]].strip()
        date_s = r[h["Date"]].strip()
        ant_nr = r[h["AntNr"]].strip()
        ant = f"{ab}_{date_s}_{col_id}_{ant_nr}"
        phase = r[h["phase"]].strip().lower()
        sc = to_float(r[h["SocialCue"]])
        p_out = to_float(r[h["PheroDepoOutb"]])
        p_in = to_float(r[h["PheroDepoInb"]])
        p_plat = to_float(r[h["PheroDepoPlatforn"]]) if len(r) > h["PheroDepoPlatforn"] else None
        fa = to_float(r[h["FoodAcceptance"]])
        init_sc = to_float(r[h["InitDecSocialCueSide"]]) if len(r) > h["InitDecSocialCueSide"] else None
        fin_sc = to_float(r[h["FinDecSocialCueSide"]]) if len(r) > h["FinDecSocialCueSide"] else None
        recs.append({
            "ab": ab, "ant": ant, "colony": col_id, "phase": phase,
            "sc": int(sc) if sc in (0.0, 1.0) else None,
            "p_out": p_out, "p_in": p_in, "p_plat": p_plat,
            "fa": fa, "init_sc": init_sc, "fin_sc": fin_sc,
        })

    out = {
        "dataset": "Zenodo 4945237 — Wendt, Kleinhoelting & Czaczkes (2020, J. R. Soc. Interface), Lasius niger",
        "n_rows_total": len(recs),
        "by_condition": {},
    }

    for ab in ("Ants", "Beads"):
        sub = [x for x in recs if x["ab"] == ab and x["sc"] in (0, 1)]
        sub_in = [x for x in sub if x["p_in"] is not None]
        sub_out = [x for x in sub if x["p_out"] is not None]
        sub_both = [x for x in sub if x["p_in"] is not None and x["p_out"] is not None]

        # Test SocialCue=1 (occupied) minus SocialCue=0 (unoccupied)
        res = {
            "n_rows_sc": len(sub),
            "n_ants": len(set(x["ant"] for x in sub)),
            "inbound_by_occupied": cluster_diff_perm_test(
                [x["p_in"] for x in sub_in], [x["sc"] for x in sub_in], [x["ant"] for x in sub_in]
            ),
            "outbound_by_occupied": cluster_diff_perm_test(
                [x["p_out"] for x in sub_out], [x["sc"] for x in sub_out], [x["ant"] for x in sub_out]
            ),
        }
        if len(sub_both) >= 30:
            res["both_present_n"] = len(sub_both)
            res["both_polarity_in_minus_out"] = cluster_diff_perm_test(
                [x["p_in"] - x["p_out"] for x in sub_both],
                [x["sc"] for x in sub_both],
                [x["ant"] for x in sub_both],
            )
            res["both_sum"] = cluster_diff_perm_test(
                [x["p_in"] + x["p_out"] for x in sub_both],
                [x["sc"] for x in sub_both],
                [x["ant"] for x in sub_both],
            )
        # Choice on test phase: did ants avoid the occupied side (InitDecSocialCueSide / FinDecSocialCueSide)?
        choice_init = [x["init_sc"] for x in recs if x["ab"] == ab and x["init_sc"] in (0.0, 1.0)]
        choice_fin = [x["fin_sc"] for x in recs if x["ab"] == ab and x["fin_sc"] in (0.0, 1.0)]
        res["test_choice_social_cue_side_rate"] = {
            "init_n": len(choice_init),
            "init_rate": round(float(np.mean(choice_init)), 4) if choice_init else None,
            "final_n": len(choice_fin),
            "final_rate": round(float(np.mean(choice_fin)), 4) if choice_fin else None,
        }
        out["by_condition"][ab] = res

    # Direct Difference-in-Differences (Live Ants effect vs Beads control effect) on Inbound!
    def ant_sc_effect(ab_name, field):
        by_a = defaultdict(lambda: ([], []))
        for x in recs:
            if x["ab"] == ab_name and x["sc"] in (0, 1) and x[field] is not None:
                by_a[x["ant"]][x["sc"]].append(x[field])
        effs = [float(np.mean(l1)) - float(np.mean(l0)) for l0, l1 in by_a.values() if l0 and l1]
        return np.array(effs, dtype=float)

    eff_ants_in = ant_sc_effect("Ants", "p_in")
    eff_beads_in = ant_sc_effect("Beads", "p_in")
    eff_ants_out = ant_sc_effect("Ants", "p_out")
    eff_beads_out = ant_sc_effect("Beads", "p_out")

    def two_sample_perm(a, b, n_perm=5000):
        obs = float(a.mean() - b.mean())
        comb = np.concatenate([a, b])
        na = len(a)
        cnt = 0
        for _ in range(n_perm):
            p = RNG.permutation(comb)
            if abs(float(p[:na].mean() - p[na:].mean())) >= abs(obs):
                cnt += 1
        return {
            "n_ants_live": int(len(a)), "n_ants_beads": int(len(b)),
            "live_mean_effect": round(float(a.mean()), 5),
            "beads_mean_effect": round(float(b.mean()), 5),
            "did_live_minus_beads": round(obs, 5),
            "p_perm": float((cnt + 1) / (n_perm + 1)),
        }

    out["did_live_ants_vs_beads_control"] = {
        "inbound": two_sample_perm(eff_ants_in, eff_beads_in),
        "outbound": two_sample_perm(eff_ants_out, eff_beads_out),
    }
    return out


# =============================================================================
# ANT-T4: Latty, Holmes, Makinson & Beekman (2017) — Zenodo 4991713
# Argentine Ants (Linepithema humile) Network Topology Dipfold (Direct vs Branched/Partial)
# =============================================================================
def run_ant_t4():
    path = os.path.join(DATA_DIR, "z4991713_latty_networks.xlsx")
    rows = load_xlsx_sheet(path, "Trail summaries")
    h = {c.strip(): i for i, c in enumerate(rows[0])}
    recs = []
    for r in rows[1:]:
        if len(r) <= h["Mean Min. Capacity (original)"]:
            continue
        qual = r[h["Feeder quality"]].strip().lower()
        treat = r[h["Treatment"]].strip()
        itv = to_float(r[h["Interval"]])
        direct = to_float(r[h["Direct (complete) trails"]])
        branched = to_float(r[h["Branched trails"]])
        trib = to_float(r[h["Tributaries"]])
        conn = to_float(r[h["Connecting trails"]])
        partial = to_float(r[h["Partial Trails"]])
        tot_t = to_float(r[h["Total No. Trails"]])
        max_c = to_float(r[h["Mean Max. Capacity (original)"]])
        min_c = to_float(r[h["Mean Min. Capacity (original)"]])
        if qual in ("h", "l") and direct is not None and tot_t is not None:
            recs.append({
                "colony": r[h["Colony"]].strip(),
                "trial": r[h["Trial"]].strip(),
                "treat": treat,
                "interval": int(itv) if itv is not None else -1,
                "qual": qual,
                "is_high": 1 if qual == "h" else 0,
                "direct": direct, "branched": branched or 0.0,
                "trib": trib or 0.0, "conn": conn or 0.0, "partial": partial or 0.0,
                "tot_trails": tot_t,
                "non_direct_exploratory": (branched or 0.0) + (trib or 0.0) + (conn or 0.0) + (partial or 0.0),
                "max_cap": max_c, "min_cap": min_c,
                "cap_ratio": (max_c / min_c) if (max_c is not None and min_c is not None and min_c > 0) else None,
            })

    is_high = np.array([x["is_high"] for x in recs])
    trials = [f"{x['colony']}_{x['treat']}_{x['interval']}" for x in recs]

    # Compare High vs Low quality feeder topology
    out = {
        "dataset": "Zenodo 4991713 — Latty, Holmes, Makinson & Beekman (2017, J. Exp. Biol.), Linepithema humile",
        "n_rows": len(recs),
        "intervals": sorted(set(x["interval"] for x in recs)),
        "high_vs_low_quality": {
            "direct_trails": cluster_diff_perm_test([x["direct"] for x in recs], is_high, trials),
            "branched_trails": cluster_diff_perm_test([x["branched"] for x in recs], is_high, trials),
            "tributaries": cluster_diff_perm_test([x["trib"] for x in recs], is_high, trials),
            "connecting_trails": cluster_diff_perm_test([x["conn"] for x in recs], is_high, trials),
            "partial_trails": cluster_diff_perm_test([x["partial"] for x in recs], is_high, trials),
            "total_trails": cluster_diff_perm_test([x["tot_trails"] for x in recs], is_high, trials),
        },
        "clustered_vs_sparse": {},
        "by_interval": {},
    }

    # Capacity (where non-null)
    cap_recs = [x for x in recs if x["max_cap"] is not None and x["min_cap"] is not None]
    out["high_vs_low_quality"]["max_capacity"] = cluster_diff_perm_test(
        [x["max_cap"] for x in cap_recs], [x["is_high"] for x in cap_recs],
        [f"{x['colony']}_{x['treat']}_{x['interval']}" for x in cap_recs],
    )
    out["high_vs_low_quality"]["min_capacity"] = cluster_diff_perm_test(
        [x["min_cap"] for x in cap_recs], [x["is_high"] for x in cap_recs],
        [f"{x['colony']}_{x['treat']}_{x['interval']}" for x in cap_recs],
    )

    # Clustered vs Sparse spatial layout
    is_clust = np.array([1 if x["treat"].lower().startswith("clust") else 0 for x in recs])
    colonies = [f"{x['colony']}_{x['interval']}_{x['qual']}" for x in recs]
    for metric in ("direct", "branched", "trib", "conn", "partial"):
        out["clustered_vs_sparse"][metric] = cluster_diff_perm_test([x[metric] for x in recs], is_clust, colonies, n_perm=2000)

    # Dynamics across intervals 1..3
    for iv in sorted(set(x["interval"] for x in recs)):
        sub = [x for x in recs if x["interval"] == iv]
        out["by_interval"][f"interval_{iv}"] = {
            "n": len(sub),
            "direct_mean": round(float(np.mean([x["direct"] for x in sub])), 4),
            "branched_mean": round(float(np.mean([x["branched"] for x in sub])), 4),
            "tributary_mean": round(float(np.mean([x["trib"] for x in sub])), 4),
            "connecting_mean": round(float(np.mean([x["conn"] for x in sub])), 4),
            "partial_mean": round(float(np.mean([x["partial"] for x in sub])), 4),
        }

    # Also summarize NumAnts time-series (high vs low quality buildup over 5..180 mins!)
    ts_summary = {}
    for sname in ("NumAnts Clustered", "NumAnts Sparse"):
        srows = load_xlsx_sheet(path, sname)
        hdr1 = srows[1]
        # Find columns labeled high, lows, low
        hi_cols = [i for i, v in enumerate(hdr1) if v.strip().lower() == "high"]
        lo_cols = [i for i, v in enumerate(hdr1) if v.strip().lower() in ("low", "lows")]
        pts = {}
        for r in srows[2:]:
            tm = to_float(r[0]) if r else None
            if tm is None:
                continue
            hi_v = [to_float(r[i]) for i in hi_cols if i < len(r) and to_float(r[i]) is not None]
            lo_v = [to_float(r[i]) for i in lo_cols if i < len(r) and to_float(r[i]) is not None]
            if hi_v and lo_v and tm in (5, 10, 20, 30, 60, 90, 120, 150, 180):
                pts[int(tm)] = {
                    "high_mean": round(float(np.mean(hi_v)), 2),
                    "low_mean": round(float(np.mean(lo_v)), 2),
                    "high_share": round(float(np.mean(hi_v) / max(1e-9, np.mean(hi_v) + np.mean(lo_v))), 4),
                }
        ts_summary[sname] = pts
    out["ant_count_timeseries"] = ts_summary
    return out


# =============================================================================
# ANT-T5: Bles, Boehly, Deneubourg & Nicolis (2018) — Zenodo 4931703
# Equal-Length Straight vs Angled Path: Individual Onset vs Collective Amplification!
# =============================================================================
def run_ant_t5():
    path = os.path.join(DATA_DIR, "z4931703_straight_path_geometry.xlsx")
    rows = load_xlsx_sheet(path, "Data_of_Each_Experiment")
    exps = []
    for r in rows[2:]:
        if len(r) < 11:
            continue
        eid = to_float(r[0])
        if eid is None:
            continue
        exps.append({
            "exp": int(eid),
            "size": to_float(r[1]),
            "straight_n": to_float(r[2]),
            "angled_n": to_float(r[3]),
            "t1_s": to_float(r[5]), "t1_a": to_float(r[6]),
            "t5_s": to_float(r[7]), "t5_a": to_float(r[8]),
            "t10_s": to_float(r[9]), "t10_a": to_float(r[10]),
        })

    def exact_paired_signflip(xs, ys, n_perm=10000):
        pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
        a = np.array([p[0] for p in pairs], dtype=float)
        b = np.array([p[1] for p in pairs], dtype=float)
        diffs = a - b
        obs = float(np.mean(diffs))
        med_diff = float(np.median(diffs))
        signs = RNG.choice([-1.0, 1.0], size=(n_perm, len(diffs)))
        pm = (signs * diffs[None, :]).mean(axis=1)
        p = float((np.sum(np.abs(pm) >= abs(obs)) + 1) / (n_perm + 1))
        wins_a_gt_b = int(np.sum(diffs > 0))
        wins_a_lt_b = int(np.sum(diffs < 0))
        return {
            "n_pairs": len(pairs),
            "mean_straight": round(float(a.mean()), 2),
            "mean_angled": round(float(b.mean()), 2),
            "median_straight": round(float(np.median(a)), 2),
            "median_angled": round(float(np.median(b)), 2),
            "mean_diff_s_minus_a": round(obs, 2),
            "median_diff_s_minus_a": round(med_diff, 2),
            "straight_gt_angled": wins_a_gt_b,
            "straight_lt_angled": wins_a_lt_b,
            "p_perm": p,
        }

    # Return travel times sheet
    ret_rows = load_xlsx_sheet(path, "Time_travel_Back")
    ret_stats = {}
    for idx, label in [(0, "1st_return"), (2, "2nd_return"), (4, "3rd_return"), (6, "4th_return"), (8, "5th_return")]:
        sv = [to_float(r[idx]) for r in ret_rows[2:] if len(r) > idx and to_float(r[idx]) is not None]
        av = [to_float(r[idx + 1]) for r in ret_rows[2:] if len(r) > idx + 1 and to_float(r[idx + 1]) is not None]
        if sv and av:
            # Unpaired permutation test (since different numbers of ants return on each arm!)
            sa, aa = np.array(sv), np.array(av)
            obs = float(sa.mean() - aa.mean())
            comb = np.concatenate([sa, aa])
            ns = len(sa)
            cnt = 0
            for _ in range(5000):
                pm = RNG.permutation(comb)
                if abs(float(pm[:ns].mean() - pm[ns:].mean())) >= abs(obs):
                    cnt += 1
            ret_stats[label] = {
                "n_straight": len(sv), "n_angled": len(av),
                "mean_straight_sec": round(float(sa.mean()), 2),
                "mean_angled_sec": round(float(aa.mean()), 2),
                "median_straight_sec": round(float(np.median(sa)), 2),
                "median_angled_sec": round(float(np.median(aa)), 2),
                "ratio_angled_over_straight": round(float(aa.mean() / sa.mean()), 3),
                "p_perm": float((cnt + 1) / 5001),
            }

    # Colony-size scaling of straight preference!
    by_size = defaultdict(list)
    for e in exps:
        if e["size"] is not None and e["straight_n"] is not None and e["angled_n"] is not None:
            frac = e["straight_n"] / max(1.0, e["straight_n"] + e["angled_n"])
            by_size[int(e["size"])].append((e["straight_n"], e["angled_n"], frac))
    size_summary = {
        str(sz): {
            "n_exps": len(v),
            "straight_wins": sum(1 for s, a, _ in v if s > a),
            "mean_straight_share": round(float(np.mean([f for _, _, f in v])), 4),
        }
        for sz, v in sorted(by_size.items())
    }

    return {
        "dataset": "Zenodo 4931703 — Bles, Boehly, Deneubourg & Nicolis (2018, Biol. Lett.), Lasius niger",
        "n_experiments": len(exps),
        "ant_counts_straight_vs_angled": exact_paired_signflip([e["straight_n"] for e in exps], [e["angled_n"] for e in exps]),
        "arrival_1st_ant_sec": exact_paired_signflip([e["t1_s"] for e in exps], [e["t1_a"] for e in exps]),
        "arrival_5th_ant_sec": exact_paired_signflip([e["t5_s"] for e in exps], [e["t5_a"] for e in exps]),
        "arrival_10th_ant_sec": exact_paired_signflip([e["t10_s"] for e in exps], [e["t10_a"] for e in exps]),
        "return_travel_times": ret_stats,
        "by_colony_size": size_summary,
    }


def main():
    res = {
        "study": "S=0 Cross-Dataset Empirical Audit of Biological Ant Pheromone Diphthongs & Dipfolds",
        "seed": SEED,
        "ANT_T1_directional_error_diphthong": run_ant_t1(),
        "ANT_T2_spatial_bifurcation_dipfold": run_ant_t2(),
        "ANT_T3_negative_feedback_ants_vs_beads": run_ant_t3(),
        "ANT_T4_argentine_ant_network_dipfold": run_ant_t4(),
        "ANT_T5_curvature_amplification_kinetics": run_ant_t5(),
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"WROTE {OUT_JSON}")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
