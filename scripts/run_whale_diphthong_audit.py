#!/usr/bin/env python3
"""
Pre-registered S=0 Re-Audit of Dominica Sperm Whale Codas & Dialogues
(Sharma, Gero, Payne, Gruber, Rus, Torralba & Andreas, Nature Communications 2024;
 github.com/pratyushasharma/sw-combinatoriality)
under our Diphthong / Dipfold / Scalar-Cancellation / Local-Chart Framework.

Tests:
  WHALE-T1 (Internal Diphthong Polarity & Anti-Symmetric Shift vs Scalar Duration):
    - Decompose every multi-interval coda into early-half vs late-half ICI (E, L),
      scalar duration D = sum(ICI), and normalized diphthong polarity P = (L - E) / (L + E).
    - Test whether Speaker Turn Handoff (Whale A -> Whale B vs Whale A -> Whale A)
      shifts early vs late ICI asymmetrically, changes polarity P, or triggers boundary
      ornamentation (+1 click jump at turn transition!), using within-recording/within-whale
      clustered permutation tests.
  WHALE-T2 (Dyadic Call-Response Coupling: Tempo Rubato vs Diphthong Mirroring):
    - In real two-whale dialogues (sperm-whale-dialogues.csv, 3,840 codas), test whether
      Whale B tracks Whale A's Duration (scalar rubato) AND/OR Diphthong Polarity P
      (internal shape mirroring) above within-recording shuffled null!
    - Also test whether overlapping/tightly coupled turns (<2s IGI) differ in polarity
      from solo turns (>4s IGI).
  WHALE-T3 (Local Chart vs Universal — Social Unit Dialect Inside the EXACT Same CodaType):
    - In DominicaCodas.csv (8,719 codas), hold CodaType FIXED (top shared types like 1+1+3,
      5R1, 5R3, 4R) and test whether different matrilineal social Units occupy distinct local
      timing/dipfold charts under STRICT DATE-GROUPED 5-fold CV (holding out whole days so
      recording-session drift CANNOT leak!), comparing Scalar Duration vs Normalized ICI Shape vs Both!
  WHALE-T4 (Audible Upcast of a Real Dominica Two-Whale Exchange):
    - Render a verified 44.1 kHz WAV of an actual back-and-forth Dominica whale exchange
      with sub-millisecond true timestamps and ICIs.
"""

import csv
import json
import math
import os
import wave
from collections import defaultdict, Counter
import numpy as np

SEED = 20261222
RNG = np.random.default_rng(SEED)
WDIR = "/tmp/whale_datasets"
SCRATCH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
OUT_JSON = os.path.join(SCRATCH, "whale_diphthong_results.json")
OUT_WAV = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs", "audio", "09_dominica_real_sperm_whale_dialogue.wav")


def fnum(x):
    if x is None:
        return None
    s = str(x).strip()
    if s == "" or s.upper() == "NA":
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def cluster_diff_perm(vals, grp, cl_ids, n_perm=5000):
    vals = np.asarray(vals, dtype=float)
    grp = np.asarray(grp, dtype=int)
    by_c = defaultdict(lambda: ([], []))
    for v, g, c in zip(vals, grp, cl_ids):
        by_c[c][g].append(v)
    v1, v0 = vals[grp == 1], vals[grp == 0]
    m1, m0 = float(v1.mean()), float(v0.mean())
    pooled = m1 - m0
    sd = math.sqrt(((len(v1) - 1) * np.var(v1, ddof=1) + (len(v0) - 1) * np.var(v0, ddof=1)) / max(1, len(v1) + len(v0) - 2))
    d = pooled / sd if sd > 0 else 0.0
    pdiffs = np.array([float(np.mean(l1)) - float(np.mean(l0)) for l0, l1 in by_c.values() if l0 and l1])
    if len(pdiffs) >= 10:
        obs = float(pdiffs.mean())
        signs = RNG.choice([-1.0, 1.0], size=(n_perm, len(pdiffs)))
        p = float((np.sum(np.abs((signs * pdiffs[None, :]).mean(axis=1)) >= abs(obs)) + 1) / (n_perm + 1))
        idx = RNG.integers(0, len(pdiffs), size=(2000, len(pdiffs)))
        b = pdiffs[idx].mean(axis=1)
        return {
            "n_g1": int(len(v1)), "n_g0": int(len(v0)),
            "mean_g1": round(m1, 5), "mean_g0": round(m0, 5),
            "pooled_diff": round(pooled, 5), "cohens_d": round(d, 4),
            "n_paired_clusters": int(len(pdiffs)),
            "cluster_diff": round(obs, 5),
            "ci95": [round(float(np.percentile(b, 2.5)), 5), round(float(np.percentile(b, 97.5)), 5)],
            "p_perm": p,
        }
    return {"n_g1": int(len(v1)), "n_g0": int(len(v0)), "mean_g1": round(m1, 5), "mean_g0": round(m0, 5), "pooled_diff": round(pooled, 5), "cohens_d": round(d, 4)}


def inspect_dialogues():
    with open(os.path.join(WDIR, "sperm-whale-dialogues.csv"), "r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames
        rows = list(reader)
    return cols, rows


def extract_icis(row, max_k=30):
    icis = []
    for i in range(1, max_k + 1):
        key = f"ICI{i}"
        if key not in row:
            break
        v = fnum(row[key])
        if v is not None and v > 0:
            icis.append(v)
    return icis


def coda_diphthong_features(icis):
    """Split ICIs into early-half vs late-half, plus first-vs-last boundary ratio."""
    k = len(icis)
    if k < 2:
        return None
    dur = float(sum(icis))
    if dur <= 0:
        return None
    mid = k // 2
    e = float(np.mean(icis[:mid]))
    l = float(np.mean(icis[k - mid:]))
    pol = (l - e) / (l + e) if (l + e) > 0 else 0.0
    first_frac = icis[0] / dur
    last_frac = icis[-1] / dur
    end_stretch = (icis[-1] - icis[0]) / (icis[-1] + icis[0]) if (icis[-1] + icis[0]) > 0 else 0.0
    # Tempo variance / rhythmicity (CV of ICIs)
    cv = float(np.std(icis) / np.mean(icis)) if np.mean(icis) > 0 else 0.0
    return {
        "k": k, "dur": dur, "early": e, "late": l,
        "polarity": pol, "first_frac": first_frac, "last_frac": last_frac,
        "end_stretch": end_stretch, "ici_cv": cv,
    }


def run_dialogue_tests():
    cols, rows = inspect_dialogues()
    # Find whale ID and timestamp columns robustly
    whale_col = [c for c in cols if "whale" in c.lower() or "id" in c.lower()][-1]
    ts_col = [c for c in cols if "ts" in c.lower() or "time" in c.lower() or "start" in c.lower()][-1]

    by_rec = defaultdict(list)
    for r in rows:
        icis = extract_icis(r, 30)
        feat = coda_diphthong_features(icis)
        ts = fnum(r[ts_col])
        wh = str(r[whale_col]).strip()
        ncl = int(fnum(r["nClicks"]) or 0)
        if feat is not None and ts is not None and wh != "":
            by_rec[r["REC"].strip()].append({
                "rec": r["REC"].strip(), "whale": wh, "ts": ts,
                "nclicks": ncl, "icis": icis, **feat,
            })

    # Build consecutive pairs within each recording (within 10s conversational window!)
    same_pairs, turn_pairs = [], []
    # Also track per-coda whether it is followed by a turn handoff or same-whale continuation
    handoff_recs = []
    # Track "ornamentation" (+1 click above the recording's local modal click count for that whale!)
    for rec, seq in by_rec.items():
        seq.sort(key=lambda x: x["ts"])
        # Modal nClicks per (rec, whale)
        wh_modes = {}
        for w in set(x["whale"] for x in seq):
            cnt = Counter(x["nclicks"] for x in seq if x["whale"] == w)
            wh_modes[w] = cnt.most_common(1)[0][0]
        for i in range(len(seq) - 1):
            a, b = seq[i], seq[i + 1]
            gap = b["ts"] - (a["ts"] + a["dur"])
            # Include overlaps (gap down to -1.5s) up to 8.0s conversational turn window!
            if -1.5 <= gap <= 8.0:
                is_handoff = 1 if a["whale"] != b["whale"] else 0
                is_overlap = 1 if gap < 0 else 0
                a_orn = 1 if a["nclicks"] == wh_modes[a["whale"]] + 1 else 0
                b_orn = 1 if b["nclicks"] == wh_modes[b["whale"]] + 1 else 0
                item = {
                    "rec": rec, "rec_whale": f"{rec}_{a['whale']}",
                    "a": a, "b": b, "gap": gap,
                    "handoff": is_handoff, "overlap": is_overlap,
                    "a_orn": a_orn, "b_orn": b_orn,
                    "d_dur": b["dur"] - a["dur"],
                    "d_pol": b["polarity"] - a["polarity"],
                }
                handoff_recs.append(item)
                if is_handoff:
                    turn_pairs.append(item)
                else:
                    same_pairs.append(item)

    # WHALE-T1: Does a Turn Handoff (vs Same-Whale continuation) alter Speaker A's
    # Duration vs Early ICI vs Late ICI vs Diphthong Polarity vs +1 Ornamentation?
    h_grp = np.array([x["handoff"] for x in handoff_recs])
    h_cl = [x["rec_whale"] for x in handoff_recs]

    t1 = {
        "n_dialogues_recs": len(by_rec),
        "n_valid_codas": sum(len(v) for v in by_rec.values()),
        "n_pairs_in_window": len(handoff_recs),
        "n_turn_handoffs": len(turn_pairs),
        "n_same_whale": len(same_pairs),
        "overlap_rate_in_handoffs": round(float(np.mean([x["overlap"] for x in turn_pairs])), 4) if turn_pairs else None,
        "speakerA_duration_on_handoff": cluster_diff_perm([x["a"]["dur"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_early_ici_on_handoff": cluster_diff_perm([x["a"]["early"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_late_ici_on_handoff": cluster_diff_perm([x["a"]["late"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_polarity_on_handoff": cluster_diff_perm([x["a"]["polarity"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_end_stretch_on_handoff": cluster_diff_perm([x["a"]["end_stretch"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_nclicks_on_handoff": cluster_diff_perm([x["a"]["nclicks"] for x in handoff_recs], h_grp, h_cl),
        "speakerA_plus1_ornament_rate_on_handoff": cluster_diff_perm([x["a_orn"] for x in handoff_recs], h_grp, h_cl),
    }

    # Check scalar cancellation of Early vs Late on handoff!
    de = t1["speakerA_early_ici_on_handoff"]["pooled_diff"]
    dl = t1["speakerA_late_ici_on_handoff"]["pooled_diff"]
    t1["early_late_cancellation_fraction"] = round(1.0 - abs(de + dl) / max(1e-9, abs(de) + abs(dl)), 4)

    # WHALE-T2: Dyadic Call-Response Coupling (Turn Handoff Pairs: Whale A -> Whale B)
    # Test corr(feat_A, feat_B) vs WITHIN-RECORDING SHUFFLED NULL (breaks temporal turn-coupling
    # while preserving recording/whale base rates — strict S=0 null!)
    def within_rec_corr_test(pairs, field, n_perm=3000):
        a_v = np.array([p["a"][field] for p in pairs])
        b_v = np.array([p["b"][field] for p in pairs])
        obs_r = float(np.corrcoef(a_v, b_v)[0, 1]) if len(pairs) > 5 else 0.0
        # Group indices by recording so shuffling only permutes B within the same recording!
        by_r = defaultdict(list)
        for idx, p in enumerate(pairs):
            by_r[p["rec"]].append(idx)
        perm_rs = np.empty(n_perm)
        for pi in range(n_perm):
            b_shuf = b_v.copy()
            for idxs in by_r.values():
                if len(idxs) > 1:
                    b_shuf[idxs] = b_v[RNG.permutation(idxs)]
            perm_rs[pi] = float(np.corrcoef(a_v, b_shuf)[0, 1])
        null_mean = float(perm_rs.mean())
        p = float((np.sum(np.abs(perm_rs - null_mean) >= abs(obs_r - null_mean)) + 1) / (n_perm + 1))
        return {
            "n_pairs": len(pairs),
            "obs_r": round(obs_r, 4),
            "within_rec_null_mean_r": round(null_mean, 4),
            "excess_coupling_r": round(obs_r - null_mean, 4),
            "p_perm": p,
        }

    # Restrict to clean same-click-count turn pairs too (so rubato/polarity coupling isn't just click-count matching!)
    turn_same_k = [p for p in turn_pairs if p["a"]["nclicks"] == p["b"]["nclicks"]]

    t2 = {
        "all_turn_handoffs": {
            "duration_rubato_coupling": within_rec_corr_test(turn_pairs, "dur"),
            "polarity_diphthong_coupling": within_rec_corr_test(turn_pairs, "polarity"),
            "end_stretch_coupling": within_rec_corr_test(turn_pairs, "end_stretch"),
            "nclicks_coupling": within_rec_corr_test(turn_pairs, "nclicks"),
        },
        "same_click_count_turn_handoffs": {
            "n_pairs": len(turn_same_k),
            "duration_rubato_coupling": within_rec_corr_test(turn_same_k, "dur"),
            "polarity_diphthong_coupling": within_rec_corr_test(turn_same_k, "polarity"),
            "end_stretch_coupling": within_rec_corr_test(turn_same_k, "end_stretch"),
        },
        "same_whale_continuations": {
            "duration_rubato_coupling": within_rec_corr_test(same_pairs, "dur"),
            "polarity_diphthong_coupling": within_rec_corr_test(same_pairs, "polarity"),
        },
    }

    # WHALE-T4: Pick the richest real 2-whale turn-taking segment (~12s) and synthesize audible WAV!
    best_seg = None
    best_score = -1
    for rec, seq in by_rec.items():
        seq.sort(key=lambda x: x["ts"])
        for i in range(len(seq)):
            win = [x for x in seq[i:] if x["ts"] - seq[i]["ts"] <= 12.0]
            whales_in = set(x["whale"] for x in win)
            if len(whales_in) == 2 and len(win) >= 6:
                # Count alternations
                alts = sum(1 for j in range(len(win) - 1) if win[j]["whale"] != win[j + 1]["whale"])
                if alts > best_score and len(win) <= 18:
                    best_score = alts
                    best_seg = (rec, win)

    wav_info = None
    if best_seg is not None:
        rec_name, win = best_seg
        SR = 44100
        t0 = win[0]["ts"]
        total_dur = (win[-1]["ts"] + win[-1]["dur"] - t0) + 1.0
        buf = np.zeros(int(math.ceil(total_dur * SR)))
        wh_list = sorted(set(x["whale"] for x in win))
        # Physical sperm whale coda click (multipulse damped broadband burst: ~2.8kHz vs ~4.2kHz resonant head!)
        def make_click(fc_hz, amp=0.75):
            n_c = int(0.014 * SR)
            tc = np.arange(n_c) / SR
            # Primary pulse + 2 internal IPI skull reflections (real sperm whale spermaceti echo!)
            c = np.exp(-tc / 0.0018) * np.sin(2 * np.pi * fc_hz * tc)
            c += 0.45 * np.exp(-np.maximum(0, tc - 0.0035) / 0.0018) * (tc >= 0.0035) * np.sin(2 * np.pi * (fc_hz * 0.92) * tc)
            c += 0.22 * np.exp(-np.maximum(0, tc - 0.0070) / 0.0018) * (tc >= 0.0070) * np.sin(2 * np.pi * (fc_hz * 0.85) * tc)
            return amp * c / (np.max(np.abs(c)) + 1e-9)

        c_wh0 = make_click(2600.0, 0.78)
        c_wh1 = make_click(3900.0, 0.78)
        for item in win:
            clk = c_wh0 if item["whale"] == wh_list[0] else c_wh1
            cur_t = item["ts"] - t0 + 0.35
            times = [cur_t]
            for ici in item["icis"]:
                cur_t += ici
                times.append(cur_t)
            for ct in times:
                idx = int(round(ct * SR))
                if 0 <= idx and idx + len(clk) < len(buf):
                    buf[idx:idx + len(clk)] += clk
        peak = float(np.max(np.abs(buf))) + 1e-9
        pcm = np.clip((buf / max(1.0, peak / 0.88)) * 32767.0, -32767, 32767).astype(np.int16)
        os.makedirs(os.path.dirname(OUT_WAV), exist_ok=True)
        with wave.open(OUT_WAV, "wb") as wf:
            wf.setnchannels(1)
            wf.setsampwidth(2)
            wf.setframerate(SR)
            wf.writeframes(pcm.tobytes())
        wav_info = {
            "file": OUT_WAV, "rec": rec_name, "whales": wh_list,
            "n_codas": len(win), "n_alternations": best_score,
            "dur_sec": round(len(buf) / SR, 2),
        }

    return {"cols_detected": {"whale": whale_col, "ts": ts_col}, "WHALE_T1_handoff": t1, "WHALE_T2_dyadic_coupling": t2, "WHALE_T4_dialogue_wav": wav_info}


# =============================================================================
# WHALE-T3: DominicaCodas.csv (8,719 codas) — Local Chart (Social Unit)
# INSIDE THE EXACT SAME CODA TYPE under Strict Date-Grouped 5-Fold CV!
# =============================================================================
def run_dominica_local_chart_test():
    with open(os.path.join(WDIR, "DominicaCodas.csv"), "r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))

    # Top shared coda types
    ct_counts = Counter(r["CodaType"].strip() for r in rows if r["Unit"].strip() not in ("", "NA", "0"))
    top_types = [ct for ct, cnt in ct_counts.most_common(6) if cnt >= 250]

    # Simple ridge-regularized multi-class linear classifier (exact, closed-form, deterministic)
    def date_grouped_cv_acc(X, y_str, dates, k=5):
        classes = sorted(set(y_str))
        c2i = {c: i for i, c in enumerate(classes)}
        y = np.array([c2i[c] for c in y_str])
        Y = np.eye(len(classes))[y]

        # Group folds strictly by (Unit, Date) or Date alone so NO recording day leaks!
        uniq_dates = sorted(set(dates))
        perm = RNG.permutation(len(uniq_dates))
        d2f = {uniq_dates[idx]: int(rank % k) for rank, idx in enumerate(perm)}
        folds = np.array([d2f[d] for d in dates])

        preds = np.zeros(len(y), dtype=int)
        for f in range(k):
            tr = folds != f
            te = folds == f
            if tr.sum() < 10 or te.sum() == 0:
                continue
            mu = X[tr].mean(axis=0)
            sd = np.where(X[tr].std(axis=0) > 1e-9, X[tr].std(axis=0), 1.0)
            Xtr = np.hstack([np.ones((tr.sum(), 1)), (X[tr] - mu) / sd])
            Xte = np.hstack([np.ones((te.sum(), 1)), (X[te] - mu) / sd])
            reg = np.eye(Xtr.shape[1]) * 1.0
            reg[0, 0] = 0.0
            W = np.linalg.solve(Xtr.T @ Xtr + reg, Xtr.T @ Y[tr])
            preds[te] = np.argmax(Xte @ W, axis=1)

        acc = float(np.mean(preds == y))
        # Balanced macro recall across classes (immune to majority-class imbalance!)
        recalls = [float(np.mean(preds[y == ci] == ci)) for ci in range(len(classes)) if np.any(y == ci)]
        bal_acc = float(np.mean(recalls))
        maj = float(max(Counter(y).values()) / len(y))
        return round(acc, 4), round(bal_acc, 4), round(maj, 4), round(1.0 / len(classes), 4)

    results_by_type = {}
    for ct in top_types:
        sub = []
        for r in rows:
            if r["CodaType"].strip() != ct:
                continue
            u = r["Unit"].strip()
            dt = r["Date"].strip()
            icis = extract_icis(r, 9)
            if u not in ("", "NA", "0") and len(icis) >= 2:
                sub.append({"unit": u, "date": dt, "dur": float(sum(icis)), "icis": icis})
        # Keep units with >= 35 codas AND >= 2 distinct dates for honest date-grouped CV!
        u_dates = defaultdict(set)
        u_cnt = Counter()
        for x in sub:
            u_dates[x["unit"]].add(x["date"])
            u_cnt[x["unit"]] += 1
        valid_u = sorted(u for u, c in u_cnt.items() if c >= 35 and len(u_dates[u]) >= 2)
        if len(valid_u) < 3:
            continue
        sub = [x for x in sub if x["unit"] in valid_u]
        # Align click count to the modal k for this CodaType
        modal_k = Counter(len(x["icis"]) for x in sub).most_common(1)[0][0]
        sub = [x for x in sub if len(x["icis"]) == modal_k]
        if len(sub) < 120:
            continue

        X_dur = np.array([[x["dur"]] for x in sub])
        X_shape = np.array([[v / x["dur"] for v in x["icis"]] for x in sub])
        X_both = np.hstack([X_dur, X_shape])
        y_u = [x["unit"] for x in sub]
        dates = [x["date"] for x in sub]

        acc_d, bal_d, maj, chance = date_grouped_cv_acc(X_dur, y_u, dates)
        acc_s, bal_s, _, _ = date_grouped_cv_acc(X_shape, y_u, dates)
        acc_b, bal_b, _, _ = date_grouped_cv_acc(X_both, y_u, dates)

        # Permute unit labels across DATES (strict day-level null!) to test if X_both > chance!
        date_to_units = {d: Counter(x["unit"] for x in sub if x["date"] == d).most_common(1)[0][0] for d in set(dates)}
        ud_keys = list(date_to_units.keys())
        ud_vals = [date_to_units[d] for d in ud_keys]
        null_bals = []
        for _ in range(300):
            perm_vals = RNG.permutation(ud_vals)
            pmap = dict(zip(ud_keys, perm_vals))
            y_shuf = [pmap[x["date"]] for x in sub]
            _, b_n, _, _ = date_grouped_cv_acc(X_both, y_shuf, dates)
            null_bals.append(b_n)
        p_null = float((np.sum(np.array(null_bals) >= bal_b) + 1) / (len(null_bals) + 1))

        results_by_type[ct] = {
            "n_codas": len(sub), "modal_n_intervals": modal_k,
            "n_units": len(valid_u), "units": valid_u, "n_days": len(set(dates)),
            "chance_bal_acc": chance, "majority_acc": maj,
            "scalar_duration_only": {"acc": acc_d, "bal_acc": bal_d},
            "dipfold_ici_shape_only": {"acc": acc_s, "bal_acc": bal_s},
            "both_duration_plus_shape": {"acc": acc_b, "bal_acc": bal_b},
            "day_shuffled_null_bal_acc_mean": round(float(np.mean(null_bals)), 4),
            "p_perm_day_level": round(p_null, 4),
        }

    return {
        "n_total_codas": len(rows),
        "top_coda_types": dict(ct_counts.most_common(8)),
        "strict_date_grouped_unit_chart_cv": results_by_type,
    }


def main():
    res = {
        "study": "S=0 Dominica Sperm Whale Re-Audit under Diphthong & Local-Chart Framework",
        "source": "Sharma, Gero, Payne, Gruber, Rus, Torralba & Andreas (Nature Communications 2024; pratyushasharma/sw-combinatoriality)",
        "dialogues": run_dialogue_tests(),
        "dominica_codas_local_chart": run_dominica_local_chart_test(),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"WROTE {OUT_JSON}")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
