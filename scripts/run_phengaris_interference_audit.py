#!/usr/bin/env python3
"""
ANT-T6: Pre-registered S=0 Multimodal Interference & Foveal-Blind-Spot Audit
Dataset: Zenodo 17791600 (Sánchez-García, Wynhoff, D'Ettorre, Leroy, Kajzer-Bonk,
         Maák, Barbero, Casacci & Witek, 2025) — Phengaris teleius & Myrmica scabrinodis
         in natural (PL) vs reintroduced (NL) populations.

Tests:
  T6-A (Vibroacoustic Diphthong & Foveal-Chart Collision):
    - Compare Phengaris (parasite) vs Myrmica Queen (Q) vs Myrmica Worker (W)
      across ALL 7 acoustic features + the a->b stridulation diphthong shift!
    - Measure per-feature overlap / standardized distance (Queen-distance vs Worker-distance)
      to discover WHICH exact dimensions form the "foveal blind spot" (low-rank resonance
      collision) vs which dimensions remain completely distinct!
  T6-B (Playback Behavioral Interference):
    - Compare ant colony responses (guard, anten, walk, rest, dig) to Queen vs Parasite
      vs Worker vs Control sound playbacks across PL (natural) vs NL (reintroduced)!
    - Test exact metamerism: does Parasite playback elicit royal guarding/antennation
      indistinguishable from Queen playback, and above Worker/Control?
  T6-C (Chemical CHC Dipfold — Pre vs Post Adoption & Local vs Universal):
    - Compare pairwise L1/cosine/Bray-Curtis similarity of Phengaris CHC profiles to
      Myrmica BEFORE (pre) vs AFTER (post) nest adoption, and Sympatric (PL-PL / NL-NL)
      vs Allopatric (PL-NL) — testing local chart adaptation vs universal mimicry!
  T6-D (Sympatric vs Allopatric Adoption & Aggression — Local vs Universal):
    - Compare adoption rates, adoption latency, and aggression/tending between
      Sympatric (S: local co-evolved pair) vs Allopatric (A: mismatched pair) across PL & NL!
"""

import csv
import json
import math
import os
from collections import defaultdict, Counter
import numpy as np

SEED = 20261222
RNG = np.random.default_rng(SEED)
EXDIR = "/tmp/ant_datasets/phengaris_17791600/extracted"
OUT_JSON = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "phengaris_interference_results.json")


def load_csv(relpath):
    with open(os.path.join(EXDIR, relpath), "r", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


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


def perm_diff(a, b, n_perm=5000):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) == 0 or len(b) == 0:
        return {"n_a": len(a), "n_b": len(b), "err": "empty"}
    obs = float(a.mean() - b.mean())
    sd = math.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / max(1, len(a) + len(b) - 2)) if (len(a) > 1 and len(b) > 1) else 0.0
    d = obs / sd if sd > 0 else 0.0
    comb = np.concatenate([a, b])
    na = len(a)
    cnt = 0
    for _ in range(n_perm):
        p = RNG.permutation(comb)
        if abs(float(p[:na].mean() - p[na:].mean())) >= abs(obs):
            cnt += 1
    return {
        "n_a": int(len(a)), "n_b": int(len(b)),
        "mean_a": round(float(a.mean()), 5),
        "mean_b": round(float(b.mean()), 5),
        "diff_a_minus_b": round(obs, 5),
        "cohens_d": round(d, 4),
        "p_perm": float((cnt + 1) / (n_perm + 1)),
    }


def analyze_vibroacoustics():
    rows = load_csv("data/vibroacoustics.csv")
    feats = ["delta", "rms", "thirdq", "stdev", "fpeak", "enfpeak", "percenfpeak"]

    # Inspect unique categories
    combos = Counter((r["site"], r["species"], r["caste"], r["unit"]) for r in rows)

    # Collapse per individual x unit (avoid pseudo-replication across trains!)
    ind_unit = defaultdict(lambda: defaultdict(list))
    ind_all = defaultdict(lambda: defaultdict(list))
    ind_meta = {}
    for r in rows:
        key_iu = (r["site"], r["species"], r["caste"], r["colony"], r["individual"], r["unit"])
        key_i = (r["site"], r["species"], r["caste"], r["colony"], r["individual"])
        ind_meta[key_i] = {"site": r["site"], "species": r["species"], "caste": r["caste"], "colony": r["colony"]}
        for ft in feats:
            v = fnum(r[ft])
            if v is not None:
                ind_unit[key_iu][ft].append(v)
                ind_all[key_i][ft].append(v)

    # Group means by (species, caste) AND by (site, species, caste)
    def grp_stats(filter_fn):
        keys = [k for k, m in ind_meta.items() if filter_fn(m)]
        out = {"n_individuals": len(keys)}
        for ft in feats:
            vals = [float(np.mean(ind_all[k][ft])) for k in keys if ind_all[k][ft]]
            if vals:
                out[ft] = {"mean": round(float(np.mean(vals)), 4), "sd": round(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0, 4)}
        return out

    species_castes = sorted(set((m["species"], m["caste"]) for m in ind_meta.values()))
    by_sc = {f"{sp}_{ca}": grp_stats(lambda m, sp=sp, ca=ca: m["species"] == sp and m["caste"] == ca) for sp, ca in species_castes}
    by_site_sc = {}
    for st in sorted(set(m["site"] for m in ind_meta.values())):
        for sp, ca in species_castes:
            g = grp_stats(lambda m, st=st, sp=sp, ca=ca: m["site"] == st and m["species"] == sp and m["caste"] == ca)
            if g["n_individuals"] > 0:
                by_site_sc[f"{st}_{sp}_{ca}"] = g

    # Foveal-Chart Collision Audit:
    # For EVERY acoustic feature, compute standardized distance |Parasite - Queen| vs |Parasite - Worker|
    # and |Queen - Worker|, PLUS exact permutation p-values!
    # Identify exact species/caste codes
    parasite_keys = [k for k, m in ind_meta.items() if m["species"] != "scab"]
    queen_keys = [k for k, m in ind_meta.items() if m["species"] == "scab" and m["caste"] == "Q"]
    worker_keys = [k for k, m in ind_meta.items() if m["species"] == "scab" and m["caste"] == "W"]

    foveal_table = {}
    for ft in feats:
        pv = np.array([float(np.mean(ind_all[k][ft])) for k in parasite_keys if ind_all[k][ft]])
        qv = np.array([float(np.mean(ind_all[k][ft])) for k in queen_keys if ind_all[k][ft]])
        wv = np.array([float(np.mean(ind_all[k][ft])) for k in worker_keys if ind_all[k][ft]])
        p_vs_q = perm_diff(pv, qv)
        p_vs_w = perm_diff(pv, wv)
        q_vs_w = perm_diff(qv, wv)
        # Closer to Queen or Worker?
        d_pq = abs(p_vs_q["cohens_d"])
        d_pw = abs(p_vs_w["cohens_d"])
        foveal_table[ft] = {
            "parasite_mean": p_vs_q["mean_a"],
            "queen_mean": p_vs_q["mean_b"],
            "worker_mean": p_vs_w["mean_b"],
            "parasite_vs_queen": p_vs_q,
            "parasite_vs_worker": p_vs_w,
            "queen_vs_worker": q_vs_w,
            "closer_to": "QUEEN" if d_pq < d_pw else "WORKER",
            "queen_vs_worker_closeness_ratio": round(d_pw / max(1e-6, d_pq), 3),
        }

    # Check a -> b DIPHTHONG STRUCTURE within Queen, Worker, and Parasite!
    ab_diphthong = {}
    for label, klist in [("Queen", queen_keys), ("Worker", worker_keys), ("Parasite", parasite_keys)]:
        sub = {}
        for ft in feats:
            diffs = []
            a_vals, b_vals = [], []
            for k in klist:
                ka = k + ("a",)
                kb = k + ("b",)
                if ka in ind_unit and kb in ind_unit and ind_unit[ka][ft] and ind_unit[kb][ft]:
                    ma = float(np.mean(ind_unit[ka][ft]))
                    mb = float(np.mean(ind_unit[kb][ft]))
                    a_vals.append(ma)
                    b_vals.append(mb)
                    diffs.append(mb - ma)
            if diffs:
                arr = np.array(diffs)
                obs = float(arr.mean())
                signs = RNG.choice([-1.0, 1.0], size=(5000, len(arr)))
                pm = (signs * arr[None, :]).mean(axis=1)
                pval = float((np.sum(np.abs(pm) >= abs(obs)) + 1) / 5001)
                sub[ft] = {
                    "n_paired_ind": len(diffs),
                    "mean_a": round(float(np.mean(a_vals)), 4),
                    "mean_b": round(float(np.mean(b_vals)), 4),
                    "b_minus_a": round(obs, 4),
                    "p_perm": pval,
                }
        ab_diphthong[label] = sub

    # Check what units Parasite actually has! (Does parasite have only 1 unit or a & b?!)
    unit_counts = {f"{sp}_{ca}": dict(Counter(r["unit"] for r in rows if r["species"] == sp and r["caste"] == ca)) for sp, ca in species_castes}

    # Site comparison (PL natural vs NL reintroduced): does parasite match local PL vs NL queen?
    site_match = {}
    for st in sorted(set(m["site"] for m in ind_meta.values())):
        pk = [k for k in parasite_keys if ind_meta[k]["site"] == st]
        qk = [k for k in queen_keys if ind_meta[k]["site"] == st]
        wk = [k for k in worker_keys if ind_meta[k]["site"] == st]
        if pk and qk and wk:
            # Standardized Euclidean distance in 7D and in peak-frequency/temporal fovea
            all_k = pk + qk + wk
            M = np.array([[float(np.mean(ind_all[k][ft])) for ft in feats] for k in all_k])
            mu, sd = M.mean(axis=0), np.where(M.std(axis=0) > 1e-9, M.std(axis=0), 1.0)
            Mz = (M - mu) / sd
            P = Mz[:len(pk)].mean(axis=0)
            Q = Mz[len(pk):len(pk)+len(qk)].mean(axis=0)
            W = Mz[len(pk)+len(qk):].mean(axis=0)
            site_match[st] = {
                "n_P": len(pk), "n_Q": len(qk), "n_W": len(wk),
                "dist7d_P_to_Q": round(float(np.linalg.norm(P - Q)), 4),
                "dist7d_P_to_W": round(float(np.linalg.norm(P - W)), 4),
                "dist7d_Q_to_W": round(float(np.linalg.norm(Q - W)), 4),
            }

    return {
        "n_rows": len(rows),
        "combos_sample": {str(k): v for k, v in sorted(combos.items())},
        "unit_counts": unit_counts,
        "by_species_caste": by_sc,
        "by_site_species_caste": by_site_sc,
        "foveal_feature_collision": foveal_table,
        "ab_diphthong_within_individual": ab_diphthong,
        "site_7d_centroids": site_match,
    }


def analyze_playback():
    rows = load_csv("data/playback.csv")
    sounds = sorted(set(r["sound"] for r in rows))
    pops = sorted(set(r["pop"] for r in rows))
    behaviors = ["total", "walk", "anten", "rest", "guard", "dig"]

    # Collapse by (pop, nest_rep, sound) sum across minutes 1..5 -> independent replicate!
    rep_map = defaultdict(lambda: defaultdict(float))
    for r in rows:
        key = (r["pop"], r["nest"], r["nest_rep"], r["sound"])
        for b in behaviors:
            v = fnum(r[b])
            if v is not None:
                rep_map[key][b] += v

    # Overall and by-pop means per sound type
    def summarize(pop_filter=None):
        out = {}
        for s in sounds:
            vals_by_b = defaultdict(list)
            for (p, n, nr, sd), d in rep_map.items():
                if sd == s and (pop_filter is None or p == pop_filter):
                    for b in behaviors:
                        vals_by_b[b].append(d[b])
            out[s] = {
                "n_replicates": len(vals_by_b["total"]),
                **{b: round(float(np.mean(vals_by_b[b])), 3) if vals_by_b[b] else None for b in behaviors},
            }
        return out

    # Paired within-replicate permutation tests comparing sounds!
    def paired_sound_test(s1, s2, beh, pop_filter=None):
        by_nr = defaultdict(dict)
        for (p, n, nr, sd), d in rep_map.items():
            if pop_filter is None or p == pop_filter:
                by_nr[(p, nr)][sd] = d[beh]
        diffs = [m[s1] - m[s2] for m in by_nr.values() if s1 in m and s2 in m]
        if not diffs:
            return None
        arr = np.array(diffs)
        obs = float(arr.mean())
        signs = RNG.choice([-1.0, 1.0], size=(5000, len(arr)))
        pm = (signs * arr[None, :]).mean(axis=1)
        p = float((np.sum(np.abs(pm) >= abs(obs)) + 1) / 5001)
        return {
            "n_paired_reps": len(diffs),
            "mean_diff": round(obs, 3),
            "p_perm": p,
        }

    # Check exact sound names and run key contrasts (guard, anten, walk, total)
    contrasts = {}
    for beh in ["guard", "anten", "walk", "total", "dig"]:
        c_beh = {}
        for i, s1 in enumerate(sounds):
            for s2 in sounds[i + 1:]:
                c_beh[f"{s1}_vs_{s2}"] = paired_sound_test(s1, s2, beh)
        contrasts[beh] = c_beh

    by_pop_contrasts = {}
    for p in pops:
        by_pop_contrasts[p] = {}
        for beh in ["guard", "anten", "walk", "total"]:
            c_beh = {}
            for i, s1 in enumerate(sounds):
                for s2 in sounds[i + 1:]:
                    c_beh[f"{s1}_vs_{s2}"] = paired_sound_test(s1, s2, beh, pop_filter=p)
            by_pop_contrasts[p][beh] = c_beh

    return {
        "n_rows": len(rows),
        "sounds": sounds,
        "populations": pops,
        "means_overall_5min_sum": summarize(None),
        "means_by_pop_5min_sum": {p: summarize(p) for p in pops},
        "paired_contrasts_overall": contrasts,
        "paired_contrasts_by_pop": by_pop_contrasts,
    }


def analyze_chc():
    rows = load_csv("data/chc.csv")
    # Build sample -> compound abundance vector (normalized to relative proportions = compositional CHC profile!)
    samples = defaultdict(dict)
    meta = {}
    compounds = set()
    for r in rows:
        sid = r["sample"]
        comp = r["compound"]
        ab = fnum(r["abundance"]) or 0.0
        samples[sid][comp] = ab
        compounds.add(comp)
        if sid not in meta:
            meta[sid] = {
                "adoption": r["adoption"],
                "species": r["species"],
                "population": r["population"],
                "nest": r["nest"],
                "host": r.get("host", ""),
                "parasite": r.get("parasite", ""),
            }
    compounds = sorted(compounds)
    comp_idx = {c: i for i, c in enumerate(compounds)}

    # Build L1-normalized relative abundance matrix
    vecs = {}
    for sid, d in samples.items():
        v = np.zeros(len(compounds))
        for c, val in d.items():
            v[comp_idx[c]] = val
        tot = v.sum()
        if tot > 0:
            vecs[sid] = v / tot

    # Summarize groups
    grp_counts = Counter((m["adoption"], m["species"], m["population"]) for sid, m in meta.items() if sid in vecs)

    # Bray-Curtis similarity = 1 - 0.5 * L1_distance on relative abundances!
    def bc_sim(u, v):
        return float(1.0 - 0.5 * np.abs(u - v).sum())

    # Helper: compute pairwise similarities between group A samples and group B samples
    def pair_sims(ids_a, ids_b, exclude_same=False):
        sims = []
        for a in ids_a:
            for b in ids_b:
                if exclude_same and a == b:
                    continue
                sims.append(bc_sim(vecs[a], vecs[b]))
        return np.array(sims, dtype=float)

    # Identify species names
    sp_set = sorted(set(m["species"] for m in meta.values()))
    ad_set = sorted(set(m["adoption"] for m in meta.values()))
    pop_set = sorted(set(m["population"] for m in meta.values()))

    # Compute similarity of parasite (pre vs post) to host ants (same-pop sympatric vs other-pop allopatric!)
    # AND baseline ant-to-ant similarity within-pop vs between-pop!
    chc_summary = {}
    ant_sp = [s for s in sp_set if "scab" in s.lower() or "myr" in s.lower()]
    par_sp = [s for s in sp_set if s not in ant_sp]
    if ant_sp and par_sp:
        asp = ant_sp[0]
        psp = par_sp[0]
        for pop in pop_set:
            ants_same = [sid for sid, m in meta.items() if sid in vecs and m["species"] == asp and m["population"] == pop]
            ants_other = [sid for sid, m in meta.items() if sid in vecs and m["species"] == asp and m["population"] != pop]
            par_pre = [sid for sid, m in meta.items() if sid in vecs and m["species"] == psp and m["population"] == pop and m["adoption"] == "pre"]
            par_post = [sid for sid, m in meta.items() if sid in vecs and m["species"] == psp and m["population"] == pop and m["adoption"] == "post"]
            chc_summary[pop] = {
                "n_ants": len(ants_same), "n_par_pre": len(par_pre), "n_par_post": len(par_post),
                "ant_within_pop_sim": round(float(pair_sims(ants_same, ants_same, True).mean()), 4) if len(ants_same) > 1 else None,
                "ant_between_pop_sim": round(float(pair_sims(ants_same, ants_other).mean()), 4) if (ants_same and ants_other) else None,
                "par_pre_to_sympatric_ant_sim": round(float(pair_sims(par_pre, ants_same).mean()), 4) if (par_pre and ants_same) else None,
                "par_pre_to_allopatric_ant_sim": round(float(pair_sims(par_pre, ants_other).mean()), 4) if (par_pre and ants_other) else None,
                "par_post_to_sympatric_ant_sim": round(float(pair_sims(par_post, ants_same).mean()), 4) if (par_post and ants_same) else None,
                "par_post_to_allopatric_ant_sim": round(float(pair_sims(par_post, ants_other).mean()), 4) if (par_post and ants_other) else None,
            }

        # Per-caterpillar mean similarity to host ants: pre vs post adoption permutation test!
        pre_ids = [sid for sid, m in meta.items() if sid in vecs and m["species"] == psp and m["adoption"] == "pre"]
        post_ids = [sid for sid, m in meta.items() if sid in vecs and m["species"] == psp and m["adoption"] == "post"]
        all_ants = [sid for sid, m in meta.items() if sid in vecs and m["species"] == asp]
        pre_scores = [float(np.mean([bc_sim(vecs[pid], vecs[aid]) for aid in all_ants if meta[aid]["population"] == meta[pid]["population"]])) for pid in pre_ids]
        post_scores = [float(np.mean([bc_sim(vecs[pid], vecs[aid]) for aid in all_ants if meta[aid]["population"] == meta[pid]["population"]])) for pid in post_ids]
        chc_summary["pre_vs_post_adoption_chemical_camouflage_shift"] = perm_diff(post_scores, pre_scores)

        # Sympatric vs Allopatric PRE-adoption chemical fit (per caterpillar paired!)
        sym_pre, allo_pre = [], []
        for pid in pre_ids:
            p_pop = meta[pid]["population"]
            same_a = [aid for aid in all_ants if meta[aid]["population"] == p_pop]
            diff_a = [aid for aid in all_ants if meta[aid]["population"] != p_pop]
            if same_a and diff_a:
                sym_pre.append(float(np.mean([bc_sim(vecs[pid], vecs[aid]) for aid in same_a])))
                allo_pre.append(float(np.mean([bc_sim(vecs[pid], vecs[aid]) for aid in diff_a])))
        diffs_sa = np.array(sym_pre) - np.array(allo_pre)
        obs = float(diffs_sa.mean())
        signs = RNG.choice([-1.0, 1.0], size=(5000, len(diffs_sa)))
        pval = float((np.sum(np.abs((signs * diffs_sa[None, :]).mean(axis=1)) >= abs(obs)) + 1) / 5001)
        chc_summary["pre_adoption_sympatric_vs_allopatric_paired"] = {
            "n_caterpillars": len(diffs_sa),
            "mean_sympatric_sim": round(float(np.mean(sym_pre)), 4),
            "mean_allopatric_sim": round(float(np.mean(allo_pre)), 4),
            "diff_sym_minus_allo": round(obs, 4),
            "p_perm": pval,
        }

        # Check chemical dimensionality: how many CHC peaks account for 90% of ant profile vs parasite pre-adoption profile?
        ant_mean = np.mean([vecs[a] for a in all_ants], axis=0)
        pre_mean = np.mean([vecs[p] for p in pre_ids], axis=0)
        post_mean = np.mean([vecs[p] for p in post_ids], axis=0)
        def k90(v):
            s = np.sort(v)[::-1]
            return int(np.searchsorted(np.cumsum(s), 0.90) + 1)
        top_ant_idx = np.argsort(ant_mean)[::-1][:10]
        top_pre_idx = np.argsort(pre_mean)[::-1][:10]
        chc_summary["chemical_dimensionality"] = {
            "n_total_compounds": len(compounds),
            "ant_k90_compounds": k90(ant_mean),
            "parasite_pre_k90_compounds": k90(pre_mean),
            "parasite_post_k90_compounds": k90(post_mean),
            "top5_ant": [(compounds[i], round(float(ant_mean[i]), 4)) for i in top_ant_idx[:5]],
            "top5_par_pre": [(compounds[i], round(float(pre_mean[i]), 4)) for i in top_pre_idx[:5]],
            "top5_par_post": [(compounds[i], round(float(post_mean[i]), 4)) for i in np.argsort(post_mean)[::-1][:5]],
            "bc_sim_centroid_pre_to_ant": round(bc_sim(pre_mean, ant_mean), 4),
            "bc_sim_centroid_post_to_ant": round(bc_sim(post_mean, ant_mean), 4),
        }

    return {
        "n_rows": len(rows),
        "n_samples": len(vecs),
        "n_compounds": len(compounds),
        "group_counts": {str(k): v for k, v in sorted(grp_counts.items())},
        "analysis": chc_summary,
    }


def analyze_behaviour():
    rows = load_csv("data/behaviour.csv")
    cols = list(rows[0].keys())
    # Collapse to unique trial (year, ant_population, ant_colony_num, ant_subcolony_letter, larvae_population, sym_allo_host)
    trials = defaultdict(list)
    for r in rows:
        key = (r["year"], r["ant_population"], r["ant_colony_num"], r["ant_subcolony_letter"], r["larvae_population"], r["sym_allo_host"])
        trials[key].append(r)

    # Check adoption, aggression, carrying, antennation columns
    out_trials = []
    for key, trows in trials.items():
        yr, ap, ac, asub, lp, sa = key
        # Grab trial-level fields (first non-NA)
        def first_num(col):
            for r in trows:
                v = fnum(r.get(col))
                if v is not None:
                    return v
            return None
        def sum_num(col):
            vals = [fnum(r.get(col)) for r in trows if fnum(r.get(col)) is not None]
            return float(sum(vals)) if vals else None
        out_trials.append({
            "year": yr, "ant_pop": ap, "larvae_pop": lp, "sym_allo": sa,
            "adopted": first_num("adopted") if "adopted" in cols else first_num("adoption"),
            "adoption_time": first_num("adoption_time") if "adoption_time" in cols else first_num("time_adoption"),
            "aggression_sum": sum_num("aggression") if "aggression" in cols else sum_num("biting"),
            "n_timepoints": len(trows),
        })

    return {
        "n_rows": len(rows),
        "columns": cols,
        "n_trials": len(out_trials),
        "sym_allo_counts": {str(k): v for k, v in Counter((t["ant_pop"], t["larvae_pop"], t["sym_allo"]) for t in out_trials).items()},
        "sample_trial": out_trials[:4],
    }


def main():
    res = {
        "study": "ANT-T6: Phengaris teleius x Myrmica scabrinodis Multimodal Interference & Local vs Universal Coevolution",
        "source": "Zenodo 17791600 (Sánchez-García, Wynhoff, D'Ettorre, Leroy, Kajzer-Bonk, Maák, Barbero, Casacci & Witek, 2025)",
        "T6A_vibroacoustics": analyze_vibroacoustics(),
        "T6B_playback": analyze_playback(),
        "T6C_chc_chemical": analyze_chc(),
        "T6D_behaviour_overview": analyze_behaviour(),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"WROTE {OUT_JSON}")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
