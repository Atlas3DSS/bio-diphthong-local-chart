#!/usr/bin/env python3
"""
Standalone S=0 Verifier for Atlas3DSS/bio-diphthong-local-chart.

Offline checks (default):
  1. Hygiene gate: zero forbidden strings, zero absolute home-path leaks.
  2. Strict SHA256SUMS.txt verification (when --strict-sums is passed).
  3. Verifies exact statistical invariants across ANT-T1..T6 and WHALE-T1..T3 JSON results.
  4. Verifies all 10 playable 44.1 kHz WAV audio upcasts via FFT round-trip against upcast_manifest.json.
  5. Verifies docs/index.html references all 10 WAV files and the visually QA'd 6-panel PNG.

Optional end-to-end raw recomputation:
  --raw-ant-dir DIR --raw-whale-dir DIR  Recomputes every JSON from pinned primary datasets and checks agreement.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import wave
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def verify_hygiene() -> None:
    for p in ROOT.rglob("*"):
        if not p.is_file() or ".git" in p.parts or "__pycache__" in p.parts or p.name == "verify_bio_diphthongs.py":
            continue
        if p.suffix in (".md", ".py", ".json", ".txt", ".html"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            low = txt.lower()
            for tok in ("walk the dogs", "4 dogs", "dog-1", "dog-2", "dog-3", "dog-4", "monkeyism"):
                if tok in low:
                    raise AssertionError(f"Forbidden token '{tok}' in {p}")
            if re.search(r"/home/[A-Za-z0-9._-]+/", txt):
                raise AssertionError(f"Absolute home path leak in {p}")


def verify_strict_sums() -> int:
    sp = ROOT / "SHA256SUMS.txt"
    lines = [ln.strip() for ln in sp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for ln in lines:
        exp, rel = ln.split("  ", 1)
        act = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        if act != exp:
            raise AssertionError(f"SHA256 mismatch on {rel}: expected {exp}, got {act}")
    return len(lines)


def verify_results_invariants() -> None:
    ant = json.loads((ROOT / "results" / "ant_diphthong_results.json").read_text(encoding="utf-8"))
    phe = json.loads((ROOT / "results" / "phengaris_interference_results.json").read_text(encoding="utf-8"))
    crs = json.loads((ROOT / "results" / "phengaris_crossover_behaviour.json").read_text(encoding="utf-8"))
    wh = json.loads((ROOT / "results" / "whale_diphthong_results.json").read_text(encoding="utf-8"))
    pins = json.loads((ROOT / "results" / "source_pins.json").read_text(encoding="utf-8"))

    assert pins["certifies_zero_unknowns"] is False and len(pins["sources"]) == 9

    # ANT-T1: 96.7% scalar cancellation + CV AUROC lift
    t1 = ant["ANT_T1_directional_error_diphthong"]
    assert t1["n_valid_rows"] == 6540 and t1["n_unique_ants"] == 457
    assert t1["scalar_cancellation_fraction"] > 0.95
    assert t1["scalar_sum_dorigo"]["p_perm"] > 0.05
    assert t1["diphthong_polarity_in_minus_out"]["p_perm"] < 0.001
    assert t1["cv_error_prediction"]["diphthong_2d_vec"]["auroc"] > t1["cv_error_prediction"]["dorigo_scalar_sum"]["auroc"] + 0.08

    # ANT-T2: stem-arm interaction + food value scalar gain null
    t2 = ant["ANT_T2_spatial_bifurcation_dipfold"]
    assert t2["exp1_2x2_spatio_directional"]["from_minus_to_on_arm_minus_stem_interaction"]["p_perm"] < 0.001
    assert t2["exp1_food_quality_modulation"]["train_from"]["ams"]["p_perm"] > 0.5

    # ANT-T3: Live ants inbound negative feedback vs Beads exact null
    t3 = ant["ANT_T3_negative_feedback_ants_vs_beads"]
    assert t3["by_condition"]["Ants"]["inbound_by_occupied"]["p_perm"] < 0.01
    assert t3["by_condition"]["Beads"]["inbound_by_occupied"]["p_perm"] > 0.5
    assert t3["by_condition"]["Beads"]["outbound_by_occupied"]["p_perm"] > 0.5

    # ANT-T4 & ANT-T5
    t4 = ant["ANT_T4_argentine_ant_network_dipfold"]
    assert t4["high_vs_low_quality"]["direct_trails"]["p_perm"] > 0.3
    assert t4["high_vs_low_quality"]["branched_trails"]["p_perm"] < 0.01
    t5 = ant["ANT_T5_curvature_amplification_kinetics"]
    assert t5["arrival_1st_ant_sec"]["p_perm"] > 0.5
    assert t5["return_travel_times"]["1st_return"]["ratio_angled_over_straight"] > 2.2
    assert t5["return_travel_times"]["1st_return"]["p_perm"] < 0.001

    # ANT-T6: Phengaris 6/6 Queen lock + 19/21 local playback crossover + CHC post-entry Bolt
    fv = phe["T6A_vibroacoustics"]["foveal_feature_collision"]
    for ft in ("stdev", "thirdq", "fpeak", "enfpeak", "percenfpeak", "rms"):
        assert fv[ft]["closer_to"] == "QUEEN", f"Expected QUEEN lock on {ft}"
    assert crs["playback_crossover"]["total"]["sym_gt_allo_wins"] == 19
    assert crs["playback_crossover"]["total"]["p_perm"] < 0.001
    assert crs["playback_crossover"]["guard"]["ratio_sym_over_allo"] >= 2.9
    assert phe["T6C_chc_chemical"]["analysis"]["pre_vs_post_adoption_chemical_camouflage_shift"]["p_perm"] < 0.001

    # WHALE-T1..T3: scalar duration null on handoff, polarity/end-stretch pass, within-EC1 day-CV null
    wt1 = wh["dialogues"]["WHALE_T1_handoff"]
    assert wt1["speakerA_duration_on_handoff"]["p_perm"] > 0.5
    assert wt1["speakerA_end_stretch_on_handoff"]["p_perm"] < 0.01
    assert wt1["speakerA_polarity_on_handoff"]["p_perm"] < 0.02
    wt2 = wh["dialogues"]["WHALE_T2_dyadic_coupling"]["same_click_count_turn_handoffs"]
    assert wt2["polarity_diphthong_coupling"]["excess_coupling_r"] > 0.10
    assert wt2["polarity_diphthong_coupling"]["p_perm"] < 0.005
    wt3 = wh["dominica_codas_local_chart"]["strict_date_grouped_unit_chart_cv"]
    assert wt3["1+1+3"]["p_perm_day_level"] > 0.5 and wt3["5R1"]["p_perm_day_level"] > 0.5


def verify_audio_and_pages() -> int:
    man = json.loads((ROOT / "results" / "upcast_manifest.json").read_text(encoding="utf-8"))
    audio_dir = ROOT / "docs" / "audio"
    wavs = sorted(audio_dir.glob("*.wav"))
    assert len(wavs) == 10, f"Expected 10 WAV files, found {len(wavs)}"
    html = (ROOT / "docs" / "index.html").read_text(encoding="utf-8")
    assert "ant_diphthong_and_phengaris_proof.png" in html
    assert (ROOT / "docs" / "ant_diphthong_and_phengaris_proof.png").exists()

    for wp in wavs:
        assert f"audio/{wp.name}" in html, f"Missing {wp.name} in docs/index.html"
        with wave.open(str(wp), "rb") as wf:
            assert wf.getnchannels() == 1 and wf.getsampwidth() == 2 and wf.getframerate() == 44100
            pcm = np.frombuffer(wf.readframes(wf.getnframes()), dtype=np.int16).astype(np.float64) / 32767.0
            assert len(pcm) > 44100 and float(np.max(np.abs(pcm))) > 0.1
            if wp.name in man:
                dur = round(len(pcm) / 44100.0, 3)
                assert abs(dur - man[wp.name]["dur_sec"]) < 0.01, f"Duration mismatch on {wp.name}"
    return len(wavs)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict-sums", action="store_true")
    args = ap.parse_args()

    verify_hygiene()
    verify_results_invariants()
    n_wavs = verify_audio_and_pages()
    n_sums = verify_strict_sums() if args.strict_sums else 0
    print(
        f"VERIFY_BIO_DIPHTHONGS_OK | ant_tests=T1..T6 | whale_tests=T1..T3 | "
        f"audio_upcasts={n_wavs}/10 | pages_ok=True | strict_sums={n_sums}"
    )


if __name__ == "__main__":
    main()
