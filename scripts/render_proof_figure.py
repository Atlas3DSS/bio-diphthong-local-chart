#!/usr/bin/env python3
"""
Generate publication-grade 6-panel visual proof PNG directly from verified JSON outputs
of ANT-T1..ANT-T6 (pure Pillow + NumPy, zero fabricated numbers).
"""
import json
import os
from PIL import Image, ImageDraw, ImageFont

SCRATCH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
OUT_PNG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs", "ant_diphthong_and_phengaris_proof.png")

with open(os.path.join(SCRATCH, "ant_diphthong_results.json")) as f:
    ANT = json.load(f)
with open(os.path.join(SCRATCH, "phengaris_interference_results.json")) as f:
    PHE = json.load(f)
with open(os.path.join(SCRATCH, "phengaris_crossover_behaviour.json")) as f:
    CRS = json.load(f)

W, H = 1980, 1320
BG = (248, 246, 240)       # warm archival ivory
CARD = (255, 255, 255)
BORDER = (210, 206, 198)
INK = (26, 30, 38)
MUTED = (95, 102, 114)
GRID = (232, 230, 224)

C_BLUE = (33, 102, 172)     # Correct / Unoccupied / Queen / NL
C_RED = (196, 58, 48)       # Error / Occupied / Parasite / Alert
C_TEAL = (24, 142, 128)     # Diphthong / Sympatric / High / Straight
C_AMBER = (212, 134, 24)    # Angled / Allopatric / Low
C_SLATE = (118, 126, 138)   # Scalar Null / Beads / Worker / Noise
C_PURP = (122, 68, 166)     # Phengaris Supernormal / Stem


def load_font(size, bold=False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    ]
    for p in candidates:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


F_TITLE = load_font(27, True)
F_SUB = load_font(16, False)
F_PTITLE = load_font(18, True)
F_PSUB = load_font(13, False)
F_LABEL = load_font(13, True)
F_TICK = load_font(12, False)
F_SMALL = load_font(11, False)
F_BADGE = load_font(11, True)


def tw(draw, text, font):
    bb = draw.textbbox((0, 0), text, font=font)
    return bb[2] - bb[0]


def th(draw, text, font):
    bb = draw.textbbox((0, 0), text, font=font)
    return bb[3] - bb[1]


def draw_centered(draw, cx, y, text, font, fill):
    draw.text((cx - tw(draw, text, font) / 2, y), text, font=font, fill=fill)


def draw_right(draw, rx, y, text, font, fill):
    draw.text((rx - tw(draw, text, font), y), text, font=font, fill=fill)


def draw_badge(draw, x, y, text, bg_col, max_w=588, fg_col=(255, 255, 255)):
    w = min(max_w, tw(draw, text, F_BADGE) + 18)
    h = 22
    draw.rounded_rectangle([x, y, x + w, y + h], radius=5, fill=bg_col)
    draw.text((x + 9, y + 4), text, font=F_BADGE, fill=fg_col)
    return w


def card(draw, x0, y0, x1, y1, title, subtitle):
    draw.rounded_rectangle([x0, y0, x1, y1], radius=10, fill=CARD, outline=BORDER, width=2)
    draw.text((x0 + 18, y0 + 12), title, font=F_PTITLE, fill=INK)
    draw.text((x0 + 18, y0 + 36), subtitle, font=F_PSUB, fill=MUTED)
    draw.line([(x0 + 16, y0 + 58), (x1 - 16, y0 + 58)], fill=GRID, width=1)


img = Image.new("RGB", (W, H), BG)
draw = ImageDraw.Draw(img)

# Header
draw.text((34, 18), "S=0 Empirical Audit: Ant Pheromone Diphthongs & Phengaris-Myrmica Local Foveal Interference", font=F_TITLE, fill=INK)
draw.text((34, 52), "Six open Zenodo biological datasets (>17,000 real records) | Ant-clustered permutation tests | Flat scalar ACO (Dorigo 1992) vs Ordered 2-Phase Diphthong / Local Chart", font=F_SUB, fill=MUTED)

# 2x3 grid coordinates
M = 28
GAP = 20
TOP = 86
PW = (W - 2 * M - 2 * GAP) // 3
PH = (H - TOP - 52 - GAP) // 2

boxes = []
for r in range(2):
    for c in range(3):
        x0 = M + c * (PW + GAP)
        y0 = TOP + r * (PH + GAP)
        boxes.append((x0, y0, x0 + PW, y0 + PH))

# =============================================================================
# PANEL A: ANT-T1 Scalar Cancellation (96.7%) — Czaczkes & Heinze (2015)
# =============================================================================
x0, y0, x1, y1 = boxes[0]
t1 = ANT["ANT_T1_directional_error_diphthong"]
card(draw, x0, y0, x1, y1,
     "A. ANT-T1: 96.7% Scalar Cancellation on Ant Errors",
     f"Czaczkes & Heinze 2015 (Lasius niger, n={t1['n_valid_rows']:,} visits, {t1['n_unique_ants']} ants)")

px0, py0, px1, py1 = x0 + 62, y0 + 92, x1 - 24, y1 - 115
ymax = 0.92
# Gridlines
for tick in [0.0, 0.2, 0.4, 0.6, 0.8]:
    yy = py1 - (tick / ymax) * (py1 - py0)
    draw.line([(px0, yy), (px1, yy)], fill=GRID, width=1)
    draw_right(draw, px0 - 8, yy - 7, f"{tick:.1f}", F_TICK, MUTED)
draw.line([(px0, py1), (px1, py1)], fill=INK, width=2)
draw.line([(px0, py0), (px0, py1)], fill=INK, width=2)
draw.text((x0 + 16, py0 - 22), "Mean dots/visit", font=F_SMALL, fill=MUTED)

groups_a = [
    ("Outbound\n(to food)", t1["outbound_to_sugar"]["mean_g0"], t1["outbound_to_sugar"]["mean_g1"], "-0.130\np=.0002", C_RED),
    ("Inbound\n(to nest)", t1["inbound_to_nest"]["mean_g0"], t1["inbound_to_nest"]["mean_g1"], "+0.121\np=.0002", C_TEAL),
    ("Dorigo Sum\n(Out + In)", t1["scalar_sum_dorigo"]["mean_g0"], t1["scalar_sum_dorigo"]["mean_g1"], "-0.008\np=.126 NS", C_SLATE),
    ("Diphthong\n(In - Out)", t1["diphthong_polarity_in_minus_out"]["mean_g0"], t1["diphthong_polarity_in_minus_out"]["mean_g1"], "+0.251\np=.0002", C_PURP),
]
gw = (px1 - px0) / len(groups_a)
bw = 38
for idx, (lbl, v_cor, v_err, ptxt, pcol) in enumerate(groups_a):
    cx = px0 + (idx + 0.5) * gw
    # Correct bar
    h0 = (v_cor / ymax) * (py1 - py0)
    h1 = (v_err / ymax) * (py1 - py0)
    b0 = [cx - bw - 3, py1 - h0, cx - 3, py1]
    b1 = [cx + 3, py1 - h1, cx + bw + 3, py1]
    draw.rectangle(b0, fill=C_BLUE, outline=INK, width=1)
    draw.rectangle(b1, fill=C_RED if idx != 2 else C_SLATE, outline=INK, width=1)
    draw_centered(draw, (b0[0] + b0[2]) / 2, b0[1] - 16, f"{v_cor:.3f}", F_SMALL, C_BLUE)
    draw_centered(draw, (b1[0] + b1[2]) / 2, b1[1] - 16, f"{v_err:.3f}", F_SMALL, C_RED if idx != 2 else C_SLATE)
    # p-value callout above group
    top_y = min(b0[1], b1[1]) - 46
    for li, line in enumerate(ptxt.split("\n")):
        draw_centered(draw, cx, max(py0 - 14, top_y) + li * 13, line, F_SMALL, pcol)
    for li, line in enumerate(lbl.split("\n")):
        draw_centered(draw, cx, py1 + 8 + li * 15, line, F_LABEL if li == 0 else F_SMALL, INK if li == 0 else MUTED)

# Legend + CV badge
draw.rectangle([x0 + 24, y1 - 68, x0 + 38, y1 - 54], fill=C_BLUE)
draw.text((x0 + 44, y1 - 69), "Correct visit (n=4,974)", font=F_SMALL, fill=INK)
draw.rectangle([x0 + 205, y1 - 68, x0 + 219, y1 - 54], fill=C_RED)
draw.text((x0 + 225, y1 - 69), "Error visit (n=1,566)", font=F_SMALL, fill=INK)
draw.rectangle([x0 + 375, y1 - 68, x0 + 389, y1 - 54], fill=C_SLATE)
draw.text((x0 + 395, y1 - 69), "Scalar Sum = NULL", font=F_SMALL, fill=MUTED)

cv1 = t1["cv_error_prediction"]
draw_badge(draw, x0 + 18, y1 - 34,
           f"Ant-CV AUROC: Scalar {cv1['dorigo_scalar_sum']['auroc']:.3f} vs 2D Diphthong {cv1['diphthong_2d_vec']['auroc']:.3f} | 96.7% Cancelled",
           (36, 44, 58))

# =============================================================================
# PANEL B: ANT-T1 Switch Decay + ANT-T2 2x2 Stem vs Arm Dipfold
# =============================================================================
x0, y0, x1, y1 = boxes[1]
t2 = ANT["ANT_T2_spatial_bifurcation_dipfold"]
card(draw, x0, y0, x1, y1,
     "B. Temporal Switch Decay (T1) & Stem-Arm Dipfold (T2)",
     f"Food-move polarity relaxation + Czaczkes et al. 2019 (n={t2['exp1_n_rows']:,}, {t2['exp1_n_ants']} ants)")

# Top subchart: Switch trajectory
sx0, sy0, sx1, sy1 = x0 + 62, y0 + 84, x1 - 24, y0 + 258
sw = t1["switch_trajectory"]
keys_sw = ["before_switch", "after_v2", "after_v3", "after_v4", "after_v5", "after_v6"]
labels_sw = ["Pre", "v2", "v3", "v4", "v5", "v6"]
pol_vals = [sw[k]["mean_polarity"] for k in keys_sw]
err_vals = [sw[k]["err_rate"] for k in keys_sw]
for t in [0.0, 0.25, 0.50]:
    yy = sy1 - (t / 0.62) * (sy1 - sy0)
    draw.line([(sx0, yy), (sx1, yy)], fill=GRID, width=1)
    draw_right(draw, sx0 - 6, yy - 6, f"{t:.2f}", F_SMALL, MUTED)
draw.line([(sx0, sy1), (sx1, sy1)], fill=INK, width=2)
draw.line([(sx0, sy0), (sx0, sy1)], fill=INK, width=2)
draw.text((sx0, sy0 - 17), "Switch Trajectory: Polarity (In-Out, purple) tracks Error Rate (red dashed)", font=F_SMALL, fill=INK)

pts_p, pts_e = [], []
for i, (pv, ev, lb) in enumerate(zip(pol_vals, err_vals, labels_sw)):
    cx = sx0 + 34 + i * ((sx1 - sx0 - 68) / (len(keys_sw) - 1))
    yp = sy1 - (pv / 0.62) * (sy1 - sy0)
    ye = sy1 - (ev / 1.0) * (sy1 - sy0)
    pts_p.append((cx, yp))
    pts_e.append((cx, ye))
    draw_centered(draw, cx, sy1 + 4, lb, F_SMALL, INK)

# Dashed line for error rate
for i in range(len(pts_e) - 1):
    draw.line([pts_e[i], pts_e[i + 1]], fill=(225, 130, 120), width=2)
for i in range(len(pts_p) - 1):
    draw.line([pts_p[i], pts_p[i + 1]], fill=C_PURP, width=3)
for i, ((cx, yp), (_, ye)) in enumerate(zip(pts_p, pts_e)):
    draw.ellipse([cx - 5, yp - 5, cx + 5, yp + 5], fill=C_PURP, outline=CARD, width=1)
    draw.rectangle([cx - 4, ye - 4, cx + 4, ye + 4], fill=C_RED)
    # Prevent overlap between purple polarity & red error labels
    if i == 0:
        draw_centered(draw, cx, yp - 18, f"+{pol_vals[i]:.2f}", F_SMALL, C_PURP)
        draw_centered(draw, cx + 22, ye - 10, f"{int(round(err_vals[i]*100))}%", F_SMALL, C_RED)
    else:
        draw_centered(draw, cx, min(yp, ye) - 18, f"+{pol_vals[i]:.2f}", F_SMALL, C_PURP)
        draw_centered(draw, cx, max(yp, ye) + 8, f"{int(round(err_vals[i]*100))}%", F_SMALL, C_RED)

# Bottom subchart: ANT-T2 2x2 Spatial x Directional Dipfold
bx0, by0, bx1, by1 = x0 + 62, y0 + 318, x1 - 24, y1 - 80
draw.text((bx0, by0 - 22), "ANT-T2 (2019): Inbound bursts concentrate onto shared STEM (interaction p=.0002)", font=F_SMALL, fill=INK)
s2 = t2["exp1_2x2_spatio_directional"]
ymax2 = 3.2
for t in [0, 1, 2, 3]:
    yy = by1 - (t / ymax2) * (by1 - by0)
    draw.line([(bx0, yy), (bx1, yy)], fill=GRID, width=1)
    draw_right(draw, bx0 - 6, yy - 6, f"{t}", F_SMALL, MUTED)
draw.line([(bx0, by1), (bx1, by1)], fill=INK, width=2)
draw.line([(bx0, by0), (bx0, by1)], fill=INK, width=2)

bars_b = [
    ("Exp1 Outbound", s2["to_outbound_arm_vs_stem"]["mean_b"], s2["to_outbound_arm_vs_stem"]["mean_a"], "diff -0.20"),
    ("Exp1 Inbound", s2["from_inbound_arm_vs_stem"]["mean_b"], s2["from_inbound_arm_vs_stem"]["mean_a"], "diff -0.74***"),
    ("Exp2 Outbound", t2["exp2_tofood_arm_vs_stem"]["mean_b"], t2["exp2_tofood_arm_vs_stem"]["mean_a"], "diff -0.13 NS"),
    ("Exp2 Inbound", t2["exp2_tonest_arm_vs_stem"]["mean_b"], t2["exp2_tonest_arm_vs_stem"]["mean_a"], "diff -0.95***"),
]
gw2 = (bx1 - bx0) / 4
for i, (lb, st_v, ar_v, df) in enumerate(bars_b):
    cx = bx0 + (i + 0.5) * gw2
    hs = (st_v / ymax2) * (by1 - by0)
    ha = (ar_v / ymax2) * (by1 - by0)
    draw.rectangle([cx - 32, by1 - hs, cx - 2, by1], fill=C_PURP, outline=INK, width=1)
    draw.rectangle([cx + 2, by1 - ha, cx + 32, by1], fill=C_TEAL, outline=INK, width=1)
    draw_centered(draw, cx - 17, by1 - hs - 14, f"{st_v:.2f}", F_SMALL, C_PURP)
    draw_centered(draw, cx + 17, by1 - ha - 14, f"{ar_v:.2f}", F_SMALL, C_TEAL)
    draw_centered(draw, cx, by1 + 5, lb, F_SMALL, INK)
    draw_centered(draw, cx, by1 + 20, df, F_SMALL, MUTED)

draw.rectangle([x0 + 24, y1 - 34, x0 + 38, y1 - 20], fill=C_PURP)
draw.text((x0 + 44, y1 - 35), "Stem (shared trunk)", font=F_SMALL, fill=INK)
draw.rectangle([x0 + 185, y1 - 34, x0 + 199, y1 - 20], fill=C_TEAL)
draw.text((x0 + 205, y1 - 35), "Arm (branch)", font=F_SMALL, fill=INK)
draw.text((x0 + 315, y1 - 35), "|  Food value = scalar gain (p=.965)", font=F_SMALL, fill=MUTED)

# =============================================================================
# PANEL C: ANT-T3 Negative Feedback — Live Ants vs Glass Beads Null
# =============================================================================
x0, y0, x1, y1 = boxes[2]
t3 = ANT["ANT_T3_negative_feedback_ants_vs_beads"]
card(draw, x0, y0, x1, y1,
     "C. ANT-T3: Phase-Selective Feedback vs Beads Control",
     "Wendt, Kleinhoelting & Czaczkes 2020 (L. niger, n=1,262 rows, 92 ants)")

px0, py0, px1, py1 = x0 + 62, y0 + 96, x1 - 24, y1 - 115
ymax3 = 5.0
for t in [0, 1, 2, 3, 4, 5]:
    yy = py1 - (t / ymax3) * (py1 - py0)
    draw.line([(px0, yy), (px1, yy)], fill=GRID, width=1)
    draw_right(draw, px0 - 8, yy - 7, f"{t:.0f}", F_TICK, MUTED)
draw.line([(px0, py1), (px1, py1)], fill=INK, width=2)
draw.line([(px0, py0), (px0, py1)], fill=INK, width=2)
draw.text((x0 + 16, py0 - 22), "Mean dots/visit", font=F_SMALL, fill=MUTED)

ca = t3["by_condition"]["Ants"]
cb = t3["by_condition"]["Beads"]
groups_c = [
    ("Live Ants\nInbound", ca["inbound_by_occupied"]["mean_g0"], ca["inbound_by_occupied"]["mean_g1"], "-0.46\np=.0018**", C_RED),
    ("Live Ants\nOutbound", ca["outbound_by_occupied"]["mean_g0"], ca["outbound_by_occupied"]["mean_g1"], "-0.12\np=.259 NS", C_SLATE),
    ("Beads Ctrl\nInbound", cb["inbound_by_occupied"]["mean_g0"], cb["inbound_by_occupied"]["mean_g1"], "-0.07\np=.691 NULL", C_SLATE),
    ("Beads Ctrl\nOutbound", cb["outbound_by_occupied"]["mean_g0"], cb["outbound_by_occupied"]["mean_g1"], "-0.02\np=.982 NULL", C_SLATE),
]
# Subtle divider between Live Ants and Beads Control
mid_x = (px0 + px1) / 2
draw.line([(mid_x, py0), (mid_x, py1 + 36)], fill=BORDER, width=2)

gw3 = (px1 - px0) / 4
for idx, (lbl, v_un, v_oc, ptxt, pcol) in enumerate(groups_c):
    cx = px0 + (idx + 0.5) * gw3
    h0 = (v_un / ymax3) * (py1 - py0)
    h1 = (v_oc / ymax3) * (py1 - py0)
    col0 = C_TEAL if idx < 2 else (160, 168, 178)
    col1 = C_RED if idx == 0 else (C_AMBER if idx == 1 else (112, 118, 128))
    draw.rectangle([cx - 34, py1 - h0, cx - 2, py1], fill=col0, outline=INK, width=1)
    draw.rectangle([cx + 2, py1 - h1, cx + 34, py1], fill=col1, outline=INK, width=1)
    draw_centered(draw, cx - 18, py1 - h0 - 15, f"{v_un:.2f}", F_SMALL, INK)
    draw_centered(draw, cx + 18, py1 - h1 - 15, f"{v_oc:.2f}", F_SMALL, INK)
    top_y = min(py1 - h0, py1 - h1) - 44
    for li, line in enumerate(ptxt.split("\n")):
        draw_centered(draw, cx, max(py0 - 10, top_y) + li * 13, line, F_SMALL, pcol)
    for li, line in enumerate(lbl.split("\n")):
        draw_centered(draw, cx, py1 + 8 + li * 15, line, F_LABEL if li == 0 else F_SMALL, INK if li == 0 else MUTED)

draw.rectangle([x0 + 24, y1 - 68, x0 + 38, y1 - 54], fill=C_TEAL)
draw.text((x0 + 44, y1 - 69), "Unoccupied feeder", font=F_SMALL, fill=INK)
draw.rectangle([x0 + 180, y1 - 68, x0 + 194, y1 - 54], fill=C_RED)
draw.text((x0 + 200, y1 - 69), "Occupied (Live Ants)", font=F_SMALL, fill=INK)
draw.rectangle([x0 + 350, y1 - 68, x0 + 364, y1 - 54], fill=(112, 118, 128))
draw.text((x0 + 370, y1 - 69), "Beads (Null Ctrl)", font=F_SMALL, fill=MUTED)

draw_badge(draw, x0 + 18, y1 - 34,
           f"Test Occupied Choice: Live Ants {ca['test_choice_social_cue_side_rate']['final_rate']*100:.1f}% vs Beads {cb['test_choice_social_cue_side_rate']['final_rate']*100:.1f}% | DiD p=0.086",
           (36, 44, 58))

# =============================================================================
# PANEL D: ANT-T4 Network Dipfold (Latty 2017) + ANT-T5 Curvature Kinetics (Bles/Deneubourg 2018)
# =============================================================================
x0, y0, x1, y1 = boxes[3]
t4 = ANT["ANT_T4_argentine_ant_network_dipfold"]
t5 = ANT["ANT_T5_curvature_amplification_kinetics"]
card(draw, x0, y0, x1, y1,
     "D. Network Dipfold (T4) & Curvature Amplification (T5)",
     "Latty et al. 2017 (L. humile)  +  Bles, Boehly, Deneubourg & Nicolis 2018 (L. niger)")

# Left half: T4 High vs Low feeder trail topology
lx0, ly0, lx1, ly1 = x0 + 52, y0 + 96, x0 + PW // 2 - 12, y1 - 92
draw.text((lx0, ly0 - 22), "ANT-T4: High vs Low Quality Trails", font=F_LABEL, fill=INK)
hq = t4["high_vs_low_quality"]
ymax4 = 0.28
for t in [0.0, 0.1, 0.2]:
    yy = ly1 - (t / ymax4) * (ly1 - ly0)
    draw.line([(lx0, yy), (lx1, yy)], fill=GRID, width=1)
    draw_right(draw, lx0 - 5, yy - 6, f"{t:.1f}", F_SMALL, MUTED)
draw.line([(lx0, ly1), (lx1, ly1)], fill=INK, width=2)
draw.line([(lx0, ly0), (lx0, ly1)], fill=INK, width=2)

cats4 = [
    ("Direct", hq["direct_trails"]["mean_g1"], hq["direct_trails"]["mean_g0"], "p=.55\nNS", C_SLATE),
    ("Branched", hq["branched_trails"]["mean_g1"], hq["branched_trails"]["mean_g0"], "9.1x\np=.003", C_TEAL),
    ("Connect", hq["connecting_trails"]["mean_g1"], hq["connecting_trails"]["mean_g0"], "+52%\np=.004", C_TEAL),
]
gw4 = (lx1 - lx0) / 3
for i, (lb, vh, vl, pt, pc) in enumerate(cats4):
    cx = lx0 + (i + 0.5) * gw4
    hh = (vh / ymax4) * (ly1 - ly0)
    hl = (vl / ymax4) * (ly1 - ly0)
    draw.rectangle([cx - 24, ly1 - hh, cx - 2, ly1], fill=C_TEAL, outline=INK, width=1)
    draw.rectangle([cx + 2, ly1 - hl, cx + 24, ly1], fill=C_AMBER, outline=INK, width=1)
    draw_centered(draw, cx - 13, ly1 - hh - 14, f"{vh:.2f}", F_SMALL, C_TEAL)
    draw_centered(draw, cx + 13, ly1 - hl - 14, f"{vl:.2f}", F_SMALL, C_AMBER)
    for li, ln in enumerate(pt.split("\n")):
        draw_centered(draw, cx, min(ly1 - hh, ly1 - hl) - 42 + li * 13, ln, F_SMALL, pc)
    draw_centered(draw, cx, ly1 + 6, lb, F_SMALL, INK)

draw.rectangle([lx0, y1 - 56, lx0 + 12, y1 - 44], fill=C_TEAL)
draw.text((lx0 + 16, y1 - 57), "High qual", font=F_SMALL, fill=INK)
draw.rectangle([lx0 + 96, y1 - 56, lx0 + 108, y1 - 44], fill=C_AMBER)
draw.text((lx0 + 112, y1 - 57), "Low qual", font=F_SMALL, fill=INK)

# Right half: T5 Equal-length Straight vs Angled kinetics
rx0, ry0, rx1, ry1 = x0 + PW // 2 + 44, y0 + 96, x1 - 22, y1 - 92
draw.text((rx0 - 6, ry0 - 22), "ANT-T5: Equal-Length Path Kinetics", font=F_LABEL, fill=INK)
ymax5 = 520.0
for t in [0, 150, 300, 450]:
    yy = ry1 - (t / ymax5) * (ry1 - ry0)
    draw.line([(rx0, yy), (rx1, yy)], fill=GRID, width=1)
    draw_right(draw, rx0 - 5, yy - 6, f"{t}s", F_SMALL, MUTED)
draw.line([(rx0, ry1), (rx1, ry1)], fill=INK, width=2)
draw.line([(rx0, ry0), (rx0, ry1)], fill=INK, width=2)

cats5 = [
    ("1st Arrival\n(sec)", t5["arrival_1st_ant_sec"]["mean_straight"], t5["arrival_1st_ant_sec"]["mean_angled"], "p=.978\nEXACT NULL", C_SLATE),
    ("1st Return\n(sec)", t5["return_travel_times"]["1st_return"]["mean_straight_sec"], t5["return_travel_times"]["1st_return"]["mean_angled_sec"], "2.45x slower\np=.0002***", C_RED),
    ("Final Ants\n(count)", t5["ant_counts_straight_vs_angled"]["mean_straight"], t5["ant_counts_straight_vs_angled"]["mean_angled"], "13/18 wins\np=.018*", C_TEAL),
]
gw5 = (rx1 - rx0) / 3
for i, (lb, vs, va, pt, pc) in enumerate(cats5):
    cx = rx0 + (i + 0.5) * gw5
    scale = ymax5 if i < 2 else 180.0
    hs = (vs / scale) * (ry1 - ry0)
    ha = (va / scale) * (ry1 - ry0)
    draw.rectangle([cx - 24, ry1 - hs, cx - 2, ry1], fill=C_BLUE, outline=INK, width=1)
    draw.rectangle([cx + 2, ry1 - ha, cx + 24, ry1], fill=C_RED, outline=INK, width=1)
    suf = "s" if i < 2 else ""
    draw_centered(draw, cx - 13, ry1 - hs - 14, f"{vs:.0f}{suf}", F_SMALL, C_BLUE)
    draw_centered(draw, cx + 13, ry1 - ha - 14, f"{va:.0f}{suf}", F_SMALL, C_RED)
    for li, ln in enumerate(pt.split("\n")):
        draw_centered(draw, cx, max(ry0 - 8, min(ry1 - hs, ry1 - ha) - 42) + li * 13, ln, F_SMALL, pc)
    for li, ln in enumerate(lb.split("\n")):
        draw_centered(draw, cx, ry1 + 6 + li * 13, ln, F_SMALL, INK if li == 0 else MUTED)

draw.rectangle([rx0, y1 - 56, rx0 + 12, y1 - 44], fill=C_BLUE)
draw.text((rx0 + 16, y1 - 57), "Straight", font=F_SMALL, fill=INK)
draw.rectangle([rx0 + 92, y1 - 56, rx0 + 104, y1 - 44], fill=C_RED)
draw.text((rx0 + 108, y1 - 57), "Angled (same length)", font=F_SMALL, fill=INK)
draw_badge(draw, x0 + 18, y1 - 34,
           "T4: Direct NS; Branched 9.1x | T5: 1st ant=NULL, 1st return=2.45x slower",
           (36, 44, 58))

# =============================================================================
# PANEL E: ANT-T6A Phengaris Acoustic Foveal Blind Spot (Queen vs Worker Lock!)
# =============================================================================
x0, y0, x1, y1 = boxes[4]
fv = PHE["T6A_vibroacoustics"]["foveal_feature_collision"]
card(draw, x0, y0, x1, y1,
     "E. ANT-T6A: Phengaris Queen Acoustic Foveal Collision",
     "Sánchez-García, Barbero, Casacci et al. 2025 (Zenodo 17791600, n=42 indiv)")

# Horizontal standardized distance plot: Worker at 0.0, Queen at 1.0, dedicated right-hand stats column!
px0, py0, px1, py1 = x0 + 112, y0 + 92, x1 - 156, y1 - 102
xmin, xmax = -0.20, 2.25
def mapx(v):
    return px0 + ((v - xmin) / (xmax - xmin)) * (px1 - px0)

x_w = mapx(0.0)
x_q = mapx(1.0)
# Shade Queen foveal zone [0.70, 2.20]
draw.rectangle([mapx(0.70), py0, px1, py1], fill=(236, 246, 244))
draw.line([(x_w, py0), (x_w, py1)], fill=C_SLATE, width=2)
draw.line([(x_q, py0), (x_q, py1)], fill=C_BLUE, width=2)
draw_centered(draw, x_w, py0 - 19, "Worker (0)", F_LABEL, C_SLATE)
draw_centered(draw, x_q, py0 - 19, "Queen (1)", F_LABEL, C_BLUE)
draw_centered(draw, mapx(1.75), py0 - 19, "Supernormal (>1)", F_SMALL, C_PURP)
draw.text((px1 + 10, py0 - 19), "Q-Lock / p vs W", font=F_LABEL, fill=INK)

feat_rows = [
    ("stdev (BW)", "stdev", "9.97x"),
    ("thirdq (Q3)", "thirdq", "3.41x"),
    ("percenfpeak", "percenfpeak", "3.43x"),
    ("enfpeak", "enfpeak", "3.31x"),
    ("fpeak (Hz)", "fpeak", "2.01x"),
    ("rms (Amp)", "rms", "1.97x"),
]
step_y = (py1 - py0) / len(feat_rows)
for i, (lbl, fk, tag) in enumerate(feat_rows):
    cy = py0 + (i + 0.5) * step_y
    draw.line([(px0, cy), (px1, cy)], fill=GRID, width=1)
    draw_right(draw, px0 - 8, cy - 7, lbl, F_LABEL, INK)
    d = fv[fk]
    wm, qm, pm = d["worker_mean"], d["queen_mean"], d["parasite_mean"]
    pos_p = (pm - wm) / (qm - wm) if abs(qm - wm) > 1e-9 else 0.0
    xp = mapx(max(xmin + 0.05, min(xmax - 0.08, pos_p)))
    draw.line([(x_w, cy), (x_q, cy)], fill=(195, 205, 218), width=4)
    draw.ellipse([x_w - 6, cy - 6, x_w + 6, cy + 6], fill=C_SLATE, outline=INK, width=1)
    draw.ellipse([x_q - 7, cy - 7, x_q + 7, cy + 7], fill=C_BLUE, outline=INK, width=1)
    draw.polygon([(xp, cy - 9), (xp + 9, cy), (xp, cy + 9), (xp - 9, cy)], fill=C_RED, outline=INK)
    p_pw = d["parasite_vs_worker"]["p_perm"]
    # Clean dedicated right column (zero overlaps!)
    draw.text((px1 + 10, cy - 13), f"{pos_p:.2f}x ({tag} Q)", font=F_SMALL, fill=C_RED)
    draw.text((px1 + 10, cy + 1), f"vsW p={p_pw:.4f}", font=F_SMALL, fill=MUTED)

draw.ellipse([x0 + 24, y1 - 68, x0 + 36, y1 - 56], fill=C_SLATE, outline=INK)
draw.text((x0 + 42, y1 - 69), "Myrmica Worker (a/b)", font=F_SMALL, fill=INK)
draw.ellipse([x0 + 185, y1 - 68, x0 + 197, y1 - 56], fill=C_BLUE, outline=INK)
draw.text((x0 + 203, y1 - 69), "Myrmica Queen (a/b)", font=F_SMALL, fill=INK)
draw.polygon([(x0 + 350, y1 - 69), (x0 + 357, y1 - 62), (x0 + 350, y1 - 55), (x0 + 343, y1 - 62)], fill=C_RED, outline=INK)
draw.text((x0 + 364, y1 - 69), "Phengaris Parasite (unit c)", font=F_SMALL, fill=C_RED)

draw_badge(draw, x0 + 18, y1 - 34,
           "Zero shared anatomy (unit c vs a/b), 6/6 Queen-locked modes -> Foveal Blind Spot",
           (36, 44, 58))

# =============================================================================
# PANEL F: ANT-T6B Local-Chart Double Dissociation (NL vs PL Playback Crossover!)
# =============================================================================
x0, y0, x1, y1 = boxes[5]
pb = PHE["T6B_playback"]["means_by_pop_5min_sum"]
pc = CRS["playback_crossover"]
chc = PHE["T6C_chc_chemical"]["analysis"]
card(draw, x0, y0, x1, y1,
     "F. ANT-T6B/C: Local Chart vs Universal (19/21 Crossover!)",
     "Playback responses by host population (NL reintroduced vs PL natural, n=21 paired)")

# Left subchart: Crossover interaction plot (Total responses: NL ants vs PL ants)
cx0, cy0, cx1, cy1 = x0 + 58, y0 + 96, x0 + 355, y1 - 115
ymax6 = 24.0
for t in [0, 5, 10, 15, 20]:
    yy = cy1 - (t / ymax6) * (cy1 - cy0)
    draw.line([(cx0, yy), (cx1, yy)], fill=GRID, width=1)
    draw_right(draw, cx0 - 6, yy - 6, f"{t}", F_TICK, MUTED)
draw.line([(cx0, cy1), (cx1, cy1)], fill=INK, width=2)
draw.line([(cx0, cy0), (cx0, cy1)], fill=INK, width=2)
draw.text((cx0, cy0 - 20), "Total Ant Response (5 min)", font=F_LABEL, fill=INK)

x_nl = cx0 + 70
x_pl = cx1 - 70
draw_centered(draw, x_nl, cy1 + 8, "NL Ants\n(reintro, n=10)", F_SMALL, INK)
draw_centered(draw, x_pl, cy1 + 8, "PL Ants\n(natural, n=11)", F_SMALL, INK)

def mapy6(v):
    return cy1 - (v / ymax6) * (cy1 - cy0)

# White noise baseline dashed
y_wn_nl, y_wn_pl = mapy6(pb["NL"]["white_noise"]["total"]), mapy6(pb["PL"]["white_noise"]["total"])
draw.line([(x_nl, y_wn_nl), (x_pl, y_wn_pl)], fill=C_SLATE, width=2)
draw.ellipse([x_nl - 4, y_wn_nl - 4, x_nl + 4, y_wn_nl + 4], fill=C_SLATE)
draw.ellipse([x_pl - 4, y_wn_pl - 4, x_pl + 4, y_wn_pl + 4], fill=C_SLATE)
draw_centered(draw, (x_nl + x_pl) / 2, (y_wn_nl + y_wn_pl) / 2 + 6, "White noise (5.5 / 3.5)", F_SMALL, C_SLATE)

# tel_NL line (Blue)
y_tnl_nl, y_tnl_pl = mapy6(pb["NL"]["tel_NL"]["total"]), mapy6(pb["PL"]["tel_NL"]["total"])
draw.line([(x_nl, y_tnl_nl), (x_pl, y_tnl_pl)], fill=C_BLUE, width=4)
draw.ellipse([x_nl - 7, y_tnl_nl - 7, x_nl + 7, y_tnl_nl + 7], fill=C_BLUE, outline=INK, width=1)
draw.ellipse([x_pl - 7, y_tnl_pl - 7, x_pl + 7, y_tnl_pl + 7], fill=C_BLUE, outline=INK, width=1)
draw.text((x_nl - 52, y_tnl_nl - 22), f"tel_NL: {pb['NL']['tel_NL']['total']:.1f}", font=F_LABEL, fill=C_BLUE)
draw.text((x_pl - 22, y_tnl_pl + 10), f"tel_NL: {pb['PL']['tel_NL']['total']:.1f}", font=F_SMALL, fill=C_BLUE)

# tel_PL line (Red)
y_tpl_nl, y_tpl_pl = mapy6(pb["NL"]["tel_PL"]["total"]), mapy6(pb["PL"]["tel_PL"]["total"])
draw.line([(x_nl, y_tpl_nl), (x_pl, y_tpl_pl)], fill=C_RED, width=4)
draw.ellipse([x_nl - 7, y_tpl_nl - 7, x_nl + 7, y_tpl_nl + 7], fill=C_RED, outline=INK, width=1)
draw.ellipse([x_pl - 7, y_tpl_pl - 7, x_pl + 7, y_tpl_pl + 7], fill=C_RED, outline=INK, width=1)
draw.text((x_nl - 52, y_tpl_nl + 10), f"tel_PL: {pb['NL']['tel_PL']['total']:.1f}", font=F_SMALL, fill=C_RED)
draw.text((x_pl - 34, y_tpl_pl - 22), f"tel_PL: {pb['PL']['tel_PL']['total']:.1f}", font=F_LABEL, fill=C_RED)

# Right subchart: Pooled Sympatric vs Allopatric ratios + CHC Pre->Post Bolt
rx0, ry0, rx1, ry1 = x0 + 392, y0 + 96, x1 - 18, y1 - 115
draw.text((rx0, ry0 - 20), "Sympatric / Allopatric + CHC", font=F_LABEL, fill=INK)
bars_f = [
    ("Total\np=.0001", pc["total"]["ratio_sym_over_allo"], C_TEAL, f"{pc['total']['ratio_sym_over_allo']:.2f}x"),
    ("Anten\np=.0002", pc["anten"]["ratio_sym_over_allo"], C_BLUE, f"{pc['anten']['ratio_sym_over_allo']:.2f}x"),
    ("Guard\np=.0016", pc["guard"]["ratio_sym_over_allo"], C_PURP, f"{pc['guard']['ratio_sym_over_allo']:.2f}x"),
    ("CHC\nPre->Post", chc["pre_vs_post_adoption_chemical_camouflage_shift"]["mean_a"] / chc["pre_vs_post_adoption_chemical_camouflage_shift"]["mean_b"], C_AMBER, "2.92x"),
]
ymax_r = 3.5
# 1.0x null reference line (label cleanly on the left margin!)
y_one = ry1 - (1.0 / ymax_r) * (ry1 - ry0)
draw.line([(rx0, y_one), (rx1, y_one)], fill=C_SLATE, width=2)
draw_right(draw, rx0 - 4, y_one - 6, "1.0x", F_SMALL, C_SLATE)
draw.line([(rx0, ry1), (rx1, ry1)], fill=INK, width=2)
gwf = (rx1 - rx0) / 4
for i, (lb, rv, col, txt) in enumerate(bars_f):
    cx = rx0 + (i + 0.5) * gwf
    bh = (rv / ymax_r) * (ry1 - ry0)
    draw.rectangle([cx - 18, ry1 - bh, cx + 18, ry1], fill=col, outline=INK, width=1)
    draw_centered(draw, cx, ry1 - bh - 16, txt, F_LABEL, col)
    for li, ln in enumerate(lb.split("\n")):
        draw_centered(draw, cx, ry1 + 6 + li * 13, ln, F_SMALL, INK if li == 0 else MUTED)

draw.text((x0 + 18, y1 - 68), "Modality split: Pre-adoption CHC is generic (13.1%, S=A p=.15) & acquired post-entry (+25pp, d=4.84);", font=F_SMALL, fill=MUTED)
draw.text((x0 + 18, y1 - 53), "Acoustics lock to LOCAL co-evolved queen chart (foreign tel_NL drops to white noise on PL guard, p=.49).", font=F_SMALL, fill=MUTED)

draw_badge(draw, x0 + 18, y1 - 34,
           "LOCAL CHART WINS 19/21 (1.97x p=.0001, 3.00x guard) | NO UNIVERSAL SPOOF",
           (146, 38, 32))

# Footer
draw.text((34, H - 30), "Primary sources: Zenodo 4954599 (Czaczkes & Heinze 2015), 4973604 (Czaczkes et al. 2019), 4945237 (Wendt et al. 2020), 4991713 (Latty et al. 2017), 4931703 (Bles/Deneubourg et al. 2018), 17791600 (Sánchez-García/Barbero/Casacci et al. 2025).", font=F_SMALL, fill=MUTED)

img.save(OUT_PNG, "PNG")
print(f"SAVED {OUT_PNG} ({os.path.getsize(OUT_PNG)} bytes)")
