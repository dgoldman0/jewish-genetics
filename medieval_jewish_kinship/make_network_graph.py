#!/usr/bin/env python3
"""
Generate Figure 4: Data-driven force-directed genetic relationship network
across 1190 CE Norwich, 1348 CE Tàrrega, and 14th-century Erfurt.

Outputs:
  - figures/fig4_kinship_network_graph.png
  - figures/fig4_kinship_network_graph.pdf
  - figures/fig4_kinship_network_interactive.html
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import networkx as nx
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def sid(x: str) -> str:
    return x.split(".")[0]


def quad_bezier_mid(p1, p2, rad: float, t: float = 0.5) -> np.ndarray:
    p1 = np.asarray(p1, dtype=float)
    p2 = np.asarray(p2, dtype=float)
    d = p2 - p1
    ctrl = 0.5 * (p1 + p2) + rad * np.array([d[1], -d[0]])
    return (1.0 - t) ** 2 * p1 + 2.0 * (1.0 - t) * t * ctrl + t ** 2 * p2


def box_overlap_area(b1, b2) -> float:
    ix = max(0.0, min(b1[2], b2[2]) - max(b1[0], b2[0]))
    iy = max(0.0, min(b1[3], b2[3]) - max(b1[1], b2[1]))
    return ix * iy


def circle_box_clearance(cx: float, cy: float, r: float, box) -> float:
    qx = max(box[0], min(cx, box[2]))
    qy = max(box[1], min(cy, box[3]))
    return math.hypot(cx - qx, cy - qy) - r


def main() -> None:
    # 1. Load verified pairwise IBD sharing (Study 5 3-site + Stage 3a uHMM)
    a3 = pd.read_csv(
        REPO / "tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/outputs/ancibd_3site_pair_summary.tsv",
        sep="\t",
    )
    u3 = pd.read_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t")

    dups = {"SB606.SG", "SB671.SG", "I14852.AG"}
    a3 = a3[(~a3["iid1"].isin(dups)) & (~a3["iid2"].isin(dups))].copy()

    uhmm_map = {}
    for _, r in u3.iterrows():
        if r["iid1"] in dups or r["iid2"] in dups:
            continue
        uhmm_map[frozenset((sid(r["iid1"]), sid(r["iid2"])))] = float(r["uhmm_sum8"])

    tar_west = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
    tar_ibe = {"ROQ2", "ROQ3", "ROQ12", "ROQ13"}
    norw_set = {"SB605", "SB676", "SB696"}

    node_group: dict[str, str] = {}
    for _, r in a3.iterrows():
        for col_id, col_c in [("iid1", "cohort1"), ("iid2", "cohort2")]:
            s = sid(r[col_id])
            c = str(r[col_c])
            if s in norw_set:
                node_group[s] = "Norwich_1190"
            elif s in tar_west:
                node_group[s] = "Tarrega_West"
            elif s in tar_ibe:
                node_group[s] = "Tarrega_Iberian"
            elif c == "Erfurt_ME":
                node_group[s] = "Erfurt_ME"
            else:
                node_group[s] = "Erfurt_EU"

    # Non-imputed individuals with verified family links
    node_group["ROQ12"] = "Tarrega_Iberian"
    node_group["I14898"] = "Erfurt_EU"
    node_group["I14855"] = "Erfurt_Unassigned"
    node_group["I14848"] = "Erfurt_Unassigned"
    node_group["I14854"] = "Erfurt_Unassigned"

    named_rel = {
        frozenset(("I14850", "I14853")): ("1st deg", "Mother – Son (1st deg)"),
        frozenset(("I14850", "I14898")): ("1st deg", "Mother – Daughter (1st deg)"),
        frozenset(("I14853", "I14898")): ("1st deg", "Full siblings (1st deg)"),
        frozenset(("I14904", "I13869")): ("1st deg", "Father – Daughter (1st deg)"),
        frozenset(("I14855", "I14848")): ("2nd deg", "2nd-degree relatives"),
        frozenset(("I14855", "I14854")): ("2nd deg", "2nd-degree relatives"),
        frozenset(("ROQ7", "I14852")):   ("3rd-2nd deg", "3rd–2nd deg paternal relative (Tàrrega ↔ Erfurt)"),
        frozenset(("I13863", "I14851")): ("4th-5th deg", "4th–5th deg extended kin"),
        frozenset(("ROQ2", "ROQ13")):    ("4th-5th deg + X", "4th–5th deg + maternal X-chr (FS 166 ↔ FS 54)"),
        frozenset(("ROQ2", "ROQ12")):    ("4th-5th deg", "~4th–5th deg (FS 166 ↔ FS 164)"),
        frozenset(("I14741", "I14903")): ("5th-6th deg", "5th–6th deg extended kin"),
        frozenset(("SB696", "SB676")):   ("norwich kin", "Extended kin (within Norwich)"),
        frozenset(("SB696", "SB605")):   ("norwich kin", "Extended kin (within Norwich)"),
        frozenset(("SB605", "SB676")):   ("norwich kin", "Extended kin (within Norwich)"),
        frozenset(("ROQ7", "I14736")):   ("chrX tie", "Direct maternal X-chr link (Tàrrega ↔ Erfurt; unrelated to I14852)"),
        frozenset(("I13865", "I13863")): ("chrX tie", "Extended kin + direct X-chr link"),
    }

    G = nx.Graph()
    for n, grp in sorted(node_group.items()):
        G.add_node(n, group=grp)

    for _, r in a3.iterrows():
        u, v = sid(r["iid1"]), sid(r["iid2"])
        k = frozenset((u, v))
        anc8 = float(r["sum_ibd1_ge8"])
        if node_group[u] == "Norwich_1190" or node_group[v] == "Norwich_1190":
            cm_val = anc8
        else:
            cm_val = uhmm_map.get(k, anc8) if anc8 >= 150.0 else anc8
        if cm_val >= 15.0 or k in named_rel:
            tier, desc = named_rel.get(k, ("web", "Shared founder-network DNA"))
            if k == frozenset(("ROQ7", "I13870")):
                desc = "Cross-site maternal-copy tie (Tàrrega ↔ Erfurt)"
            elif k == frozenset(("SB676", "ROQ7")):
                desc = "Cross-site tie sharing paternal chr12 with I14852 (Norwich ↔ Tàrrega)"
            elif k == frozenset(("SB605", "I14736")):
                desc = "Strongest Norwich ↔ Erfurt link"
            elif k == frozenset(("SB676", "I14852")):
                desc = "Cross-site tie sharing chr12 with ROQ7 (Norwich ↔ Erfurt)"
            G.add_edge(u, v, cm=round(cm_val, 1), anc_cm=round(anc8, 1), tier=tier, desc=desc)

    extra_edges = [
        ("ROQ2", "ROQ12", 245.0, "4th-5th deg", "~4th–5th deg (FS 166 ↔ FS 164)"),
        ("I14850", "I14898", 3500.0, "1st deg", "Mother – Daughter (1st deg)"),
        ("I14853", "I14898", 2600.0, "1st deg", "Full siblings (1st deg)"),
        ("I14855", "I14848", 1700.0, "2nd deg", "2nd-degree relatives"),
        ("I14855", "I14854", 1700.0, "2nd deg", "2nd-degree relatives"),
    ]
    for u, v, cm_val, tier, desc in extra_edges:
        G.add_edge(u, v, cm=cm_val, anc_cm=cm_val, tier=tier, desc=desc)

    # 2. Pure Data-Driven Spring Layout (IBD-proportional edge weights >= 25 cM)
    G_layout = nx.Graph()
    for n in G.nodes():
        G_layout.add_node(n)
    for u, v, d in G.edges(data=True):
        cm = d["cm"]
        if cm >= 25.0 or d["tier"] != "web":
            w = (min(cm, 300.0) / 25.0) ** 1.15
            G_layout.add_edge(u, v, weight=w)

    comps = sorted(nx.connected_components(G_layout), key=len, reverse=True)
    G_main = G_layout.subgraph(comps[0]).copy()
    pos_main = nx.spring_layout(G_main, weight="weight", k=1.18, iterations=700, seed=42)
    pts = {n: np.array(p, dtype=float) for n, p in pos_main.items()}

    # Rigid-body rotation ONLY (preserves pairwise distances & topology)
    c_eu = np.mean([pts[n] for n in pts if node_group[n] == "Erfurt_EU"], axis=0)
    c_fa = np.mean([pts[n] for n in pts if node_group[n] in ("Erfurt_ME", "Norwich_1190")], axis=0)
    vec = c_fa - c_eu
    ang = math.atan2(vec[1], vec[0])
    ca, sa = math.cos(-ang), math.sin(-ang)
    R = np.array([[ca, -sa], [sa, ca]])
    for n in pts:
        pts[n] = R @ pts[n]

    c_ib = np.mean([pts[n] for n in ("ROQ2", "ROQ13", "ROQ12")], axis=0)
    if c_ib[1] < 0:
        for n in pts:
            pts[n][1] = -pts[n][1]

    theta = math.radians(-14.0)
    R2 = np.array([[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]])
    for n in pts:
        pts[n] = R2 @ pts[n]

    for n in pts:
        pts[n][0] *= 1.34

    node_list = list(pts.keys())
    for _ in range(320):
        moved = False
        for i in range(len(node_list)):
            for j in range(i + 1, len(node_list)):
                ni, nj = node_list[i], node_list[j]
                dv = pts[ni] - pts[nj]
                dist = float(np.linalg.norm(dv))
                min_d = 0.275
                if dist < min_d:
                    if dist < 1e-6:
                        dv = np.array([1.0, 0.0])
                        dist = 1.0
                    push = (min_d - dist) * 0.34 * (dv / dist)
                    pts[ni] += push
                    pts[nj] -= push
                    moved = True
        if not moved:
            break

    # Place separate low-coverage Erfurt trio in open left flank beside Erfurt-EU
    eu_arr = np.array([pts[n] for n in pts if node_group[n] == "Erfurt_EU"])
    trio_cx = eu_arr[:, 0].min() - 0.44
    trio_cy = eu_arr[:, 1].mean() - 0.14
    pts["I14855"] = np.array([trio_cx - 0.10, trio_cy + 0.04])
    pts["I14848"] = np.array([trio_cx + 0.18, trio_cy + 0.19])
    pts["I14854"] = np.array([trio_cx + 0.15, trio_cy - 0.19])

    # 3. Color Palette & Sizing
    grp_color = {
        "Norwich_1190":      ("#0d9488", "#115e59"),
        "Erfurt_ME":         ("#2563eb", "#1e3a8a"),
        "Tarrega_West":      ("#f97316", "#9a3412"),
        "Tarrega_Iberian":   ("#eab308", "#854d0e"),
        "Erfurt_EU":         ("#9333ea", "#581c87"),
        "Erfurt_Unassigned": ("#64748b", "#334155"),
    }

    deg_w = {
        n: sum(1 for _, _, d in G.edges(n, data=True) if d["cm"] >= 25.0 or d["tier"] != "web")
        for n in G.nodes()
    }

    raw_xy = np.array(list(pts.values()))
    est_w = (raw_xy[:, 0].max() - raw_xy[:, 0].min()) * 1.14
    est_h = (raw_xy[:, 1].max() - raw_xy[:, 1].min()) * 1.24
    target_ratio = (16.5 * 0.96) / (10.2 * 0.76)
    if est_w / est_h < target_ratio:
        est_w = est_h * target_ratio
    else:
        est_h = est_w / target_ratio
    pt_to_dx = est_w / (16.5 * 0.96 * 72.0)
    pt_to_dy = est_h / (10.2 * 0.76 * 72.0)

    node_sz = {}
    node_rad = {}
    for n in G.nodes():
        sz = 175 + 21 * deg_w[n]
        if n in ("ROQ7", "I14852", "ROQ2", "ROQ13", "SB605", "SB676", "I14736"):
            sz = max(sz, 390)
        node_sz[n] = sz
        node_rad[n] = math.sqrt(sz / math.pi) * pt_to_dx * 1.18

    # 4. Render Static Network Graph
    fig, ax = plt.subplots(figsize=(16.5, 10.2), dpi=240)
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    def pick_best_rad(u, v, rads=(-0.34, -0.26, -0.18, -0.10, 0.0, 0.10, 0.18, 0.26, 0.34)):
        p1, p2 = pts[u], pts[v]
        others = [pts[k] for k in pts if k not in (u, v)]
        best_r, best_score = 0.0, -1e9
        for r in rads:
            min_clear = 1e9
            for t in (0.25, 0.4, 0.5, 0.6, 0.75):
                q = quad_bezier_mid(p1, p2, r, t)
                for op in others:
                    min_clear = min(min_clear, float(np.linalg.norm(q - op)))
            score = min(min_clear, 0.25) - 0.12 * abs(r)
            if score > best_score:
                best_score = score
                best_r = r
        return best_r

    for u, v, d in G.edges(data=True):
        if d["tier"] != "web" or d["cm"] < 25.0:
            continue
        cm = d["cm"]
        x1, y1 = pts[u]
        x2, y2 = pts[v]
        is_cross = (node_group[u].split("_")[0] != node_group[v].split("_")[0])
        norm_s = max(0.0, min(1.0, (cm - 25.0) / 75.0))
        if is_cross:
            col = "#0284c7"
            alpha = 0.10 + 0.52 * (norm_s ** 1.25)
            lw = 0.65 + 1.65 * (norm_s ** 1.15)
            zo = 1.6
        else:
            col = "#94a3b8"
            alpha = 0.08 + 0.36 * (norm_s ** 1.35)
            lw = 0.55 + 1.35 * (norm_s ** 1.15)
            zo = 1.0
        ax.plot([x1, x2], [y1, y2], color=col, lw=lw, alpha=alpha, zorder=zo, solid_capstyle="round")

    tier_style = {
        "1st deg":        ("#0f172a", 3.6, "-",  0.95, 5.0),
        "2nd deg":        ("#334155", 2.8, "-",  0.90, 5.0),
        "3rd-2nd deg":    ("#dc2626", 4.8, "-",  0.98, 6.2),
        "4th-5th deg + X":("#059669", 3.2, "-",  0.92, 5.2),
        "4th-5th deg":    ("#059669", 3.0, "-",  0.92, 5.1),
        "5th-6th deg":    ("#10b981", 2.6, "-",  0.90, 5.0),
        "norwich kin":    ("#059669", 3.0, "-",  0.92, 5.1),
        "chrX tie":       ("#db2777", 2.9, "--", 0.94, 5.6),
    }

    drawn_special = {}
    for u, v, d in G.edges(data=True):
        tier = d["tier"]
        if tier == "web":
            continue
        col, lw, ls, alpha, zo = tier_style[tier]
        dist_uv = float(np.linalg.norm(pts[u] - pts[v]))
        if tier in ("chrX tie", "3rd-2nd deg", "4th-5th deg", "5th-6th deg") and dist_uv > 0.28:
            rad = pick_best_rad(u, v)
        else:
            rad = 0.0
        patch = FancyArrowPatch(
            pts[u], pts[v],
            connectionstyle=f"arc3,rad={rad}",
            arrowstyle="-", color=col, lw=lw, linestyle=ls, alpha=alpha,
            capstyle="round", zorder=zo,
        )
        ax.add_patch(patch)
        if tier == "4th-5th deg + X":
            patch_x = FancyArrowPatch(
                pts[u], pts[v],
                connectionstyle="arc3,rad=0.14",
                arrowstyle="-", color="#db2777", lw=2.3, linestyle="--", alpha=0.92,
                capstyle="round", zorder=zo + 0.1,
            )
            ax.add_patch(patch_x)
        drawn_special[frozenset((u, v))] = (u, v, rad, col)

    for n in G.nodes():
        x, y = pts[n]
        fc, ec = grp_color[node_group[n]]
        sz = node_sz[n]
        ax.scatter([x], [y], s=sz, c=fc, edgecolors="white", linewidths=2.2, zorder=7.2)
        ax.scatter([x], [y], s=sz * 1.12, c="none", edgecolors=ec, linewidths=1.3, zorder=7.0)

    # 5. Automated Collision-Free Placement for All Node & Edge Labels
    placed_boxes = []
    priority_nodes = ["ROQ7", "I14852", "I14736", "SB605", "SB676", "SB696", "I13870", "ROQ2", "ROQ13", "ROQ12"]
    ordered_nodes = priority_nodes + [n for n in sorted(G.nodes(), key=lambda x: -deg_w[x]) if n not in priority_nodes]

    special_pts = []
    for k, (u, v, rad, _) in drawn_special.items():
        for t in np.linspace(0.15, 0.85, 8):
            special_pts.append(quad_bezier_mid(pts[u], pts[v], rad, t))
    special_pts = np.array(special_pts) if special_pts else np.zeros((0, 2))

    angles = np.array([
        -math.pi/2, math.pi/2, 0.0, math.pi,
        -math.pi/4, -3*math.pi/4, math.pi/4, 3*math.pi/4,
        -math.pi/6, -5*math.pi/6, math.pi/6, 5*math.pi/6,
        -math.pi/3, -2*math.pi/3, math.pi/3, 2*math.pi/3,
    ])

    for n in ordered_nodes:
        x, y = pts[n]
        lbl = "SB605*" if n == "SB605" else n
        is_key = n in ("ROQ7", "I14852", "ROQ2", "ROQ13", "ROQ12", "SB605", "SB676", "SB696", "I14736", "I13870")
        fs = 8.4 if is_key else 7.4
        hw = (0.5 * 0.72 * fs * len(lbl) + 4.5) * pt_to_dx
        hh = (0.5 * 1.45 * fs + 3.5) * pt_to_dy
        r0 = node_rad[n]

        best_pos = None
        best_cost = 1e9
        for mult in (0.95, 1.12, 1.30):
            for ang_i in angles:
                ca_i, sa_i = math.cos(ang_i), math.sin(ang_i)
                dist_c = r0 + 0.015 * mult + abs(ca_i) * hw * 0.94 + abs(sa_i) * hh * 1.02
                lx, ly = x + ca_i * dist_c, y + sa_i * dist_c
                box = (lx - hw, ly - hh, lx + hw, ly + hh)

                cost = 0.25 * (mult - 0.95)
                if n == "I14852" and sa_i > 0.2:
                    cost += 4.0
                for m in G.nodes():
                    clr = circle_box_clearance(pts[m][0], pts[m][1], node_rad[m] * 1.08, box)
                    if clr < 0:
                        cost += 240.0 * (abs(clr) + 0.02)
                    elif clr < 0.018:
                        cost += 8.0 * (0.018 - clr)
                d_own = math.hypot(lx - x, ly - y)
                for m in G.nodes():
                    if m == n:
                        continue
                    d_other = math.hypot(lx - pts[m][0], ly - pts[m][1])
                    if d_other < d_own * 1.15:
                        cost += 12.0 * (d_own * 1.15 - d_other)
                for pb in placed_boxes:
                    ov = box_overlap_area(box, pb)
                    if ov > 0:
                        cost += 6000.0 * ov + 35.0
                    else:
                        dx = max(0.0, max(pb[0] - box[2], box[0] - pb[2]))
                        dy = max(0.0, max(pb[1] - box[3], box[1] - pb[3]))
                        d_gap = math.hypot(dx, dy)
                        if d_gap < 0.022:
                            cost += 2.5 * (0.022 - d_gap)
                if len(special_pts):
                    d_sp = np.linalg.norm(special_pts - np.array([lx, ly]), axis=1).min()
                    if d_sp < 0.048:
                        cost += 2.0 * (0.048 - d_sp) / 0.048
                if cost < best_cost:
                    best_cost = cost
                    best_pos = (lx, ly, box)
            if best_cost < 0.20:
                break

        lx, ly, box = best_pos
        placed_boxes.append(box)
        ax.text(
            lx, ly, lbl, fontsize=fs, fontweight="bold",
            color="#0f172a" if is_key else "#1e293b",
            ha="center", va="center", zorder=10.5,
            bbox=dict(boxstyle="round,pad=0.09", fc="white", ec="none", alpha=0.86),
        )

    short_edge_lbl = {
        frozenset(("ROQ7", "I14852")):   ("3rd–2nd deg\n(paternal)", "#dc2626"),
        frozenset(("ROQ7", "I14736")):   ("maternal X", "#db2777"),
        frozenset(("ROQ2", "ROQ13")):    ("4th–5th + X", "#047857"),
        frozenset(("ROQ2", "ROQ12")):    ("~4th–5th", "#047857"),
        frozenset(("I13863", "I14851")): ("4th–5th", "#047857"),
        frozenset(("I14741", "I14903")): ("5th–6th", "#047857"),
        frozenset(("I13865", "I13863")): ("X link", "#db2777"),
        frozenset(("I14850", "I14853")): ("1st deg", "#0f172a"),
        frozenset(("I14904", "I13869")): ("1st deg", "#0f172a"),
        frozenset(("I14855", "I14848")): ("2nd deg", "#334155"),
    }

    for k, (txt, col) in short_edge_lbl.items():
        if k not in drawn_special:
            continue
        u, v, rad, _ = drawn_special[k]
        p1, p2 = pts[u], pts[v]
        lines = txt.split("\n")
        ef = 7.6
        hw = (0.5 * 0.72 * ef * max(len(s) for s in lines) + 6.0) * pt_to_dx
        hh = (0.5 * 1.48 * ef * len(lines) + 4.5) * pt_to_dy

        other_sp = []
        for k2, (u2, v2, r2, _) in drawn_special.items():
            if k2 == k:
                continue
            for tt in (0.25, 0.50, 0.75):
                other_sp.append(quad_bezier_mid(pts[u2], pts[v2], r2, tt))
        other_sp = np.array(other_sp) if other_sp else np.zeros((0, 2))

        best_e = None
        best_cost = 1e9
        for t in (0.50, 0.44, 0.56, 0.36, 0.64):
            q = quad_bezier_mid(p1, p2, rad, t)
            q_next = quad_bezier_mid(p1, p2, rad, min(0.99, t + 0.02))
            tang = q_next - q
            nrm = max(1e-6, float(np.linalg.norm(tang)))
            perp = np.array([-tang[1], tang[0]]) / nrm
            for side in (1.0, -1.0):
                for off in (0.055, 0.085, 0.115, 0.145):
                    lx, ly = q + side * off * perp
                    box = (lx - hw, ly - hh, lx + hw, ly + hh)
                    cost = 0.7 * abs(t - 0.50) + 1.1 * (off - 0.055)
                    for m in G.nodes():
                        clr = circle_box_clearance(pts[m][0], pts[m][1], node_rad[m] * 1.35, box)
                        if clr < 0:
                            cost += 340.0 * (abs(clr) + 0.02)
                        elif clr < 0.025:
                            cost += 10.0 * (0.025 - clr)
                    for pb in placed_boxes:
                        ov = box_overlap_area(box, pb)
                        if ov > 0:
                            cost += 8000.0 * ov + 50.0
                        else:
                            dx = max(0.0, max(pb[0] - box[2], box[0] - pb[2]))
                            dy = max(0.0, max(pb[1] - box[3], box[1] - pb[3]))
                            d_gap = math.hypot(dx, dy)
                            if d_gap < 0.025:
                                cost += 4.0 * (0.025 - d_gap)
                    if len(other_sp):
                        d_o = np.linalg.norm(other_sp - np.array([lx, ly]), axis=1).min()
                        if d_o < 0.14:
                            cost += 14.0 * (0.14 - d_o) / 0.14
                    if k == frozenset(("ROQ2", "ROQ12")) and ly > 0.5 * (p1[1] + p2[1]):
                        cost += 8.0
                    if cost < best_cost:
                        best_cost = cost
                        best_e = (lx, ly, box)
        lx, ly, box = best_e
        placed_boxes.append(box)
        ax.text(
            lx, ly, txt, fontsize=ef, fontweight="bold", color=col,
            ha="center", va="center", zorder=11.0,
            bbox=dict(boxstyle="round,pad=0.13", fc="white", ec=col, lw=0.55, alpha=0.93),
        )

    # 6. Floating Region Titles
    all_xy = np.array(list(pts.values()))
    xmin = min(all_xy[:, 0].min(), min(b[0] for b in placed_boxes))
    xmax = max(all_xy[:, 0].max(), max(b[2] for b in placed_boxes))
    ymin = min(all_xy[:, 1].min(), min(b[1] for b in placed_boxes))
    ymax = max(all_xy[:, 1].max(), max(b[3] for b in placed_boxes))

    eu_pts = np.array([pts[n] for n in G.nodes() if node_group[n] == "Erfurt_EU"])
    fa_pts = np.array([pts[n] for n in G.nodes() if node_group[n] in ("Erfurt_ME", "Norwich_1190", "Tarrega_West")])
    ib_pts = np.array([pts[n] for n in ("ROQ2", "ROQ13", "ROQ12")])
    trio_pts = np.array([pts[n] for n in ("I14855", "I14848", "I14854")])

    eu_tx = eu_pts[:, 0].mean() - 0.14
    eu_ty = max(eu_pts[:, 1].max() + 0.30, fa_pts[:, 1].max() + 0.32)
    ax.text(eu_tx, eu_ty, "Erfurt-EU Subnetwork", fontsize=11.8, fontweight="bold", color="#581c87", ha="center", va="bottom", zorder=12)
    ax.text(eu_tx, eu_ty - 0.030, "Same Erfurt cemetery · separate cluster", fontsize=8.8, color="#475569", ha="center", va="top", zorder=12)

    fa_tx = fa_pts[:, 0].mean() - 0.04
    fa_ty = fa_pts[:, 1].max() + 0.32
    ax.text(fa_tx, fa_ty, "Dense Franco-Ashkenazi Subnetwork", fontsize=12.2, fontweight="bold", color="#1e3a8a", ha="center", va="bottom", zorder=12)
    ax.text(fa_tx, fa_ty - 0.030, "Norwich (1190) + Erfurt-ME + Tàrrega ROQ7", fontsize=8.8, color="#475569", ha="center", va="top", zorder=12)

    ib_tx = ib_pts[:, 0].mean() + 0.04
    ib_ty = ib_pts[:, 1].max() + 0.24
    ax.text(ib_tx, ib_ty, "Tàrrega Local Iberian", fontsize=11.4, fontweight="bold", color="#854d0e", ha="center", va="bottom", zorder=12)
    ax.text(ib_tx, ib_ty - 0.030, "Separate 3-grave family", fontsize=8.6, color="#475569", ha="center", va="top", zorder=12)

    trio_tx = trio_pts[:, 0].mean()
    trio_ty = trio_pts[:, 1].min() - 0.17
    ax.text(trio_tx, trio_ty, "Erfurt Low-Cov Trio", fontsize=9.8, fontweight="bold", color="#334155", ha="center", va="top", zorder=12)
    ax.text(trio_tx, trio_ty - 0.068, "Not imputed (2nd-deg)", fontsize=8.1, color="#64748b", ha="center", va="top", zorder=12)

    top_max = max(ymax, eu_ty + 0.10, fa_ty + 0.10, ib_ty + 0.10)
    bot_min = min(ymin, trio_ty - 0.14)
    pad_x = (xmax - xmin) * 0.045
    pad_y = (top_max - bot_min) * 0.04
    x_lo, x_hi = xmin - pad_x, xmax + pad_x
    y_lo, y_hi = bot_min - pad_y, top_max + pad_y

    cur_w, cur_h = x_hi - x_lo, y_hi - y_lo
    if cur_w / cur_h < target_ratio:
        extra = (cur_h * target_ratio - cur_w) * 0.5
        x_lo -= extra
        x_hi += extra
    else:
        extra = (cur_w / target_ratio - cur_h) * 0.5
        y_lo -= extra
        y_hi += extra
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)

    fig.subplots_adjust(left=0.02, right=0.98, top=0.895, bottom=0.135)
    fig.suptitle(
        "Medieval Jewish Genetic Relationship Network (Force-Directed by Shared DNA)",
        fontsize=15.0, fontweight="bold", color="#0f172a", y=0.965,
    )
    fig.text(
        0.50, 0.925,
        "Node positions emerge directly from pairwise shared DNA (no grouping boxes)  ·  Node size = number of connections  ·  *SB605 ≡ SB606 ≡ SB671",
        ha="center", fontsize=9.1, color="#475569",
    )

    node_leg = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0d9488", markeredgecolor="#115e59", markersize=9.5, label="1190 CE Norwich"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2563eb", markeredgecolor="#1e3a8a", markersize=9.5, label="14th-c. Erfurt-ME"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#f97316", markeredgecolor="#9a3412", markersize=9.5, label="1348 CE Tàrrega (West)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#eab308", markeredgecolor="#854d0e", markersize=9.5, label="1348 CE Tàrrega (Iberian)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#9333ea", markeredgecolor="#581c87", markersize=9.5, label="14th-c. Erfurt-EU"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#64748b", markeredgecolor="#334155", markersize=9.5, label="Erfurt low-cov trio"),
    ]
    edge_leg = [
        Line2D([0], [0], color="#0f172a", lw=3.6, label="1st–2nd deg family"),
        Line2D([0], [0], color="#dc2626", lw=4.5, label="3rd–2nd deg cross-site (ROQ7 × I14852)"),
        Line2D([0], [0], color="#059669", lw=3.0, label="4th–6th deg extended kin"),
        Line2D([0], [0], color="#db2777", lw=2.8, ls="--", label="Direct X-chromosome link"),
        Line2D([0], [0], color="#0284c7", lw=2.0, alpha=0.65, label="Cross-site web edge (>=25 cM)"),
        Line2D([0], [0], color="#94a3b8", lw=1.6, alpha=0.55, label="Within-site web edge (>=25 cM)"),
    ]
    fig.legend(handles=node_leg, loc="lower center", bbox_to_anchor=(0.50, 0.068), ncol=6, fontsize=8.7, frameon=False)
    fig.legend(handles=edge_leg, loc="lower center", bbox_to_anchor=(0.50, 0.012), ncol=3, fontsize=8.7, frameon=False)

    png_out = FIG / "fig4_kinship_network_graph.png"
    pdf_out = FIG / "fig4_kinship_network_graph.pdf"
    html_out = FIG / "fig4_kinship_network_interactive.html"

    fig.savefig(png_out, dpi=240, facecolor="white")
    fig.savefig(pdf_out, facecolor="white")
    plt.close(fig)

    # 7. Export Synced Zero-Dependency Interactive HTML Explorer
    xs = np.array([pts[n][0] for n in G.nodes()])
    ys = np.array([pts[n][1] for n in G.nodes()])
    x0, x1 = xs.min(), xs.max()
    y0, y1 = ys.min(), ys.max()

    nodes_json = []
    for n in G.nodes():
        nx_p = 0.09 + 0.82 * (pts[n][0] - x0) / max(1e-6, x1 - x0)
        ny_p = 0.13 + 0.74 * (1.0 - (pts[n][1] - y0) / max(1e-6, y1 - y0))
        fc, ec = grp_color[node_group[n]]
        nodes_json.append({
            "id": n,
            "label": "SB605*" if n == "SB605" else n,
            "fullLabel": "SB605 (=SB606/SB671)" if n == "SB605" else n,
            "group": node_group[n],
            "color": fc,
            "stroke": ec,
            "deg": deg_w[n],
            "x": round(float(nx_p), 4),
            "y": round(float(ny_p), 4),
        })

    edges_json = []
    for u, v, d in G.edges(data=True):
        edges_json.append({
            "source": u,
            "target": v,
            "cm": d["cm"],
            "tier": d["tier"],
            "desc": d["desc"],
            "cross": node_group[u].split("_")[0] != node_group[v].split("_")[0],
        })

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Medieval Jewish Kinship Network</title>
<style>
  body {{ margin:0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background:#0f172a; color:#f1f5f9; overflow:hidden; }}
  #topbar {{ display:flex; align-items:center; justify-content:space-between; padding:10px 18px; background:#1e293b; border-bottom:1px solid #334155; font-size:13px; gap:16px; flex-wrap:wrap; }}
  #topbar h1 {{ margin:0; font-size:15px; font-weight:700; color:#f8fafc; }}
  .ctrl {{ display:flex; align-items:center; gap:12px; flex-wrap:wrap; }}
  .pill {{ display:inline-flex; align-items:center; gap:6px; font-size:12px; color:#cbd5e1; }}
  .dot {{ width:10px; height:10px; border-radius:50%; display:inline-block; }}
  button {{ background:#334155; color:#f8fafc; border:1px solid #475569; border-radius:6px; padding:4px 10px; font-size:12px; cursor:pointer; }}
  button:hover {{ background:#475569; }}
  #canvas {{ width:100vw; height:calc(100vh - 56px); display:block; cursor:grab; }}
  #canvas:active {{ cursor:grabbing; }}
  #legend {{ position:fixed; left:16px; bottom:14px; background:rgba(30,41,59,0.88); border:1px solid #334155; border-radius:8px; padding:8px 12px; font-size:11.5px; color:#cbd5e1; display:flex; gap:14px; flex-wrap:wrap; pointer-events:none; }}
  .litem {{ display:inline-flex; align-items:center; gap:6px; }}
  .line {{ width:18px; height:0; border-top:3px solid #fff; display:inline-block; }}
  #tooltip {{ position:fixed; pointer-events:none; background:rgba(15,23,42,0.96); border:1px solid #475569; border-radius:8px; padding:9px 13px; font-size:12px; line-height:1.45; color:#f8fafc; display:none; max-width:340px; box-shadow:0 8px 24px rgba(0,0,0,0.45); }}
</style>
</head>
<body>
<div id="topbar">
  <h1>Medieval Jewish Genetic Relationship Network</h1>
  <div class="ctrl">
    <label>Min shared DNA: <strong id="thrVal">25 cM</strong></label>
    <input id="thr" type="range" min="15" max="150" value="25" step="5" />
    <label><input id="onlyNamed" type="checkbox" /> Named kin &amp; X links only</label>
    <button id="resetBtn">Reset layout</button>
  </div>
  <div class="ctrl">
    <span class="pill"><span class="dot" style="background:#0d9488"></span>Norwich 1190</span>
    <span class="pill"><span class="dot" style="background:#2563eb"></span>Erfurt-ME</span>
    <span class="pill"><span class="dot" style="background:#f97316"></span>Tàrrega West</span>
    <span class="pill"><span class="dot" style="background:#eab308"></span>Tàrrega Iberian</span>
    <span class="pill"><span class="dot" style="background:#9333ea"></span>Erfurt-EU</span>
    <span class="pill"><span class="dot" style="background:#64748b"></span>Erfurt low-cov</span>
  </div>
</div>
<canvas id="canvas"></canvas>
<div id="legend">
  <span class="litem"><span class="line" style="border-color:#f8fafc"></span>1st–2nd deg</span>
  <span class="litem"><span class="line" style="border-color:#ef4444;border-top-width:4px"></span>3rd–2nd cross-site</span>
  <span class="litem"><span class="line" style="border-color:#10b981"></span>4th–6th extended kin</span>
  <span class="litem"><span class="line" style="border-color:#f472b6;border-top-style:dashed"></span>Direct X-chr link</span>
  <span class="litem"><span class="line" style="border-color:#38bdf8;border-top-width:2px"></span>Cross-site web</span>
  <span class="litem"><span class="line" style="border-color:#64748b;border-top-width:2px"></span>Within-site web</span>
</div>
<div id="tooltip"></div>
<script>
const NODES = {json.dumps(nodes_json)};
const EDGES = {json.dumps(edges_json)};
const canvas = document.getElementById("canvas");
const ctx = canvas.getContext("2d");
const tip = document.getElementById("tooltip");
const thrSlider = document.getElementById("thr");
const thrVal = document.getElementById("thrVal");
const onlyNamed = document.getElementById("onlyNamed");
const resetBtn = document.getElementById("resetBtn");

let W = window.innerWidth, H = window.innerHeight - 56;
const nodes = NODES.map(n => ({{ ...n, px: n.x * W, py: n.y * H, r: 8.5 + Math.min(11, n.deg * 0.55) }}));
const byId = Object.fromEntries(nodes.map(n => [n.id, n]));
let hoverNode = null, dragNode = null;

function resize() {{
  W = window.innerWidth; H = window.innerHeight - 56;
  canvas.width = W * devicePixelRatio; canvas.height = H * devicePixelRatio;
  canvas.style.width = W + "px"; canvas.style.height = H + "px";
  ctx.setTransform(devicePixelRatio, 0, 0, devicePixelRatio, 0, 0);
  draw();
}}

function edgeColor(e) {{
  if (e.tier === "1st deg") return "#f8fafc";
  if (e.tier === "2nd deg") return "#cbd5e1";
  if (e.tier === "3rd-2nd deg") return "#ef4444";
  if (e.tier === "norwich kin" || e.tier === "4th-5th deg + X" || e.tier === "4th-5th deg" || e.tier === "5th-6th deg") return "#10b981";
  if (e.tier === "chrX tie") return "#f472b6";
  return e.cross ? "#38bdf8" : "#64748b";
}}

function visibleEdges() {{
  const t = Number(thrSlider.value);
  const named = onlyNamed.checked;
  return EDGES.filter(e => e.tier !== "web" ? true : (!named && e.cm >= t));
}}

function drawEdge(a, b, dashed, bend) {{
  ctx.beginPath();
  ctx.setLineDash(dashed ? [7, 5] : []);
  if (bend) {{
    const mx = (a.px + b.px) / 2, my = (a.py + b.py) / 2;
    const dx = b.px - a.px, dy = b.py - a.py;
    ctx.moveTo(a.px, a.py);
    ctx.quadraticCurveTo(mx - dy * bend, my + dx * bend, b.px, b.py);
  }} else {{
    ctx.moveTo(a.px, a.py); ctx.lineTo(b.px, b.py);
  }}
  ctx.stroke();
  ctx.setLineDash([]);
}}

function draw() {{
  ctx.clearRect(0, 0, W, H);
  const vis = visibleEdges();
  for (const e of vis) {{
    if (e.tier !== "web") continue;
    const a = byId[e.source], b = byId[e.target];
    const hl = hoverNode && (hoverNode.id === a.id || hoverNode.id === b.id);
    const s = Math.max(0, Math.min(1, (e.cm - 15) / 85));
    ctx.strokeStyle = edgeColor(e);
    ctx.globalAlpha = hoverNode ? (hl ? 0.85 : 0.05) : (0.08 + (e.cross ? 0.48 : 0.30) * Math.pow(s, 1.25));
    ctx.lineWidth = hl ? 2.2 : (0.6 + 1.6 * s);
    drawEdge(a, b, false, 0);
  }}
  for (const e of vis) {{
    if (e.tier === "web") continue;
    const a = byId[e.source], b = byId[e.target];
    const hl = !hoverNode || hoverNode.id === a.id || hoverNode.id === b.id;
    ctx.strokeStyle = edgeColor(e);
    ctx.globalAlpha = hl ? 0.96 : 0.14;
    ctx.lineWidth = e.tier === "3rd-2nd deg" ? 4.5 : (e.tier === "1st deg" ? 3.6 : 2.8);
    drawEdge(a, b, e.tier === "chrX tie", e.tier === "chrX tie" ? 0.14 : 0);
    if (e.tier === "4th-5th deg + X") {{
      ctx.strokeStyle = "#f472b6";
      ctx.lineWidth = 2.2;
      drawEdge(a, b, true, 0.14);
    }}
  }}
  ctx.globalAlpha = 1.0;
  for (const n of nodes) {{
    const conn = !hoverNode || hoverNode.id === n.id || vis.some(e => (e.source === hoverNode.id && e.target === n.id) || (e.target === hoverNode.id && e.source === n.id));
    ctx.globalAlpha = conn ? 1.0 : 0.16;
    ctx.beginPath();
    ctx.arc(n.px, n.py, n.r, 0, Math.PI * 2);
    ctx.fillStyle = n.color; ctx.fill();
    ctx.lineWidth = (hoverNode && hoverNode.id === n.id) ? 3.2 : 1.8;
    ctx.strokeStyle = "#f8fafc"; ctx.stroke();
    ctx.fillStyle = "#f8fafc";
    ctx.font = "600 11px -apple-system, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(n.label, n.px, n.py + n.r + 13);
  }}
  ctx.globalAlpha = 1.0;
}}

function pickNode(mx, my) {{
  for (let i = nodes.length - 1; i >= 0; i--) {{
    const n = nodes[i];
    if (Math.hypot(mx - n.px, my - n.py) <= n.r + 5) return n;
  }}
  return null;
}}

canvas.addEventListener("mousedown", ev => {{
  const rect = canvas.getBoundingClientRect();
  dragNode = pickNode(ev.clientX - rect.left, ev.clientY - rect.top);
}});
window.addEventListener("mouseup", () => {{ dragNode = null; }});
canvas.addEventListener("mousemove", ev => {{
  const rect = canvas.getBoundingClientRect();
  const mx = ev.clientX - rect.left, my = ev.clientY - rect.top;
  if (dragNode) {{
    dragNode.px = mx; dragNode.py = my;
    draw(); return;
  }}
  const n = pickNode(mx, my);
  if (n !== hoverNode) {{ hoverNode = n; draw(); }}
  if (n) {{
    const rels = visibleEdges().filter(e => e.source === n.id || e.target === n.id).sort((a,b) => b.cm - a.cm);
    const lines = rels.slice(0, 10).map(e => {{
      const o = e.source === n.id ? e.target : e.source;
      const lbl = e.tier !== "web" ? e.desc : (e.desc !== "Shared founder-network DNA" ? e.desc : "Shared network web");
      return `• <b>${{o}}</b>: ${{lbl}}`;
    }}).join("<br>");
    tip.innerHTML = `<div style="font-size:13px;font-weight:700;margin-bottom:4px">${{n.fullLabel}} <span style="color:#94a3b8;font-weight:400">(${{n.group.replace("_"," ")}})</span></div><div>${{rels.length}} visible connections:</div><div style="margin-top:4px">${{lines || "None at this threshold"}}</div>`;
    tip.style.display = "block";
    tip.style.left = Math.min(window.innerWidth - 350, ev.clientX + 14) + "px";
    tip.style.top = Math.min(window.innerHeight - 210, ev.clientY + 14) + "px";
  }} else {{
    tip.style.display = "none";
  }}
}});

thrSlider.addEventListener("input", () => {{ thrVal.textContent = thrSlider.value + " cM"; draw(); }});
onlyNamed.addEventListener("change", draw);
resetBtn.addEventListener("click", () => {{
  for (const n of nodes) {{ n.px = n.x * W; n.py = n.y * H; }}
  draw();
}});
window.addEventListener("resize", () => {{
  const oldW = W, oldH = H;
  resize();
  for (const n of nodes) {{ n.px = (n.px / oldW) * W; n.py = (n.py / oldH) * H; }}
  draw();
}});
resize();
</script>
</body>
</html>
"""
    html_out.write_text(html, encoding="utf-8")
    print(f"Saved {png_out}, {pdf_out}, and {html_out}")


if __name__ == "__main__":
    main()
