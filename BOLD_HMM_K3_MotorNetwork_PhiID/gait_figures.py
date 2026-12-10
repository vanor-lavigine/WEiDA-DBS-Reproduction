"""Reproduce the gait supplement figures. Use --group-only without private data.

The two summary figures use released group estimates. A local run additionally
checks patient/scan alignment, recomputes the planned statistics, and writes the
individual scatterplots and multipage vector PDF under private/ only.
"""
import argparse
import os

import numpy as np
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

from shared import (ROOT, REP, OUT, P, AT, GN, END, CLIN, SEED, CFG, CONDS,
                    read, check, lockcheck, get)
from inference import holm, paired, assoc

os.environ["MPLCONFIGDIR"] = str(P / "mpl_cache")
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

PUB = REP / "supplement" / "figures"
LOCAL = P / "gait"
KEYS = list("ABCD")
LABEL = ["状态信息存储", "单步转移熵", "单步反向转移熵", "脑区条件互信息"]
GROUPS = np.array([list(s) for s in ("ACAC", "BDBD", "ACAC", "BDBD")])
TAG = ["R", "U(V)", "U(S)", "Syn"]
GAIT = "gait_balance"
INK, MUTED, GRID, LIGHT = "#122D41", "#486073", "#CAD9E0", "#E6EEF2"
COLOR = ["#775596", "#00796E", "#235FA3", "#A95823"]
PALE = ["#F3EFF8", "#E6F5F1", "#EBF2FC", "#FDF2E8"]
W, H = 1040, 666
DPI = 300
FONT = next((s for s in ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC")
             if s in font_manager.fontManager.get_font_names()), None)
check(FONT is not None, "Install a Chinese sans-serif font")
plt.rcParams.update({"font.family": [FONT, "DejaVu Sans"], "pdf.fonttype": 42,
                     "text.color": INK, "figure.facecolor": "white",
                     "axes.unicode_minus": False, "axes.edgecolor": GRID,
                     "axes.labelcolor": MUTED, "xtick.color": MUTED,
                     "ytick.color": MUTED, "xtick.major.size": 0,
                     "ytick.major.size": 0, "font.size": 11})


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-11)


def group_data():
    """Read unrounded results and derive only the specified post-hoc Holm3."""
    p = read(OUT / "Network_Conditional_MI.csv")
    c = read(OUT / "Network_Conditional_MI_Motor.csv")
    a = read(OUT / "Network_PhiID_Motor_Association.csv")
    def selected(z):
        return z[((z.network_group == "GLOBAL") & (z.feature == "A")) |
                 ((z.network_group == "MM") & z.feature.isin(list("BCD")))].copy()
    pair = selected(p).set_index("feature").loc[KEYS].copy()
    corr = selected(c)
    check((len(pair), len(corr)) == (4, 20), "gait families")
    check(not corr.duplicated(["feature", "endpoint"]).any(), "duplicate endpoint")
    for mask, col in ((corr.feature == "A", "holm5"), (corr.feature != "A", "holm15")):
        close(holm(corr.loc[mask, "p_permutation"]), corr.loc[mask, col])
    scope = p[p.network_group.isin(["MM", "MO", "OO"]) & p.feature.isin(list("BCD"))]
    check(len(scope) == 9, "expected the three-region paired family")
    close(holm(scope.p_permutation), scope.holm9)
    gait = corr[corr.endpoint == GAIT].set_index("feature").loc[KEYS].copy()
    gait["prespecified"] = gait.holm5.combine_first(gait.holm15)
    gait.loc[list("BCD"), "posthoc"] = holm(gait.loc[list("BCD"), "p_permutation"])
    pair["paired_p"] = pair.holm1.combine_first(pair.holm9)
    atoms = a[(a.network_group == "MM") & (a.endpoint == GAIT)].set_index("feature").loc[AT]
    check(len(atoms) == 16 and list(CFG["atoms"]) == ["R", "U_V", "U_S", "Syn"], "atom axes")
    close(holm(atoms.p_permutation), atoms.holm16)
    for table in [pair, gait, atoms]:
        check((table.n == 25).all(), "unexpected n")
    check((gait.posthoc < .05).tolist() == [False, True, True, False] and
          (gait.prespecified >= .05).all() and (atoms.p_permutation >= .05).all(),
          "clinical findings changed; revisit captions")
    decline = 100 * (1 - pair.mean_ON / pair.mean_OFF)
    check(np.round(decline.loc[["B", "C"]], 1).tolist() == [47.8, 47.6], "decline changed")
    return pair, gait, atoms, corr


def verify_private(pair, gait, atoms, corr):
    """Validate the plotted pairs and the permutation and bootstrap numbers."""
    check(lockcheck() == get(OUT / "Freeze.json")["files"], "input inventory")
    clinical = read(CLIN).sort_values("patient_id").reset_index(drop=True)
    check(clinical.patient_id.nunique() == len(clinical) == 25 and
          np.unique(clinical[["off_scan_id", "on_scan_id"]]).size == 50, "roster")
    with np.load(P / "analysis.npz", allow_pickle=False) as z:
        check(z["patients"].tolist() == clinical.patient_id.astype(str).tolist(), "patient order")
        cm, net = z["cm"], z["net"]
        y = np.column_stack([clinical[e + "_off"] - clinical[e + "_on"] for e in END])
        close(y, z["scores"])
        close(y, clinical[[e + "_improvement" for e in END]])
        yall = np.column_stack([y, z["f32"]])
    check(CONDS == ["OFF", "ON"] and GN[:4] == ["MM", "MO", "OO", "GLOBAL"], "array axes")
    values = cm[:, :, 0, :].copy()
    close(values[:, :, 0], cm[:, :, 3, 0])
    values[:, :, 0] = cm[:, :, 3, 0]
    check(values.shape == (25, 2, 4) and np.isfinite(values).all(), "complete pairs")
    source = read(P / "network_cmi_scan.csv")
    for k, feature in enumerate(KEYS):
        group = "MM" if k else "GLOBAL"
        for j, condition in enumerate(CONDS):
            rows = source[(source.feature == feature) & (source.network_group == group) &
                          (source.condition == condition)].sort_values("subject")
            check(rows.subject.tolist() == clinical.patient_id.tolist() and
                  rows.scan.tolist() == clinical[condition.lower() + "_scan_id"].tolist(),
                  "scan order")
            check((rows.pair_count == (28 if k else 3003)).all(), "coverage")
            close(rows.value, values[:, j, k])
    # Sum within a patient and condition, then rank the patient differences.
    pieces = net[:, :, 0, 9:]
    for i, key in enumerate(KEYS):
        close(pieces[:, :, GROUPS.ravel() == key].sum(-1), values[:, :, i])
    dy = y[:, END.index(GAIT)]
    dx = values[:, 1] - values[:, 0]
    close([spearmanr(col, dy).statistic for col in dx.T], gait.rho)
    close([spearmanr(col, dy).statistic for col in (pieces[:, 1] - pieces[:, 0]).T], atoms.rho)
    keys = [("cmi", "MM" if k else "GLOBAL", s) for k, s in enumerate(KEYS)]
    boot = np.random.default_rng(SEED).integers(0, 25, size=(CFG["bootstrap"], 25))
    q = paired(values, keys, boot).set_index("feature").loc[KEYS]
    for col in ("mean_OFF", "mean_ON", "mean_delta", "p_permutation",
                "Cohen_dz", "dz_CI_lower", "dz_CI_upper"):
        close(q[col], pair[col])
    idx = ["feature", "endpoint"]
    r = assoc(dx, keys, yall, boot).set_index(idx).sort_index()
    ref = corr.set_index(idx).sort_index()
    check(r.index.equals(ref.index), "endpoint order")
    for col in ("rho", "p_permutation", "CI95_lower", "CI95_upper"):
        close(r[col], ref[col])
    check(np.array_equal(np.unique(dy), np.arange(-1, 5)), "gait ticks")
    print("Checked 25 patients, 50 scans, 16 atom correlations, 4 paired effects,",
          "20 associations, 199999 permutations and 10000 bootstrap samples.")
    return dx, dy


def text(fig, x, y, s, size=11, color=INK, bold=False, ha="left"):
    return fig.text(x / W, 1 - y / H, s, fontsize=size, color=color,
                    ha=ha, va="center", weight="bold" if bold else "normal")


def rect(fig, x, y, w, h, color):
    fig.add_artist(Rectangle((x / W, 1 - (y+h) / H), w / W, h / H,
                             transform=fig.transFigure, lw=0, color=color, zorder=-2))


def rule(fig, y, x1=44, x2=996, color=GRID, lw=.8):
    fig.add_artist(Line2D([x1/W, x2/W], [1-y/H]*2, transform=fig.transFigure,
                          lw=lw, color=color, zorder=-1))


def axes(fig, x, y, width, height):
    ax = fig.add_axes([x/W, 1-(y+height)/H, width/W, height/H])
    ax.patch.set_visible(False)
    ax.spines[:].set_visible(False)
    return ax


def page(title, subtitle, area):
    fig = plt.figure(figsize=(W/72, H/72), dpi=110)
    text(fig, 44, 29, "STN-DBS    /    三帧 HMM   K = 3    /    AAL78    /    ΦID", 11, COLOR[1], True)
    text(fig, 996, 29, area, 10.7, MUTED, ha="right")
    text(fig, 42, 65, title, 23, INK, True)
    text(fig, 44, 99, subtitle, 12.5, MUTED)
    return fig


def fmt(x, n=4):
    return f"{x:.{n}f}".replace("-", "−")


def ci(v, lo, hi, n=3):
    return f"{fmt(v,n)}   [{fmt(lo,n)}, {fmt(hi,n)}]"


def feature_label(fig, k, y):
    text(fig, 48, y, KEYS[k], 13, COLOR[k], True)
    text(fig, 71, y, LABEL[k], 11.4, INK, k in (1, 2))


def forest(fig, top, table, cols, lim, ticks):
    ax = axes(fig, 214, top, 255, 120)
    ax.set(xlim=lim, ylim=(3.5, -.5))
    ax.set_xticks(ticks, [f"{t:g}".replace("-", "−") for t in ticks], fontsize=9.4)
    ax.set_yticks([])
    ax.tick_params(axis="x", pad=4)
    for t in ticks:
        ax.axvline(t, lw=1 if t == 0 else .65, color="#8CA0AE" if t == 0 else LIGHT,
                   linestyle=(0, (3, 2)) if t == 0 else "-", zorder=0)
    for i, key in enumerate(KEYS):
        est, lo, hi = table.loc[key, list(cols)]
        check(lim[0] < lo < est < hi < lim[1], "interval outside scale")
        ax.plot([lo, hi], [i, i], color=COLOR[i], lw=2.1, solid_capstyle="round")
        ax.scatter(est, i, s=73, color=COLOR[i], edgecolor="white", linewidth=1, zorder=4)
        text(fig, 580, top + 15 + 30*i, ci(est, lo, hi, 4 if cols[0] == "rho" else 3),
             10.5, ha="center")


def summary_page(pair, gait):
    decline = 100 * (1 - pair.mean_ON / pair.mean_OFF)
    fig = page(f"DBS 开启后，B 平均下降 {decline['B']:.1f}%，C 平均下降 {decline['C']:.1f}%",
               "B 为单步转移熵，C 为单步反向转移熵。两项指标下降较少或有所上升的患者，步态与平衡通常改善更多。",
               "25 名患者配对  /  群体结果")
    for j, (title, heads, desc) in enumerate([
        ("ON 与 OFF 的配对差异", ["OFF 均值", "ON 均值", "配对检验 p"],
         ["配对效应量", "Cohen's dz  [95% CI]"]),
        ("指标变化与步态、平衡改善的相关", ["原始 p", "预设校正 p", "事后 Holm3 p"],
         ["Spearman ρ", "ρ  [95% CI]"])]):
        top = 181 + j*218
        rule(fig, top-61)
        text(fig, 44, top-40, title, 15, INK, True)
        text(fig, 996, top-40, "均值单位为 nat，效应方向为 ON − OFF" if not j else
             "脑指标取 ON − OFF，评分改善取 OFF − ON", 10.6, MUTED, ha="right")
        xcols = [733, 837, 944]
        for x, head in zip([46, 341, 580]+xcols, ["指标"]+desc+heads):
            text(fig, x, top-13, head, 10.2, MUTED, True, "left" if x == 46 else "center")
        for k, key in enumerate(KEYS):
            y = top + 15 + 30*k
            if k % 2 == 0:
                rect(fig, 44, y-15, 952, 30, "#F5F8FA")
            feature_label(fig, k, y)
            p, g = pair.loc[key], gait.loc[key]
            vals = ([fmt(p.mean_OFF, 5), fmt(p.mean_ON, 5), fmt(p.paired_p, 6)]
                    if not j else [fmt(g.p_permutation, 6), fmt(g.prespecified, 6),
                                   fmt(g.posthoc, 6) if k else "—"])
            for h, (x, label) in enumerate(zip(xcols, vals)):
                accent = h == 2 and k in (1, 2)
                text(fig, x, y, label, 11.1, COLOR[k] if accent else INK, accent, "center")
    forest(fig, 181, pair, ("Cohen_dz", "dz_CI_lower", "dz_CI_upper"),
           (-1.26, .65), [-1, -.5, 0, .5])
    forest(fig, 399, gait, ("rho", "CI95_lower", "CI95_upper"),
           (-.47, 1.01), [-.4, 0, .4, .8])
    rule(fig, 551)
    text(fig, 44, 575, "B、C 与步态改善的关联通过事后 Holm3 校正，预设 Holm15 校正均未达显著。", 13, INK, True)
    text(fig, 44, 600, "A 为全脑状态信息，配对检验报告原始 p，临床关联采用 Holm5。B、C、D 取感觉运动区内 28 对脑区的均值，配对检验采用三组 Holm9。", 10.4, MUTED)
    text(fig, 44, 621, "预设 Holm15 覆盖 3 项指标与 5 项运动评分。事后 Holm3 仅覆盖 3 项指标与步态、平衡改善的相关，结果属于探索性发现。", 10.4, MUTED)
    text(fig, 44, 642, "点和横线表示估计值及逐项 95% 置信区间。患者级重抽样 10,000 次，双侧置换或符号翻转 199,999 次。", 10.4, MUTED)
    return fig

def separate_ties(x, y, points_per_x, points_per_y, gap=9.1):
    """Place colliding dots above/below integer scores, never shift x."""
    offsets = np.zeros_like(x)
    for score in np.unique(y):
        ix = np.flatnonzero(y == score)
        ix = ix[np.argsort(x[ix])]
        clusters = np.split(ix, np.flatnonzero(np.diff(x[ix])*points_per_x >= gap) + 1)
        for ids in clusters:
            for a, idx in enumerate(ids):
                prev = ids[:a]
                dist = np.abs(x[prev] - x[idx]) * points_per_x
                use = dist < gap
                prev, dist = prev[use], dist[use]
                diff = np.sqrt(gap**2 - dist**2)
                possible = np.r_[0., offsets[prev] - diff, offsets[prev] + diff]
                valid = np.all((possible[:, None]-offsets[prev])**2 + dist**2 >= gap**2 - 1e-7, axis=1)
                cand = possible[valid]
                offsets[idx] = cand[np.argmin(np.abs(cand))]
            offsets[ids] -= (max(offsets[ids]) + min(offsets[ids])) / 2
    placed = y + offsets/points_per_y
    check(np.array_equal(placed.round(), y) and np.max(np.abs(placed-y)) < .3, "score displacement")
    pair = np.triu_indices(len(y), k=1)
    sep = np.hypot(np.subtract.outer(x,x)*points_per_x, np.subtract.outer(placed,placed)*points_per_y)
    check(sep[pair].min() >= gap - 1e-5, "overlapping markers")
    return placed


def patient_page(dx, dy, gait):
    fig = page("B、C 下降较少或有所上升的患者，步态改善通常更多",
               "每个点代表一名患者。横轴越靠右，脑指标的变化量越大。纵轴越高，步态与平衡评分改善越多。",
               "感觉运动区内  /  28 对脑区  /  25 名患者")
    rule(fig, 120)
    for k, x0 in [(1, 84), (2, 565)]:
        key, col = KEYS[k], COLOR[k]
        x = dx[:, k].copy()
        g = gait.loc[key]
        text(fig, x0, 148, f"{key}    {LABEL[k]}", 16, col, True)
        text(fig, x0+404, 148, f"Spearman ρ = {g.rho:.4f}", 13, col, True, "right")
        text(fig, x0, 174, "给定当前状态，当前脑区信号与下一状态" if k == 1 else
             "给定下一状态，下一帧脑区信号与当前状态", 10.7, MUTED)
        text(fig, x0+404, 174, f"95% CI  [{g.CI95_lower:.4f}, {g.CI95_upper:.4f}]", 10.7, MUTED, ha="right")
        ax = axes(fig, x0, 196, 404, 242)
        ax.set(xlim=(-.14, .05), ylim=(-1.52, 4.48))
        ax.set_xticks([-.12,-.08,-.04,0,.04], ["−0.12","−0.08","−0.04","0","+0.04"])
        ax.set_yticks(range(-1, 5), ["−1","0","1","2","3","4"])
        ax.tick_params(labelsize=10.5, pad=6)
        ax.spines["bottom"].set_visible(True)
        ax.spines["left"].set_visible(True)
        for t in range(-1, 5):
            ax.axhline(t, lw=1 if not t else .7, color="#93AAB6" if not t else LIGHT, zorder=0)
        ax.axvline(0, color="#7B94A4", lw=1, ls=(0,(4,3)), zorder=0)
        placed = separate_ties(x, dy, 404 / .19, 242 / 6)
        points = ax.scatter(x, placed, s=65, color=col, edgecolor="white", linewidth=.85, zorder=2)
        check(len(points.get_offsets()) == 25 and (x > -.14).all() and (x < .05).all(), "patient points")
        close(points.get_offsets()[:,0], dx[:,k])
        ax.set_xlabel(f"Δ{key}（ON − OFF，nat）", fontsize=11.5, labelpad=8, color=INK)
        if k == 1:
            ax.set_ylabel("步态与平衡改善（OFF − ON，分）", fontsize=11.6, labelpad=10, color=INK)
        rect(fig, x0-8, 496, 420, 58, PALE[k])
        for j, (label, val) in enumerate([("双侧置换 p", g.p_permutation),
                                           ("预设 Holm15 p", g.prespecified),
                                           ("事后 Holm3 p", g.posthoc)]):
            pos = x0+62+140*j
            text(fig, pos, 511, label, 10.2, MUTED, ha="center")
            text(fig, pos, 535, fmt(val, 6), 13, col if j==2 else INK, j==2, "center")
    rule(fig, 574)
    text(fig, 44, 596, "两项正相关均通过事后步态 Holm3 校正，预设的五项运动评分 Holm15 校正均未达显著。", 12.5, INK, True)
    text(fig, 44, 620, "仅将重叠的点上下错开以便辨认。统计使用原始分值。竖虚线表示脑指标无变化，横向零线表示评分无变化。", 10.5, MUTED)
    text(fig, 44, 640, "两图来自同一组患者。双侧患者级置换 199,999 次，逐项 95% 置信区间由 10,000 次患者级重抽样得到。结果为探索性关联。", 10.5, MUTED)
    return fig


def atom_page(atoms, gait):
    fig = page("16 个信息原子如何组合成 A、B、C、D",
               "每个原子先计算 ON − OFF。对每位患者，把同一组的四个变化量相加，再计算这个和与步态改善的 Spearman 相关。",
               "感觉运动区内  /  28 对脑区  /  25 名患者")
    rule(fig, 121)
    text(fig, 44, 148, "单个原子与步态改善的相关", 15.3, INK, True)
    text(fig, 44, 174, "行表示当前时刻，列表示下一时刻。格内数值为 ρ。", 10.6, MUTED)
    text(fig, 547, 148, "从单个原子到四个原子之和", 15.3, INK, True)
    rho = atoms.rho.to_numpy().reshape(4,4)
    for i in range(4):
        text(fig, 144 + 96*i, 213, TAG[i], 11.2, MUTED, True, "center")
        text(fig, 67, 268 + 75*i, TAG[i], 11.2, MUTED, True, "center")
        for j in range(4):
            t = GROUPS[i,j]
            k = KEYS.index(t)
            x, y = 144 + j*96, 268 + i*75
            rect(fig, x-46, y-35, 92, 71, PALE[k])
            text(fig, x, y-12, t, 13, COLOR[k], True, "center")
            text(fig, x, y+12, f"{rho[i,j]:+.4f}".replace("-", "−"), 12, INK, False, "center")
    # The cell order within each row is retained vertically for tied estimates.
    ax = axes(fig, 675, 231, 249, 300)
    ax.set(xlim=(-.27, .66), ylim=(3.5, -.5))
    ax.set_yticks([])
    ax.set_xticks([-.2, 0, .2, .4, .6], ["−0.2", "0", "0.2", "0.4", "0.6"], fontsize=10.3)
    ax.tick_params(pad=7)
    for v in [-.2, 0, .2, .4, .6]:
        ax.axvline(v, lw=1 if not v else .7, color="#A9BDCA" if not v else LIGHT, zorder=0)
    text(fig, 547, 213, "指标", 10.3, MUTED, True)
    text(fig, 799, 213, "Spearman ρ", 10.3, MUTED, True, "center")
    text(fig, 964, 213, "组合 ρ", 10.3, MUTED, True, "center")
    for i, key in enumerate(KEYS):
        y = 268 + i*75
        vals = rho[GROUPS == key]
        check(len(vals)==4, "four atoms")
        text(fig, 547, y-11, key, 13.5, COLOR[i], True)
        text(fig, 547, y+10, LABEL[i], 10.7, INK)
        if i < 3:
            rule(fig, y+37.5, 547, 996, LIGHT)
        ax.scatter(vals, i + np.array([-.254,-.116,.116,.254]), s=40, facecolor="white",
                   edgecolor=COLOR[i], lw=1.5, zorder=3)
        est = gait.loc[key, "rho"]
        ax.scatter(est, i, s=75, marker="D", color=COLOR[i], edgecolor="white", linewidth=.85, zorder=4)
        text(fig, 965, y, fmt(est), 11.7, COLOR[i], True, "center")
    fig.add_artist(Line2D([552/W],[1-175/H], marker="o", ms=6.7, markeredgewidth=1.4,
                          markerfacecolor="white", markeredgecolor=MUTED, linestyle="none",
                          transform=fig.transFigure))
    fig.add_artist(Line2D([713/W],[1-175/H], marker="D", ms=6.7, color=INK,
                          linestyle="none", transform=fig.transFigure))
    text(fig, 565, 175, "单个原子的 ρ", 10.8, MUTED)
    text(fig, 727, 175, "四个原子求和后的 ρ", 10.8, MUTED)
    rule(fig, 570)
    text(fig, 44, 593, f"16 个原子单独检验的最小原始 p 为 {atoms.p_permutation.min():.6f}。B 和 C 的组合相关仅通过事后 Holm3 校正。", 12.5, INK, True)
    text(fig, 44, 618, "R 表示冗余信息，U(V) 表示双脑区信号独有的信息，U(S) 表示脑状态独有的信息，Syn 表示协同信息。颜色和字母表示所属组合。", 10.5, MUTED)
    text(fig, 44, 640, "A 在同一扫描内由全脑共享。B、C、D 取感觉运动区内均值。组合相关使用患者级变化量重新排序，四个单原子的相关系数不可直接相加。", 10.5, MUTED)
    return fig


def save(fig, out):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for t in fig.texts:
        bounds = t.get_window_extent(r)
        check(bounds.x0 > 0 and bounds.x1 < fig.bbox.x1 and bounds.y0 > 0 and
              bounds.y1 < fig.bbox.y1, "text outside page " + t.get_text())
    out.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(out, dpi=DPI, facecolor="white")
    print(out.relative_to(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group-only", action="store_true", help="Use group CSVs only.")
    args = parser.parse_args()
    pair, gait, atoms, corr = group_data()
    if not args.group_only:
        dx, dy = verify_private(pair, gait, atoms, corr)
    group = summary_page(pair, gait)
    detail = atom_page(atoms, gait)
    save(group, PUB / "PhiID_Gait_Summary.png")
    save(detail, PUB / "PhiID_Gait_Atoms.png")
    if not args.group_only:
        scatter = patient_page(dx, dy, gait)
        save(scatter, LOCAL / "PhiID_Gait_Patients.png")
        dest = LOCAL / "PhiID_Gait_Figures.pdf"
        with PdfPages(dest, metadata={"Title":"STN-DBS / ΦID 与步态改善",
                                      "Creator":"gait_figures.py", "CreationDate": None}) as pdf:
            for fig in (scatter, group, detail):
                pdf.savefig(fig)
        check(b"/Subtype /Image" not in dest.read_bytes(), "expected vector pages")
        print(dest.relative_to(ROOT))
    plt.close("all")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
