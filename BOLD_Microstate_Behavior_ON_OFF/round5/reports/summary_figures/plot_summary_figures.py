"""Render the six Round 1–5 report figures from published aggregate results.

Run this file with Python, Matplotlib, NumPy, pandas, and a Chinese font.
Figure 1 reads the pinned public Markdown report from the local Git object store.
For a shallow clone, fetch origin report/behavior-offhc or pass its downloaded
Behavior_OFF_HC_Report.md with --off-hc-report. All remaining tables are in this tree.
"""

import argparse
from itertools import takewhile
from pathlib import Path
import re
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
ROUND5 = HERE.parents[1]
MODULE = ROUND5.parent
OFF_HC_SOURCE = (
    "ddfb95da200fabcb5b84b0663ad5bf074e52a080:" "BOLD_Microstate_Behavior_OFF_HC/reports/Behavior_OFF_HC_Report.md"
)
STATES = ["M1", "M2", "M3", "M4"]
INK, MUTED, GRID = "#213541", "#50656D", "#D6E0E2"
HC, OFF, ON = "#448876", "#B9753D", "#386D91"
POS, NEG = "#B56D32", "#417B9C"


def configure_font():
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC", "WenQuanYi Zen Hei"):
        try:
            font_manager.findfont(family, fallback_to_default=False)
        except ValueError:
            continue
        plt.rcParams.update(
            {
                "font.family": family,
                "font.size": 11,
                "axes.labelcolor": INK,
                "text.color": INK,
                "xtick.color": MUTED,
                "ytick.color": MUTED,
                "axes.edgecolor": GRID,
                "axes.linewidth": 0.8,
            }
        )
        return
    raise RuntimeError("Install a Simplified Chinese font such as Noto Sans CJK SC.")


def canvas(title, subtitle, height=4.2):
    fig = plt.figure(figsize=(11, height), facecolor="white")
    fig.text(0.06, 0.915, title, weight="bold", fontsize=18, va="center")
    fig.text(0.06, 0.812, subtitle, fontsize=10.5, color=MUTED, va="center")
    fig.add_artist(Line2D([0.06, 0.955], [0.755, 0.755], transform=fig.transFigure, color=GRID, lw=0.8))
    return fig


def axis(fig, rect, grid="x"):
    ax = fig.add_axes(rect)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(length=0, pad=5)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.7)
    return ax


def signed(value):
    return f"{value:+.2f}".replace("-", "−")


def panel(fig, x, title):
    fig.text(x, 0.673, title, va="center", fontsize=12.5, weight="bold")


def whisker(ax, y, mean, low, high, color, filled=True):
    ax.hlines(y, low, high, color=color, lw=2.1)
    ax.vlines([low, high], y - 0.08, y + 0.08, color=color, lw=1.1)
    ax.scatter(mean, y, s=52, facecolor=color if filled else "white", edgecolor=color, lw=1.4, zorder=3)


def source_table(markdown, first_columns):
    lines = markdown.splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith(first_columns))
    rows = [
        line.strip("|").replace("**", "").replace("−", "-").split("|")
        for line in takewhile(lambda line: line.startswith("|"), lines[header + 2 :])
    ]
    table = {row[0].strip(): [c.strip() for c in row[1:]] for row in rows}
    if list(table) != STATES:
        raise ValueError(f"Unexpected state rows in {first_columns}")
    return table


def off_hc_duration(report):
    original = source_table(report, "| 状态 | 原窗 OFF 均值")
    censored = source_table(report, "| 状态 | 固定 FD 删帧 OFF")
    fig = canvas(
        "M4 的平均持续时间在 OFF 组更长", "25 名 OFF 患者与 15 名健康对照独立比较。每个窗口的四态分别作 BH 校正。"
    )
    summary = pd.read_csv(MODULE.parent / "V4_Microstate_Statistical_Significance/results/Duration_Results.csv")
    summary = summary.loc[summary.contrast.eq("OFF-HC")].set_index("state", verify_integrity=True).loc[STATES]
    assert summary.group_a.eq("OFF").all() and summary.group_b.eq("HC").all()
    assert summary.n_a.eq(25).all() and summary.n_b.eq(15).all()
    panel(fig, 0.06, "A   四个状态的持续时间分布")
    panel(fig, 0.545, "B   两个窗口中的 M4 均值差")
    ax = axis(fig, [0.119, 0.19, 0.335, 0.375], grid="y")
    for x, state in enumerate(STATES, 1):
        row = summary.loc[state]
        published_means = [float(cell.split("±")[0]) for cell in original[state][:2]]
        np.testing.assert_allclose([row.mean_a, row.mean_b], published_means, atol=0.005)
        for offset, group, suffix, shade in [(-0.16, "HC", "b", HC), (0.16, "OFF", "a", OFF)]:
            mid = x + offset
            low, median, high, mean = [row[f"{stat}_{suffix}"] for stat in ["q1", "median", "q3", "mean"]]
            ax.bar(
                mid,
                high - low,
                bottom=low,
                width=0.25,
                facecolor=colors.to_rgba(shade, 0.32),
                edgecolor=shade,
                label=group if x == 1 else None,
            )
            ax.hlines(median, mid - 0.125, mid + 0.125, color=shade, lw=1.7)
            ax.scatter(mid, mean, s=27, facecolor="white", edgecolor=shade, lw=1.3, zorder=3)
    ax.set(
        xlim=(0.53, 4.47),
        ylim=(4.6, 16),
        yticks=[5, 8, 11, 14],
        xticks=range(1, 5),
        xticklabels=STATES,
        ylabel="持续时间（秒）",
    )
    ax.legend(
        loc="upper left", ncol=2, frameon=False, borderaxespad=0, fontsize=9, handlelength=1.0, handletextpad=0.4
    )
    bx = axis(fig, [0.653, 0.19, 0.265, 0.375])
    for y, row, col in [(1, original["M4"], 2), (0, censored["M4"], 0)]:
        mean, low, high = map(float, re.findall(r"[-+]?\d+(?:\.\d+)?", row[col]))
        whisker(bx, y, mean, low, high, ON)
        bx.text(mean, y + 0.16, f"{signed(mean)} 秒   q = {row[-1]}", ha="center", fontsize=9.5)
    bx.axvline(0, lw=0.9, color=MUTED)
    bx.set(
        xlim=(-0.2, 6.6),
        xticks=[0, 2, 4, 6],
        ylim=(-0.45, 1.58),
        yticks=[1, 0],
        yticklabels=["原共同窗", "固定删帧窗"],
        xlabel="OFF−HC 均值差与 95% 区间（秒）",
    )
    return fig


def paired_duration():
    data = pd.read_csv(MODULE / "results/Duration_Paired_Results.csv").set_index("endpoint").loc[STATES]
    assert data.n.eq(25).all() and data.bh_family_size.eq(4).all()
    np.testing.assert_allclose(data.mean_change, data.on_mean - data.off_mean)
    fig = canvas(
        "ON 条件下，M2 和 M4 的连续停留时间缩短",
        "25 名患者的配对变化。左图横线为均差的 95% 自助区间，实心点表示通过四态 BH 校正。",
    )
    panel(fig, 0.06, "A   ON−OFF 的平均差值")
    panel(fig, 0.610, "B   每个状态中缩短和延长的人数")
    ax = axis(fig, [0.103, 0.19, 0.327, 0.385])
    ax.axvline(0, color=MUTED, lw=1, ls="--")
    ax.set(
        xlim=(-5.25, 3.1),
        xticks=[-4, -2, 0, 2],
        ylim=(-0.6, 3.6),
        yticks=[3, 2, 1, 0],
        yticklabels=STATES,
        xlabel="配对差值（秒）",
    )
    bx = axis(fig, [0.658, 0.19, 0.279, 0.385], grid=None)
    bx.set(
        xlim=(0, 25),
        xticks=[0, 5, 10, 15, 20, 25],
        ylim=(-0.6, 3.6),
        yticks=[3, 2, 1, 0],
        yticklabels=STATES,
        xlabel="患者数",
    )
    for y, (_, row) in zip(range(3, -1, -1), data.iterrows()):
        sig = row.fdr_q < 0.05
        color = ON if sig else "#73878D"
        whisker(ax, y, row.mean_change, row.ci95_low, row.ci95_high, color, sig)
        ax.text(
            1.025,
            y,
            f"{signed(row.mean_change)} / {row.fdr_q:.4g}",
            transform=ax.get_yaxis_transform(),
            fontsize=9,
            va="center",
            color=color,
        )
        start = 0
        for count, shade, label, txt in [
            (row.n_decreased, ON, "缩短", "white"),
            (row.n_unchanged, GRID, "持平", INK),
            (row.n_increased, "#E4CAA9", "延长", INK),
        ]:
            if count:
                bx.barh(y, count, left=start, height=0.59, color=shade, edgecolor="white", lw=0.7)
                bx.text(
                    start + count / 2, y, f"{label} {count:.0f}", va="center", ha="center", color=txt, fontsize=9.5
                )
            start += count
        assert start == row.n
    ax.text(1.025, 1.035, "均差 / BH4 q", transform=ax.transAxes, color=MUTED, fontsize=9)
    return fig


def reference_distance():
    row = pd.read_csv(MODULE / "round2/results/M4_HC_Reference_Summary.csv").iloc[0]
    assert row.n_closer + row.n_unchanged + row.n_farther == row.n_pairs
    np.testing.assert_allclose(row.off_distance_mean_s - row.on_distance_mean_s, row.distance_change_mean_s)
    fig = canvas(
        "ON 时，更多患者的 M4 持续时间向健康参照靠近",
        f"以 {int(row.n_hc)} 名健康对照的 M4 均值 {row.hc_center_s:.2f} 秒为参照，先逐人计算绝对距离，再比较 OFF 和 ON。",
    )
    panel(fig, 0.06, "A   患者到健康参照的平均距离")
    panel(fig, 0.565, "B   距离变近或变远的人数")
    ax = axis(fig, [0.115, 0.23, 0.328, 0.325])
    for y, value, color in [(1, row.off_distance_mean_s, OFF), (0, row.on_distance_mean_s, ON)]:
        ax.barh(y, value, height=0.50, color=color)
        ax.text(value + 0.09, y, f"{value:.2f}", va="center", weight="bold")
    ax.set(
        xlim=(0, 5.45),
        xticks=[0, 1, 2, 3, 4, 5],
        ylim=(-0.45, 1.45),
        yticks=[1, 0],
        yticklabels=["OFF", "ON"],
        xlabel="平均绝对距离（秒）",
    )
    bx = axis(fig, [0.57, 0.30, 0.36, 0.165], grid=None)
    start = 0
    for count, label, color in [
        (row.n_closer, "更近", ON),
        (row.n_unchanged, "持平", GRID),
        (row.n_farther, "更远", "#E4CAA9"),
    ]:
        if count:
            bx.barh(0, count, left=start, height=0.65, color=color, edgecolor="white")
            bx.text(
                start + count / 2,
                0,
                f"{label} {int(count)} 人",
                ha="center",
                va="center",
                color="white" if label == "更近" else INK,
                weight="bold",
            )
        start += count
    bx.set(xlim=(0, row.n_pairs), ylim=(-0.45, 0.45), yticks=[], xticks=[0, 5, 10, 15, 20, 25], xlabel="患者数")
    fig.text(
        0.115,
        0.065,
        f"平均距离减少 {row.distance_change_mean_s:.2f} 秒（95% 自助区间 {row.ci95_low_s:.2f}–{row.ci95_high_s:.2f}）。",
        color=MUTED,
        fontsize=10,
    )
    return fig


def paint_matrix(ax, values, norm, cmap, difference=False):
    image = ax.imshow(np.ma.masked_invalid(values), cmap=cmap, norm=norm, interpolation="nearest")
    for i, j in np.ndindex(values.shape):
        value = values[i, j]
        if np.isnan(value):
            text, color = "—", "#99A6A7"
        else:
            text = f"{value:+.1f}".replace("-", "−") if difference else f"{value:.1f}"
            luma = np.dot(cmap(norm(value))[:3], [0.2126, 0.7152, 0.0722])
            color = "white" if luma < 0.5 else INK
        ax.text(j, i, text, ha="center", va="center", fontsize=10.2, color=color)
    ax.set(xticks=range(4), xticklabels=STATES, yticks=range(4), yticklabels=STATES)
    ax.set_xticks(np.arange(-0.5, 4), minor=True)
    ax.set_yticks(np.arange(-0.5, 4), minor=True)
    ax.grid(which="minor", color="white", lw=1)
    ax.tick_params(which="both", length=0, pad=3, labelsize=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return image


def transition_matrices():
    edges = pd.read_csv(ROUND5 / "results/Omnibus_Transition_Vector.csv")
    omni = pd.read_csv(ROUND5 / "results/Omnibus_Transition_Results.csv").query("scope=='fixed_primary'").iloc[0]
    assert len(edges) == omni.dimensions == 12 and edges.n_pairs.eq(omni.n_pairs).all()
    assert set(zip(edges.from_state, edges.to_state)) == {(i, j) for i in STATES for j in STATES if i != j}
    np.testing.assert_allclose(edges.mean_on - edges.mean_off, edges.mean_difference)
    fig = canvas(
        "四态之间的 12 条转移路径在 ON 与 OFF 间整体改变",
        f"{int(omni.n_pairs)} 对患者，联合 Wald 统计量 {omni.wald_statistic:.3f}，"
        f"{int(omni.permutations):,} 次置换，整体 P = {omni.raw_p:.5f}。",
        4.55,
    )
    seq = colors.LinearSegmentedColormap.from_list("prob", ["#F2F7F1", "#BFDCCF", "#70B39F", "#337C76", "#174B58"])
    div = colors.LinearSegmentedColormap.from_list(
        "change", ["#366B8B", "#ACCAD6", "#F7F6F1", "#E9C1A0", "#A75F34"]
    )
    for cmap in (seq, div):
        cmap.set_bad("#EDF0EF")
    for index, (col, title) in enumerate(
        [("mean_off", "OFF（%）"), ("mean_on", "ON（%）"), ("mean_difference", "ON−OFF（百分点）")]
    ):
        ax = fig.add_axes([0.101 + 0.31 * index, 0.225, 0.179, 0.433])
        mat = 100 * edges.pivot(index="from_state", columns="to_state", values=col).reindex(
            index=STATES, columns=STATES
        )
        difference = col == "mean_difference"
        image = paint_matrix(
            ax,
            mat.to_numpy(),
            colors.Normalize(-6, 6) if difference else colors.Normalize(0, 18),
            div if difference else seq,
            difference,
        )
        ax.set_title(title, fontsize=12, weight="bold", pad=5)
        if index:
            cax = fig.add_axes([0.724, 0.13, 0.175, 0.020] if difference else [0.149, 0.13, 0.410, 0.020])
            bar = fig.colorbar(
                image, cax=cax, orientation="horizontal", ticks=[-6, 0, 6] if difference else [0, 6, 12, 18]
            )
            bar.outline.set_visible(False)
            bar.ax.tick_params(length=0, labelsize=8.5, pad=2)
    fig.text(
        0.06, 0.027, "行是当前状态，列是下一帧状态。灰格为自循环，保留在概率分母中。", fontsize=9.6, color=MUTED
    )
    return fig


def m4_entry_exit(effects):
    fig = canvas(
        "M4 自循环减少，进入与退出的变化取决于路径",
        "25 对患者。从各来源状态出发的概率和已经离开 M4 后的去向使用不同的分母。",
        4.35,
    )
    for x, title in [
        (0.06, "A   下一帧仍在 M4"),
        (0.365, "B   进入 M4 的配对变化"),
        (0.665, "C   离开 M4 后的去向"),
    ]:
        panel(fig, x, title)
    ax = axis(fig, [0.105, 0.24, 0.185, 0.32])
    loop = effects.loc["P44"]
    for y, value, color in [(1, 100 * loop.mean_b, OFF), (0, 100 * loop.mean_a, ON)]:
        ax.barh(y, value, height=0.50, color=color)
        ax.text(value - 2, y, f"{value:.2f}%", va="center", ha="right", color="white", fontsize=10)
    ax.set(
        xlim=(0, 100),
        xticks=[0, 50, 100],
        ylim=(-0.45, 1.45),
        yticks=[1, 0],
        yticklabels=["OFF", "ON"],
        xlabel="自循环概率（%）",
    )
    bx = axis(fig, [0.434, 0.24, 0.172, 0.32])
    bx.axvline(0, color=MUTED, lw=1)
    for y, key in zip([2, 1, 0], ["P14", "P24", "P34"]):
        v = float(100 * effects.at[key, "mean_diff"])
        bx.hlines(y, min(0, v), max(0, v), lw=2, color=NEG if v < 0 else POS)
        bx.scatter(v, y, s=36, color=NEG if v < 0 else POS, zorder=3)
        bx.annotate(signed(v), (v, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=9)
    bx.set(
        xlim=(-6.9, 3.0),
        xticks=[-6, -3, 0, 3],
        ylim=(-0.45, 2.65),
        yticks=[2, 1, 0],
        yticklabels=["M1→M4", "M2→M4", "M3→M4"],
        xlabel="ON−OFF（百分点）",
    )
    cx = axis(fig, [0.703, 0.24, 0.248, 0.32], grid=None)
    for y, col in [(1, "mean_b"), (0, "mean_a")]:
        start = 0
        for j, shade in enumerate(["#E3B888", "#B2C3D7", "#A2C8BB"], 1):
            v = 100 * effects.at[f"P4{j}_exit", col]
            cx.barh(y, v, left=start, height=0.70, color=shade, edgecolor="white", lw=0.7)
            cx.text(start + v / 2, y, f"M{j}\n{v:.1f}%", ha="center", va="center", fontsize=9)
            start += v
        np.testing.assert_allclose(start, 100)
    cx.set(
        xlim=(0, 100),
        xticks=[0, 50, 100],
        ylim=(-0.50, 1.50),
        yticks=[1, 0],
        yticklabels=["OFF", "ON"],
        xlabel="退出后的去向比例（%）",
    )
    p41 = effects.loc["P41"]
    fig.text(
        0.06,
        0.065,
        f"若计入全部从 M4 出发的帧对，M4→M1 的概率为 OFF {100*p41.mean_b:.2f}%、ON {100*p41.mean_a:.2f}%。"
        "进入与退出的变化方向为描述性结果。",
        fontsize=9.5,
        color=MUTED,
    )
    return fig


def m4_coverage(effects):
    coverage = effects.loc["coverage"]
    initial, final = 100 * coverage.mean_b, 100 * coverage.mean_a
    duration = 100 * effects.at["coverage_duration_component", "mean_diff"]
    occurrence = 100 * effects.at["coverage_occurrence_component", "mean_diff"]
    net = 100 * coverage.mean_diff
    np.testing.assert_allclose([duration + occurrence, final - initial], [net, net])
    fig = canvas(
        "M4 占用率下降的主要分量是每次停留时间缩短",
        f"25 对患者逐人分解后取均值。驻留时间贡献 {signed(duration)} 个百分点，出现率贡献 {signed(occurrence)} 个百分点。",
        4.4,
    )
    ax = axis(fig, [0.11, 0.207, 0.78, 0.455], grid="y")
    middle = initial + duration
    bars = [(0, 0, initial, OFF), (1, initial, middle, NEG), (2, middle, final, "#DDAC76"), (3, 0, final, ON)]
    for x, lo, hi, col in bars:
        ax.bar(x, hi - lo, bottom=lo, width=0.52, color=col, zorder=2)
    for i, y in enumerate([initial, middle, final]):
        ax.hlines(y, i + 0.26, i + 0.74, color=MUTED, lw=1, ls=":")
    for x, y, t in [
        (0, initial, f"{initial:.2f}%"),
        (1, initial, signed(duration)),
        (2, final, signed(occurrence)),
        (3, final, f"{final:.2f}%"),
    ]:
        ax.text(x, y + 1.2, t, va="bottom", ha="center", weight="bold", fontsize=12)
    ax.set(
        xlim=(-0.58, 3.58),
        ylim=(0, 44),
        xticks=range(4),
        xticklabels=["OFF 占用率", "驻留时间分量", "出现率分量", "ON 占用率"],
        yticks=[0, 10, 20, 30, 40],
        ylabel="M4 占用率（%）",
    )
    fig.text(
        0.11,
        0.063,
        f"净变化 {signed(net)} 个百分点。两端柱为占用率，中间柱为两项相加得到的变化分量。",
        fontsize=10,
        color=MUTED,
    )
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--off-hc-report", type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    configure_font()
    if args.off_hc_report:
        report = args.off_hc_report.read_text(encoding="utf-8-sig")
    else:
        report = subprocess.check_output(["git", "-C", str(MODULE.parent), "show", OFF_HC_SOURCE]).decode(
            "utf-8-sig"
        )
    effects = (
        pd.read_csv(ROUND5 / "results/M4_Dynamics_Paired_Effects.csv")
        .query("contrast=='ON-OFF'")
        .set_index("metric", verify_integrity=True)
    )
    assert effects.n_pairs.eq(25).all()
    figures = [
        ("01_off_hc_duration", off_hc_duration(report)),
        ("02_on_off_duration", paired_duration()),
        ("03_m4_hc_distance", reference_distance()),
        ("04_transition_matrices", transition_matrices()),
        ("05_m4_entry_exit", m4_entry_exit(effects)),
        ("06_m4_coverage", m4_coverage(effects)),
    ]
    args.output.mkdir(parents=True, exist_ok=True)
    for name, fig in figures:
        fig.savefig(args.output / (name + ".png"), dpi=175, facecolor="white", metadata={"Software": "Matplotlib"})
        plt.close(fig)


if __name__ == "__main__":
    main()
