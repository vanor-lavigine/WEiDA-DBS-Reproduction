"""Public figure suite using only group-level summaries and spatial templates."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.ticker import PercentFormatter
import numpy as np

from pooled_comparison import FIXED_CLINICAL_ENDPOINTS


METHODS = ("Five-fold", "Pooled")
PALETTE = ("#355481", "#00816d")
INK = "#17304a"
MUTED = "#4c6072"
STATES = ["M1", "M2", "M3", "M4"]
CONDITIONS = ("HC", "OFF", "ON")
FIGURE_NAMES = (
    "Figure_01_Template_Spatial_Comparison.png",
    "Figure_02_Yeo7_Network_Profile.png",
    "Figure_03_Duration_Conditions_and_Contrasts.png",
    "Figure_04_M4_HC_Distance.png",
    "Figure_05_Transition_Matrices.png",
    "Figure_06_Transition_Omnibus_Vector.png",
    "Figure_07_Clinical_Associations.png",
)


def save(fig, output, index):
    fig.savefig(output / FIGURE_NAMES[index], dpi=160, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


def intervals(ax, positions, means, low, high, color, *, label=None, vertical=False):
    if vertical:
        ax.vlines(positions, low, high, color=color, linewidth=1.3, alpha=.82)
        ax.scatter(positions, means, color=color, s=23, label=label, zorder=3)
    else:
        ax.hlines(positions, low, high, color=color, linewidth=1.3, alpha=.82)
        ax.scatter(means, positions, color=color, s=24, label=label, zorder=3)


def template_figure(result, matching, output):
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 6.2), sharex=True, sharey=True, layout="constrained")
    roi_names = result["roi_names"]
    table = result["templates"]
    x = np.arange(1, len(roi_names) + 1)
    for index, ax in enumerate(axs.flat):
        state = index + 1
        template = table.loc[table.state.eq(state)].set_index("fold")
        frozen = template.loc[range(5), roi_names].to_numpy(dtype=float)
        pooled = template.loc[-1, roi_names].to_numpy(dtype=float)
        record = matching.iloc[index]
        ax.fill_between(x, frozen.min(axis=0), frozen.max(axis=0), color=PALETTE[0], alpha=.13,
                        edgecolor="none", label="Five-fold span" if index == 0 else None)
        ax.plot(x, frozen[0], color=PALETTE[0], linewidth=1.35, label="Fold 0" if index == 0 else None)
        ax.plot(x, pooled, color=PALETTE[1], linewidth=1.05, label="Pooled" if index == 0 else None)
        ax.axhline(0, color="#a2adb8", linewidth=.65)
        status = "" if bool(record.qualified) else " · match below gate"
        ax.set_title(f"M{state}   |r| = {record.abs_correlation:.3f}{status}", loc="left")
        ax.set(xlim=(1, len(roi_names)))
    axs[0, 0].legend(loc="lower left", fontsize=8, ncols=3, frameon=False)
    fig.supxlabel("AAL78 parcel index")
    fig.supylabel("Signed spatial weight")
    fig.suptitle("Spatial templates across training designs", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 0)


def network_figure(result, output):
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.2), sharex=True, layout="constrained")
    selected = ("Visual", "Somatomotor", "Dorsal Attention", "Ventral Attention", "Limbic",
                "Frontoparietal", "Default", "Unmapped Cortex")
    display = ("Visual", "Somatomotor", "Dorsal attn.", "Ventral attn.", "Limbic",
               "Frontoparietal", "Default", "Unmapped cortex")
    profiles = result["profiles"]
    marks = np.arange(len(selected))[::-1]
    field = "squared_share_whole_template"
    for index, ax in enumerate(axs.flat):
        group = profiles.loc[profiles.state.eq(index + 1)].set_index("category").loc[list(selected)]
        intervals(ax, marks + .12, group[f"five_fold_mean_{field}"], group[f"five_fold_min_{field}"],
                  group[f"five_fold_max_{field}"], PALETTE[0], label="Five-fold mean and range")
        ax.scatter(group[f"pooled_{field}"], marks - .12, s=24, color=PALETTE[1], label="Pooled", zorder=3)
        status = "" if group.fold0_match_qualified.all() else " (match below gate)"
        ax.set_title(f"M{index + 1}{status}", loc="left")
        ax.set_yticks(marks, display)
        ax.xaxis.set_major_formatter(PercentFormatter(1))
        ax.grid(axis="x", color="#e5e9ed", linewidth=.65)
        if index == 0:
            ax.legend(loc="upper right", fontsize=8, frameon=False)
    fig.supxlabel("Share of squared weight in the whole template")
    fig.suptitle("Yeo7 spatial annotation", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 1)


def duration_figure(tables, output):
    original_off = tables.read("OFF_HC_Duration_Comparisons.csv", kind="offhc")
    pooled_off = tables.read("OFF_HC_Scalar_Comparisons.csv", kind="pooled")
    pooled_off = pooled_off.loc[pooled_off.variant.eq("original_common")]
    fig = plt.figure(figsize=(10.2, 6.8), layout="constrained")
    grid = fig.add_gridspec(2, 6, height_ratios=(1, 1.1))
    axs = [fig.add_subplot(grid[0, start:start + 2]) for start in (0, 2, 4)]
    contrasts = [fig.add_subplot(grid[1, start:start + 3]) for start in (0, 3)]
    x = np.arange(4)
    maximum = 0.
    for offset, color, kind, name, off in zip((-.10, .10), PALETTE, ("frozen", "pooled"), METHODS,
                                              (original_off, pooled_off), strict=True):
        paired = tables.rounds(1, "Duration_Paired_Results", kind).set_index("endpoint").loc[STATES]
        independent = off.set_index("duration").loc[[f"duration_{i}" for i in range(1, 5)]]
        for index, (ax, condition, means) in enumerate(zip(axs, CONDITIONS, (
                independent.mean_s_hc, independent.mean_s_off, paired.on_mean), strict=True)):
            ax.scatter(x + offset, means.to_numpy(), s=34, color=color, label=name if index == 0 else None)
            maximum = max(maximum, means.max())
            ax.set(title=condition)
            ax.set_xticks(x, STATES)
            ax.grid(axis="y", color="#e5e9ed", linewidth=.65)
        intervals(contrasts[0], x + offset, independent.effect_s, independent.ci95_low_s,
                  independent.ci95_high_s, color)
        intervals(contrasts[1], x + offset, paired.mean_change, paired.ci95_low, paired.ci95_high, color)
    for ax in axs:
        ax.set_ylim(0, 1.16 * maximum)
    for axes, title in zip(contrasts, ("OFF − HC", "ON − OFF"), strict=True):
        axes.set_title(title, loc="left")
        axes.axvline(0, color="#a2adb8", linewidth=.75)
        axes.set_yticks(x, STATES)
        axes.invert_yaxis()
        axes.set_xlabel("Mean difference (s), 95% CI")
        axes.grid(axis="x", color="#e5e9ed", linewidth=.65)
    axs[0].set_ylabel("Mean duration (s)")
    axs[0].legend(loc="upper left", fontsize=8, frameon=False)
    fig.suptitle("State duration by condition and contrast", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 2)


def distance_figure(tables, output):
    fig, (ax, effect) = plt.subplots(1, 2, figsize=(8.8, 3.8), layout="constrained")
    for index, (method, color, kind) in enumerate(zip(METHODS, PALETTE, ("frozen", "pooled"), strict=True)):
        row = tables.rounds(2, "M4_HC_Reference_Summary", kind).iloc[0]
        positions = np.arange(2) + (-.14 if index == 0 else .14)
        ax.bar(positions, [row.off_distance_mean_s, row.on_distance_mean_s], width=.25, color=color, label=method)
        intervals(effect, index, row.distance_change_mean_s, row.ci95_low_s, row.ci95_high_s, color)
        effect.annotate(f"{int(row.n_closer)}/{int(row.n_pairs)} closer",
                        xy=(row.distance_change_mean_s, index), xytext=(0, 11),
                        textcoords="offset points", ha="center", fontsize=8, color=MUTED)
    ax.set_xticks(np.arange(2), ["OFF", "ON"])
    ax.set_ylabel("Mean absolute distance (s)")
    ax.set_title("Distance to HC M4 duration center", loc="left")
    ax.legend(loc="upper right", fontsize=8, frameon=False)
    effect.axvline(0, color="#a2adb8", linewidth=.75)
    effect.set_yticks(np.arange(2), METHODS)
    effect.set_ylim(1.5, -.5)
    effect.set_title("Within-patient distance reduction", loc="left")
    effect.set_xlabel("OFF distance minus ON distance (s), 95% CI")
    fig.suptitle("M4 duration relative to the HC reference", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 3)


def transition_figure(tables, output):
    fig, axs = plt.subplots(2, 3, figsize=(10.6, 6.7), sharex=True, sharey=True, layout="constrained")
    for method, kind, row in zip(METHODS, ("frozen", "pooled"), axs, strict=True):
        data = tables.rounds(4, "Transition_Probability_WEiDA", kind)
        for i, (condition, ax) in enumerate(zip(CONDITIONS, row, strict=True)):
            probabilities = (data.loc[data.condition.eq(condition)]
                             .pivot(index="from_state", columns="to_state", values="mean").loc[STATES, STATES])
            image = ax.imshow(probabilities.to_numpy(), cmap="Blues", vmin=0, vmax=1)
            ax.set_title(f"{method}     {condition}", loc="left")
            ax.set_xticks(range(4), STATES)
            ax.set_yticks(range(4), STATES)
            if i == 0:
                ax.set_ylabel("Origin")
            for source in range(4):
                for destination in range(4):
                    value = probabilities.iloc[source, destination]
                    ax.text(destination, source, f"{value:.1%}", ha="center", va="center", fontsize=8,
                            color="white" if value >= .55 else INK)
    legend = fig.colorbar(image, ax=axs, shrink=.83)
    legend.ax.yaxis.set_major_formatter(PercentFormatter(1))
    fig.supxlabel("Next valid frame state")
    fig.suptitle("Mean 4 × 4 transition probabilities, including self-loops", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 4)


def omnibus_figure(tables, output):
    fig, ax = plt.subplots(figsize=(8.5, 5.8), layout="constrained")
    labels = []
    for method, color, kind, offset in zip(METHODS, PALETTE, ("frozen", "pooled"), (-.12, .12), strict=True):
        vector = tables.rounds(5, "Omnibus_Transition_Vector", kind)
        overview = tables.rounds(5, "Omnibus_Transition_Results", kind).iloc[0]
        intervals(ax, np.arange(len(vector)) + offset, 100 * vector.mean_difference, 100 * vector.ci95_low,
                  100 * vector.ci95_high, color, label=f"{method}  Wald {overview.wald_statistic:.1f}, P = {overview.raw_p:.4g}")
        labels = [edge.replace("->", " → ") for edge in vector.edge]
    ax.axvline(0, color="#a2adb8", linewidth=.75)
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.invert_yaxis()
    ax.set_xlabel("ON − OFF transition probability (percentage points), pointwise 95% CI")
    ax.legend(loc="lower right", fontsize=8, frameon=False)
    ax.grid(axis="x", color="#e5e9ed", linewidth=.65)
    fig.suptitle("12-dimensional transition comparison", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 5)


def clinical_figure(tables, output):
    fig, axs = plt.subplots(3, 2, figsize=(10.1, 10), height_ratios=(1, 1, 3.3), layout="constrained")
    specs = ((1, "Duration_Motor_Associations", "Duration and absolute improvement"),
             (3, "Coverage_Clinical_Rate_Associations", "Coverage and improvement rate"),
             (4, "Transition_Clinical_Associations", "Transition and absolute improvement"))
    endpoints = list(FIXED_CLINICAL_ENDPOINTS)
    display = ["Total", "Rigidity", "Bradykinesia", "Tremor", "Gait / balance"]
    cmap = matplotlib.colormaps["RdBu_r"].copy()
    cmap.set_bad("#cbd2d8")
    for plot_row, (stage, name, label) in zip(axs, specs, strict=True):
        for ax, method, kind in zip(plot_row, METHODS, ("frozen", "pooled"), strict=True):
            correlations = tables.rounds(stage, name, kind)
            if stage == 4:
                correlations = correlations.assign(state=correlations.from_state + " → " + correlations.to_state)
                rows = [f"{src} → {dst}" for src in STATES for dst in STATES]
            else:
                rows = STATES
            columns = "behavior" if stage == 1 else "clinical_endpoint"
            values = correlations.pivot(index="state", columns=columns, values="rho").loc[rows, endpoints]
            adjusted = correlations.pivot(index="state", columns=columns, values="fdr_q").loc[rows, endpoints]
            image = ax.imshow(values, norm=colors.Normalize(vmin=-1, vmax=1), cmap=cmap, aspect="auto")
            ax.set_title(f"{method}  ·  {label}", loc="left", fontsize=10)
            ax.set_xticks(range(len(display)), display, fontsize=8)
            ax.set_yticks(range(len(rows)), rows, fontsize=8)
            for y, x in np.ndindex(values.shape):
                rho = values.iloc[y, x]
                star = "*" if adjusted.iloc[y, x] < .05 else ""
                ax.text(x, y, f"{rho:.2f}{star}" if np.isfinite(rho) else "NA", ha="center", va="center", fontsize=7,
                        color="white" if abs(rho) >= .53 else INK)
    fig.colorbar(image, ax=axs, shrink=.80, label="Spearman ρ")
    fig.suptitle("Clinical association profiles · * marks adjusted q < 0.05", color=INK, fontsize=14, fontweight="bold")
    save(fig, output, 6)


def build_figures(tables, network, matching):
    output = tables.experiment / "figures"
    output.mkdir(exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.labelcolor": INK, "axes.titlecolor": INK, "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED}):
        template_figure(network, matching, output)
        network_figure(network, output)
        duration_figure(tables, output)
        distance_figure(tables, output)
        transition_figure(tables, output)
        omnibus_figure(tables, output)
        clinical_figure(tables, output)
