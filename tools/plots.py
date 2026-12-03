"""Plots for benchmark results of runs with multiple tools."""

import os
import re
import zlib
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


# Colors are a function of the tool name in the data only, so a tool has the
# same color in every plot, whatever other tools are shown next to it.
#: Peak RAM and GPU memory in MiB, see RAM_COL and GPU_MEM_COL in
#: summarize.py.
RAM_COL = "max_rss"
GPU_MEM_COL = "max_gpu_mem"

#: Line spacing of the multi-line runtime labels (matplotlib default 1.2).
LABEL_LINESPACING = 1.35

#: Style of the VRAM line of a runtime label, which sets it apart from the
#: RAM line above it without spelling out "VRAM".
VRAM_STYLE = dict(color="#1f5fbf", fontstyle="italic")

PALETTE = sns.color_palette("deep") + sns.color_palette("tab20b")[0::4]

# Fixed palette slots of known tools, so that they never share a color.
TOOL_COLOR_INDEX = {
    "learnMSA": 0,
    "learnMSA2": 1,
    "learnMSA_struct": 4,
    "learnMSA2_struct": 9,
    "famsa": 2,
    "clustalo": 5,
    "kalign": 6,
    "mafft": 7,
    "mafft_dpparttree": 7,
    "mafft_3Di": 8,
    "muscle_super5": 3,
    "t-coffee": 10,
    "foldmason": 11,
    "muscle_3d": 12,
    "muscle_3d_super7": 13,
}


def tint(color: Tuple[float, float, float],
         factor: float = 0.45) -> Tuple[float, float, float]:
    """``color`` mixed with white, keeping ``factor`` of the color. Used
    instead of alpha so that overlaid bars stay opaque and vivid."""
    return tuple(1 - (1 - c) * factor for c in color)


def tool_color(tool: str) -> Tuple[float, float, float]:
    """The color of a tool, given by its name in the data. Unknown tools get
    a color from a stable hash of their name, which may coincide with the
    color of another tool."""
    index = TOOL_COLOR_INDEX.get(tool)
    if index is None:
        index = zlib.crc32(tool.encode()) % len(PALETTE)
    return PALETTE[index]


def tool_palettes(
    tools: List[str], tool_name_map: Optional[dict] = None,
) -> Tuple[Dict[str, tuple], Dict[str, tuple]]:
    """Tinted and full colors of ``tools`` keyed by their display names."""
    light, full = {}, {}
    for tool in tools:
        name = tool_name_map.get(tool, tool) if tool_name_map else tool
        full[name] = tool_color(tool)
        light[name] = tint(full[name])
    return light, full


def replica_means(data: pd.DataFrame, col: str) -> Dict[str, np.ndarray]:
    """Per tool, the mean of ``col`` over all rows (families) of each replica.

    Only tools with at least two replicas are returned, so a tool without
    replicas, or a dataframe without a ``replica`` column, gets no error bar.
    """
    if "replica" not in data.columns:
        return {}
    per_replica = data.groupby(["tool", "replica"])[col].mean().dropna()
    result = {}
    for tool, values in per_replica.groupby(level="tool"):
        if len(values) >= 2:
            result[tool] = values.to_numpy()
    return result


def draw_replica_errors(
    ax: plt.Axes, data: pd.DataFrame, col: str, display_order: List[str],
) -> None:
    """Draw, at the top of each bar of ``col``, the error of the replicas: the
    sample standard deviation of the per-replica means over all families, as
    an error bar, together with the individual replica means as dots."""
    bar_heights = data.groupby("tool")[col].mean()
    per_tool = replica_means(data, col)
    for i, tool in enumerate(display_order):
        values = per_tool.get(tool)
        if values is None:
            continue
        ax.errorbar(
            i, bar_heights[tool], yerr=np.std(values, ddof=1), fmt="none",
            ecolor=".2", elinewidth=1.5, capsize=4, capthick=1.5, zorder=4,
        )
        offsets = np.linspace(-0.12, 0.12, len(values)) if len(values) > 1 \
            else [0]
        ax.scatter(
            i + np.asarray(offsets), values, s=14, color=".2",
            edgecolor="white", linewidth=0.5, zorder=5,
        )


def sorted_tools(
    df: pd.DataFrame, candidates: List[str], col: str, sort_by_score: bool,
) -> List[str]:
    """``candidates`` sorted by the mean of ``col`` descending, or in their
    given order if not ``sort_by_score``."""
    if not sort_by_score:
        return list(candidates)
    return (
        df[df["tool"].isin(candidates)].groupby("tool")[col].mean()
        .sort_values(ascending=False)
        .index.tolist()
    )


def format_runtime(seconds: float) -> str:
    """A runtime label in the largest fitting unit (s, m or h)."""
    if seconds >= 3600:
        return f"{seconds / 3600:.2f}h"
    if seconds >= 60:
        return f"{seconds / 60:.1f}m"
    return f"{seconds:.0f}s"


def format_mem(mib: float) -> str:
    """A memory label in GB (1024 MiB) from 1 GB on, otherwise in MB."""
    if mib >= 1024:
        return f"{mib / 1024:.1f} GB"
    return f"{mib:.0f} MB"


def resource_cols(data: pd.DataFrame, time_col: str) -> List[str]:
    """The runtime column and the memory columns present in ``data``."""
    return [time_col] + [c for c in (RAM_COL, GPU_MEM_COL)
                         if c in data.columns]


def tool_resources(
    data: pd.DataFrame, time_col: str, memory: bool = True
) -> pd.DataFrame:
    """Per tool, the mean runtime and the peak RAM and VRAM over all
    samples (the peak, like the memory reported in the FAMSA2 paper).
    Without ``memory``, only the runtime, so labels show nothing else."""
    cols = resource_cols(data, time_col) if memory else [time_col]
    return data.groupby("tool")[cols].agg(
        {c: "mean" if c == time_col else "max" for c in cols})


def resource_label(resources: pd.Series, time_col: str) -> str:
    """Runtime label of a tool with its peak RAM on a second line.
    ``resources`` is the row of the tool in ``tool_resources``."""
    lines = [format_runtime(resources[time_col])]
    ram = resources.get(RAM_COL, np.nan)
    if not pd.isna(ram):
        lines.append(format_mem(ram))
    return "\n".join(lines)


def vram_label(resources: pd.Series) -> Optional[str]:
    """Peak VRAM of a tool, or *None* if it did not use the GPU."""
    vram = resources.get(GPU_MEM_COL, np.nan)
    # CPU-only tools record 0 (or -1, NaN after make_merged_df)
    if pd.isna(vram) or vram <= 0:
        return None
    return format_mem(vram)


def annotate_resources(
    ax: plt.Axes,
    resources: pd.Series,
    time_col: str,
    xy: Tuple[float, float],
    xytext: Tuple[float, float],
    ha: str,
    va: str,
    font_size: float,
    zorder: Optional[float] = None,
) -> None:
    """Draw the runtime label of a tool (``resource_label``) at ``xy``,
    offset by ``xytext`` points, and its peak VRAM in ``VRAM_STYLE``
    directly below it."""
    style = dict(
        textcoords="offset points", ha=ha, fontsize=font_size,
        linespacing=LABEL_LINESPACING,
        path_effects=[pe.withStroke(linewidth=3, foreground="white")],
    )
    if zorder is not None:
        style["zorder"] = zorder
    main = ax.annotate(resource_label(resources, time_col), xy,
                       xytext=xytext, va=va, color="black", **style)
    vram = vram_label(resources)
    if vram is not None:
        # anchored to the bottom of the main label, so it follows it
        # whatever its number of lines
        anchor_x = {"left": 0.0, "center": 0.5, "right": 1.0}[ha]
        gap = (LABEL_LINESPACING - 1) * font_size
        ax.annotate(vram, (anchor_x, 0.0), xycoords=main,
                    xytext=(0, -gap), va="top", **VRAM_STYLE, **style)


def draw_runtime(
    ax: plt.Axes,
    resources: pd.DataFrame,
    time_col: str,
    display_order: List[str],
    label_y: float,
    font_size: float,
    runtime_line: bool = False,
) -> None:
    """Show the mean runtime of each tool.

    By default, as a text label at height ``label_y`` over each bar, with
    the peak RAM and VRAM below it (see ``annotate_resources``). With
    ``runtime_line``, as red dots connected by a red line on a second y axis
    on the right hand side, in the unit that fits the largest runtime.
    ``resources`` is the output of ``tool_resources``.
    """
    resources = resources.loc[display_order]
    seconds = resources[time_col]
    if not runtime_line:
        # bar k of a seaborn bar plot is centred on x = k
        for k, tool in enumerate(display_order):
            annotate_resources(
                ax, resources.loc[tool], time_col, (k, label_y), (0, 0),
                ha="center", va="center", font_size=font_size * 0.85,
            )
        return

    longest = seconds.max()
    if longest >= 3600:
        unit, scale = "h", 3600
    elif longest >= 60:
        unit, scale = "min", 60
    else:
        unit, scale = "s", 1
    rt_ax = ax.twinx()
    # The grid of the score axis is enough; a second one would not align
    rt_ax.grid(False)
    rt_ax.plot(
        np.arange(len(display_order)), seconds.to_numpy() / scale,
        color="red", marker="o", markersize=6, linewidth=1.5, zorder=6,
    )
    rt_ax.set_ylim(bottom=0)
    rt_ax.set_ylabel(f"Runtime ({unit})", color="red", fontsize=font_size)
    rt_ax.tick_params(axis="y", colors="red", labelsize=font_size)
    rt_ax.spines["right"].set_color("red")


def draw_failure_labels(
    ax: plt.Axes,
    data: pd.DataFrame,
    bar_tops: pd.Series,
    display_order: List[str],
    font_size: float,
) -> None:
    """Above the bar of each tool with failed alignments, a red label
    "<successful>/<total>" alignments. Tools without failures get none.
    Raises the top of the y axis to make room for the labels."""
    if "success" not in data.columns:
        return
    successful = (data["success"] == 1).groupby(data["tool"]).sum()
    total = data.groupby("tool").size()
    bottom, top = ax.get_ylim()
    pad = (top - bottom) * 0.05
    highest = top
    for i, tool in enumerate(display_order):
        if successful[tool] == total[tool]:
            continue
        y = np.nan_to_num(bar_tops[tool]) + pad
        ax.text(
            i, y, f"{successful[tool]}/{total[tool]}",
            ha="center", va="bottom", color="red",
            fontsize=font_size * 0.85, fontweight="bold",
        )
        highest = max(highest, y + (top - bottom) * 0.08)
    ax.set_ylim(top=highest)


def barplot(
    df: pd.DataFrame,
    run_name: str,
    tools: Optional[List[str]] = None,
    output_path: Optional[str] = None,
    title: Optional[str] = None,
    font_size: Optional[int] = None,
    tool_name_map: Optional[dict] = None,
    time_col: str = "s",
    runtime_line: bool = False,
    sort_by_score: bool = True,
    label_y: Optional[float] = None,
    memory_labels: bool = True,
) -> None:
    """Create a bar plot for a single run overlaying SP-Score (faded) and TC
    (solid) bars, with mean runtime, peak RAM and (for GPU tools) peak
    VRAM as a label over each bar group.

    Parameters
    ----------
    df:
        Merged dataframe as returned by ``make_merged_df`` from summarize.py,
        already filtered to this run.
        With a ``replica`` column (``--average-replicas``), error bars show
        the standard deviation of the per-replica means over all families.
        Tools with failed alignments (``success`` != 1) get a red label
        "<successful>/<total>" above their bar.
    run_name:
        Name used for the default output filename.
    tools:
        Ordered list of tool names to include. If *None* all tools in *df* are
        used, sorted by mean TC score descending.
    output_path:
        File path to save the figure (PDF). If *None* the figure is saved as
        ``<run_name>_barplot.pdf`` in the current working directory.
    title:
        Title for the figure. Defaults to *run_name*.
    font_size:
        Base font size. Defaults to 10.
    tool_name_map:
        Mapping from dataframe tool names to display names shown on the plot.
    time_col:
        Runtime column for the labels, e.g. "s", "tool_s" or "runtime".
    runtime_line:
        Instead of runtime labels, plot the runtimes as red dots connected
        by a red line on a second y axis on the right hand side.
    sort_by_score:
        Sort the tools by score. If *False*, plot them in the order of
        *tools* (all tools in *df* in order of appearance if *None*).
    label_y:
        Height (in score units) of the centre of the runtime labels. If
        *None*, halfway between the lowest mean TC and the highest mean
        SP-Score.
    memory_labels:
        Show the peak RAM and VRAM in the runtime labels. If *False*, the
        labels show only the runtime.
    """
    sns.set_style("whitegrid")

    available = df["tool"].unique().tolist()

    if tools is None:
        candidates = available
    else:
        candidates = [t for t in tools if t in available]

    order = sorted_tools(df, candidates, "TC", sort_by_score)

    if not order:
        raise ValueError("No matching tools found in the dataframe.")

    data = df[df["tool"].isin(order)].copy()
    resources = tool_resources(data, time_col, memory_labels)
    means = data.groupby("tool")[["SP-Score", "TC"]].mean().join(resources)

    # Apply display-name mapping
    if tool_name_map:
        display_order = [tool_name_map.get(t, t) for t in order]
        data["tool"] = data["tool"].map(lambda t: tool_name_map.get(t, t))
        means.index = [tool_name_map.get(t, t) for t in means.index]
    else:
        display_order = order

    n_tools = len(display_order)
    font_size = font_size if font_size is not None else 10
    fig, ax = plt.subplots(figsize=(max(5, n_tools * 1.2), 4.5))
    fig.suptitle(title if title is not None else run_name, fontsize=font_size + 2, fontweight="bold")

    color_light, color_full = tool_palettes(order, tool_name_map)

    # SP-Score bars (faded)
    sns.barplot(
        data=data, x="tool", y="SP-Score", hue="tool", order=display_order,
        errorbar=None,
        linewidth=1, edgecolor=".6",
        palette=color_light, ax=ax,
    )

    # TC bars (solid) overlaid
    sns.barplot(
        data=data, x="tool", y="TC", hue="tool", order=display_order,
        errorbar=None,
        palette=color_full, ax=ax,
    )

    draw_replica_errors(ax, data, "SP-Score", display_order)
    draw_replica_errors(ax, data, "TC", display_order)

    # Runtime labels centred on each bar group
    y_min = means["TC"].min()
    y_mid = means["SP-Score"].max()
    if label_y is None:
        label_y = y_min + (y_mid - y_min) / 2
    draw_runtime(ax, means[resources.columns], time_col,
                 display_order, label_y, font_size, runtime_line)

    ax.set_xlabel("")
    ax.set_ylabel("SP-Score (fade) / TC (solid)", fontsize=font_size)
    ax.set_ylim(bottom=max(0, y_min - 0.05))
    draw_failure_labels(ax, data, means["SP-Score"], display_order,
                        font_size)
    for item in ax.get_xticklabels():
        item.set_rotation(20)
        item.set_size(font_size)
    ax.legend_ and ax.legend_.remove()

    plt.tight_layout()

    if output_path is None:
        output_path = f"{run_name}_barplot.pdf"
    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)

    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Saved bar plot to {output_path}")
    plt.close(fig)


def lddt_tool_label(col: str) -> Optional[str]:
    """Display name of an LDDT computed by a specific tool: every
    ``lddt_muscle*`` variant -> ``LDDT (Muscle)``, ``lddt_fm`` ->
    ``LDDT (FoldMason)``. *None* for other columns."""
    if col.startswith("lddt_muscle"):
        return "LDDT (Muscle)"
    if col == "lddt_fm":
        return "LDDT (FoldMason)"
    return None


def score_label(col: str) -> str:
    """Display name of a score column, e.g. ``lddt_muscle`` ->
    ``LDDT (Muscle)`` (see ``lddt_tool_label``), ``lddt_core`` ->
    ``LDDT Core``."""
    named = lddt_tool_label(col)
    if named is not None:
        return named
    words = []
    for word in col.split("_"):
        if "lddt" in word.lower():
            word = re.sub("lddt", "LDDT", word, flags=re.IGNORECASE)
        else:
            word = word[:1].upper() + word[1:]
        words.append(word)
    return " ".join(words)


#: Marker shapes of the tools drawn as single points next to the curve.
OTHER_TOOL_MARKERS = ["s", "^", "D", "v", "P", "X", "*", "<", ">"]

#: Marker shapes of the scatter plot, one per tool or group of tools.
SCATTER_MARKERS = ["o"] + OTHER_TOOL_MARKERS + ["h", "p"]


def group_tools(
    tools: List[str], patterns: Optional[Sequence[str]] = None,
) -> List[List[str]]:
    """Split ``tools`` into groups, keeping their order within each group.

    Group i holds the tools whose name fully matches the regular expression
    ``patterns[i]`` and none before it; a last group holds the tools no
    pattern matches. Without ``patterns`` every tool is its own group.
    """
    if patterns is None:
        return [[tool] for tool in tools]
    groups = [[] for _ in range(len(patterns) + 1)]
    for tool in tools:
        k = next((i for i, p in enumerate(patterns) if re.fullmatch(p, tool)),
                 len(patterns))
        groups[k].append(tool)
    return groups


def scatterplot_lddt(
    df: pd.DataFrame,
    run_name: str,
    tools: Optional[List[str]] = None,
    score_cols: Sequence[str] = ("coverage", "lddt_muscle_conf"),
    output_path: Optional[str] = None,
    title: Optional[str] = None,
    font_size: Optional[int] = None,
    tool_name_map: Optional[dict] = None,
    sort_by_score: bool = True,
    time_col: str = "s",
    runtime_labels: bool = False,
    memory_labels: bool = True,
    marker_groups: Optional[Sequence[str]] = None,
) -> None:
    """Scatter plot of two structural scores for a single run: one point per
    tool at the mean of both scores over all families, in the usual color
    of the tool and with the marker shape of its group (by default its own).

    Parameters
    ----------
    df:
        Merged dataframe as returned by ``make_merged_df`` from summarize.py.
        With ``--average-replicas``, the replicas of a tool are averaged
        into its single point.
    run_name:
        Name used for the default output filename.
    tools:
        Ordered list of tool names to include. If *None* all tools in *df* are
        used, sorted by mean of the second score descending.
    score_cols:
        The two score columns on the x and y axis.
    output_path:
        File path to save the figure (PDF). If *None* the figure is saved as
        ``<run_name>_scatter_<x>_<y>.pdf`` in the current working directory.
    title:
        Title for the figure. Defaults to *run_name*.
    font_size:
        Base font size. Defaults to 10.
    tool_name_map:
        Mapping from dataframe tool names to display names in the legend.
    sort_by_score:
        Order the legend by the second score. If *False*, use the order of
        *tools* (all tools in *df* in order of appearance if *None*).
    time_col:
        Runtime column for the labels, e.g. "s", "tool_s" or "runtime".
    runtime_labels:
        Label each point with the mean runtime, peak RAM and (for GPU
        tools) peak VRAM of its tool.
    memory_labels:
        Show the peak RAM and VRAM in the runtime labels. If *False*, the
        labels show only the runtime.
    marker_groups:
        Regular expressions, each matching the full names of a group of
        tools; the tools no expression matches form a last group. All tools
        of a group share a marker shape and the groups come first to last
        in the legend, see ``group_tools``. If *None*, every tool gets its
        own marker shape.
    """
    sns.set_style("whitegrid")

    score_cols = list(score_cols)
    if len(score_cols) != 2:
        raise ValueError("score_cols must contain exactly two score columns.")
    x_col, y_col = score_cols

    available = df["tool"].unique().tolist()
    if tools is None:
        candidates = available
    else:
        candidates = [t for t in tools if t in available]

    order = sorted_tools(df, candidates, y_col, sort_by_score)
    if not order:
        raise ValueError("No matching tools found in the dataframe.")

    data = df[df["tool"].isin(order)]
    means = data.groupby("tool")[score_cols].mean()
    # a tool scored by an older version lacks newer scores (e.g. coverage);
    # matplotlib would skip its point but keep its legend entry
    unscored = [t for t in order if means.loc[t].isna().any()]
    if unscored:
        print(f"Warning: scatter plot skips {', '.join(unscored)}: no "
              f"{' or '.join(score_cols)} in their results (rescore the "
              "run with \"rescore\": true in its config).")
        order = [t for t in order if t not in unscored]
    if not order:
        raise ValueError(
            f"No tool has both {score_cols[0]} and {score_cols[1]}.")
    groups = group_tools(order, marker_groups)
    order = [tool for group in groups for tool in group]
    markers = {tool: SCATTER_MARKERS[k % len(SCATTER_MARKERS)]
               for k, group in enumerate(groups) for tool in group}
    names = tool_name_map or {}
    if runtime_labels:
        resources = tool_resources(data, time_col, memory_labels)

    font_size = font_size if font_size is not None else 10
    fig, ax = plt.subplots(figsize=(7, 5))
    fig.suptitle(title if title is not None else run_name,
                 fontsize=font_size + 2, fontweight="bold")

    for tool in order:
        x, y = means.loc[tool, x_col], means.loc[tool, y_col]
        ax.scatter(
            x, y, s=80, color=tool_color(tool),
            marker=markers[tool],
            edgecolor=".2", linewidth=0.6, zorder=5,
            label=names.get(tool, tool).replace("\n", " "),
        )
        if runtime_labels and not pd.isna(resources.loc[tool, time_col]):
            # va="bottom": the extra lines grow upwards, away from the point
            annotate_resources(
                ax, resources.loc[tool], time_col, (x, y), (7, 7),
                ha="left", va="bottom", font_size=font_size * 0.8,
                zorder=6,
            )

    ax.set_xlabel(score_label(x_col), fontsize=font_size)
    # the LDDT of Muscle or FoldMason is named after the tool, any older
    # LDDT variant (lddt, lddt_ref, lddt_core) is labeled plainly "LDDT"
    y_label = lddt_tool_label(y_col) or (
        "LDDT" if "lddt" in y_col.lower() else score_label(y_col))
    ax.set_ylabel(y_label, fontsize=font_size)
    ax.tick_params(axis="both", labelsize=font_size)
    ax.margins(0.1)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=font_size * 0.85, frameon=False)

    plt.tight_layout()

    if output_path is None:
        output_path = f"{run_name}_scatter_{x_col}_{y_col}.pdf"
    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)

    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Saved LDDT scatter plot to {output_path}")
    plt.close(fig)


def draw_replica_spread(
    ax: plt.Axes, x: float, mean: float, values: np.ndarray,
) -> None:
    """Error of the replicas as in the bar plots: the standard deviation of
    the per-replica means as an error bar at ``mean``, with the replica
    means as dots."""
    if len(values) < 2:
        return
    ax.errorbar(x, mean, yerr=np.std(values, ddof=1), fmt="none",
                ecolor=".2", elinewidth=1.5, capsize=4, capthick=1.5,
                zorder=4)
    ax.scatter(np.full(len(values), x), values, s=14, color=".2",
               edgecolor="white", linewidth=0.5, zorder=5)


def missing_struct_curve(
    df: pd.DataFrame,
    score_col: str = "lddt_muscle",
    output_path: str = "missing_struct_curve.pdf",
    title: Optional[str] = None,
    font_size: Optional[int] = None,
    tool: str = "learnMSA_struct",
    others: Optional[pd.DataFrame] = None,
    tool_name_map: Optional[dict] = None,
    curve_label: Optional[str] = None,
) -> None:
    """Line plot of a score over the fraction p of available structures,
    from p = 1 (all structures) on the left to p = 0 on the right.

    Parameters
    ----------
    df:
        One row per alignment with the columns ``p``, ``replica`` and
        ``score_col``.
    score_col:
        Score on the y axis.
    output_path:
        File path to save the figure (PDF).
    title:
        Title for the figure. No title if *None*.
    font_size:
        Base font size. Defaults to 10.
    tool:
        Tool of the curve, for its color and legend label.
    others:
        Other tools, drawn as one point each (own marker, in their usual
        color) at the p given in their rows, with a legend. One row per
        alignment with the columns ``tool``, ``p``, ``replica`` and
        ``score_col``.
    tool_name_map:
        Mapping from tool names to legend labels.
    curve_label:
        Legend label of the curve, instead of the mapped name of *tool*.
    """
    sns.set_style("whitegrid")
    font_size = font_size if font_size is not None else 10
    names = tool_name_map or {}

    def label(name: str) -> str:
        return names.get(name, name).replace("\n", " ")

    means = df.groupby("p")[score_col].mean().sort_index(ascending=False)
    per_replica = df.groupby(["p", "replica"])[score_col].mean()

    with_others = others is not None and len(others) > 0
    # Room for the legend next to the axes
    fig, ax = plt.subplots(figsize=(7.5 if with_others else 5, 4))
    if title is not None:
        fig.suptitle(title, fontsize=font_size + 2, fontweight="bold")
    ax.plot(means.index, means.values, color=tool_color(tool), marker="o",
            lw=2, zorder=3,
            label=curve_label if curve_label is not None else label(tool))
    for p, values in per_replica.groupby(level="p"):
        draw_replica_spread(ax, p, means[p], values.to_numpy())

    if with_others:
        order = list(dict.fromkeys(others["tool"]))
        for k, other in enumerate(order):
            rows = others[others["tool"] == other]
            mean = rows[score_col].mean()
            x = rows["p"].iloc[0]
            ax.scatter(x, mean, s=60, color=tool_color(other),
                       marker=OTHER_TOOL_MARKERS[k % len(OTHER_TOOL_MARKERS)],
                       edgecolor=".2", linewidth=0.6, zorder=6,
                       label=label(other))
            replicas = rows.groupby("replica")[score_col].mean().to_numpy()
            draw_replica_spread(ax, x, mean, replicas)
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5),
                  fontsize=font_size * 0.85, frameon=False)
    # Start with all structures (p = 1) on the left
    ax.set_xlim(1.05, -0.05)

    ax.set_xticks(means.index)
    ax.set_xticklabels([f"{p:g}" for p in means.index], fontsize=font_size)
    ax.set_xlabel("Fraction of available structures p", fontsize=font_size)
    ax.set_ylabel(score_label(score_col), fontsize=font_size)
    ax.tick_params(axis="y", labelsize=font_size)

    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Saved missing structure curve to {output_path}")
    plt.close(fig)


def format_depth(depth: float) -> str:
    """Tick label of an alignment depth, e.g. 50000 -> ``50k``."""
    for factor, suffix in ((1_000_000, "M"), (1000, "k")):
        if depth >= factor and depth % factor == 0:
            return f"{depth // factor:g}{suffix}"
    return f"{depth:g}"


def depth_curve(
    df: pd.DataFrame,
    score_col: str = "TC",
    output_path: str = "depth_curve.pdf",
    tools: Optional[Sequence[str]] = None,
    title: Optional[str] = None,
    font_size: Optional[int] = None,
    tool_name_map: Optional[dict] = None,
    logy: bool = False,
) -> None:
    """Line plot of a score over the alignment depth (number of aligned
    sequences, log scale), one curve per tool in its usual color.

    Parameters
    ----------
    df:
        One row per alignment with the columns ``tool``, ``depth``,
        ``replica`` and ``score_col``.
    score_col:
        Score on the y axis, averaged per depth over all rows (families,
        subsamples and replicas).
    output_path:
        File path to save the figure (PDF).
    tools:
        Tools to draw, in legend order. Default: all tools in *df*.
    title:
        Title for the figure. No title if *None*.
    font_size:
        Base font size. Defaults to 10.
    tool_name_map:
        Mapping from tool names to legend labels.
    logy:
        Logarithmic y axis, e.g. for runtimes.
    """
    sns.set_style("whitegrid")
    font_size = font_size if font_size is not None else 10
    names = tool_name_map or {}
    if tools is None:
        tools = list(dict.fromkeys(df["tool"]))

    fig, ax = plt.subplots(figsize=(8, 4))
    if title is not None:
        fig.suptitle(title, fontsize=font_size + 2, fontweight="bold")
    # Shift the error bars of the tools apart a little on the log x axis
    shifts = 1.04 ** (np.arange(len(tools)) - (len(tools) - 1) / 2)
    for k, tool in enumerate(tools):
        rows = df[df["tool"] == tool]
        means = rows.groupby("depth")[score_col].mean().sort_index()
        ax.plot(means.index * shifts[k], means.values,
                color=tool_color(tool),
                marker=OTHER_TOOL_MARKERS[k % len(OTHER_TOOL_MARKERS)],
                markersize=7, markeredgecolor=".2", markeredgewidth=0.6,
                lw=2, zorder=3,
                label=names.get(tool, tool).replace("\n", " "))
        per_replica = rows.groupby(["depth", "replica"])[score_col].mean()
        for depth, values in per_replica.groupby(level="depth"):
            draw_replica_spread(ax, depth * shifts[k], means[depth],
                                values.dropna().to_numpy())

    depths = np.sort(df["depth"].unique())
    ax.set_xscale("log")
    ax.set_xticks(depths)
    ax.set_xticklabels([format_depth(d) for d in depths], fontsize=font_size)
    ax.minorticks_off()
    ax.set_xlim(depths[0] / 1.4, depths[-1] * 1.4)
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel("Alignment depth (number of sequences)", fontsize=font_size)
    ax.set_ylabel("Runtime (s)" if score_col == "tool_s"
                  else score_label(score_col), fontsize=font_size)
    ax.tick_params(axis="y", labelsize=font_size)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=font_size * 0.85, frameon=False)

    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Saved depth curve to {output_path}")
    plt.close(fig)
