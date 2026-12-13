"""Elements of the charts of the CYP2C9 analyses.

The analyses draw their figures as charts of sbmlsim (`sbmlsim.plot.chart`),
drawn by the renderer of sbmlsim-core; the elements which the charts do not
have as such are composed here: the outline of a histogram (a step curve,
matplotlib's `histtype="step"`), the stacked density histograms of seaborn,
the density of a kernel density estimate of seaborn, box plots of a given
height (seaborn's boxes are wider than the boxes of the renderer), error bars
of different lengths to both sides and the entries of a legend which draw
nothing but their swatch.
"""

import colorsys
import math
from collections.abc import Sequence
from typing import Literal

import numpy as np
from sbmlsim.plot.chart import ChartPlot
from sbmlsim.plot.colors import normalize_color
from scipy.stats import gaussian_kde

#: the color of the lines of the box plots of seaborn
BOX_EDGE_COLOR = "#3f3f3f"


def desaturate(color: str, prop: float) -> str:
    """Get a color with its saturation reduced to a proportion, seaborn's `desaturate`.

    Seaborn draws the boxes of its box plots in the colors of their palette
    desaturated to 0.75 (`saturation`).

    Args:
        color: the color, a name of matplotlib or hex.
        prop: the proportion of the saturation of the color.

    Returns:
        The color as `#rrggbb`.
    """
    hex_color = str(normalize_color(color))
    r, g, b = (int(hex_color[k : k + 2], 16) / 255 for k in (1, 3, 5))
    h, lightness, saturation = colorsys.rgb_to_hls(r, g, b)
    rgb = colorsys.hls_to_rgb(h, lightness, saturation * prop)
    return "#" + "".join(f"{round(255 * v):02x}" for v in rgb)


def legend_patch(
    plot: ChartPlot,
    label: str,
    color: str,
    fill: str = "white",
    fill_opacity: float = 0.0,
    width: float = 1.0,
) -> None:
    """Add an entry to the legend whose swatch is a patch, a box with an edge.

    The entry is a bar without data, which draws nothing but its swatch: the
    legend handle of a histogram or a patch of matplotlib.

    Args:
        plot: the plot.
        label: the label of the entry.
        color: the color of the edge of the box.
        fill: the color of the box.
        fill_opacity: the opacity of the box, 0 for an outline only.
        width: the width of the edge in pixels.
    """
    plot.bar(
        [math.nan],
        [math.nan],
        color=color,
        fill=fill,
        fill_opacity=fill_opacity,
        line="solid",
        width=width,
        label=label,
        legend=label,
    )


def legend_entry(
    plot: ChartPlot,
    label: str,
    line: Literal["solid", "dashed", "dotted", "dashdot", "none"] = "none",
    color: str | None = None,
    width: float = 2.0,
) -> None:
    """Add an entry to the legend which draws nothing but its swatch.

    The entry is a curve without data, e.g. the title of a legend (no line:
    no mark) or a line of a legend of a figure.

    Args:
        plot: the plot.
        label: the label of the entry.
        line: the type of the line of the swatch, `none` for none.
        color: the color of the line.
        width: the width of the line in pixels.
    """
    plot.curve(
        [math.nan],
        [math.nan],
        line=line,
        color=color,
        width=width,
        label=label,
        legend=label,
    )


def step_histogram(
    plot: ChartPlot,
    values: np.ndarray,
    bins: int | Sequence[float] | np.ndarray,
    color: str,
    width: float,
    label: str | None = None,
) -> None:
    """Draw the outline of the density histogram of values.

    The outline of the bars of a histogram as matplotlib draws it with
    `histtype="step"`, down to zero at its first and last edge; its entry in
    the legend is the outline of a box, as in matplotlib.

    Args:
        plot: the plot.
        values: the values.
        bins: the number of bins over the range of the values or their edges.
        color: the color of the outline.
        width: the width of the outline in pixels.
        label: the entry in the legend, none without.
    """
    counts, edges = np.histogram(values, bins=bins, density=True)
    x = np.repeat(edges, 2)
    y = np.concatenate([[0.0], np.repeat(counts, 2), [0.0]])
    if label is not None:
        legend_patch(plot, label, color=color, width=width)
    plot.curve(x, y, color=color, width=width)


def stacked_histogram(
    plot: ChartPlot,
    groups: Sequence[tuple[np.ndarray, str]],
    edges: np.ndarray,
    total: int,
    fill_opacity: float,
) -> float:
    """Draw the density histogram of groups of values stacked on each other.

    The density of every group is relative to all values (`total`), as the
    stacked histograms of seaborn (`multiple="stack"`, `stat="density"`), the
    first group at the bottom; every bar has a black outline.

    Args:
        plot: the plot.
        groups: the values and the color of every group, from the bottom.
        edges: the edges of the bins.
        total: the number of all values.
        fill_opacity: the opacity of the bars.

    Returns:
        The height of the highest stack.
    """
    widths = np.diff(edges)
    bottom = np.zeros(len(widths))
    for values, color in groups:
        counts, _ = np.histogram(values, bins=edges)
        heights = counts / (total * widths)
        rings = [
            [(x0, y0), (x1, y0), (x1, y0 + h), (x0, y0 + h)]
            for x0, x1, y0, h in zip(
                edges[:-1], edges[1:], bottom, heights, strict=True
            )
            if h > 0
        ]
        if rings:
            plot.polygon(
                rings,
                color="black",
                width=1.0,
                fill=color,
                fill_opacity=fill_opacity,
            )
        bottom = bottom + heights
    return float(bottom.max()) if len(bottom) else 0.0


def kde_curve(
    values: np.ndarray, cut: float = 3.0, points: int = 200
) -> tuple[np.ndarray, np.ndarray]:
    """Get the density of a gaussian kernel density estimate of values.

    The grid of the density extends `cut` bandwidths beyond the values, as the
    kernel density estimates of seaborn (`kdeplot`, Scott's bandwidth).

    Returns:
        The grid and the density on it.
    """
    kde = gaussian_kde(values)
    bandwidth = float(np.sqrt(kde.covariance[0, 0]))
    grid = np.linspace(
        values.min() - cut * bandwidth, values.max() + cut * bandwidth, points
    )
    return grid, kde(grid)


def box_stats(values: np.ndarray) -> dict[str, float]:
    """Get the statistics of a box plot of values.

    The quartiles and the whiskers at the most extreme values within 1.5 times
    the interquartile range of the quartiles, as the box plots of matplotlib.
    """
    values = np.asarray(values, dtype=float)
    q1, median, q3 = np.percentile(values, [25, 50, 75])
    iqr = q3 - q1
    low = values[values >= q1 - 1.5 * iqr]
    high = values[values <= q3 + 1.5 * iqr]
    return {
        "low_whisker": float(low.min()) if len(low) else float(q1),
        "q1": float(q1),
        "median": float(median),
        "q3": float(q3),
        "high_whisker": float(high.max()) if len(high) else float(q3),
    }


def horizontal_box(
    plot: ChartPlot,
    position: float,
    values: np.ndarray,
    color: str,
    opacity: float,
    width: float = 1.5,
    box_height: float = 0.8,
    median_color: str = BOX_EDGE_COLOR,
) -> None:
    """Draw a horizontal box plot of values without outliers, a box plot of seaborn.

    The box spans `box_height` of the y axis (seaborn's 0.8 of a category, the
    renderer draws its boxes half as wide as their spacing), its fill and its
    edge at `opacity` (matplotlib's alpha of a patch); the whiskers and their
    caps (half the height of the box) are lines of the color of seaborn.

    Args:
        plot: the plot.
        position: the position of the box on the y axis, the index of its
            category on a category axis.
        values: the values.
        color: the fill color of the box.
        opacity: the opacity of the box.
        width: the width of the lines in pixels.
        box_height: the height of the box in units of the y axis.
        median_color: the color of the median.
    """
    stat = box_stats(values)
    half = box_height / 2
    cap = box_height / 4
    plot.polygon(
        [
            [
                (stat["q1"], position - half),
                (stat["q3"], position - half),
                (stat["q3"], position + half),
                (stat["q1"], position + half),
            ]
        ],
        color=BOX_EDGE_COLOR,
        opacity=opacity,
        width=width,
        fill=color,
        fill_opacity=1.0,
    )
    plot.curve(
        [stat["median"], stat["median"]],
        [position - half, position + half],
        color=median_color,
        width=width,
    )
    x: list[float] = []
    y: list[float] = []
    for end, whisker in [("q1", "low_whisker"), ("q3", "high_whisker")]:
        x += [stat[end], stat[whisker], math.nan, stat[whisker], stat[whisker]]
        y += [position, position, math.nan, position - cap, position + cap]
        x.append(math.nan)
        y.append(math.nan)
    plot.curve(x, y, color=BOX_EDGE_COLOR, width=width)


def range_error_bar(
    plot: ChartPlot,
    low: float,
    high: float,
    y: float,
    color: str,
    error_cap: float,
    width: float = 1.0,
    opacity: float = 1.0,
) -> None:
    """Draw a horizontal error bar from `low` to `high` at a position of y.

    The renderer draws the errors of a curve alike to both sides: the error
    bar of a range around a value not in its middle (matplotlib's `xerr` of
    two rows) is the error bar of the middle of the range without a marker.

    Args:
        plot: the plot.
        low: the left end of the bar.
        high: the right end of the bar.
        y: the position on the y axis.
        color: the color of the bar.
        error_cap: the size of the caps in pixels, matplotlib's `capsize`.
        width: the width of the bar in pixels.
        opacity: the opacity of the bar.
    """
    plot.curve(
        [0.5 * (low + high)],
        [y],
        xerr=[0.5 * (high - low)],
        error_cap=error_cap,
        error_width=width,
        line="none",
        marker="none",
        color=color,
        opacity=opacity,
    )
