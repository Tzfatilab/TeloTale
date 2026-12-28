"""NanoTel's two analysis figures without R.

Port of make_analysis_plot_data, make_telomere_line_plot and save_analysis_plot
(NanoTel.R) and of data/nanotel_histogram.R. The figures are written as the
Plotly JSON R's plotly package makes (plotly_json), with R's own numerics:
pretty() breaks, hist() counts and the FFT density() curve.
"""
from __future__ import annotations

import json
import math
import secrets
import sys
from html import escape as _escape
from pathlib import Path

import numpy as np

from telotale.analysis.r_format import _r_scientific

DBL_EPSILON = sys.float_info.epsilon
DBL_MIN = sys.float_info.min
DBL_MAX = sys.float_info.max
PALETTE = ["31,119,180", "255,127,14", "44,160,44", "214,39,40", "148,103,189",
           "140,86,75", "227,119,194", "127,127,127", "188,189,34", "23,190,207"]
DEFAULT_CONFIG = {"modeBarButtonsToAdd": ["hoverclosest", "hovercompare"], "showSendToCloud": False}
HIGHLIGHT = {"on": "plotly_click", "persistent": False, "dynamic": False, "selectize": False,
             "opacityDim": 0.2, "selected": {"opacity": 1}, "debounce": 0}
SHINY_EVENTS = ["plotly_hover", "plotly_click", "plotly_selected", "plotly_relayout",
                "plotly_brushed", "plotly_brushing", "plotly_clickannotation", "plotly_doubleclick",
                "plotly_deselect", "plotly_afterplot", "plotly_sunburstclick"]


# ----------------------------------------------------------------- R numerics

def html_escape(text: str) -> str:
    """htmltools::htmlEscape(attribute = FALSE)."""
    return _escape(text, quote=False)


def r_seq(start: float, end: float, length: int) -> list[float]:
    """seq.int(from, to, length.out = n), filled from both ends as R does."""
    if length <= 0:
        return []
    out = [0.0] * length
    out[0] = float(start)
    if length > 1:
        out[-1] = float(end)
    if length > 2:
        by = (end - start) / (length - 1)
        for i in range(1, length - 1):
            out[i] = start + i * by if i < length // 2 else end - (length - 1 - i) * by
    return out


def r_pretty(lo: float, up: float, n: int = 45) -> list[float]:
    """pretty.default(c(lo, up), n) (R_pretty in src/appl/pretty.c, bounds = TRUE)."""
    min_n, shrink, h = n // 3, 0.75, 1.5
    h5, f_min = 0.5 + 1.5 * h, 2.0 ** -20
    rounding_eps = 1e-10
    ndiv = n
    dx = up - lo
    if dx == 0 and up == 0:
        cell, small = 1.0, True
    else:
        cell = max(abs(lo), abs(up))
        u = 1 + (1 / (1 + h) if h5 >= 1.5 * h + 0.5 else 1.5 / (1 + h5))
        u *= max(1, ndiv) * DBL_EPSILON
        small = dx < cell * u * 3
    if small:
        if cell > 10:
            cell = 9 + cell / 10
        cell *= shrink
        if min_n > 1:
            cell /= min_n
    else:
        cell = dx
        if ndiv > 1:
            cell /= ndiv
    subsmall = f_min * DBL_MIN or DBL_MIN
    if cell < subsmall:
        cell = subsmall
    elif cell > DBL_MAX / 1.25:
        cell = 0.1 * DBL_MAX
    base = 10.0 ** math.floor(math.log10(cell))
    unit = base
    if 2 * base - cell < h * (cell - unit):
        unit = 2 * base
        if 5 * base - cell < h5 * (cell - unit):
            unit = 5 * base
            if 10 * base - cell < h * (cell - unit):
                unit = 10 * base
    ns = math.floor(lo / unit + rounding_eps)
    nu = math.ceil(up / unit - rounding_eps)
    while ns * unit > lo + rounding_eps * unit:
        ns -= 1
    while nu * unit < up - rounding_eps * unit:
        nu += 1
    k = int(0.5 + nu - ns)
    if k < min_n:
        k = min_n - k
        if ns >= 0:
            nu += k // 2
            ns -= k // 2 + k % 2
        else:
            ns -= k // 2
            nu += k // 2 + k % 2
        ndiv = min_n
    else:
        ndiv = k
    low, high = lo, up
    if ns * unit < low:
        low = ns * unit
    if nu * unit > high:
        high = nu * unit
    s = r_seq(low, high, ndiv + 1)
    if ndiv:
        delta = (max(low, high) - min(low, high)) / ndiv
        s = [0.0 if abs(v) < 1e-14 * delta else v for v in s]
    return s


def r_median(values: list[float]) -> float:
    """Return the sample median, averaging the middle pair for even-sized input."""
    v = sorted(values)
    n = len(v)
    half = n // 2
    return v[half] if n % 2 else (v[half - 1] + v[half]) / 2


def r_hist_counts(x: list[float], breaks: list[float]) -> list[int]:
    """hist(x, breaks, include.lowest = TRUE, right = TRUE)$counts (fuzzy breaks + BinCount)."""
    nb = len(breaks)
    h = [b - a for a, b in zip(breaks, breaks[1:])]
    if nb > 5:
        diddle = 1e-7 * r_median(h)
    elif nb <= 3:
        diddle = 1e-7 * (max(x) - min(x))
    else:
        diddle = 1e-7 * min(v for v in h if v > 0)
    fuzzy = [breaks[0] - diddle] + [b + diddle for b in breaks[1:]]
    counts = [0] * (nb - 1)
    top = nb - 1
    for v in x:
        if not math.isfinite(v):
            continue
        lo, hi = 0, top
        if fuzzy[lo] <= v and (v < fuzzy[hi] or v == fuzzy[hi]):
            while hi - lo >= 2:
                mid = (hi + lo) // 2
                if v > fuzzy[mid]:
                    lo = mid
                else:
                    hi = mid
            counts[lo] += 1
    return counts


def _r_mean(x: list[float]) -> float:
    """Reproduce the corrected mean used by R numerical helpers."""
    n = len(x)
    s = math.fsum(x) / n
    return s + math.fsum(v - s for v in x) / n


def r_sd(x: list[float]) -> float:
    """Return sample standard deviation using the R-compatible mean."""
    m = _r_mean(x)
    return math.sqrt(math.fsum((v - m) ** 2 for v in x) / (len(x) - 1))


def r_quantile7(sorted_x: list[float], p: float) -> float:
    """Interpolate a quantile of sorted input using R's default type-7 rule."""
    index = 1 + (len(sorted_x) - 1) * p
    lo, hi = math.floor(index), math.ceil(index)
    q = sorted_x[lo - 1]
    if index > lo and sorted_x[hi - 1] != q:
        g = index - lo
        q = (1 - g) * q + g * sorted_x[hi - 1]
    return q


def bw_nrd0(x: list[float]) -> float:
    """Choose the Gaussian smoothing bandwidth using R's nrd0 rule."""
    hi = r_sd(x)
    s = sorted(x)
    lo = min(hi, (r_quantile7(s, 0.75) - r_quantile7(s, 0.25)) / 1.34)
    if not lo:
        lo = hi or abs(x[0]) or 1.0
    return 0.9 * lo * len(x) ** -0.2


def _dnorm(x: np.ndarray, sd: float) -> np.ndarray:
    """R's dnorm4 (log = FALSE) for a vector."""
    z = np.abs(x / sd)
    out = np.zeros_like(z)
    near = z < 5
    out[near] = 0.398942280401432677939946059934 * np.exp(-0.5 * z[near] * z[near]) / sd
    far = (~near) & (z <= math.sqrt(-2 * math.log(2) * (-1021 + 1 - 53)))
    x1 = np.ldexp(np.round(np.ldexp(z[far], 16)), -16)
    x2 = z[far] - x1
    out[far] = 0.398942280401432677939946059934 / sd * (np.exp(-0.5 * x1 * x1) * np.exp((-0.5 * x2 - x1) * x2))
    return out


def r_density(x: list[float], start: float, end: float, n: int = 512):
    """density(x, bw = "nrd0", kernel = "gaussian", n, from, to) -> (x, y)."""
    nx = len(x)
    bw = bw_nrd0(x)
    grid = max(n, 512)
    if grid > 512:
        grid = 2 ** math.ceil(math.log2(grid))
    lo, up = start - 4 * bw, end + 4 * bw
    y = np.zeros(2 * grid)
    delta = (up - lo) / (grid - 1)
    weight = 1 / nx
    for v in x:
        pos = (v - lo) / delta
        ix = math.floor(pos)
        fx = pos - ix
        if 0 <= ix <= grid - 2:
            y[ix] += weight * (1 - fx)
            y[ix + 1] += weight * fx
        elif ix == -1:
            y[0] += weight * fx
        elif ix == grid - 1:
            y[ix] += weight * (1 - fx)
    # Preserve the current kernel grid. R 4.3.1 uses a slightly different grid;
    # the measured smoothing difference is documented in the parity checks.
    kords = np.array(r_seq(0.0, (2 * grid - 1) / (grid - 1) * (up - lo), 2 * grid))
    kords[grid + 1:] = -kords[grid - 1:0:-1]
    kords = _dnorm(kords, bw)
    conv = np.fft.ifft(np.fft.fft(y) * np.conj(np.fft.fft(kords))).real[:grid]
    values = np.maximum(0.0, conv)
    xords = r_seq(lo, up, grid)
    points = r_seq(start, end, n)
    return points, [_approx(xords, values, v) for v in points]


def _approx(xs, ys, v):
    """Linearly interpolate one point on a sorted grid; return None outside it."""
    i, j = 0, len(xs) - 1
    if v < xs[i] or v > xs[j]:
        return None
    while i < j - 1:
        ij = (i + j) // 2
        if v < xs[ij]:
            j = ij
        else:
            i = ij
    if v == xs[j]:
        return float(ys[j])
    if v == xs[i]:
        return float(ys[i])
    return float(ys[i] + (ys[j] - ys[i]) * ((v - xs[i]) / (xs[j] - xs[i])))


def r_format(values: list, integer: bool = False) -> list[str]:
    """format(x, big.mark = ",", trim = TRUE) for a numeric vector (7 digits)."""
    if integer:
        return ["NA" if v is None else f"{int(v):,}" for v in values]
    finite = [v for v in values if v is not None and math.isfinite(v)]
    rgt, mxsl, mxns, mxe, mne, neg = 0, -10 ** 9, -10 ** 9, -10 ** 9, 10 ** 9, 0
    mxl = -10 ** 9
    for v in finite:
        sneg, kpower, nsig, widens = _r_scientific(float(v), 7)
        left = kpower + 1 - (1 if widens else 0)
        sleft = sneg + (1 if left <= 0 else left)
        rgt = max(rgt, nsig - left)
        mxl, mxsl = max(mxl, left), max(mxsl, sleft)
        mxns, mxe, mne = max(mxns, nsig), max(mxe, kpower), min(mne, kpower)
        neg = neg or sneg
    fixed = True
    if finite:
        if mxl < 0:
            mxsl = 1 + neg
        wf = mxsl + rgt + (1 if rgt else 0)
        e = 2 if (mxe >= 100 or mne <= -99) else 1
        d = mxns - 1
        fixed = wf <= neg + (1 if d > 0 else 0) + d + 4 + e
    out = []
    for v in values:
        if v is None or (isinstance(v, float) and math.isnan(v)):
            out.append("NA")
        elif fixed:
            out.append(f"{v:,.{rgt}f}")
        else:
            out.append(f"{v:.{mxns - 1}e}".replace("e+0", "e+").replace("e-0", "e-"))
    return out


# ----------------------------------------------------------------- figures

def barcode_title(barcode: str) -> str:
    """Format the barcode label used in native analysis figure titles."""
    import re
    if re.match(r"^(barcode|bc)[_-]?[0-9]+$", barcode, re.I):
        return "Barcode %02d" % int(re.sub(r"[^0-9]", "", barcode))
    return barcode


def _unbox(values: list):
    """Match R JSON scalar unboxing for a one-element vector."""
    return values[0] if len(values) == 1 else values


def _line_gaps(args: dict) -> dict:
    """plotly's handling of missing values in line traces: each run of points
    with a missing x or y becomes one all-missing point (a gap in the line)."""
    x, y = args.get("x"), args.get("y")
    if "lines" not in str(args.get("mode", "")) or not isinstance(x, list) or not isinstance(y, list):
        return args
    n = len(x)
    if all(a is not None and b is not None for a, b in zip(x, y)):
        return args
    per_point = [k for k, v in args.items() if isinstance(v, list) and len(v) == n]
    if "hovertemplate" not in per_point and n > 1:
        per_point.append("hovertemplate")
    keep, previous_missing = [], False
    for j in range(n):
        missing = x[j] is None or y[j] is None
        if missing:
            if not previous_missing:
                keep.append(None)
        else:
            keep.append(j)
        previous_missing = missing
    while keep and keep[0] is None:
        keep.pop(0)
    while keep and keep[-1] is None:
        keep.pop()
    out = dict(args)
    for k in per_point:
        values = args[k] if isinstance(args[k], list) else [args[k]] * n
        out[k] = [None if j is None else values[j] for j in keep]
    return out


class Figure:
    """The parts of an R plotly object that plotly_json writes."""

    def __init__(self):
        self.traces: list[dict] = []
        self.attrs: list[dict] = []
        self.layout: dict = {}

    def add_trace(self, **args):
        self.attrs.append(args)

    def build(self, config: dict | None = None) -> dict:
        data = []
        for i, args in enumerate(self.attrs):
            args = _line_gaps(args)
            trace = {}
            length = len(args["x"]) if isinstance(args.get("x"), list) else 0
            for key, value in args.items():
                if key in ("x", "y", "width"):
                    if value:
                        trace[key] = list(value)
                    continue
                if key in ("hovertemplate", "textposition") and length > 1 and not isinstance(value, list):
                    value = [value] * length
                if isinstance(value, list):
                    value = _unbox(value)
                trace[key] = value
            color = f"rgba({PALETTE[i % 10]},1)"
            if "marker" not in trace:
                trace["marker"] = {"color": color, "line": {"color": color}}
            # Like plotly's R build, scatter traces get a default line colour,
            # and a trace keeps an axis it names (the KM censored-read strip
            # uses yaxis "y2").
            if str(trace.get("type", "")).startswith("scatter") and "line" not in trace:
                trace["line"] = {"color": color}
            trace["error_y"] = {"color": color}
            trace["error_x"] = {"color": color}
            trace.setdefault("xaxis", "x")
            trace.setdefault("yaxis", "y")
            trace["frame"] = None
            data.append(trace)
        if not data:
            color = f"rgba({PALETTE[0]},1)"
            data.append({"type": "scatter", "mode": "markers",
                         "marker": {"color": color, "line": {"color": color}},
                         "error_y": {"color": color}, "error_x": {"color": color},
                         "line": {"color": color}, "xaxis": "x", "yaxis": "y", "frame": None})
        layout = {"margin": {"b": 40, "l": 60, "t": 25, "r": 10}}
        user_margin = self.layout.get("margin", {})
        layout["margin"].update(user_margin)
        for key, value in self.layout.items():
            if key == "margin":
                continue
            if key in ("xaxis", "yaxis") and isinstance(value, dict):
                value = dict({"domain": [0, 1], "automargin": True}, **value)
            layout[key] = value
        layout["hovermode"] = "closest"
        layout["showlegend"] = len(self.attrs) > 1
        key = secrets.token_hex(6)
        attrs = {}
        for i, args in enumerate(self.attrs or [{}]):
            entry = {"alpha_stroke": 1, "sizes": [10, 100], "spans": [1, 20]}
            if args:
                # R unboxes length-1 values here, x and y included (the data traces keep them boxed).
                entry.update({k: (_unbox(v) if isinstance(v, list) and k != "width" else v)
                              for k, v in args.items()})
                entry["inherit"] = True
            # R plotly keeps one data id for every trace; the names come out as id, id.1, id.2.
            attrs[key if i == 0 else f"{key}.{i}"] = entry
        return {"visdat": {key: ["function () ", "plotlyVisDat"]}, "cur_data": key, "attrs": attrs,
                "layout": layout, "source": "A", "config": config or dict(DEFAULT_CONFIG),
                "data": data, "highlight": HIGHLIGHT, "shinyEvents": SHINY_EVENTS,
                "base_url": "https://plot.ly"}


def histogram_data(lengths: list):
    """make_telomere_histogram_data: (reads, bins, trend, excluded)."""
    valid = [v for v in lengths if v is not None and math.isfinite(v) and v > 0]
    excluded = len(lengths) - len(valid)
    if not valid:
        return valid, [], [], excluded
    breaks = r_pretty(min(valid), max(valid), 45)
    counts = r_hist_counts(valid, breaks)
    bins = [{"lower": a, "upper": b, "center": 0.5 * (a + b), "count": c, "pct": 100 * c / len(valid)}
            for a, b, c in zip(breaks, breaks[1:], counts)]
    trend = []
    if len(valid) >= 2 and len(set(valid)) > 1:
        xs, ys = r_density(valid, max(0.0, min(breaks)), max(breaks), 512)
        step = breaks[1] - breaks[0]
        trend = [{"x": x, "count": y * len(valid) * step, "pct": y * 100 * step} for x, y in zip(xs, ys)]
    return valid, bins, trend, excluded


def histogram_figure(lengths: list, barcode: str, mismatch: int, include_km: bool = False,
                     read_ids: list | None = None, events: list | None = None) -> Figure:
    """make_telomere_histogram_plot(make_telomere_histogram_data(...))."""
    keep = [i for i, v in enumerate(lengths) if v is not None and math.isfinite(v) and v > 0]
    reads, bins, trend, excluded = histogram_data(lengths)
    events = events or [None] * len(lengths)
    mode = "exact" if mismatch == 0 else "mismatch"
    title = "Telomere Lengths Distribution - " + barcode_title(barcode)
    subtitle = "Final-filtered reads | " + mode
    if include_km:
        kept_events = [events[i] for i in keep]
        subtitle = "Final-filtered reads | %s | complete: %d | censored: %d | unknown: %d" % (
            mode, sum(e == 1 for e in kept_events), sum(e == 0 for e in kept_events),
            sum(e is None for e in kept_events))
    if excluded:
        subtitle += f" | non-positive/non-finite lengths omitted: {excluded}"
    figure = Figure()
    if bins:
        hover = ["Telomere length: %s%.0f, %.0f] bp<br>Reads: %d<br>Percentage of plotted reads: %.2f%%"
                 % ("[" if i == 0 else "(", b["lower"], b["upper"], b["count"], b["pct"])
                 for i, b in enumerate(bins)]
        figure.add_trace(x=[b["center"] for b in bins], y=[b["count"] for b in bins],
                         width=[b["upper"] - b["lower"] for b in bins], type="bar", name="Telomeric reads",
                         marker={"color": "#D9E8F5", "line": {"color": "white", "width": 1}},
                         text=hover, textposition="none", hovertemplate="%{text}<extra></extra>")
        if trend:
            figure.add_trace(x=[t["x"] for t in trend], y=[t["count"] for t in trend], type="scatter",
                             mode="lines", name="Smoothed observed lengths",
                             line={"color": "#263B64", "width": 2.5},
                             hovertemplate="Telomere length: %{x:,.0f} bp<br>Smoothed height: %{y:.2f}"
                                           "<extra>Observed lengths only</extra>")
        counts = [_unbox([b["count"] for b in bins])]
        pcts = [_unbox([b["pct"] for b in bins])]
        if trend:
            counts.append([t["count"] for t in trend])
            pcts.append([t["pct"] for t in trend])
        indices = [0, 1] if trend else [0]
        figure.layout["updatemenus"] = [{"type": "buttons", "direction": "right", "x": 0, "y": 1.13, "buttons": [
            {"label": "Read count", "method": "update", "args": [
                {"y": counts}, {"yaxis.title.text": "Read count", "yaxis.ticksuffix": "",
                                "yaxis.tickformat": ",d", "yaxis.autorange": True}, indices]},
            {"label": "Percentage", "method": "update", "args": [
                {"y": pcts}, {"yaxis.title.text": "Percentage of plotted reads", "yaxis.ticksuffix": "%",
                              "yaxis.tickformat": ".1f", "yaxis.autorange": True}, indices]}]}]
    if include_km:
        ids = read_ids or [None] * len(lengths)
        figure.layout["meta"] = {"read_completeness": [
            {"read_id": ids[i], "event": events[i]} for i in keep]}
        censored = [i for i in keep if events[i] == 0]
        if censored:
            figure.add_trace(x=[lengths[i] for i in censored], y=[0.5] * len(censored), yaxis="y2",
                             type="scatter", mode="markers", name="Censored reads (observed lengths)",
                             marker={"symbol": "line-ns", "size": 16, "color": "#CC79A7", "opacity": 0.55,
                                     "line": {"color": "#CC79A7", "width": 1}},
                             text=[html_escape(str(ids[i])) for i in censored],
                             hovertemplate="Read: %{text}<br>Observed telomere length: %{x:,.0f} bp<br>"
                                           "Censored: full length unknown<extra></extra>")
    figure.layout.update({
        "title": {"text": html_escape(title) + "<br><sup>" + subtitle + "</sup>"},
        "xaxis": {"title": "Telomere length (bp)", "tickformat": ",d", "anchor": "y2" if include_km else "y"},
        "yaxis": {"title": "Read count", "tickformat": ",d", "rangemode": "tozero",
                  "domain": [0.12, 1] if include_km else [0, 1]},
    })
    if include_km:
        figure.layout["yaxis2"] = {"domain": [0, 0.07], "range": [0, 1], "visible": False, "fixedrange": True}
        figure.layout["shapes"] = [{"type": "rect", "xref": "paper", "yref": "paper", "x0": 0, "x1": 1,
                                    "y0": 0, "y1": 0.07, "fillcolor": "#FFF8FA",
                                    "line": {"color": "#F1DCE5", "width": 1}, "layer": "below"}]
    figure.layout.update({"legend": {"orientation": "h", "y": -0.18}, "margin": {"t": 145, "b": 110},
                          "dragmode": "zoom", "plot_bgcolor": "white", "paper_bgcolor": "white"})
    if not reads:
        figure.layout["annotations"] = [{"text": "No final-filtered reads with finite positive telomere lengths",
                                         "x": 0.5, "y": 0.5, "xref": "paper", "yref": "paper",
                                         "showarrow": False}]
    return figure


def line_figure(rows: list[dict], barcode: str, mismatch: int, max_edge: float) -> Figure:
    """make_telomere_line_plot(make_analysis_plot_data(rows))."""
    import re
    mode = "exact" if mismatch == 0 else "mismatch"
    length_column = "Telomere_length" + ("" if mismatch == 0 else "_mismatch")
    index = list(range(1, len(rows) + 1))
    read_length = [r["sequence_length"] for r in rows]
    telomere = [r[length_column] for r in rows]
    median = [r["TelLenMM_RunningMed"] for r in rows]
    edge = [r["SeqLen_minus_RunMed"] for r in rows]
    retained = [None if e is None else e > max_edge for e in edge]
    ids = [re.sub(r"\s.*$", "", str(r["sequence_ID"]), flags=re.S) for r in rows]
    if rows:
        lengths, tel_text, med_text = r_format(read_length, True), r_format(telomere, True), r_format(median)
        hover = [f"Read: {html_escape(i)}<br>Rank: {k}<br>Read length: {a} bp"
                 f"<br>Telomere length ({mode}): {b} bp<br>Running median: {c} bp<br>Edge filter: "
                 + ("Unknown" if keep is None else "Retained" if keep else "Removed")
                 for i, k, a, b, c, keep in zip(ids, index, lengths, tel_text, med_text, retained)]
    else:
        hover = [f"Read: <br>Rank: <br>Read length:  bp<br>Telomere length ({mode}):  bp"
                 "<br>Running median:  bp<br>Edge filter: "]
    figure = Figure()
    for name, values, color in (("Read Length", read_length, "#E8735A"),
                                (f"Telomere Length ({mode})", telomere, "#228B22"),
                                ("Running Median Telomere Length", median, "#4169E1")):
        figure.add_trace(x=index, y=values, type="scattergl", mode="lines", name=name,
                         line={"color": color}, text=hover,
                         hovertemplate="%{text}<extra>%{fullData.name}</extra>")
    figure.layout.update({
        "title": {"text": "Telomere and Read Lengths - " + html_escape(barcode_title(barcode))
                          + "<br><sup>Density/start-filtered reads, before edge filtering</sup>"},
        "xaxis": {"title": "Read rank (longest to shortest)", "tickformat": ",d"},
        "yaxis": {"title": "Length (bp)", "tickformat": ",d", "rangemode": "tozero"},
        "legend": {"orientation": "h", "y": -0.18}, "margin": {"t": 95, "b": 110},
        "dragmode": "zoom", "plot_bgcolor": "white", "paper_bgcolor": "white"})
    if not rows:
        figure.layout["annotations"] = [{"text": "No reads passed the density/start filters", "x": 0.5,
                                         "y": 0.5, "xref": "paper", "yref": "paper", "showarrow": False}]
    return figure


def _json_number(value):
    """Convert non-finite floats to null-compatible values before JSON export."""
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        if value.is_integer() and abs(value) < 1e15:
            return int(value)
    return value


def _clean(value):
    """Recursively normalize a figure for strict JSON serialization."""
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_clean(v) for v in value]
    return _json_number(value)


def to_json(figure: dict) -> str:
    """Serialize the figure as strict JSON, without NaN or Infinity."""
    return json.dumps(_clean(figure), indent=2, ensure_ascii=False, allow_nan=False)


def save_plot(figure: Figure, prefix: Path) -> None:
    """save_analysis_plot: config, then report_details/<name>.plotly.json."""
    config = dict(DEFAULT_CONFIG)
    config.update(displaylogo=False, responsive=True,
                  toImageButtonOptions={"format": "png", "filename": prefix.name,
                                        "width": 1800, "height": 900, "scale": 1})
    details = prefix.parent / "report_details"
    details.mkdir(parents=True, exist_ok=True)
    (details / (prefix.name + ".plotly.json")).write_text(to_json(figure.build(config)) + "\n", encoding="utf-8")


def render(rows: list[dict], save: Path, barcode: str, max_edge: float, mismatch: int, include_km: bool = False) -> None:
    """NanoTel.R's per-read plot and histogram, for rows already in df_for_plot order."""
    length_column = "Telomere_length" + ("" if mismatch == 0 else "_mismatch")
    final = []
    ids, events = [], []
    if include_km:
        from telotale.analysis.nanotel.kaplan_meier import BUFFER
    for r in rows:
        edge = r["SeqLen_minus_RunMed"]
        if edge is None:
            ids.append(None)
            events.append(None)
            final.append(None)              # R's df[NA, ] keeps an all-NA row
        elif edge > max_edge:
            final.append(r[length_column])
            ids.append(str(r['sequence_ID']).split()[0])
            if include_km:
                end = r['Telomere_end' + ('' if mismatch == 0 else '_mismatch')]
                events.append(int(r['sequence_length'] - end >= BUFFER))
            else:
                events.append(None)
    save_plot(line_figure(rows, barcode, mismatch, max_edge), save / f"{barcode}_telomere_plot")
    save_plot(histogram_figure(final, barcode, mismatch, include_km=include_km,
                               read_ids=ids, events=events), save / f"{barcode}_telomere_histogram")


def render_requests(requests: list[dict]) -> dict:
    """Report histograms (formerly data/render_nanotel_histograms.R): request id -> figure (default config)."""
    figures = {}
    for request in requests:
        lengths = [None if v is None else float(v) for v in request.get("lengths_bp") or []]
        ids = [None if v is None else str(v) for v in request.get("read_ids") or []]
        if len(ids) != len(lengths):
            raise ValueError("read_ids and lengths_bp differ in length")
        figure = histogram_figure(lengths, str(request["barcode"]), int(request["mismatch_allowance"]),
                                  include_km=request.get("include_km") is True, read_ids=ids)
        figures[request["id"]] = _clean(figure.build())
    return figures
