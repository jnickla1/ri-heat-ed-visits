#!/usr/bin/env python3
"""
hawkins_plot_v23.py  (v22 + outcome-specific label fixes for the supplement figures)
v23 changes (labels only; no data, band or style change; fluid output unchanged):
  - renal: % panel label x-positions moved so "Unexplained" and "Modeled uncertainty" do not collide
  - heat : no left-panel labels for "Care utilization" / "Unexplained" (bands are ~0 thick, so the labels floated)
  - output stem is now hawkins_ED_v28...

Two-panel uncertainty figure, drawn two ways and saved as two files:

  *_split_additive.{pdf,png}      Hawkins & Sutton-style nesting. Band i spans
        2*sqrt(cum_i) .. 2*sqrt(cum_{i+1}) where cum is the running SUM of
        variances. Outer edge = +/-2 sd of total, but a band's visible
        thickness depends on its stacking order (sqrt is concave).
  *_split_proportional.{pdf,png}  Same outer edge (+/-2 sd of total), but the
        half-width is divided among components in proportion to each one's
        share of the variance: hw_i = 2*sqrt(total) * v_i/total. Thickness
        then equals panel b's percentage at the same year. Caption note:
        thickness shows share of variance, not a component's own +/-2 sd.

  Left  : absolute warm-season fluid/electrolyte ED visits per 1,000 adults
  Right : % of total variance (SPLIT_YEAR - PCT_END)

Groups, innermost -> outermost:
  Actionable: Emissions (scenario), Care utilization (util)
  Non-modifiable: DLNM fit (epi); Other (clim_mod, clim_int, demog);
                  Unexplained ED variation (ed_noise)

SHOW_HOLDOUT (env HAWKINS_HOLDOUT=0/1) switches the hold-out window off entirely:
no hold-out bands/points, no second divider, and the projection starts in 2020.
HAWKINS_TAG selects tagged inputs/outputs (e.g. "_trend1").

Windows: fit (2005-2019) | hold-out (2020-2023, observed weather, NOT in the fit) |
projection (2024+). The hold-out is drawn with exactly the same scheme as the fit
window (continuous fitted line, weather backdrop about the linear trend, util / DLNM
fit / unexplained bands), just continued; two dashed vertical lines mark the windows.

History (2005-2019): weather backdrop (mid-orange, centred on a linear
trend of the fitted line) plus bands around the fitted line from util, epi,
ed_noise, split the same way as the projection.

Set HAWKINS_ROOT to point at a different data folder.
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple

plt.rcParams.update({"font.size": 12})
FS_LABEL  = 12
FS_LEGEND = 9
FS_TAG    = 13

ROOT = Path(os.environ.get("HAWKINS_ROOT",
                           os.environ.get("RI_HEAT_PROJECT", "."))).expanduser()
TAG  = os.environ.get("HAWKINS_TAG", "_trend1")   # "" = the df=5 files
SHOW_HOLDOUT = os.environ.get("HAWKINS_HOLDOUT", "1") != "0"
# HAWKINS_OUTCOME: "" (default) = fluid/electrolyte; "allcause", "renal", "heat" for supplements
OUTCOME = os.environ.get("HAWKINS_OUTCOME", "")
OSUFFIX = f"_{OUTCOME}" if OUTCOME else ""
CSV  = ROOT / f"hawkins_components_all{OSUFFIX}{TAG}.csv"
HIST = ROOT / f"hawkins_historical{OSUFFIX}{TAG}.csv"
HOLD = ROOT / f"hawkins_holdout{OSUFFIX}{TAG}.csv"
OBS  = ROOT / f"observed_summer_totals_all{OSUFFIX}{TAG}.csv"
# how the care-utilization half-width enters the yellow lines (additive figure only):
#   "quad"   : added in quadrature with weather + DLNM fit, exactly like the ribbons, so the
#              lines sit on the ribbons' outer 'Other' edge at the start of the projection
#   "linear" : utilization half-width simply ADDED to the weather + DLNM half-width. Flares
#              and pinches as much as the blue band does (a conservative envelope), but the
#              lines then sit outside the ribbons' 'Other' edge at the start of the projection
LINE_UTIL = os.environ.get("HAWKINS_LINE_UTIL", "quad")
# lines' centre eases from the continued fit-window trend to the projection centre over this many
# years; 1 = lines follow the projection from the first post-fit year (use with a no-drift projection)
BLEND_YEARS = max(int(os.environ.get("HAWKINS_BLEND", "5")), 1)
SHOW_LINES = os.environ.get("HAWKINS_LINES", "1") != "0"   # 0 = no yellow weather-range lines
SHOW_SSP = os.environ.get("HAWKINS_SSP", "1") != "0"        # 0 = no per-SSP dashed lines / SSP legend column
MERGE_MODELED = os.environ.get("HAWKINS_MERGE", "0") == "1"  # 1 = DLNM fit + other non-modifiable
                                                            #     drawn as one "modeled uncertainty" band
SUFFIX = (os.environ.get("HAWKINS_SUFFIX", "") + ("_merged" if MERGE_MODELED else "")
          + ("" if SHOW_LINES else "_nolines")
          + ("" if SHOW_SSP else "_nossp"))             # keeps differently styled outputs apart
OUTBASE = ROOT / f"hawkins_ED_v28{OSUFFIX}{TAG}{'_linearutil' if LINE_UTIL == 'linear' else ''}{SUFFIX}"
MODES = ("additive", "proportional")

FIT_START  = 2005
HIST_END   = 2019          # last year in the DLNM fit
# first projected year: hold-out occupies HIST_END+1 .. SPLIT_YEAR-1 when shown
SPLIT_YEAR = 2024 if SHOW_HOLDOUT else HIST_END + 1
ABS_END    = 2075
PCT_START  = HIST_END + 1  # right panel always starts with the first post-fit year
PCT_END    = 2100

# ---- colors (Okabe-Ito; blue = actionable, orange = non-modifiable) -------
C_EMIS  = "#008F8C"   # turquoise / blue-green
C_UTIL  = "#56B4E9"   # sky blue
C_DLNM  = "#DA6C00"   # orange-vermillion (a bit more yellow than Okabe-Ito #D55E00)
C_OTHER = "#F0B000"   # amber (weather, climate-model spread, demography)
C_NOISE = "#F5D79A"   # pale orange
C_OBS   = "white"     # observed points: white fill, black edge

# listed innermost -> outermost
# (label for % panel, short label for absolute panel, keys, color)
GROUPS = [
    ("Emissions",                       "Emissions",         ["scenario"],                        C_EMIS),
    ("Care\nutilization",               "Care\nutilization", ["util"],                            C_UTIL),
    ("DLNM curve fit",                  "DLNM fit",          ["epi"],                             C_DLNM),
    ("Other non-modifiable:\nweather, climate-model\nspread, demography",
                                        "Other\nnon-modifiable", ["clim_mod", "clim_int", "demog"], C_OTHER),
    ("Unexplained\nED variation",       "Unexplained",       ["ed_noise"],                        C_NOISE),
]

if MERGE_MODELED:
    # DLNM curve fit (epi) + Other non-modifiable (clim_mod, clim_int, demog) -> one band, gold
    GROUPS = [GROUPS[0], GROUPS[1],
              ("Modeled uncertainty:\nDLNM fit, weather,\nclimate-model spread,\ndemography",
               "Modeled\nuncertainty", ["epi", "clim_mod", "clim_int", "demog"], C_OTHER),
              GROUPS[4]]

# x-windows (fraction of the x-range) for labels in the proportional version
PROP_LABEL_WINDOWS = {
    "Care\nutilization":      (0.30, 0.34),
    "DLNM fit":               (0.55, 0.59),
    "Emissions":              (0.86, 0.90),
}

# x-windows for labels in the additive left panel (keeps "Care utilization" and the
# "Unexplained" label above it clear of the legend)
ADD_LABEL_WINDOWS = {
    "Care\nutilization":      (0.42, 0.50),
}

# Fixed x (year) for selected labels in the % panel, so Care utilization / DLNM curve
# fit / Emissions never overlap. Others use the widest point in (0.30, 0.72).
PCT_LABEL_X = {
    "Care\nutilization": 2038,
    "DLNM curve fit":    2045,
    "Emissions":         2087,
}

# v23: outcome-specific label overrides (empty for fluid, i.e. OUTCOME == "")
_MODELED = "Modeled uncertainty:\nDLNM fit, weather,\nclimate-model spread,\ndemography"
PCT_LABEL_X_BY_OUTCOME = {
    "renal": {"Unexplained\nED variation": 2085, _MODELED: 2080},
}
PCT_LABEL_X.update(PCT_LABEL_X_BY_OUTCOME.get(OUTCOME, {}))
SKIP_ABS_LABELS = {
    "heat": {"Care\nutilization", "Unexplained"},   # variance share < ~1% => band not visible
}.get(OUTCOME, set())

# historical bands hugging the fitted line, innermost -> outermost
HIST_COMPONENTS = [
    ("Care utilization", ["util"],     C_UTIL),
    ("DLNM fit",         ["epi"],      C_OTHER if MERGE_MODELED else C_DLNM),
    ("Unexplained",      ["ed_noise"], C_NOISE),
]


def boilerplate(ax):
    ax.tick_params(direction="in", bottom=True, top=True, left=True, right=True)
    ax.tick_params(axis="x", pad=5)
    for s in ax.spines.values():
        s.set_linewidth(0.8)


def label_band(ax, x, lo, hi, text, x_window=(0.15, 0.88), color="0.05", force_i=None):
    """Label at the band's widest point within x_window (fractions of x-range),
    or at index force_i. Returns the index used."""
    if not text:
        return None
    width = np.asarray(hi) - np.asarray(lo)
    a, b = int(x_window[0] * len(x)), int(x_window[1] * len(x))
    if b <= a:
        a, b = 0, len(x)
    i = force_i if force_i is not None else a + int(np.argmax(width[a:b]))
    ax.text(x[i], (lo[i] + hi[i]) / 2, text, ha="center", va="center",
            fontsize=FS_LABEL, color=color, zorder=10, linespacing=0.95,
            bbox=dict(facecolor="white", alpha=0.62, edgecolor="none", pad=1.6))
    return i


def _sum(df, keys):
    return sum((df[k].to_numpy(dtype=float) for k in keys if k in df.columns),
               np.zeros(len(df)))


def band_edges(variances, mode):
    """Half-width (inner, outer) arrays for each component, innermost first.

    additive     : 2*sqrt(cumulative sum of variances)  (outer = 2*sqrt(total))
    proportional : 2*sqrt(total) * cumulative variance share
    Both end at the same outer edge, 2*sqrt(total)."""
    edges = []
    if mode == "additive":
        cum = np.zeros_like(variances[0])
        prev = np.zeros_like(variances[0])
        for v in variances:
            cum = cum + v
            hw = 2 * np.sqrt(cum)
            edges.append((prev, hw))
            prev = hw
    elif mode == "proportional":
        total = np.sum(variances, axis=0)
        tot_hw = 2 * np.sqrt(total)
        cs = np.zeros_like(total)
        prev = np.zeros_like(total)
        for v in variances:
            cs = cs + v
            hw = tot_hw * cs / total
            edges.append((prev, hw))
            prev = hw
    else:
        raise ValueError(mode)
    return edges


def plot_absolute(ax, yr, centre, dsub, groups, mode):
    """Each group fills only its own annulus on both sides of centre."""
    variances = [_sum(dsub, keys) for _, _, keys, _ in groups]
    edges = band_edges(variances, mode)
    for (_, short, _, color), (lo, hi) in zip(groups, edges):
        ax.fill_between(yr, centre + lo, centre + hi,
                        color=color, lw=0, zorder=2, antialiased=False)
        ax.fill_between(yr, centre - hi, centre - lo,
                        color=color, lw=0, zorder=2, antialiased=False)
    # In proportional mode the three inner bands are thin and their labels
    # would pile up at the same x, so each gets its own x-window (fractions
    # of the x-range).
    windows = PROP_LABEL_WINDOWS if mode == "proportional" else ADD_LABEL_WINDOWS
    used = {}
    for (_, short, _, _), (lo, hi) in zip(groups, edges):
        # "Unexplained" is placed directly above the "Care utilization" label
        force = used.get("Care\nutilization") if short == "Unexplained" else None
        if short in SKIP_ABS_LABELS:      # v23: invisible band, no label
            used[short] = None
            continue
        used[short] = label_band(ax, yr, centre + lo, centre + hi, short,
                                 x_window=windows.get(short, (0.15, 0.88)), force_i=force)
    return edges[-1][1]


def plot_percent(ax, yr, total, dsub, groups, x_window=(0.30, 0.72)):
    # (the % panel keeps the long names; PCT_LABEL_WINDOWS overrides x-windows)
    lower = np.zeros_like(total)
    entries = []
    for name, _, keys, color in groups:
        upper = lower + 100 * _sum(dsub, keys) / total
        ax.fill_between(yr, lower, upper, color=color, lw=0, zorder=2,
                        antialiased=False)
        entries.append((lower.copy(), upper.copy(), name))
        lower = upper
    for lo, hi, name in entries:
        if np.max(hi - lo) < 6:      # too thin to hold a label
            continue
        fi = (int(np.argmin(np.abs(np.asarray(yr) - PCT_LABEL_X[name])))
              if name in PCT_LABEL_X else None)
        label_band(ax, yr, lo, hi, name, x_window=x_window, force_i=fi)


def weather_lines(h, d, mode):
    """One pair of lines: centre +/- the outer edge of [care utilization, DLNM fit, weather].

    Fit window (<= HIST_END)
      centre     : trend term at average weather (trend_level; declines ~0.6 %/yr)
      half-width : care utilization (trend_level * se_t)^2  -> flares at the ends, pinches mid-window
                   DLNM fit = its fit-window mean; weather = the first projected year's climate terms
    Years HIST_END+1 .. SPLIT_YEAR
      half-width : the projection's own components (same nesting as the ribbons)
      centre     : the fit-window trend CONTINUED at its end-of-window slope, eased over
                   BLEND_YEARS into the projection's centre, so there is no step at 2019/2020
                   and the lines meet the projected centre exactly at 2024."""
    fit = h[h["Year"] <= HIST_END]
    yrs = fit["Year"].to_numpy(dtype=float)
    if "trend_level" in fit.columns and fit["trend_level"].notna().all():
        cen = fit["trend_level"].to_numpy(dtype=float)
    else:                                    # fallback: straight line through the fitted line
        pf = np.polyfit(yrs - yrs.mean(), fit["fitted_total"].to_numpy(), 1)
        cen = np.polyval(pf, yrs - yrs.mean())
    se = fit["se"].to_numpy(dtype=float) if "se" in fit.columns else None
    util_t = (cen * se) ** 2 if se is not None else fit["util"].to_numpy(dtype=float)
    epi_bar = np.full_like(cen, fit["epi"].mean())
    d0 = d[d["Year"] > HIST_END].iloc[0]
    wx = np.full_like(cen, sum(float(d0[k]) for k in ("scenario", "clim_mod", "clim_int", "demog")))
    ed = fit["ed_noise"].to_numpy(dtype=float)

    dd = d[(d["Year"] > HIST_END) & (d["Year"] <= SPLIT_YEAR)].reset_index(drop=True)
    var_g = [_sum(dd, keys) for _, _, keys, _ in GROUPS]
    other_idx = [("clim_int" in g[2]) for g in GROUPS].index(True)   # the weather-bearing group

    if LINE_UTIL == "linear" and mode == "additive":
        hw_fit  = 2 * np.sqrt(epi_bar + wx) + 2 * np.sqrt(util_t)
        non_u   = _sum(dd, ["scenario", "clim_mod", "demog", "clim_int", "epi"])
        hw_proj = 2 * np.sqrt(non_u) + 2 * np.sqrt(dd["util"].to_numpy(dtype=float))
    else:
        hw_fit  = band_edges([util_t, epi_bar, wx, ed], mode)[2][1]
        hw_proj = band_edges(var_g, mode)[other_idx][1]

    # centre in the post-fit years: continued fit-window trend -> projection centre
    if "tr_ann" in fit.columns:
        S = float(fit["tr_ann"].iloc[-1] - fit["tr_ann"].iloc[-2])
    else:
        S = float(np.log(cen[-1] / cen[-2]))
    t = dd["Year"].to_numpy(dtype=float)
    ext = cen[-1] * np.exp(S * (t - HIST_END))
    wgt = np.clip((t - HIST_END) / BLEND_YEARS, 0, 1)
    c_proj = (1 - wgt) * ext + wgt * dd["centre"].to_numpy(dtype=float)

    return (np.concatenate([yrs, t]), np.concatenate([cen, c_proj]),
            np.concatenate([hw_fit, hw_proj]))


def draw_history(ax, h, o, mode, d=None):
    hy = h["Year"].to_numpy(dtype=float)
    hf = h["fitted_total"].to_numpy()

    # ribbons run half a year past the last year (to the divider)
    hx  = np.append(hy, hy[-1] + 0.5)
    ext = lambda a: np.append(a, a[-1])

    variances = [_sum(h, keys) for _, keys, _ in HIST_COMPONENTS]
    edges = band_edges(variances, mode)
    for (_, _, color), (lo, hi) in zip(HIST_COMPONENTS, edges):
        ax.fill_between(hx, ext(hf + lo), ext(hf + hi), color=color, lw=0,
                        zorder=2, antialiased=False)
        ax.fill_between(hx, ext(hf - hi), ext(hf - lo), color=color, lw=0,
                        zorder=2, antialiased=False)
    outer = edges[-1][1]
    lo_y, hi_y = (hf - outer).min(), (hf + outer).max()

    # weather / DLNM fit / utilization range: above the bands, below line and points
    if d is not None and SHOW_LINES:
        lx, lc, lw_ = weather_lines(h, d, mode)
        for sgn in (+1, -1):
            ax.plot(lx, lc + sgn * lw_, "-", color=C_OTHER, lw=2.6,
                    solid_capstyle="butt", zorder=4)
        lo_y, hi_y = min(lo_y, (lc - lw_).min()), max(hi_y, (lc + lw_).max())

    ax.plot(hy, hf, "-", color="k", lw=2.0, zorder=6)
    if o is not None:
        ax.plot(o["Year"], o["total"], "o", ms=4.5, color=C_OBS,
                mec="k", mew=0.8, zorder=7)
        lo_y, hi_y = min(lo_y, o["total"].min()), max(hi_y, o["total"].max())
    return lo_y, hi_y


def build_figure(mode, d, h, o, hd=None):
    yr_all, centre_all, total_all = (d["Year"].to_numpy(),
                                     d["centre"].to_numpy(),
                                     d["total"].to_numpy())
    m_abs = (yr_all >= SPLIT_YEAR) & (yr_all <= ABS_END)
    yr_a, centre_a, d_a = yr_all[m_abs], centre_all[m_abs], d[m_abs].reset_index(drop=True)
    m_pct = (yr_all >= PCT_START) & (yr_all <= PCT_END)
    yr_p, total_p, d_p = yr_all[m_pct], total_all[m_pct], d[m_pct].reset_index(drop=True)

    fig, (ax_l, ax_r) = plt.subplots(
        1, 2, figsize=(30 / 2.54, 10 / 2.54 * 1.1), constrained_layout=True,
        gridspec_kw={"width_ratios": [2.3, 0.8], "wspace": 0.08})

    boilerplate(ax_l); ax_l.set_xlim(FIT_START, ABS_END)
    ax_l.set_xlabel("Year")
    _ylabels = {
        "":         "Warm-season fluid/electrolyte\nED visits per 1,000 adults",
        "allcause": "Warm-season all-cause\nED visits per 1,000 adults",
        "renal":    "Warm-season renal\nED visits per 1,000 adults",
        "heat":     "Warm-season explicit heat-related\nED visits per 1,000 adults",
    }
    ax_l.set_ylabel(_ylabels.get(OUTCOME, f"Warm-season {OUTCOME}\nED visits per 1,000 adults"))
    boilerplate(ax_r); ax_r.set_xlim(PCT_START, PCT_END)
    ax_r.set_xlabel("Year"); ax_r.set_ylim(0, 100)
    ax_r.set_yticks(np.arange(0, 110, 10))
    ax_r.set_ylabel("Fractional contribution\nto total variance (%)")

    # ---- left panel ----
    ylo, yhi = np.inf, -np.inf
    if h is not None:
        h_draw, o_draw = h, o
        if hd is not None:                   # continue the fit-window scheme through the hold-out
            cols = ["Year", "fitted_total", "epi", "util", "ed_noise"]
            h_draw = pd.concat([h, hd[cols]], ignore_index=True)   # fit-window extras kept
            if "observed" in hd.columns:
                ho = hd[["Year", "observed"]].rename(columns={"observed": "total"})
                o_draw = ho if o is None else pd.concat([o[["Year", "total"]], ho],
                                                        ignore_index=True)
        ylo, yhi = draw_history(ax_l, h_draw, o_draw, mode, d=d)
    ax_l.plot(yr_a, centre_a, "-", color="k", lw=2.0, zorder=6)
    for scn, ls in (("ssp245", "--"), ("ssp370", "-."), ("ssp585", ":")):
        if SHOW_SSP and scn in d_a.columns:
            ax_l.plot(yr_a, d_a[scn], ls, color="k", lw=0.9, zorder=6)
    divs = (HIST_END + 0.5, SPLIT_YEAR - 0.5) if SHOW_HOLDOUT else (HIST_END + 0.5,)
    for xv in divs:
        ax_l.axvline(xv, color="0.35", lw=0.8, ls=(0, (4, 3)), zorder=3)
    hw = plot_absolute(ax_l, yr_a, centre_a, d_a, GROUPS, mode)
    ylo = min(ylo, (centre_a - hw).min())
    yhi = max(yhi, (centre_a + hw).max())
    pad = 0.05 * (yhi - ylo)
    ax_l.set_ylim(ylo - pad, yhi + pad)
    # window labels along the bottom edge
    windows = [(FIT_START, HIST_END + 0.5, "DLNM fit window")]
    if SHOW_HOLDOUT:
        windows.append((HIST_END + 0.5, SPLIT_YEAR - 0.5, "hold-out\n(not fit)"))
    windows.append((windows[-1][1], ABS_END, "projection"))
    for x0, x1, txt in windows:
        small = txt.startswith("hold-out")
        ax_l.text((x0 + x1) / 2, 0.015, txt, transform=ax_l.get_xaxis_transform(),
                  ha="center", va="bottom", fontsize=6.3 if small else 8, color="0.25",
                  linespacing=0.9, zorder=8,
                  bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.6))

    # ---- right panel ----
    plot_percent(ax_r, yr_p, total_p, d_p, GROUPS)

    for ax, tag in ((ax_l, "a"), (ax_r, "b")):
        ax.text(0.02, 0.965, f"{tag})", transform=ax.transAxes,
                fontsize=10, fontweight="bold", va="top")

    # ---- legends: main column (lines + source swatches), SSP column to its right ----
    def box(c):                       # one swatch; c=None -> invisible spacer
        return (Patch(facecolor="none", edgecolor="none") if c is None else
                Patch(facecolor=c, edgecolor="0.35", linewidth=0.4))
    entries = [
        (Line2D([0], [0], color="k", lw=2.0), "DLNM fit to historical /\n projected likely future"),
        (Line2D([0], [0], marker="o", color=C_OBS, mec="k", mew=0.8, lw=0, ms=4.5),
         "Observed seasonal total"),
    ]
    if SHOW_LINES:
        entries.append((Line2D([0], [0], color=C_OTHER, lw=2.6),
                        "Range incl. weather, DLNM fit\n and care utilization (\u00b12 SD)"))
    non_mod = ((box(C_OTHER), box(C_NOISE), box(None)) if MERGE_MODELED
               else (box(C_DLNM), box(C_OTHER), box(C_NOISE)))
    entries += [(non_mod, "Non-modifiable uncertainties"),                 # modelled / unexplained shades
                ((box(C_UTIL), box(C_EMIS), box(None)), "Modifiable uncertainties")]
    handles = [e[0] for e in entries]
    labels = [e[1] for e in entries]
    leg1 = ax_l.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.15, 1.0),
                       fontsize=FS_LEGEND, framealpha=0.85, handlelength=1.8,
                       labelspacing=0.5,
                       handler_map={tuple: HandlerTuple(ndivide=None, pad=0)})
    ax_l.add_artist(leg1)

    fig.canvas.draw()                 # need the legend's extent to place the second column
    bb = leg1.get_window_extent(fig.canvas.get_renderer()).transformed(ax_l.transAxes.inverted())
    if SHOW_SSP:
        ssp = [
            Line2D([0], [0], color="k", lw=0.9, ls="--", label="SSP2-4.5 (moderate emissions)"),
            Line2D([0], [0], color="k", lw=0.9, ls="-.", label="SSP3-7.0 (high emissions)"),
            Line2D([0], [0], color="k", lw=0.9, ls=":",  label="SSP5-8.5 (improbably extreme)"),
        ]
        ax_l.legend(handles=ssp, loc="upper left", bbox_to_anchor=(bb.x1 + 0.006, bb.y1),
                    borderaxespad=0, fontsize=FS_LEGEND, framealpha=0.85,
                    handlelength=1.8, labelspacing=0.5)

    stem = f"{OUTBASE}_split_{mode}"
    fig.savefig(f"{stem}.pdf", format="pdf", bbox_inches="tight")
    fig.savefig(f"{stem}.png", dpi=400, format="png", bbox_inches="tight")
    print(f"wrote {stem}.pdf / .png")
    return fig


def main():
    d = pd.read_csv(CSV).sort_values("Year").reset_index(drop=True)
    h = pd.read_csv(HIST).sort_values("Year") if HIST.exists() else None
    hd = (pd.read_csv(HOLD).sort_values("Year")
          if (SHOW_HOLDOUT and HOLD.exists()) else None)
    if SHOW_HOLDOUT and hd is None:
        print(f"note: {HOLD.name} not found; hold-out window not drawn")
    o = pd.read_csv(OBS) if OBS.exists() else None

    # boundary diagnostic: component variances, last historical vs first
    # projected year (care utilization / DLNM fit should be continuous)
    if h is not None:
        hl = h[h["Year"] == HIST_END].iloc[0]
        pf = d[d["Year"] == SPLIT_YEAR].iloc[0]
        h0 = hd.iloc[0] if hd is not None else None
        print(f"{'component':<10}{HIST_END:>12}{(int(h0['Year']) if h0 is not None else '-'):>12}"
              f"{SPLIT_YEAR:>12}   (variance: last fit | first hold-out | first projected)")
        for k in ("scenario", "util", "epi", "ed_noise"):
            hv = h0.get(k, float('nan')) if h0 is not None else float('nan')
            print(f"{k:<10}{hl.get(k, float('nan')):>12.5f}{hv:>12.5f}"
                  f"{pf.get(k, float('nan')):>12.5f}")
    if hd is not None and "observed" in hd.columns:
        z = (hd["observed"] - hd["fitted_total"]) / np.sqrt(hd["total"])
        print("hold-out z-scores:", dict(zip(hd["Year"].astype(int), z.round(2))))

    import datetime as _dt
    print(f"TAG = {TAG!r} | SHOW_HOLDOUT = {SHOW_HOLDOUT}")
    for pth in (CSV, HIST, HOLD, OBS):
        stamp = (_dt.datetime.fromtimestamp(pth.stat().st_mtime).strftime("%Y-%m-%d %H:%M")
                 if pth.exists() else "MISSING")
        print(f"  {pth.name:<42}{stamp}")
    print(f"  projection centre {SPLIT_YEAR}: {d.loc[d.Year == SPLIT_YEAR, 'centre'].iloc[0]:.3f}")
    print(f"  LINE_UTIL = {LINE_UTIL!r}")
    for _m in ("additive", "proportional"):
        _x, _c, _w = weather_lines(h, d, _m)
        _i = {int(y): k for k, y in enumerate(_x)}
        print(f"  weather lines {_m}: centre 2019 {_c[_i[2019]]:.3f} -> 2020 {_c[_i[2020]]:.3f} -> "
              f"{int(_x[-1])} {_c[-1]:.3f} (projection {d.loc[d.Year == _x[-1], 'centre'].iloc[0]:.3f}); "
              f"half-width 2012 {_w[_i[2012]]:.3f} | 2019 {_w[_i[2019]]:.3f} | {int(_x[-1])} {_w[-1]:.3f}")
    OUTBASE.parent.mkdir(parents=True, exist_ok=True)
    for mode in MODES:
        build_figure(mode, d, h, o, hd)
    if matplotlib.get_backend().lower() != "agg":
        plt.show()


if __name__ == "__main__":
    main()
