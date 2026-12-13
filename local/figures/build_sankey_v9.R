# build_sankey_v9.R -- v8 plus: the two sub-0.1% groups (county not assigned, ZIP not matched)
# peel off their total as a hairline and widen to their mark. Mark sizes are unchanged from v8.
# Earlier changes (v8, from v7):
#   1. Funnel and county counts come from the Stronghold recount (sankey_recount.R), not the
#      stale cache: sankey_funnel_counts.csv and sankey_county_counts.csv in project_dir.
#   2. Last exclusion = age <18, missing age, or unmatched ZIP (so the arithmetic closes
#      on the analytic cohort, 2,554,779).
#   3. County column recounted from ALL records (ZIP -> county, ri_zip_geo.csv), so it adds up
#      to "All ED visits"; out-of-state / unmatched ZIPs go to the "Unknown location" box.
#      (v7 county numbers were stale: June-August, age >=45.)
#   4. "Heat-Attributed" -> "Explicitly heat-related"; ">=18" -> "\u226518".
#   5. Diagnosis ribbons start from a full-height "All adults" bar, not the
#      Admitted/Discharged boundary; title removed (the caption carries it); tighter canvas.
library(ggplot2)
library(dplyr)
library(stringr)
COL_EP_BLUE <- "#4C78A8"
library(data.table)

project_dir <- Sys.getenv("RI_HEAT_PROJECT", ".")   # Zenodo release: local working folder
cache_path  <- file.path(project_dir, "sankey_counts_cache.rds")
out_dir     <- file.path(project_dir, "figs")
dir.create(path.expand(out_dir), showWarnings = FALSE)

SHOW_COUNTY <- TRUE

# Counts: funnel and counties from sankey_recount.R (Stronghold); outcome and disposition
# counts are the Table 1 values for the analytic cohort.
EXPORT <- file.path(path.expand(project_dir), "stronghold_export1213")
fun    <- fread(file.path(EXPORT, "sankey_funnel_counts.csv"))
getn   <- function(k) as.numeric(fun[step == k, n])
T1_PATH <- file.path(EXPORT, "Table1_main_results.csv")
t1   <- fread(T1_PATH)
num  <- function(x) as.numeric(gsub("[^0-9]", "", sub("\\(.*", "", x)))   # strip commas/spaces/"(pct)"
t1_row <- function(o) t1[trimws(Outcome) == o]
n_total_cohort <- num(t1_row("All-cause")[["Total ED presentations"]])
n_admitted     <- num(t1_row("All-cause")[["Hospitalized, n (%)"]])
n_intmed       <- num(t1_row("Renal")[["Total ED presentations"]])
n_fluid        <- num(t1_row("Fluid/electrolyte")[["Total ED presentations"]])
n_heat         <- num(t1_row("Explicit heat illness")[["Total ED presentations"]])
n_discharged   <- n_total_cohort - n_admitted
# Last exclusion split in two: age <18 or missing (fixed from recount) and the computed residual
n_age_excl <- getn("age_under18") + getn("age_missing")
n_resid    <- getn("years_2005_2019") - n_age_excl - n_total_cohort
cat("Cohort N:", n_total_cohort, "| age <18/missing:", n_age_excl, "| ZIP not matched:", n_resid, "\n")
if (n_resid < 0 || n_resid > 15000) stop("Residual exclusion implausible: ", n_resid)
shared_n <- c(getn("all_ed_visits"), getn("may_september"), getn("years_2005_2019"),
              getn("years_2005_2019") - n_age_excl, n_total_cohort)
LBL_LAST <- "ZIP not matched\nto an RI ZCTA"

cty <- fread(file.path(EXPORT, "sankey_county_counts.csv"))
n_unknown_final <- if ("Unknown" %in% cty$county) cty[county == "Unknown", n] else 0
county_tab <- cty[county != "Unknown"]
stopifnot(sum(cty$n) == shared_n[1])     # county column must add up to "All ED visits"
counts <- list(county_counts = county_tab)

county_df    <- as.data.frame(counts$county_counts)
fmt_n <- function(n) formatC(round(n), format = "d", big.mark = ",")

# ---- Layout constants ----------------------------------------------------
H   <- 0.50
nw  <- 0.48
x_county <- 1.0
xs       <- c(3.0, 5.1, 7.2, 9.3, 11.4)
x_ep     <- 13.6
nw_ep    <- 0.38

y_lo       <- -H / 2
y_hi       <-  H / 2
y_term_bot <- y_hi + 0.18
tw         <- nw * 0.75

COL_MAIN      <- "#2c3e50"
COL_CONT      <- "#5d6d7e"
COL_EXCL      <- "#c0392b"
COL_ADMITTED  <- "#1a5276"   # dark navy for admitted sub-block
COL_EP_YELLOW <- "#D18F00"   # dark yellow, matches renal color in other figures
COL_EP_PINK   <- "#f194aa"

county_cols <- c(Bristol    = "#1a5276",
                 Kent       = "#1f618d",
                 Newport    = "#2874a6",
                 Providence = "#2e86c1",
                 Washington = "#3498db")
county_order <- c("Bristol", "Newport", "Washington", "Kent", "Providence")

county_df  <- county_df[match(county_order, county_df$county), ]
county_df  <- county_df[!is.na(county_df$county), ]
county_n   <- county_df$n
county_frac <- county_n / sum(county_n)
county_h    <- county_frac * H

y_splay   <- 0.65
y_splay_centers <- seq(-y_splay + 0.35, y_splay + 0.15, length.out = length(county_order))

county_y_lo_splay <- y_splay_centers - county_h / 2
county_y_hi_splay <- y_splay_centers + county_h / 2

county_y_lo_cont <- y_lo + cumsum(c(0, county_frac[-length(county_frac)])) * H
county_y_hi_cont <- county_y_lo_cont + county_h

# ---- County box data frame -----------------------------------------------
county_box_df <- data.frame(
  xmin    = x_county - nw,
  xmax    = x_county + nw,
  ymin    = county_y_lo_splay,
  ymax    = county_y_hi_splay,
  xc      = x_county,
  yc      = y_splay_centers,
  fill    = county_cols[county_order],
  county  = county_order,
  n_val   = county_n,
  h_box   = county_h,
  stringsAsFactors = FALSE
)
label_thresh <- 0.10
county_box_df$inside  <- county_box_df$h_box >= label_thresh
county_box_df$y_below <- county_box_df$ymin - 0.025

# ---- Unknown location box ------------------------------------------------
H_unk <- max(H * (n_unknown_final / max(sum(county_n), 1)), 0.006)   # minimum so it stays visible
y_unk_lo <- max(county_y_hi_splay) + 0.14
y_unk_hi <- y_unk_lo + H_unk

unk_box_df <- data.frame(
  xmin = x_county - nw, xmax = x_county + nw,
  ymin = y_unk_lo, ymax = y_unk_hi,
  xc = x_county, yc = (y_unk_lo + y_unk_hi) / 2
)

# ---- Bezier ribbon helper ------------------------------------------------
make_ribbon <- function(x0, y0_lo, y0_hi, x1, y1_lo, y1_hi,
                        n = 120, grp, fill) {
  t  <- seq(0, 1, length.out = n)
  cx <- (x0 + x1) / 2
  px <- (1-t)^3*x0 + 3*(1-t)^2*t*cx + 3*(1-t)*t^2*cx + t^3*x1
  sm <- t^2 * (3 - 2*t)
  data.frame(
    x = c(px, rev(px)),
    y = c(y0_hi + (y1_hi - y0_hi)*sm,
          rev(y0_lo + (y1_lo - y0_lo)*sm)),
    group = grp, fill = fill, stringsAsFactors = FALSE
  )
}

# ---- County ribbons ------------------------------------------------------
county_ribbons <- lapply(seq_along(county_order), function(i) {
  make_ribbon(
    x0 = x_county + nw, y0_lo = county_y_lo_splay[i], y0_hi = county_y_hi_splay[i],
    x1 = xs[1]    - nw, y1_lo = county_y_lo_cont[i],  y1_hi = county_y_hi_cont[i],
    grp = paste0("cty_", i),
    fill = county_cols[county_order[i]]
  )
})
county_ribbon_df <- do.call(rbind, county_ribbons)

# ---- Main attrition ribbons ----------------------------------------------
# NOTE: lbl_excl has only 3 entries (between 4 stages); update age label
lbl_main  <- c("All ED visits", "May\u2013\nSeptember",
               "2005\u20132019", "Age \u226518 yrs", "Analytic cohort")
lbl_excl  <- c("Not May\u2013September", "2020\u20132023", "Age <18\nor missing", LBL_LAST)

n_stages  <- length(shared_n)
n_excl_s  <- n_stages - 1
ret       <- shared_n[-1] / shared_n[-n_stages]
excl_frac <- 1 - ret
excl_n    <- shared_n[-n_stages] - shared_n[-1]

all_ribbons  <- list()
term_df_list <- list()

for (i in seq_len(n_excl_s)) {
  x_exit  <- xs[i]   + nw
  x_enter <- xs[i+1] - nw
  h_cont  <- H * ret[i]
  h_excl  <- H * excl_frac[i]
  x_mid   <- (xs[i] + xs[i+1]) / 2

  all_ribbons[[paste0("C",i)]] <- make_ribbon(
    x0=x_exit,  y0_lo=y_lo,          y0_hi=y_lo+h_cont,
    x1=x_enter, y1_lo=y_lo,          y1_hi=y_lo+h_cont,
    grp=paste0("C",i), fill=COL_CONT)

  all_ribbons[[paste0("E",i)]] <- make_ribbon(
    x0=x_exit,    y0_lo=y_lo+h_cont, y0_hi=y_hi,
    x1=x_mid-tw,  y1_lo=y_term_bot,  y1_hi=y_term_bot+h_excl,
    grp=paste0("E",i), fill=COL_EXCL)

  term_df_list[[i]] <- data.frame(
    xmin=x_mid-tw, xmax=x_mid+tw,
    ymin=y_term_bot, ymax=y_term_bot+max(h_excl, 0.012),
    xc=x_mid, yc=y_term_bot+max(h_excl, 0.012)/2,
    y_lbl=y_term_bot-0.07,
    lbl_in=if (h_excl < 0.02) "" else paste0("-",fmt_n(excl_n[i]),"\n(",round(100*excl_frac[i],1),"%)"),
    lbl_dn=if (h_excl < 0.02) paste0("-",fmt_n(excl_n[i])," (<0.1%)\n",lbl_excl[i]) else lbl_excl[i],
    stringsAsFactors=FALSE)
}

ribbon_df <- do.call(rbind, all_ribbons)
term_df   <- do.call(rbind, term_df_list)

# ---- Main blocks (blocks 1-3 drawn normally; block 4 handled separately) -
block_df <- data.frame(
  xmin=xs-nw, xmax=xs+nw, ymin=y_lo, ymax=y_hi,
  xc=xs, label=lbl_main, n_val=shared_n, stringsAsFactors=FALSE)
block_df_main <- block_df[1:4, ]   # drawn with standard fill
block_df_4    <- block_df[5, ]     # handled separately as split block

# ---- Split block 4: Discharged (bottom) and Admitted (top) ---------------
frac_discharged <- n_discharged / n_total_cohort   # ~0.748
frac_admitted   <- n_admitted   / n_total_cohort   # ~0.252
y_split <- y_lo + H * frac_discharged              #  ~0.124

split_df <- data.frame(
  xmin  = xs[5] - nw,
  xmax  = xs[5] + nw,
  ymin  = c(y_lo,   y_split),
  ymax  = c(y_split, y_hi),
  fill  = c(COL_CONT, COL_ADMITTED),
  label = c("Discharged", "Admitted"),
  n_lbl = c(paste0("N=", fmt_n(n_discharged)),
             paste0("N=", fmt_n(n_admitted))),
  yc    = c((y_lo + y_split)/2, (y_split + y_hi)/2),
  stringsAsFactors = FALSE
)

# ---- Expansion triangles (blocks 2-4) ------------------------------------
tri_d    <- nw * 0.55
tri_list <- lapply(2:n_stages, function(i) {
  h_cont <- H * ret[i-1]
  x_face <- xs[i] - nw
  data.frame(
    x=c(x_face-tri_d, x_face, x_face),
    y=c(y_lo+h_cont/2, y_lo, y_hi),
    group=paste0("tri_",i), stringsAsFactors=FALSE)
})
tri_df <- do.call(rbind, tri_list)

# ---- Endpoint boxes and ribbons ------------------------------------------
# Three endpoints: Renal (green), Fluid (blue), Heat (pink)
# Denominator is n_total_cohort (2,554,779) for consistency with updated counts
frac_renal <- n_intmed / n_total_cohort
frac_fluid <- n_fluid  / n_total_cohort
frac_heat  <- n_heat   / n_total_cohort

# Source positions on the right face of block 4 (stacked bottom to top)
# Ribbons originate from the Admitted/Discharged boundary so they visually
# span both groups rather than appearing to come only from Discharged.
total_src_h    <- H * (frac_renal + frac_fluid + frac_heat)
x_bar_lo <- xs[5] + nw + 0.12; x_bar_hi <- x_bar_lo + 0.10   # v8: full-height "all adults" bar
y_ep_src_lo    <- 0 - total_src_h / 2
y_renal_src_lo <- y_ep_src_lo
y_renal_src_hi <- y_ep_src_lo + H * frac_renal
y_fluid_src_lo <- y_renal_src_hi
y_fluid_src_hi <- y_fluid_src_lo + H * frac_fluid
y_heat_src_lo  <- y_fluid_src_hi
y_heat_src_hi  <- y_heat_src_lo  + H * frac_heat

# Endpoint box heights (magnified for readability)
h_ep_renal <- max(H * frac_renal * 4, 0.15)
h_ep_fluid <- max(H * frac_fluid * 4, 0.15)
h_ep_heat  <- max(H * frac_heat  * 4, 0.15)

y_ep_gap       <- 0.08
y_ep_renal_lo  <- 0.08
y_ep_renal_hi  <- y_ep_renal_lo + h_ep_renal
y_ep_fluid_lo  <- y_ep_renal_lo - y_ep_gap - h_ep_fluid
y_ep_fluid_hi  <- y_ep_fluid_lo + h_ep_fluid
y_ep_heat_lo   <- y_ep_fluid_lo - y_ep_gap - h_ep_heat
y_ep_heat_hi   <- y_ep_heat_lo  + h_ep_heat

ep_renal_ribbon <- make_ribbon(
  x0=x_bar_hi,   y0_lo=y_renal_src_lo, y0_hi=y_renal_src_hi,
  x1=x_ep-nw_ep, y1_lo=y_ep_renal_lo,  y1_hi=y_ep_renal_hi,
  grp="ep_renal", fill=COL_EP_YELLOW)

ep_fluid_ribbon <- make_ribbon(
  x0=x_bar_hi,   y0_lo=y_fluid_src_lo, y0_hi=y_fluid_src_hi,
  x1=x_ep-nw_ep, y1_lo=y_ep_fluid_lo,  y1_hi=y_ep_fluid_hi,
  grp="ep_fluid", fill=COL_EP_BLUE)

ep_heat_ribbon <- make_ribbon(
  x0=x_bar_hi,   y0_lo=y_heat_src_lo, y0_hi=y_heat_src_hi,
  x1=x_ep-nw_ep, y1_lo=y_ep_heat_lo,  y1_hi=y_ep_heat_hi,
  grp="ep_heat", fill=COL_EP_PINK)

ep_df <- data.frame(
  xmin    = x_ep - nw_ep,
  xmax    = x_ep + nw_ep,
  ymin    = c(y_ep_renal_lo, y_ep_fluid_lo, y_ep_heat_lo),
  ymax    = c(y_ep_renal_hi, y_ep_fluid_hi, y_ep_heat_hi),
  xc      = x_ep,
  yc      = c((y_ep_renal_lo+y_ep_renal_hi)/2,
              (y_ep_fluid_lo+y_ep_fluid_hi)/2,
              (y_ep_heat_lo +y_ep_heat_hi )/2),
  fill    = c(COL_EP_YELLOW, COL_EP_BLUE, COL_EP_PINK),
  label   = c("Renal\nDiagnoses", "Fluid /\nElectrolyte", "Explicitly\nheat-related"),
  n_lbl   = c(paste0("N=", fmt_n(n_intmed)),
              paste0("N=", fmt_n(n_fluid)),
              paste0("N=", fmt_n(n_heat))),
  pct_lbl = c(paste0("(", round(100*frac_renal, 1), "%)"),
              paste0("(", round(100*frac_fluid, 2), "%)"),
              paste0("(", round(100*frac_heat,  3), "%)")),
  stringsAsFactors = FALSE
)

# ---- Axis label data -----------------------------------------------------
axis_df <- data.frame(
  x   = c(x_county, xs, x_ep),
  y   = y_lo - 0.24,
  lbl = c("County of\nResidence", "All ED\nVisits",
          "Summer", "Year",
          "Adult\n(\u226518)", "RI ZIP\nmatched", "Diagnosis"),
  stringsAsFactors = FALSE
)

# ---- Slivers: hairline at the source, widening to the existing mark ---------
HAIR <- 0.0012
i_last <- n_excl_s                       # ZIP-not-matched exclusion
sliver_excl <- make_ribbon(
  x0=xs[i_last]+nw,   y0_lo=y_hi-HAIR,  y0_hi=y_hi,
  x1=term_df$xmin[i_last], y1_lo=term_df$ymin[i_last], y1_hi=term_df$ymax[i_last],
  grp="sl_excl", fill=COL_EXCL)
sliver_unk <- make_ribbon(               # county not assigned -> "All ED visits"
  x0=x_county+nw, y0_lo=y_unk_lo,  y0_hi=y_unk_hi,
  x1=xs[1]-nw,    y1_lo=y_hi-HAIR, y1_hi=y_hi,
  grp="sl_unk", fill=COL_EXCL)
sliver_df <- rbind(sliver_excl, if (n_unknown_final > 0) sliver_unk)

# ---- Assemble plot -------------------------------------------------------
p <- ggplot() +
  # County ribbons
  {if (SHOW_COUNTY) geom_polygon(data=county_ribbon_df,
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.75, color=NA) else list()} +
  # Continuing main-flow ribbons
  geom_polygon(data=ribbon_df[grepl("^C", ribbon_df$group), ],
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.80, color=NA) +
  # Excluded main-flow ribbons
  geom_polygon(data=ribbon_df[grepl("^E", ribbon_df$group), ],
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.85, color=NA) +
  # Endpoint ribbons
  geom_polygon(data=ep_renal_ribbon,
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.80, color=NA) +
  geom_polygon(data=ep_fluid_ribbon,
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.80, color=NA) +
  geom_polygon(data=ep_heat_ribbon,
               aes(x=x, y=y, group=group, fill=fill),
               alpha=0.80, color=NA) +
  geom_polygon(data=sliver_df, aes(x=x, y=y, group=group, fill=fill),
               alpha=0.85, color=NA) +
  scale_fill_identity() +
  # Exclusion terminal boxes + labels
  geom_rect(data=term_df,
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax),
            fill=COL_EXCL, color=NA) +
  geom_text(data=term_df, aes(x=xc, y=yc, label=lbl_in),
            color="white", size=3.2, fontface="bold", lineheight=0.85) +
  geom_text(data=term_df, aes(x=xc + c(0.25, 0, 0, 0.14), y=y_lbl, label=lbl_dn),
            color=COL_EXCL, size=3.3, lineheight=0.85) +
  # County boxes
  {if (SHOW_COUNTY) geom_rect(data=county_box_df,
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, fill=fill),
            color=NA) else list()} +
  # County labels inside thick boxes
  {d <- county_box_df[county_box_df$inside, ]
   if (SHOW_COUNTY && nrow(d) > 0)
     list(
       geom_text(data=d, aes(x=xc, y=yc+0.018, label=county),
                 color="white", size=2.8, fontface="bold"),
       geom_text(data=d, aes(x=xc, y=yc-0.022,
                             label=paste0("N=",fmt_n(n_val))),
                 color="white", size=2.4)
     ) else list()} +
  # County labels below thin boxes
  {d <- county_box_df[!county_box_df$inside, ]
   if (SHOW_COUNTY && nrow(d) > 0)
     geom_text(data=d,
               aes(x=xc, y=y_below,
                   label=paste0(county, "\nN=", fmt_n(n_val))),
               color=COL_MAIN, size=2.4, lineheight=0.85, vjust=1)
   else list()} +
  # Unknown location box (only if present)
  {if (n_unknown_final > 0) list(
    geom_rect(data=unk_box_df,
              aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax),
              fill=COL_EXCL, color=NA),
    geom_text(data=unk_box_df,
              aes(x=xc, y=ymax + 0.02),
              label=paste0("County not assigned\nN=", fmt_n(n_unknown_final)),
              color=COL_EXCL, size=2.8, vjust=0, lineheight=0.85)
  ) else list()} +
  # Expansion triangles
  geom_polygon(data=tri_df, aes(x=x, y=y, group=group),
               fill=COL_CONT, color=NA, alpha=0.80) +
  # Main blocks 1-3 (standard solid fill)
  geom_rect(data=block_df_main,
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax),
            fill=COL_MAIN, color=NA) +
  geom_text(data=block_df_main, aes(x=xc, y=0.07, label=label),
            color="white", size=4.2, fontface="bold", lineheight=0.85) +
  geom_text(data=block_df_main,
            aes(x=xc, y=-0.10,
                label=paste0("N=",fmt_n(n_val))),
            color="white", size=3.4) +
  # Block 4 -- split into Discharged / Admitted
  geom_rect(data=split_df,
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, fill=fill),
            color=NA) +
  geom_text(data=split_df,
            aes(x=(xmin+xmax)/2, y=yc, label=label),
            color="white", size=3.2, fontface="bold") +
  geom_text(data=split_df,
            aes(x=(xmin+xmax)/2, y=yc - 0.04, label=n_lbl),
            color="white", size=2.6) +
  # Block 4 header label above block
  annotate("text", x=xs[5]+0.45, y=y_hi + 0.08,
           label=paste0("Analytic cohort\nN=", fmt_n(n_total_cohort)),
           color=COL_MAIN, size=3.8, fontface="bold", lineheight=0.85) +
  # v8: full-height bar = all adults feed the diagnosis subsets
  annotate("rect", xmin=x_bar_lo, xmax=x_bar_hi, ymin=y_lo, ymax=y_hi, fill=COL_MAIN) +
  # Endpoint boxes
  geom_rect(data=ep_df,
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, fill=fill),
            color=NA) +
  geom_text(data=ep_df,
            aes(x=xc, y=ymax - 0.025, label=paste0(label, "\n", n_lbl)),
            color="black", size=2.8, fontface="bold", lineheight=0.85, vjust=1) +
  geom_text(data=ep_df,
            aes(x=xmax+0.10, y=yc, label=pct_lbl),
            color="black", size=3.8, hjust=0) +
  # X-axis stage labels
  geom_text(data=if (SHOW_COUNTY) axis_df else axis_df[-1, ], aes(x=x, y=y, label=lbl),
            color="gray40", size=3.0, lineheight=0.85) +
  coord_cartesian(xlim=c(if (SHOW_COUNTY) -0.3 else 2.2, 15.2), ylim=if (SHOW_COUNTY) c(-0.60, 1.20) else c(-0.75, 0.75), clip="off") +
  theme_void(base_size=11) +
  theme(
    plot.title  = element_text(face="bold", hjust=0.5, size=14,
                               margin=margin(b=12)),
    plot.margin = margin(15, 40, 30, 30)
  )

# ---- Save ----------------------------------------------------------------
ggsave(file.path(path.expand(out_dir), "sankey_v9.pdf"),
       plot=p, width=18, height=7, device=grDevices::cairo_pdf)
ggsave(file.path(path.expand(out_dir), "sankey_v9.png"),
       plot=p, width=18, height=7, dpi=400, bg='white')
message("Saved sankey_v9 to ", out_dir)
