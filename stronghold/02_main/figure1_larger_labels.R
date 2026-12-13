## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Figure 1 with all text about 30% larger. Canvas size is unchanged.
# Run in the pipeline session AFTER plot_combined_dlnm_vertical.R, which defines
# draw_combined_dlnm_vertical(). Your script is not modified; this re-draws it at
# a larger point size and writes *_v2 files.

if (!exists("draw_combined_dlnm_vertical")) stop("Run plot_combined_dlnm_vertical.R first.")
FIG1_DIR <- file.path(ROOT, "AnnalsED_figures")
FIG1_PT  <- 14    # was 11

# At this size the one-line y titles clip and R hides the 1.0 and 10 ticks on the
# log axis. Patch the in-memory copy of the panel function only (file untouched).
src <- paste(deparse(draw_one_panel), collapse = "\n")
if (!any(grepl("gap.axis", src, fixed = TRUE))) {   # skip if already patched
  src <- gsub("Cumulative relative", "Cumulative\\nrelative", src, fixed = TRUE)
  src <- gsub("las = 1,", "las = 1, yaxt = \"n\",", src, fixed = TRUE)   # left axis drawn below
  src <- gsub("axis(4,", "axis(2, at = rr_ticks, las = 1, gap.axis = -1)\n    axis(4, gap.axis = -1,",
              src, fixed = TRUE)
  src <- gsub("visit_ticks <- rr_ticks", "if (log_y) rr_ticks <- c(0.5, 1, 3, 10, 30)\n    visit_ticks <- rr_ticks",
              src, fixed = TRUE)
  src <- gsub("5.2,", "6.2,", src, fixed = TRUE)                        # wider left margin
  draw_one_panel <- eval(parse(text = src), envir = globalenv())
}

src2 <- paste(deparse(draw_combined_dlnm_vertical), collapse = "\n")
src2 <- gsub("oma = c(1.6,", "oma = c(2.4,", src2, fixed = TRUE)          # room for x title
draw_combined_dlnm_vertical <- eval(parse(text = src2), envir = globalenv())

png(file.path(FIG1_DIR, "combined_dlnm_vertical_one_knot_v2.png"),
    width = 1800, height = 2500, res = 250, pointsize = FIG1_PT)
draw_combined_dlnm_vertical()
dev.off()

pdf(file.path(FIG1_DIR, "combined_dlnm_vertical_one_knot_v2.pdf"),
    width = 7.2, height = 10, pointsize = FIG1_PT, useDingbats = FALSE)
draw_combined_dlnm_vertical()
dev.off()
message("Saved combined_dlnm_vertical_one_knot_v2.png/.pdf")
