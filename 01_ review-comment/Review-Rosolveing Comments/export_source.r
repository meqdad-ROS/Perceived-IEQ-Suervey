## ===========================================================================
##  export_source.r  --  Render edit_plan.r as human-readable PDF + XLSX.
##    * edit_plan_source.pdf   : monospaced listing, line numbers down the
##                               margin, section dividers in bold, one block
##                               per page
##    * edit_plan_source.xlsx  : one worksheet; cols = line_no, section, code
##                               (monospace), with section-header rows
##                               highlighted, panes frozen, autofilter on
## ===========================================================================

suppressPackageStartupMessages({
  library(openxlsx);  library(grid);  library(stringr)
})

HERE   <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth/Review-Rosolveing Comments"
SRC    <- file.path(HERE, "edit_plan.r")
STAMP  <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT    <- file.path(HERE, paste0("edit_plan_source_", STAMP))
dir.create(OUT, showWarnings = FALSE)
PDF    <- file.path(OUT, "edit_plan_source.pdf")
XLSX   <- file.path(OUT, "edit_plan_source.xlsx")

lines  <- readLines(SRC, warn = FALSE)
n      <- length(lines)

## Parse section headers from `## ===` banners and `## ---` sub-headers.
is_bigrule <- grepl("^##\\s*====+", lines)
is_subrule <- grepl("^##\\s*----+", lines)
section    <- rep("", n)
cur <- "(preamble)"
for (i in seq_len(n)) {
  if (is_bigrule[i] || is_subrule[i]) {
    nxt <- if (i < n) lines[i + 1] else ""
    lab <- sub("^##\\s*", "", nxt)
    lab <- sub("^\\s*", "", lab)
    if (nzchar(lab) && grepl("^##", lines[i + 1]))
      cur <- substr(lab, 1, 80)
  }
  section[i] <- cur
}

## ---------------------------------------------------------------------------
## XLSX
## ---------------------------------------------------------------------------
df <- data.frame(line_no = seq_len(n),
                 section = section,
                 code    = lines,
                 stringsAsFactors = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "edit_plan.r", gridLines = FALSE)
hdr   <- createStyle(textDecoration = "bold", border = "bottom",
                    fgFill = "#EEEEEE", halign = "left")
mono  <- createStyle(fontName = "Courier New", fontSize = 10, valign = "top")
rule  <- createStyle(textDecoration = "bold", fgFill = "#FFF4C2",
                    fontName = "Courier New", fontSize = 10)
comnt <- createStyle(fontColour = "#196F3D", fontName = "Courier New",
                    fontSize = 10)

writeData(wb, "edit_plan.r", df, headerStyle = hdr)
setColWidths(wb, "edit_plan.r", cols = 1:3, widths = c(8, 32, 140))
addStyle(wb, "edit_plan.r", mono,
         rows = 2:(n + 1), cols = 3, gridExpand = TRUE)

banner_rows <- which(is_bigrule | is_subrule) + 1
comment_rows <- which(grepl("^\\s*##", lines) &
                       !(is_bigrule | is_subrule)) + 1
if (length(banner_rows))
  addStyle(wb, "edit_plan.r", rule, rows = banner_rows,
           cols = 1:3, gridExpand = TRUE, stack = TRUE)
if (length(comment_rows))
  addStyle(wb, "edit_plan.r", comnt, rows = comment_rows,
           cols = 3, gridExpand = TRUE, stack = TRUE)

freezePane(wb, "edit_plan.r", firstActiveRow = 2, firstActiveCol = 2)
setRowHeights(wb, "edit_plan.r", rows = 1, heights = 22)
saveWorkbook(wb, XLSX, overwrite = TRUE)
cat("Wrote ", XLSX, "\n", sep = "")

## ---------------------------------------------------------------------------
## PDF -- monospace multi-page listing
## ---------------------------------------------------------------------------
PER_PAGE <- 62L
n_pages  <- as.integer(ceiling(n / PER_PAGE))

pdf(PDF, width = 11, height = 8.5, onefile = TRUE)

for (p in seq_len(n_pages)) {
  i0 <- (p - 1L) * PER_PAGE + 1L
  i1 <- min(p * PER_PAGE, n)
  block     <- lines[i0:i1]
  block_sec <- section[i0:i1]
  block_num <- i0:i1
  block_rule <- is_bigrule[i0:i1] | is_subrule[i0:i1]

  grid.newpage()
  ## Header
  grid.text(sprintf("edit_plan.r  --  page %d of %d", p, n_pages),
            x = 0.02, y = 0.97, just = c("left","top"),
            gp = gpar(fontface = "bold", fontsize = 11))
  grid.text(sprintf("lines %d-%d   |   section: %s",
                    i0, i1, block_sec[1]),
            x = 0.02, y = 0.945, just = c("left","top"),
            gp = gpar(fontsize = 9, col = "grey35"))
  ## Footer
  grid.text(sprintf("edit_plan.r  -  %d lines total  -  %s",
                    n, format(Sys.time(), "%Y-%m-%d")),
            x = 0.98, y = 0.02, just = c("right","bottom"),
            gp = gpar(fontsize = 8, col = "grey50"))

  ## Code body
  pushViewport(viewport(x = 0.02, y = 0.92, width = 0.96, height = 0.88,
                        just = c("left","top")))
  y_step <- 1 / PER_PAGE
  for (k in seq_along(block)) {
    y <- 1 - (k - 0.5) * y_step
    face <- if (isTRUE(block_rule[k])) "bold" else "plain"
    col <- if (isTRUE(block_rule[k])) "black"
           else if (startsWith(sub("^\\s*", "", block[k]), "##"))
             "#196F3D"
           else "black"
    ## line number (right aligned, grey)
    grid.text(sprintf("%4d", block_num[k]),
              x = unit(0, "npc") + unit(3, "mm"),
              y = y, just = c("left","center"),
              gp = gpar(fontfamily = "mono", fontsize = 7, col = "grey45"))
    ## code
    txt <- str_replace_all(block[k], "\\t", "    ")
    ## truncate at 150 chars to avoid overflow
    if (nchar(txt) > 150) txt <- paste0(substr(txt, 1, 148), " .")
    grid.text(txt,
              x = unit(0, "npc") + unit(14, "mm"),
              y = y, just = c("left","center"),
              gp = gpar(fontfamily = "mono", fontsize = 8,
                        fontface = face, col = col))
  }
  popViewport()
}
dev.off()
cat("Wrote ", PDF, "\n", sep = "")

invisible(TRUE)
