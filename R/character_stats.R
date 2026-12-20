# Per-character summary statistics (counts of missing "?" and inapplicable "-" data),
# independent of the tree, plus plotting helpers for dense matrices.

#' Default colorblind-safe palette (Okabe-Ito) for the three data categories used throughout this file: scored, missing ("?") and inapplicable ("-")
#' @noRd
CHAR_STATS_COLORS <- c(scored = "#009E73", missing = "#E69F00", inapplicable = "#56B4E9")


#' Completes a (possibly partial) scored/missing/inapplicable color vector
#' @noRd
.resolve_stats_colors <- function(colors) {
  out <- CHAR_STATS_COLORS
  if (is.null(colors)) return(out)
  for (k in intersect(names(colors), names(out))) {
    v <- as.character(colors[[k]])
    if (length(v) == 1 && !is.na(v) && is_valid_color(v)) out[[k]] <- v
  }
  out
}


#' Black or white, whichever reads better on top of each fill color
#' @noRd
.contrast_ink <- function(fill) {
  m <- grDevices::col2rgb(fill) / 255
  lin <- ifelse(m <= 0.03928, m / 12.92, ((m + 0.055) / 1.055)^2.4)
  lum <- 0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ]
  ifelse(lum > 0.179, "#000000", "#FFFFFF")
}


#' Classifies each cell of a character column as scored/missing/inapplicable
#' @noRd
.classify_character_values <- function(vals) {
  vals       <- as.character(vals)
  vals_trim  <- trimws(vals)
  is_missing <- is.na(vals) | vals_trim %in% c("", "?")
  is_inapp   <- !is_missing & vals_trim == "-"
  ifelse(is_missing, "missing", ifelse(is_inapp, "inapplicable", "scored"))
}


# PARSIMONY INFORMATIVENESS
#
# A character is parsimony-informative when its number of steps is not the same on
# every tree, i.e. when its minimum length m (over all trees) is smaller than its
# maximum length g (Farris 1989). For unordered characters, with each taxon carrying
# a set of possible states (a polymorphism "0/1" is the set {0, 1}; "?" and "-" carry
# every state and are dropped):
#   g = n - max_s f(s)   f(s) = number of taxa whose set contains state s
#   m = h - 1            h = smallest number of states that intersect every set
# Without polymorphisms this is the textbook rule: at least two states, each present
# in at least two taxa.

#' Smallest number of states that intersect every set of states
#'
#' States that are the only one of some taxon are forced; the other states are tried
#' by increasing subset size. Falls back to a greedy cover (an upper bound) in the
#' unlikely case of more than 20 candidate states.
#' @noRd
.min_hitting_set_size <- function(sets) {
  sets   <- unique(sets)
  forced <- unique(unlist(sets[lengths(sets) == 1L]))
  rest   <- sets[!vapply(sets, function(s) any(s %in% forced), logical(1))]
  if (length(rest) == 0L) return(length(forced))
  cand <- setdiff(unique(unlist(rest)), forced)
  if (length(cand) > 20L) {
    n_extra <- 0L
    while (length(rest) > 0L) {
      best <- cand[which.max(vapply(cand, function(s)
        sum(vapply(rest, function(x) s %in% x, logical(1))), numeric(1)))]
      rest <- rest[!vapply(rest, function(x) best %in% x, logical(1))]
      n_extra <- n_extra + 1L
    }
    return(length(forced) + n_extra)
  }
  for (k in seq_along(cand)) {
    hit <- utils::combn(cand, k, FUN = function(cs)
      all(vapply(rest, function(x) any(cs %in% x), logical(1))), simplify = TRUE)
    if (any(hit)) return(length(forced) + k)
  }
  length(forced) + length(cand)
}

#' Minimum and maximum number of steps of one character over all trees
#'
#' Returns the number of taxa with data (\code{n}), the minimum (\code{m}) and the
#' maximum (\code{g}) steps, and whether any taxon is polymorphic.
#' @noRd
.parsimony_steps <- function(vals) {
  vals <- trimws(as.character(vals))
  vals <- vals[!is.na(vals) & !vals %in% c("", "?", "-")]
  n    <- length(vals)
  if (n < 2L) return(list(n = n, m = NA_integer_, g = NA_integer_, poly = FALSE))
  poly <- .is_polymorphic(vals)
  if (!any(poly)) {                         # textbook case: count the states
    tab <- table(vals)
    return(list(n = n, m = length(tab) - 1L, g = n - max(tab), poly = FALSE))
  }
  sets <- lapply(vals, function(v) { p <- .parse_polymorphism(v); if (is.null(p)) v else p })
  freq <- table(unlist(lapply(sets, unique)))
  list(n = n, m = .min_hitting_set_size(sets) - 1L, g = n - max(freq), poly = TRUE)
}

#' Class of a character from its minimum and maximum steps
#' @noRd
.parsimony_class <- function(m, g) {
  ifelse(is.na(m), "no_data",
         ifelse(g == 0L, "constant",
                ifelse(m == g, "autapomorphic", "informative")))
}


#' Parsimony informativeness of each character
#'
#' Decides, for each character, whether it can favor one tree over another under
#' parsimony. A character is \emph{informative} when the number of steps it needs
#' is not the same on every possible tree, that is, when its minimum number of steps
#' \code{min_steps} is smaller than its maximum \code{max_steps} (Farris 1989).
#' Characters are treated as unordered.
#'
#' Without polymorphisms this is the usual rule: the character is informative when
#' at least two states are each present in at least two taxa. Missing (\code{"?"})
#' and inapplicable (\code{"-"}) taxa are compatible with every state, add no steps
#' on any tree, and are left out. A polymorphic taxon (\code{"0/1"}, \code{"[01]"},
#' \code{"01"}) is a set of possible states, as in the Fitch reconstruction of this
#' package, and no counting rule is exact for it. The exact values are
#' \code{max_steps = n - max f(s)}, where \eqn{n} is the number of taxa with data and
#' \eqn{f(s)} the number of taxa whose set of states contains \eqn{s}, and
#' \code{min_steps = h - 1}, where \eqn{h} is the smallest number of states that
#' appear in the set of every taxon.
#'
#' @inheritParams character_stats
#' @return A data.frame with one row per character and columns \code{character},
#'   \code{n_scored} (taxa with data), \code{min_steps}, \code{max_steps},
#'   \code{parsimony_class} and \code{informative}. The class is
#'   \code{"informative"}; \code{"constant"} (one state compatible with every
#'   taxon); \code{"autapomorphic"} (variable, but every tree needs the same
#'   number of steps, so there is no grouping information); or \code{"no_data"}
#'   (fewer than two taxa with data).
#' @references Farris, J. S. (1989). The retention index and the rescaled
#'   consistency index. \emph{Cladistics} 5: 417-419.
#' @examples
#' chars <- data.frame(Species = paste0("t", 1:6),
#'                     constant = c(0, 0, 0, 0, 0, 0),
#'                     autapo   = c(0, 0, 0, 0, 0, 1),
#'                     two_pairs = c(0, 0, 0, 1, 1, 1),
#'                     poly      = c("1", "0", "1/2", "2", "0", "0"))
#' character_informativeness(chars)
#' @export
character_informativeness <- function(character_data, characters = NULL) {
  if (!is.data.frame(character_data))
    stop("'character_data' must be a data.frame.")
  if (is.null(characters)) characters <- setdiff(colnames(character_data), "Species")
  missing_ch <- setdiff(characters, colnames(character_data))
  if (length(missing_ch) > 0)
    stop("Character(s) not found in 'character_data': ", paste(missing_ch, collapse = ", "))
  rows <- lapply(characters, function(ch) {
    s <- .parsimony_steps(.normalize_polymorphism(as.character(character_data[[ch]])))
    data.frame(character = ch, n_scored = s$n, min_steps = s$m, max_steps = s$g,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$parsimony_class <- .parsimony_class(out$min_steps, out$max_steps)
  out$informative     <- out$parsimony_class == "informative"
  out
}


#' Missing- and inapplicable-data statistics per character
#'
#' For each character column, counts how many taxa are scored \code{"?"}
#' (missing data, including blank/\code{NA} cells) and how many are scored
#' \code{"-"} (inapplicable), alongside how many taxa carry an actual
#' observed state and how many distinct states are observed. Polymorphic
#' codings (e.g. \code{"0/1"}, \code{"01"}) count as one scored taxon and
#' contribute all of their member states to the observed-state count.
#'
#' @param character_data  Data.frame with a \code{"Species"} column and one
#'                         column per character, as produced by
#'                         \code{load_data()} or passed directly to
#'                         \code{execute_phylogeny()}.
#' @param characters       Optional character vector of column names to
#'                          summarize. Defaults to every column except
#'                          \code{"Species"}.
#' @return A data.frame with one row per character and columns:
#'   \code{character}, \code{n_taxa}, \code{n_missing}, \code{pct_missing},
#'   \code{n_inapplicable}, \code{pct_inapplicable}, \code{n_scored},
#'   \code{n_states}, and the parsimony columns \code{min_steps},
#'   \code{max_steps}, \code{parsimony_class} and \code{informative} (see
#'   \code{\link{character_informativeness}}). An extra \code{"TOTAL"} row
#'   aggregates across all summarized characters (percentages over the pooled
#'   cell count; the parsimony columns are \code{NA} there).
#' @examples
#' csv <- system.file("extdata", "bats_matrix.csv", package = "MultiMapR")
#' m <- read.csv(csv, header = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
#' chars <- stats::setNames(m, c("Species", paste0("char", seq_len(ncol(m) - 1))))
#' head(character_stats(chars))
#' @export
character_stats <- function(character_data, characters = NULL) {
  if (!is.data.frame(character_data))
    stop("'character_data' must be a data.frame.")

  if (is.null(characters)) characters <- setdiff(colnames(character_data), "Species")
  missing_ch <- setdiff(characters, colnames(character_data))
  if (length(missing_ch) > 0)
    stop("Character(s) not found in 'character_data': ", paste(missing_ch, collapse = ", "))
  if (length(characters) == 0)
    stop("No characters to summarize.")

  rows <- lapply(characters, function(ch) {
    vals      <- as.character(character_data[[ch]])
    vals_trim <- trimws(vals)
    n_taxa    <- length(vals)

    cls        <- .classify_character_values(vals)
    n_missing  <- sum(cls == "missing")
    n_inapp    <- sum(cls == "inapplicable")
    n_scored   <- sum(cls == "scored")

    scored_vals <- vals_trim[cls == "scored"]
    n_states <- length(.single_states(scored_vals))
    steps    <- .parsimony_steps(scored_vals)

    data.frame(
      character        = ch,
      n_taxa           = n_taxa,
      n_missing        = n_missing,
      pct_missing      = round(100 * n_missing / n_taxa, 1),
      n_inapplicable   = n_inapp,
      pct_inapplicable = round(100 * n_inapp / n_taxa, 1),
      n_scored         = n_scored,
      n_states         = n_states,
      min_steps        = steps$m,
      max_steps        = steps$g,
      parsimony_class  = .parsimony_class(steps$m, steps$g),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)

  total_taxa  <- sum(out$n_taxa)
  total_row <- data.frame(
    character        = "TOTAL",
    n_taxa           = total_taxa,
    n_missing        = sum(out$n_missing),
    pct_missing      = round(100 * sum(out$n_missing) / total_taxa, 1),
    n_inapplicable   = sum(out$n_inapplicable),
    pct_inapplicable = round(100 * sum(out$n_inapplicable) / total_taxa, 1),
    n_scored         = sum(out$n_scored),
    n_states         = NA_integer_,
    min_steps        = NA_integer_,
    max_steps        = NA_integer_,
    parsimony_class  = NA_character_,
    stringsAsFactors = FALSE
  )

  out$informative       <- out$parsimony_class == "informative"
  total_row$informative <- NA
  out <- rbind(out, total_row)
  rownames(out) <- NULL
  out
}


#' Prints a character-statistics table to the console
#' @noRd
print_character_stats <- function(character_data, characters = NULL) {
  st <- character_stats(character_data, characters)
  body <- st[st$character != "TOTAL", , drop = FALSE]
  total <- st[st$character == "TOTAL", , drop = FALSE]

  cat("\n=== Character statistics (missing / inapplicable data) ===\n")
  name_w <- max(8L, nchar(body$character))
  for (i in seq_len(nrow(body))) {
    cat(sprintf(
      "  %-*s  states=%-2d  scored=%-3d  missing(?)=%-3d (%5.1f%%)  inapplicable(-)=%-3d (%5.1f%%)  %s\n",
      name_w, body$character[i], body$n_states[i], body$n_scored[i],
      body$n_missing[i], body$pct_missing[i],
      body$n_inapplicable[i], body$pct_inapplicable[i], body$parsimony_class[i]))
  }
  cat(sprintf(
    "  %-*s              scored=%-3d  missing(?)=%-3d (%5.1f%%)  inapplicable(-)=%-3d (%5.1f%%)\n",
    name_w, "TOTAL", total$n_scored, total$n_missing, total$pct_missing,
    total$n_inapplicable, total$pct_inapplicable))
  n_inf <- sum(body$informative, na.rm = TRUE)
  cat(sprintf("  Parsimony-informative characters: %d of %d (constant: %d, autapomorphic: %d)\n",
              n_inf, nrow(body), sum(body$parsimony_class == "constant", na.rm = TRUE),
              sum(body$parsimony_class == "autapomorphic", na.rm = TRUE)))

  invisible(st)
}


# PLOTS

#' Bar chart of missing / inapplicable data per character
#'
#' Horizontal stacked bar chart, one bar per character, with segments for
#' scored / missing ("?") / inapplicable ("-") taxon counts. Visual
#' companion to \code{\link{character_stats}} for matrices where the printed
#' table is too dense to scan quickly.
#'
#' @param character_data   See \code{\link{character_stats}}.
#' @param characters       See \code{\link{character_stats}}.
#' @param sort_by          One of \code{"none"} (matrix column order),
#'                         \code{"pct_missing"}, \code{"pct_inapplicable"} or
#'                         \code{"character"}. The two percentage options
#'                         sort descending, so the most incomplete
#'                         characters appear at the top of the plot.
#' @param colors           Named vector with entries \code{scored},
#'                         \code{missing}, \code{inapplicable}. Defaults to
#'                         an Okabe-Ito colorblind-safe triplet; any entry
#'                         left out keeps its default.
#' @param border           Color of the outline drawn around every bar
#'                         segment, or \code{NA} for none.
#' @param export_filename  Optional path (without extension) to also save
#'                         the plot as PNG/PDF. \code{NULL} (default) draws
#'                         on the active graphics device only.
#' @param export_format    \code{"png"} (default) or \code{"pdf"}.
#' @param width,height     Device size in inches when exporting. Defaults
#'                         scale with the number of characters.
#' @return Invisibly, the \code{character_stats()} data.frame used to draw
#'   the plot (without the \code{"TOTAL"} row), in the order plotted.
#' @examples
#' csv <- system.file("extdata", "bats_matrix.csv", package = "MultiMapR")
#' m <- read.csv(csv, header = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
#' chars <- stats::setNames(m, c("Species", paste0("char", seq_len(ncol(m) - 1))))
#' plot_character_stats(chars)
#' @export
plot_character_stats <- function(character_data, characters = NULL,
                                  sort_by = c("none", "pct_missing", "pct_inapplicable", "character"),
                                  colors = CHAR_STATS_COLORS,
                                  border = "grey25",
                                  export_filename = NULL,
                                  export_format = c("png", "pdf"),
                                  width = NULL, height = NULL) {
  sort_by       <- match.arg(sort_by)
  export_format <- match.arg(export_format)
  colors        <- .resolve_stats_colors(colors)

  st <- character_stats(character_data, characters)
  st <- st[st$character != "TOTAL", , drop = FALSE]
  st <- switch(sort_by,
    pct_missing      = st[order(-st$pct_missing), ],
    pct_inapplicable = st[order(-st$pct_inapplicable), ],
    character        = st[order(st$character), ],
    st
  )
  rownames(st) <- NULL

  n_chars <- nrow(st)
  mat <- t(as.matrix(st[, c("n_scored", "n_missing", "n_inapplicable")]))
  rownames(mat) <- c("scored", "missing", "inapplicable")
  colnames(mat) <- st$character
  storage.mode(mat) <- "numeric"
  # barplot(horiz=TRUE) draws its first column at the bottom; reverse the
  # columns so the first row of `st` (as sorted above) ends up on top.
  mat <- mat[, rev(seq_len(n_chars)), drop = FALSE]

  draw <- function() {
    left_mar <- max(6, max(nchar(colnames(mat))) * 0.55 + 2)
    old_par  <- par(mar = c(4, left_mar, 3, 9), xpd = NA)
    on.exit(par(old_par))

    # Names as large as the row pitch allows (about 85% of it), never above 1:
    # a fixed 30 / n_chars shrank them to 0.35 with many characters even though
    # the figure is tall enough (0.28 in per row) to read them.
    pitch_in  <- par("pin")[2L] / n_chars
    cex_names <- min(1, max(0.35, 0.85 * pitch_in / par("cin")[2L]))

    barplot(mat, horiz = TRUE, col = colors[rownames(mat)], border = border,
            lwd = 0.6, las = 1, cex.names = cex_names,
            xlab = "Number of taxa",
            main = "Character data completeness")

    usr <- par("usr")
    legend(x = usr[2], y = usr[4], xjust = 0, yjust = 1,
           legend = c("Scored", "Missing (?)", "Inapplicable (-)"),
           fill = colors[c("scored", "missing", "inapplicable")],
           border = if (is.na(border)) "grey25" else border,
           bty = "n", cex = 0.85, xpd = NA)
  }

  if (!is.null(export_filename)) {
    w_in <- width  %||% 8
    h_in <- height %||% max(3, 0.28 * n_chars + 1.5)
    prev_dev <- dev.cur()
    .emtree_open_device(export_filename, export_format, w_in, h_in)
    draw()
    .close_device_restore(prev_dev)
    cat("Saved:", paste0(export_filename, ".", export_format), "\n")
  }

  draw()
  invisible(st)
}


#' Page layout (in inches) of the taxon x character heatmap
#' @noRd
.completeness_layout <- function(species, characters, cell_in = 0.2) {
  n_taxa       <- length(species); n_chars <- length(characters)
  ch_w         <- 0.075                                # ~ width of one glyph at cex 0.8
  sp_w         <- max(nchar(species))    * ch_w + 0.2
  cl_h         <- max(nchar(characters)) * ch_w + 0.2
  right_labels <- n_chars > 15                    # repeat taxa on the right
  top_labels   <- n_taxa > 20                    # repeat characters on top
  head_h       <- 0.7                                  # title + legend
  mai          <- c(cl_h, sp_w, head_h + if (top_labels) cl_h else 0.1,
           if (right_labels) sp_w else 0.25)
  list(mai = mai,
       width  = n_chars * cell_in + mai[2] + mai[4],
       height = n_taxa * cell_in + mai[1] + mai[3],
       right_labels = right_labels, top_labels = top_labels)
}


#' Taxon x character completeness heatmap
#'
#' Tile plot with one row per taxon and one column per character, colored by
#' whether that cell is scored, missing ("?") or inapplicable ("-"). Each
#' cell is outlined and, when there is room, labelled with the state coded
#' for that taxon, so the matrix can be read cell by cell. Taxon names are
#' repeated on the right and character names on top for wide / tall
#' matrices, and heavier guide lines every \code{guide_every} rows/columns
#' help follow a row or column across the plot.
#'
#' @param character_data    Data.frame with a \code{"Species"} column and one
#'                          column per character.
#' @param characters        Optional subset of character columns (default:
#'                          all).
#' @param colors            Named vector with entries \code{scored},
#'                          \code{missing}, \code{inapplicable}. Defaults to
#'                          an Okabe-Ito colorblind-safe triplet; any entry
#'                          left out keeps its default.
#' @param border            Color of the cell outlines, or \code{NA} for none.
#' @param show_values       Write the coded state inside each cell.
#'                          \code{NULL} (default) does so whenever the text
#'                          fits the cell.
#' @param guide_every       Draw a heavier guide line every this many rows
#'                          and columns (\code{0} disables them).
#' @param show_char_labels  Show character names. \code{NULL} (default)
#'                          shows them whenever they fit the column width.
#' @param export_filename   Optional path (without extension) to also save
#'                          the plot as PNG/PDF. \code{NULL} (default) draws
#'                          on the active graphics device only.
#' @param export_format     \code{"png"} (default) or \code{"pdf"}.
#' @param width,height      Device size in inches when exporting. Defaults
#'                          scale with matrix dimensions.
#' @return Invisibly, \code{NULL}.
#' @examples
#' csv <- system.file("extdata", "bats_matrix.csv", package = "MultiMapR")
#' m <- read.csv(csv, header = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
#' chars <- stats::setNames(m, c("Species", paste0("char", seq_len(ncol(m) - 1))))
#' plot_character_completeness(chars)
#' @export
plot_character_completeness <- function(character_data, characters = NULL,
                                         colors = CHAR_STATS_COLORS,
                                         border = "grey30",
                                         show_values = NULL,
                                         guide_every = 5,
                                         show_char_labels = NULL,
                                         export_filename = NULL,
                                         export_format = c("png", "pdf"),
                                         width = NULL, height = NULL) {
  if (!is.data.frame(character_data))
    stop("'character_data' must be a data.frame.")
  if (is.null(characters)) characters <- setdiff(colnames(character_data), "Species")
  missing_ch <- setdiff(characters, colnames(character_data))
  if (length(missing_ch) > 0)
    stop("Character(s) not found in 'character_data': ", paste(missing_ch, collapse = ", "))
  if (length(characters) == 0)
    stop("No characters to summarize.")

  export_format <- match.arg(export_format)
  colors        <- .resolve_stats_colors(colors)

  species <- if ("Species" %in% colnames(character_data)) {
    as.character(character_data$Species)
  } else {
    as.character(seq_len(nrow(character_data)))
  }
  n_taxa <- length(species)
  n_chars <- length(characters)

  vals <- vapply(characters, function(ch) {
    v <- trimws(as.character(character_data[[ch]]))
    v[is.na(v) | v == ""] <- "?"
    v
  }, character(n_taxa))
  vals <- matrix(vals, nrow = n_taxa, ncol = n_chars)
  cls  <- .classify_character_values(vals)          # column-major, like `vals`
  fill <- unname(colors[cls])
  ink  <- .contrast_ink(fill)

  layout <- .completeness_layout(species, characters)

  draw <- function() {
    din <- par("din")
    mai <- layout$mai
    # Shrink the label margins if the device is too small to hold them.
    for (idx in list(c(2, 4), c(1, 3))) {
      avail <- din[if (idx[1] == 2) 1 else 2] - 0.8
      if (sum(mai[idx]) > avail) mai[idx] <- mai[idx] * max(avail, 0.1) / sum(mai[idx])
    }
    old_par <- par(mai = mai, xpd = NA)
    on.exit(par(old_par))

    plot.new()
    plot.window(xlim = c(0, n_chars), ylim = c(0, n_taxa), xaxs = "i", yaxs = "i")
    pin    <- par("pin")
    cell_w <- pin[1] / n_chars
    cell_h <- pin[2] / n_taxa
    line_h <- par("cin")[2]                             # text line height at cex 1

    xl <- rep(seq_len(n_chars) - 1, each = n_taxa)
    yb <- rep(n_taxa - seq_len(n_taxa), times = n_chars)
    # Outlines on cells narrower than ~1.5 mm would just grey the whole plot.
    rect(xl, yb, xl + 1, yb + 1, col = fill,
         border = if (min(cell_w, cell_h) < 0.06) NA else border, lwd = 0.6)

    if (guide_every > 0) {
      guide_col <- "grey10"
      if (n_chars > guide_every) {
        gx <- seq(guide_every, n_chars - 1, by = guide_every)
        segments(gx, 0, gx, n_taxa, col = guide_col, lwd = 1.8)
      }
      if (n_taxa > guide_every) {
        gy <- n_taxa - seq(guide_every, n_taxa - 1, by = guide_every)
        segments(0, gy, n_chars, gy, col = guide_col, lwd = 1.8)
      }
    }
    rect(0, 0, n_chars, n_taxa, border = "grey15", lwd = 1.2)

    # State written inside each cell
    val_cex <- min(0.8, 0.75 * cell_h / line_h,
                   0.8 * cell_w / (max(nchar(vals)) * 0.6 * par("cin")[1]))
    fits <- val_cex >= 0.35 && min(cell_w, cell_h) >= 0.11
    if (isTRUE(show_values) || (is.null(show_values) && fits)) {
      text(xl + 0.5, yb + 0.5, labels = as.vector(vals), cex = max(val_cex, 0.2),
           col = ink, family = "mono")
    }

    # Taxon labels (left, and right on wide matrices)
    sp_cex <- min(0.8, 0.9 * cell_h / line_h)
    sp_at  <- n_taxa - seq_len(n_taxa) + 0.5
    mtext(species, side = 2, at = sp_at, las = 1, line = 0.3, cex = sp_cex, adj = 1)
    if (layout$right_labels)
      mtext(species, side = 4, at = sp_at, las = 1, line = 0.3, cex = sp_cex, adj = 0)

    # Character labels (bottom, and top on tall matrices)
    ch_cex <- min(0.8, 0.9 * cell_w / line_h)
    if (isTRUE(show_char_labels) || (is.null(show_char_labels) && ch_cex >= 0.3)) {
      ch_at <- seq_len(n_chars) - 0.5
      mtext(characters, side = 1, at = ch_at, las = 2, line = 0.3, cex = ch_cex, adj = 1)
      if (layout$top_labels)
        mtext(characters, side = 3, at = ch_at, las = 2, line = 0.3, cex = ch_cex, adj = 0)
    }

    # Title and a horizontal legend in the top margin
    top_y  <- function(inches) grconvertY(din[2] - inches, from = "inches", to = "user")
    left_x <- grconvertX(0.15, from = "inches", to = "user")
    text(left_x, top_y(0.2), "Character matrix completeness", adj = c(0, 0.5),
         font = 2, cex = 1)
    legend(x = left_x, y = top_y(0.47), xjust = 0, yjust = 0.5, horiz = TRUE,
           legend = c("Scored", "Missing (?)", "Inapplicable (-)"),
           fill = colors[c("scored", "missing", "inapplicable")],
           border = if (is.na(border)) "grey25" else border,
           bty = "n", cex = 0.8, xpd = NA)
  }

  if (!is.null(export_filename)) {
    w_in <- width  %||% max(6, layout$width)
    h_in <- height %||% max(4, layout$height)
    prev_dev <- dev.cur()
    .emtree_open_device(export_filename, export_format, w_in, h_in)
    draw()
    .close_device_restore(prev_dev)
    cat("Saved:", paste0(export_filename, ".", export_format), "\n")
  }

  draw()
  invisible(NULL)
}
