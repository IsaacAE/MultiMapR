# Export engine: draws N branch-color histories on a phylogeny (phylogram,
# cladogram or fan) to PNG/PDF, or to the screen (plot_multimapr_screen()).
# Branches are drawn by hand over a transparent "blank canvas" so layer
# offsets can be computed from the real device geometry.

# INTERNAL VALIDATORS

#' Checks that `tree` is a valid phylo object with edges and tip.labels
#' @noRd
.emtree_validate_tree <- function(tree) {
  if (!inherits(tree, "phylo"))
    stop("`tree` must be an object of class 'phylo'.")
  if (is.null(tree$edge) || nrow(tree$edge) == 0L)
    stop("`tree$edge` is empty: the tree has no branches.")
  if (is.null(tree$tip.label))
    stop("`tree$tip.label` is NULL: the tree has no tip labels.")
}

#' Checks that `color_list` is consistent with the number of tree edges
#' @noRd
.emtree_validate_color_list <- function(color_list, n_edges) {
  if (!is.list(color_list) || length(color_list) == 0L)
    stop("`color_list` must be a non-empty list of color vectors.")
  for (i in seq_along(color_list)) {
    vec <- color_list[[i]]
    if (!is.character(vec))
      stop(sprintf("`color_list[[%d]]` must be a character vector.", i))
    if (length(vec) != n_edges)
      stop(sprintf(
        "`color_list[[%d]]` has length %d, but the tree has %d branches. ",
        i, length(vec), n_edges),
        "Each vector must have exactly one entry per edge.")
  }
}

#' Checks scalar type and format arguments
#' @noRd
.emtree_validate_type_format <- function(type, format) {
  valid_types   <- c("phylogram", "cladogram", "fan")
  valid_formats <- c("png", "pdf")
  if (!is.character(type)   || length(type) != 1L || !type   %in% valid_types)
    stop(sprintf("`type` must be one of: %s.", paste(valid_types, collapse = ", ")))
  if (!is.character(format) || length(format) != 1L || !format %in% valid_formats)
    stop(sprintf("`format` must be one of: %s.", paste(valid_formats, collapse = ", ")))
}

#' Checks the tip-label options shared by the export and screen engines
#' @noRd
.emtree_validate_labels <- function(show_labels, label_size, label_color) {
  if (!is.logical(show_labels) || length(show_labels) != 1L || is.na(show_labels))
    stop("`show_labels` must be TRUE or FALSE.")
  if (!is.numeric(label_size) || length(label_size) != 1L || is.na(label_size) || label_size <= 0)
    stop("`label_size` must be a positive number.")
  if (!is.character(label_color) || length(label_color) != 1L || !is_valid_color(label_color))
    stop("`label_color` must be a single valid R color name or hex code.")
}

#' Checks that `filename` is a non-empty string (no extension required)
#' @noRd
.emtree_validate_filename <- function(filename) {
  if (!is.character(filename) || length(filename) != 1L || !nzchar(trimws(filename)))
    stop("`filename` must be a non-empty string (without extension).")
}


# INTERNAL GEOMETRIC HELPERS

#' Safely retrieves .PlotPhyloEnv from the ape namespace
#' @noRd
.emtree_get_PlotPhyloEnv <- function() {
  get(".PlotPhyloEnv", envir = asNamespace("ape"))
}

#' Opens the appropriate graphics device according to `format`
#' @noRd
.emtree_open_device <- function(filename, format, width_in, height_in) {

  path <- paste0(filename, ".", format)
  if (format == "png") {
    png(filename = path,
        width    = width_in,
        height   = height_in,
        units    = "in",
        res      = 300,
        bg       = "white")
  } else {
    pdf(file   = path,
        width  = width_in,
        height = height_in)
  }
  invisible(NULL)
}

#' Computes the offset vector from the current physical device parameters (par("usr") / par("pin"))
#' @noRd
.emtree_calc_offsets <- function(N, offset_range = 0.1, step_in = NULL) {
  if (N == 1L)
    return(list(dx = 0, dy = 0))

  if (!is.null(step_in)) {
    usr <- par("usr"); pin <- par("pin")
    scale_x <- (usr[2L] - usr[1L]) / pin[1L]
    scale_y <- (usr[4L] - usr[3L]) / pin[2L]
    indices <- seq_len(N) - (N + 1L) / 2
    return(list(dx = indices * step_in * scale_x, dy = indices * step_in * scale_y))
  }

  # Fixed step between consecutive layers, centred on 0, so the separation is
  # the same for any N (N=2 -> c(-r/2, +r/2); N=3 -> c(-r, 0, +r)).
  indices    <- seq_len(N) - (N + 1L) / 2
  offsets_y  <- indices * offset_range

  usr <- par("usr")   # c(x1, x2, y1, y2) -- coordinate system limits
  pin <- par("pin")   # c(width_in, height_in) -- physical plot area dimensions

  scale_x <- (usr[2L] - usr[1L]) / pin[1L]   # data_units / inch (X)
  scale_y <- (usr[4L] - usr[3L]) / pin[2L]   # data_units / inch (Y)

  offsets_x <- offsets_y * (scale_x / scale_y)

  list(dx = offsets_x, dy = offsets_y)
}


# LEGEND HELPER -- EXCLUSIVE SPACE

#' Converts the user-chosen corner into margins and legend position
#' @noRd
.emtree_config_legend <- function(corner, mar_base, legend_h = 4,
                                  legend_w = 6, n_chars = 1L) {
  # Space for the legend is reserved with .emtree_measure_legend() after the
  # first render (expanding xlim/ylim); this only maps a corner to margins.
  valid_corners <- c("topleft", "topright", "bottomleft", "bottomright")
  if (!corner %in% valid_corners)
    stop(sprintf("`legend_corner` must be one of: %s.",
                 paste(valid_corners, collapse = ", ")))

  legend_h_total <- legend_h * max(1L, n_chars) + max(0L, n_chars - 1L)

  mar <- mar_base
  if (grepl("top",    corner)) mar[3L] <- max(mar[3L], legend_h_total)
  if (grepl("bottom", corner)) mar[1L] <- max(mar[1L], legend_h_total)
  if (grepl("left",   corner)) mar[2L] <- max(mar[2L], legend_w)
  if (grepl("right",  corner)) mar[4L] <- max(mar[4L], legend_w)

  list(mar = mar, corner = corner)
}

#' Horizontal gap between a legend symbol and its label, in character widths (\code{legend(x.intersp = )}; R's default of 1 leaves the text too close)
#' @noRd
.LEGEND_X_INTERSP <- 1.6

#' Legend spacing that grows with the symbol size
#' @noRd
.legend_intersp <- function(cex, pt_cex) {
  r <- max(1, pt_cex / cex)
  list(x = max(.LEGEND_X_INTERSP, 0.3 * r + 1.1),
       y = max(1, 0.5 * r))
}

#' Positions of the per-character legend blocks
#' @noRd
.legend_layout <- function(blocks, corner, layout = "vertical",
                           cex = 0.8, pt_cex = cex * 1.2, pch = 15) {
  layout <- match.arg(layout, c("vertical", "horizontal"))
  usr <- par("usr")
  n   <- length(blocks)
  if (n == 0L) return(list(x = numeric(0), y = numeric(0), w = 0, h = 0))
  sp <- .legend_intersp(cex, pt_cex)
  # Titles are drawn apart from legend() (see .legend_draw_blocks()): with a
  # built-in title wider than its entries, legend() centres the entries under
  # it and the symbols of different blocks would no longer line up.
  rects <- lapply(blocks, function(b)
    legend(x = usr[1L], y = usr[4L], legend = b$labels, pch = pch,
           x.intersp = sp$x, y.intersp = sp$y,
           bty = "n", cex = cex, pt.cex = pt_cex,
           xjust = 0, yjust = 1, plot = FALSE)$rect)
  title_h <- .legend_title_height(cex)
  title_w <- vapply(blocks, function(b)
    if (is.null(b$title)) 0 else strwidth(b$title, cex = cex) + .legend_title_pad(cex), numeric(1))
  w <- pmax(vapply(rects, function(r) r$w, numeric(1)), title_w)
  h <- vapply(rects, function(r) r$h, numeric(1)) + title_h
  gap_y <- strheight("M", cex = cex) * 1.4
  gap_x <- strwidth("MM", cex = cex)
  if (layout == "horizontal") {
    W <- sum(w) + gap_x * (n - 1L); H <- max(h)
    x <- c(0, cumsum(w + gap_x))[seq_len(n)]
    y <- rep(0, n)
  } else {
    W <- max(w); H <- sum(h) + gap_y * (n - 1L)
    x <- rep(0, n)
    y <- -c(0, cumsum(h + gap_y))[seq_len(n)]
  }
  x_left <- if (grepl("right", corner)) usr[2L] - W else usr[1L]
  y_top  <- if (grepl("top",   corner)) usr[4L]     else usr[3L] + H
  list(x = x_left + x, y = y_top + y, w = W, h = H)
}

#' Height reserved for a legend block title (data units, current device)
#' @noRd
.legend_title_height <- function(cex) strheight("M", cex = cex) * 1.6

#' Left offset of a legend block title, so it starts where the symbols do
#' @noRd
.legend_title_pad <- function(cex) strwidth("m", cex = cex) * 0.5

#' Draws legend blocks at the positions computed by \code{.legend_layout()}
#' @noRd
.legend_draw_blocks <- function(lay, blocks, cex, pt_cex, pch, filled = FALSE) {
  title_h <- .legend_title_height(cex)
  pad     <- .legend_title_pad(cex)
  sp      <- .legend_intersp(cex, pt_cex)
  for (k in seq_along(blocks)) {
    b <- blocks[[k]]
    if (!is.null(b$title))
      text(lay$x[k] + pad, lay$y[k], labels = b$title, adj = c(0, 1), cex = cex)
    args <- list(x = lay$x[k], y = lay$y[k] - title_h, legend = b$labels, pch = pch,
                 x.intersp = sp$x, y.intersp = sp$y, bty = "n", cex = cex, pt.cex = pt_cex,
                 horiz = FALSE, xjust = 0, yjust = 1)
    if (filled) { args$pt.bg <- b$colors; args$col <- "black" } else args$col <- b$colors
    do.call(legend, args)
  }
  invisible(NULL)
}

#' Blocks of a grouped legend in the form expected by \code{.legend_layout()}
#' @noRd
.legend_blocks <- function(legend_by_char) {
  keep <- vapply(legend_by_char, function(b) length(b$labels) > 0L, logical(1))
  Map(function(nm, b) list(title = nm, labels = b$labels, colors = b$colors),
      names(legend_by_char)[keep], legend_by_char[keep])
}

#' Measures the space occupied by the legend in data coordinates using `legend(..., plot = FALSE)`, which calculates the rect without rendering
#' @noRd
.emtree_measure_legend <- function(corner,
                                   legend_by_char  = NULL,
                                   legend_labels   = NULL,
                                   legend_title    = NULL,
                                   cex_legend      = 0.8,
                                   legend_layout   = "vertical") {

  going_down <- grepl("top",   corner)
  on_right   <- grepl("right", corner)
  usr        <- par("usr")

  measure_block <- function(labels, title_txt, x_ref, y_ref) {
    lg <- legend(x.intersp = .LEGEND_X_INTERSP,
                 x      = x_ref,
                 y      = y_ref,
                 legend = labels,
                 pch    = 15,
                 col    = rep("black", length(labels)),
                 title  = title_txt,
                 bty    = "n",
                 cex    = cex_legend,
                 horiz  = FALSE,
                 pt.cex = cex_legend * 1.2,
                 xjust  = if (on_right) 1 else 0,
                 yjust  = if (going_down) 1 else 0,
                 plot   = FALSE)
    lg$rect
  }

  # Reference position: the corner of the data area
  x_ref <- if (on_right)   usr[2L] else usr[1L]
  y_ref <- if (going_down) usr[4L] else usr[3L]

  total_w <- 0
  total_h <- 0
  line_h  <- strheight("M", cex = cex_legend) * 1.4

  if (!is.null(legend_by_char) && length(legend_by_char) > 0L) {
    lay     <- .legend_layout(.legend_blocks(legend_by_char), corner, legend_layout,
                              cex = cex_legend, pt_cex = cex_legend * 1.2, pch = 15)
    total_w <- lay$w
    total_h <- lay$h
  } else if (!is.null(legend_labels) && length(legend_labels) > 0L) {
    rect    <- measure_block(legend_labels, legend_title, x_ref, y_ref)
    total_w <- rect$w
    total_h <- rect$h
  } else {
    return(list(dx = 0, dy = 0, going_down = going_down, on_right = on_right))
  }

  # Safety margin: 8% extra so the legend does not touch the border
  list(dx         = total_w * 1.08,
       dy         = total_h * 1.08,
       going_down = going_down,
       on_right   = on_right)
}

#' Draws the legend in the reserved corner of the margin
#' @noRd
.emtree_draw_legend <- function(corner,
                                legend_by_char  = NULL,
                                legend_labels   = NULL,
                                legend_colors   = NULL,
                                legend_title    = NULL,
                                pch             = 15,
                                cex_legend      = 0.8,
                                legend_layout   = "vertical") {

  old_xpd <- par("xpd")
  par(xpd = NA)
  on.exit(par(xpd = old_xpd))

  # Grouped mode: one block per character, laid out together and drawn
  # left-aligned so symbols and state names line up.
  if (!is.null(legend_by_char) && length(legend_by_char) > 0L) {
    blocks <- .legend_blocks(legend_by_char)
    lay    <- .legend_layout(blocks, corner, legend_layout,
                             cex = cex_legend, pt_cex = cex_legend * 1.2, pch = pch)
    .legend_draw_blocks(lay, blocks, cex = cex_legend, pt_cex = cex_legend * 1.2, pch = pch)
    return(invisible(NULL))
  }

  # Legacy (flat) mode: a single block
  if (is.null(legend_labels) || length(legend_labels) == 0L)
    return(invisible(NULL))

  legend(corner, x.intersp = .LEGEND_X_INTERSP,
         legend = legend_labels,
         col    = legend_colors,
         pch    = pch,
         title  = legend_title,
         bty    = "n",
         cex    = cex_legend,
         horiz  = FALSE,
         pt.cex = cex_legend * 1.2)

  invisible(NULL)
}


# TOPOLOGY RENDERERS

# Phylogram

.emtree_render_phylogram <- function(pp, tree, color_list, lwd, offsets,
                                     tip_end = "round") {
  xx <- pp$xx
  yy <- pp$yy
  lend_code <- .emtree_lend_code(tip_end)

  edges      <- tree$edge
  parent_idx <- edges[, 1L]
  child_idx  <- edges[, 2L]
  n_tips     <- Ntip(tree)

  internal_nodes <- unique(edges[edges[, 1L] > n_tips, 1L])
  node_x         <- xx[internal_nodes]
  entry_idx      <- match(internal_nodes, edges[, 2L])   # NA = root
  children_of    <- lapply(internal_nodes,
                           function(nd) edges[edges[, 1L] == nd, 2L])

  N <- length(color_list)
  node_x_pos <- node_y_pos <- matrix(NA_real_, length(internal_nodes), N)

  for (i in seq_len(N)) {
    ec    <- color_list[[i]]
    lwd_i <- lwd[min(i, length(lwd))]
    dy    <- offsets$dy[min(i, length(offsets$dy))]
    dx    <- offsets$dx[min(i, length(offsets$dx))]
    node_x_pos[, i] <- node_x + dx
    node_y_pos[, i] <- yy[internal_nodes] + dy

    # Horizontals, vectorized. `tip_end` only styles free tip ends: branches
    # ending in an internal node keep a butt cap so the elbow stays flush.
    is_tip <- child_idx <= n_tips
    # (a split color -- polymorphic taxon -- is drawn in equal consecutive pieces)
    .edge_segments(x0   = (xx[parent_idx] + dx)[!is_tip],
                   y0   = (yy[child_idx]  + dy)[!is_tip],
                   x1   = (xx[child_idx]  + dx)[!is_tip],
                   y1   = (yy[child_idx]  + dy)[!is_tip],
                   col  = ec[!is_tip],
                   lwd  = lwd_i,
                   lend = 1L)
    .edge_segments(x0   = (xx[parent_idx] + dx)[is_tip],
                   y0   = (yy[child_idx]  + dy)[is_tip],
                   x1   = (xx[child_idx]  + dx)[is_tip],
                   y1   = (yy[child_idx]  + dy)[is_tip],
                   col  = ec[is_tip],
                   lwd  = lwd_i,
                   lend = lend_code)

    # Verticals: one per internal node, joining its children.
    for (m in seq_along(internal_nodes)) {
      ie         <- entry_idx[m]
      node_color <- if (!is.na(ie)) {
        ec[ie]
      } else {
        # Root has no incoming edge: use the algorithm's root color instead of
        # borrowing the first child's edge color.
        rc <- attr(ec, "root_color")
        if (!is.null(rc)) rc else ec[which(edges[, 1L] == internal_nodes[m])[1L]]
      }
      node_color <- .first_color(node_color)

      children_m <- children_of[[m]]
      y_children <- yy[children_m]
      y_min      <- min(y_children)
      y_max      <- max(y_children)

      if (y_min != y_max) {   # Skip degenerate segments (polytomies / length 0)
        segments(x0   = node_x[m] + dx,
                 y0   = y_min     + dy,
                 x1   = node_x[m] + dx,
                 y1   = y_max     + dy,
                 col  = node_color,
                 lwd  = lwd_i,
                 lend = 1L)
      }
    }
  }

  invisible(list(nodes = internal_nodes, x = node_x_pos, y = node_y_pos))
}


# Cladogram
# Each history is a filled band parallel to the branch, offset perpendicular to
# it (in inches) so lanes look alike on rising and falling branches. Neighbouring
# bands share an edge; child bands start where they cross the parent's (miter
# joins). A parent band stops at the join cut, and edges are drawn root to tips
# so the straight continuation of a node covers the side branch's outer corner.
# At the tips every lane ends on the tip vertical; only there `tip_end` applies.
#
# `branch_angle` (degrees from horizontal, default 45) compresses the tree
# horizontally so every branch runs at +/- that angle; if the canvas is too narrow
# the closest angle that fits is used. NULL stretches the tree to the full width.
# Lane corners sit ~d/tan(angle) from the node, so 30-60 degrees works best.

#' Extra room (data units) above the plot for rotated column headers
#' @noRd
.emtree_header_space <- function(labels, cex, yy_tips) {
  if (length(labels) == 0L) return(0)
  usr   <- par("usr")
  pin_h <- par("pin")[2L]
  rng   <- usr[4L] - usr[3L]
  w_in  <- max(strwidth(labels, units = "inches", cex = cex, font = 2L))
  h_in  <- max(strheight(labels, units = "inches", cex = cex, font = 2L))
  a_in  <- w_in * sin(pi / 4) + h_in               # rotated text height + padding
  base  <- max(yy_tips) + diff(range(yy_tips)) * 0.04
  if (a_in >= pin_h) return(0)
  max(0, (base + a_in * rng / pin_h - usr[4L]) / (1 - a_in / pin_h))
}

#' Multiplies the terminal (tip) branches by `terminal_stretch`
#'
#' Without branch lengths every branch counts as 1, so only the tips grow and the
#' topology is preserved; with real lengths the terminal ones are multiplied.
#' With `aligned = TRUE` (cladograms) the lengths come from the topology alone and
#' the tips stay aligned: they all end `terminal_stretch` units beyond the deepest
#' internal node, which is the usual cladogram layout when it equals 1.
#' @noRd
.emtree_stretch_terminals <- function(tree, terminal_stretch, aligned = FALSE) {
  if (!is.numeric(terminal_stretch) || length(terminal_stretch) != 1L ||
      is.na(terminal_stretch) || terminal_stretch <= 0)
    stop("`terminal_stretch` must be a positive number.")
  if (terminal_stretch == 1) return(tree)
  is_tip <- tree$edge[, 2L] <= Ntip(tree)
  if (aligned) {
    unit <- tree
    unit$edge.length <- rep(1, nrow(tree$edge))
    depth <- node.depth.edgelength(unit)
    tree$edge.length <- ifelse(is_tip,
                               max(depth[-seq_len(Ntip(tree))]) + terminal_stretch -
                                 depth[tree$edge[, 1L]],
                               1)
    return(tree)
  }
  if (is.null(tree$edge.length)) tree$edge.length <- rep(1, nrow(tree$edge))
  tree$edge.length[is_tip] <- tree$edge.length[is_tip] * terminal_stretch
  tree
}

#' Normalizes and validates a cladogram branch angle
#' @noRd
.emtree_branch_angle <- function(branch_angle) {
  if (is.null(branch_angle) || (length(branch_angle) == 1L && is.na(branch_angle)))
    return(NULL)
  if (!is.numeric(branch_angle) || length(branch_angle) != 1L ||
      branch_angle < 10 || branch_angle > 80)
    stop("`branch_angle` must be a number of degrees between 10 and 80, or NULL.")
  branch_angle
}

#' Automatic figure width in inches
#' @noRd
.emtree_auto_width <- function(type, height, branch_angle = 45) {
  branch_angle <- .emtree_branch_angle(branch_angle)
  if (!identical(type, "cladogram") || is.null(branch_angle)) return(12)
  max(6, 0.55 * height / tan(branch_angle * pi / 180) + 4)
}

.emtree_lend_code <- function(tip_end) {
  switch(tip_end %||% "round", "round" = 0L, "butt" = 1L, "square" = 2L,
         stop("`tip_end` must be one of \"round\", \"butt\" or \"square\"."))
}

#' Geometry of a cladogram line offset by `d` inches (a band edge or lane center)
#' @noRd
.emtree_clado_lanes <- function(X, Y, edges, n_tips, d) {
  par_i <- edges[, 1L]
  chi_i <- edges[, 2L]
  E     <- nrow(edges)

  ux  <- X[chi_i] - X[par_i]
  uy  <- Y[chi_i] - Y[par_i]
  len <- sqrt(ux^2 + uy^2)
  len[len == 0] <- 1
  ux <- ux / len; uy <- uy / len
  # Lane anchor: parent shifted along the left normal (-uy, ux)
  ax <- X[par_i] - d * uy
  ay <- Y[par_i] + d * ux

  # Parameter t along lane `e` where it crosses lane `f` (NA if parallel)
  cross_t <- function(e, f) {
    cr <- ux[e] * uy[f] - uy[e] * ux[f]
    if (abs(cr) < 1e-9) return(NA_real_)
    ((ax[f] - ax[e]) * uy[f] - (ay[f] - ay[e]) * ux[f]) / cr
  }

  entry  <- match(par_i, chi_i)            # incoming edge of each edge's parent
  t0 <- numeric(E)
  for (e in seq_len(E)) {
    f <- entry[e]
    if (is.na(f)) {                        # root: pair with a sibling lane
      sib <- which(par_i == par_i[e] & seq_len(E) != e)
      f   <- if (length(sib)) sib[1L] else NA_integer_
    }
    t0[e] <- if (is.na(f)) 0 else cross_t(e, f)
    # Miter limit: nearly collinear lanes cross far away -> bevel instead
    if (is.na(t0[e]) || abs(t0[e]) > 4 * abs(d)) t0[e] <- 0
  }

  t1 <- len                                # default: shifted child node
  for (e in seq_len(E)) {
    ch <- chi_i[e]
    if (ch <= n_tips) {
      # Cut on the tip vertical so every lane ends at the same x
      if (abs(ux[e]) > 1e-9) t1[e] <- (X[ch] - ax[e]) / ux[e]
    } else {
      kids <- which(par_i == ch)
      # Children start on this lane (t0 of kid measured on the kid's lane);
      # map those points back onto this lane and extend to the farthest one.
      tk <- vapply(kids, function(k) {
        (ax[k] + t0[k] * ux[k] - ax[e]) * ux[e] + (ay[k] + t0[k] * uy[k] - ay[e]) * uy[e]
      }, numeric(1))
      t1[e] <- max(c(len[e], tk))
    }
  }

  list(x0 = ax + t0 * ux, y0 = ay + t0 * uy,
       x1 = ax + t1 * ux, y1 = ay + t1 * uy)
}

.emtree_render_cladogram <- function(pp, tree, color_list, lwd, offsets,
                                     tip_end = "round", branch_angle = 45) {
  edges      <- tree$edge
  parent_idx <- edges[, 1L]
  child_idx  <- edges[, 2L]
  n_tips     <- Ntip(tree)
  lend_code  <- .emtree_lend_code(tip_end)

  # Work in inches so perpendicular distances are isotropic on the device
  usr          <- par("usr"); pin <- par("pin")
  sx           <- (usr[2L] - usr[1L]) / pin[1L]
  sy           <- (usr[4L] - usr[3L]) / pin[2L]
  xx           <- pp$xx
  branch_angle <- .emtree_branch_angle(branch_angle)
  if (!is.null(branch_angle)) {
    dxe   <- xx[child_idx] - xx[parent_idx]
    slope <- stats::median(abs((pp$yy[child_idx] - pp$yy[parent_idx])[dxe != 0] / dxe[dxe != 0]))
    x_tip <- max(xx)
    span  <- x_tip - min(xx)
    if (is.finite(slope) && slope > 0 && span > 0) {
      # device slope = tan(branch_angle)
      k     <- slope * sx / sy / tan(branch_angle * pi / 180)
      k_max <- (x_tip - usr[1L]) / span            # keep the root inside the plot
      xx    <- x_tip - (x_tip - xx) * min(k, k_max)
    }
  }
  X   <- xx / sx
  Y   <- pp$yy / sy

  N <- length(color_list)

  # Band edges: lane widths are the line widths (lwd 1 = 1/96 in), stacked
  # without gaps; a hair of overlap hides anti-aliasing seams.
  w_in   <- lwd[pmin(seq_len(N), length(lwd))] / 96
  bounds <- c(0, cumsum(w_in)) - sum(w_in) / 2
  seam   <- 0.004                                  # inches (~1 px at 300 dpi)
  geo    <- lapply(bounds, function(o) .emtree_clado_lanes(X, Y, edges, n_tips, o))
  centre <- lapply(seq_len(N), function(i) .emtree_clado_lanes(
    X, Y, edges, n_tips, (bounds[i] + bounds[i + 1L]) / 2))

  # Unit direction and left normal of every edge (inches)
  ux <- X[child_idx] - X[parent_idx]; uy <- Y[child_idx] - Y[parent_idx]
  ul <- sqrt(ux^2 + uy^2); ul[ul == 0] <- 1
  ux <- ux / ul; uy <- uy / ul
  nx <- -uy; ny <- ux

  # Draw root to tips so a child band covers its parent's join; among siblings
  # the straight continuation goes last (it hides the side branch's corner).
  depth     <- ape::node.depth.edgelength(ape::compute.brlen(tree, 1))
  entry     <- match(parent_idx, child_idx)
  collinear <- !is.na(entry) &
    (ux * ux[entry] + uy * uy[entry]) > cos(2 * pi / 180)
  collinear[is.na(collinear)] <- FALSE
  draw        <- order(depth[parent_idx], collinear)
  is_tip_edge <- child_idx <= n_tips
  continues   <- child_idx %in% parent_idx[collinear]   # edge has a straight continuation

  for (e in draw) {
    for (i in seq_len(N)) {
      lo <- geo[[i]]; hi <- geo[[i + 1L]]
      # widen by `seam` along the band normal so adjacent bands overlap slightly
      sx_e <- nx[e] * seam; sy_e <- ny[e] * seam
      if (is_tip_edge[e]) {
        # Tip: cut perpendicular to the branch through the lane centre, which
        # sits on the tip vertical, so caps are clean and lanes stay aligned.
        cx <- centre[[i]]$x1[e]; cy <- centre[[i]]$y1[e]
        hw <- w_in[i] / 2
        end_lo <- c(cx - nx[e] * hw, cy - ny[e] * hw)
        end_hi <- c(cx + nx[e] * hw, cy + ny[e] * hw)
      } else if (continues[e]) {
        # Guard: the straight continuation covers everything past the node, so
        # the band stops at the node's perpendicular cut.
        cn <- child_idx[e]
        end_lo <- c(X[cn] + nx[e] * bounds[i],      Y[cn] + ny[e] * bounds[i])
        end_hi <- c(X[cn] + nx[e] * bounds[i + 1L], Y[cn] + ny[e] * bounds[i + 1L])
      } else {
        end_lo <- c(lo$x1[e], lo$y1[e])
        end_hi <- c(hi$x1[e], hi$y1[e])
      }
      px <- c(lo$x0[e] - sx_e, end_lo[1L] - sx_e, end_hi[1L] + sx_e, hi$x0[e] + sx_e)
      py <- c(lo$y0[e] - sy_e, end_lo[2L] - sy_e, end_hi[2L] + sy_e, hi$y0[e] + sy_e)
      .band_polygon(px * sx, py * sy, color_list[[i]][e])
    }
  }

  # Tip ends: "butt" keeps the flat perpendicular cut; "round" / "square" add a cap.
  if (lend_code != 1L) {
    eps <- 1e-4 * max(diff(range(X)), diff(range(Y)), 1e-8)
    for (i in seq_len(N)) {
      ct <- centre[[i]]
      vx <- ct$x1 - ct$x0; vy <- ct$y1 - ct$y0
      vl <- sqrt(vx^2 + vy^2); vl[vl == 0] <- 1
      e  <- which(is_tip_edge)
      segments(x0   = (ct$x1[e] - vx[e] / vl[e] * eps) * sx,
               y0   = (ct$y1[e] - vy[e] / vl[e] * eps) * sy,
               x1   = ct$x1[e] * sx, y1 = ct$y1[e] * sy,
               col  = .last_color(color_list[[i]][e]),
               lwd  = lwd[min(i, length(lwd))],
               lend = lend_code)
    }
  }

  # Node positions per lane: the children's lanes start on the miter join with
  # the parent's lane, so their mean is where the lane turns at the node.
  internal_nodes <- unique(parent_idx)
  kids_of <- lapply(internal_nodes, function(nd) which(parent_idx == nd))
  lane_xy <- function(i, coord)
    vapply(kids_of, function(k) mean(centre[[i]][[coord]][k]), numeric(1))
  node_x_pos <- vapply(seq_len(N), function(i) lane_xy(i, "x0") * sx,
                       numeric(length(internal_nodes)))
  node_y_pos <- vapply(seq_len(N), function(i) lane_xy(i, "y0") * sy,
                       numeric(length(internal_nodes)))
  invisible(list(nodes = internal_nodes,
                 x = matrix(node_x_pos, ncol = N), y = matrix(node_y_pos, ncol = N)))
}


# Fan
# Concentric polar geometry. Layers should look nearly parallel, so the total
# spread is a small share of R_max (the tree's maximum radius): spread = R_max * 0.03,
# split across N layers (see the lwd-based factor below). Each node's angle is
# corrected per layer (dtheta) so every traced endpoint keeps its own angle and
# layers stay parallel to the original. Angles are normalised to [0, 2pi); a clade
# crossing 0 degrees (ang_max - ang_min > pi) has its small angles raised by 2pi.

.emtree_render_fan <- function(pp, tree, color_list, lwd, offsets,
                               tip_end = "round") {
  xx        <- pp$xx
  yy        <- pp$yy
  edges     <- tree$edge
  n_tips    <- Ntip(tree)
  N         <- length(color_list)
  lend_code <- .emtree_lend_code(tip_end)

  node_angles <- atan2(yy, xx)

  internal_nodes <- unique(edges[edges[, 1L] > n_tips, 1L])
  entry_idx      <- match(internal_nodes, edges[, 2L])
  children_of    <- lapply(internal_nodes, function(nd) edges[edges[, 1L] == nd, 2L])

  R_max  <- max(sqrt(xx^2 + yy^2))
  # Spread between layers scales with branch width (empirical 0.0025 * lwd,
  # normalised by R_max); the widest lwd is used as a conservative reference.
  lwd_ref <- max(lwd)
  spread  <- R_max * max(0.01, lwd_ref * 0.0025)
  vect_D  <- if (N == 1L) 0 else {
    indices <- seq_len(N) - (N + 1L) / 2
    indices * (spread / max(1L, N - 1L))
  }

  # Auxiliary function: exact angular compensation for parallelism
  # Deltatheta = asin(D / (R + D))  -- clamp avoids NaN when R+D ~ 0
  calc_dtheta <- function(R, D) {
    R_new <- R + D
    if (abs(R_new) < 1e-8) return(pi / 2)
    ratio <- max(-1, min(1, D / R_new))
    asin(ratio)
  }

  node_x_pos <- node_y_pos <- matrix(NA_real_, length(internal_nodes), N)

  for (i in seq_len(N)) {
    ec    <- color_list[[i]]
    lwd_i <- lwd[min(i, length(lwd))]
    dr    <- vect_D[i]

    # 1. Radial segments
    for (j in seq_len(nrow(edges))) {
      p <- edges[j, 1L];  h <- edges[j, 2L]

      R_p <- sqrt(xx[p]^2 + yy[p]^2)
      R_h <- sqrt(xx[h]^2 + yy[h]^2)

      R_p_new <- R_p + dr
      R_h_new <- R_h + dr

      # Exact angular compensation at each endpoint according to its local radius
      dtheta_p <- calc_dtheta(R_p, dr)
      dtheta_h <- calc_dtheta(R_h, dr)

      # Both endpoints use the child's angle; R handles negative radii natively
      theta_p_new <- node_angles[h] + dtheta_p
      theta_h_new <- node_angles[h] + dtheta_h

      # `tip_end` only styles free tip ends; internal ends keep a butt cap.
      .edge_segments(x0 = R_p_new * cos(theta_p_new),
                     y0 = R_p_new * sin(theta_p_new),
                     x1 = R_h_new * cos(theta_h_new),
                     y1 = R_h_new * sin(theta_h_new),
                     col = ec[j], lwd = lwd_i,
                     lend = if (h <= n_tips) lend_code else 1L)
    }

    # 2. Arcs
    for (m in seq_along(internal_nodes)) {
      nd         <- internal_nodes[m]
      ie         <- entry_idx[m]
      node_color <- if (!is.na(ie)) {
        ec[ie]
      } else {
        rc <- attr(ec, "root_color")
        if (!is.null(rc)) rc else ec[which(edges[, 1L] == nd)[1L]]
      }
      node_color <- .first_color(node_color)

      children_m <- children_of[[m]]
      R_nd       <- sqrt(xx[nd]^2 + yy[nd]^2)
      R_new      <- R_nd + dr

      dtheta_nd <- calc_dtheta(R_nd, dr)
      # Node on its arc, where the incoming radial segment arrives
      node_x_pos[m, i] <- R_new * cos(node_angles[nd] + dtheta_nd)
      node_y_pos[m, i] <- R_new * sin(node_angles[nd] + dtheta_nd)

      theta_adj_list <- numeric(length(children_m))
      for (k in seq_along(children_m)) {
        h <- children_m[k]
        theta_adj_list[k] <- node_angles[h] + dtheta_nd
      }

      ang_norm <- ifelse(theta_adj_list < 0, theta_adj_list + 2 * pi, theta_adj_list)
      ang_min  <- min(ang_norm)
      ang_max  <- max(ang_norm)

      if ((ang_max - ang_min) > pi) {
        ang_norm <- ifelse(ang_norm < pi, ang_norm + 2 * pi, ang_norm)
        ang_min  <- min(ang_norm)
        ang_max  <- max(ang_norm)
      }

      ang_seq <- seq(ang_min, ang_max, length.out = 100L)

      lines(x   = R_new * cos(ang_seq),
            y   = R_new * sin(ang_seq),
            col = node_color, lwd = lwd_i, lend = 1L)
    }
  }

  invisible(list(nodes = internal_nodes, x = node_x_pos, y = node_y_pos))
}


# INTERNAL NODE STATES

#' Symbol (pch) for the internal-node figures
#' @noRd
.emtree_node_pch <- function(shape) {
  named <- c(circle = 21L, square = 22L, diamond = 23L, triangle = 24L, triangle_down = 25L)
  if (is.character(shape) && length(shape) == 1L && shape %in% names(named))
    return(named[[shape]])
  pch <- suppressWarnings(as.integer(shape))
  if (length(pch) != 1L || is.na(pch) || !pch %in% 21:25)
    stop("`node_shape` must be one of \"circle\", \"square\", \"diamond\", ",
         "\"triangle\", \"triangle_down\" or a pch between 21 and 25.")
  pch
}

#' Checks the legend size multiplier
#' @noRd
.emtree_validate_legend_size <- function(legend_size) {
  if (!is.numeric(legend_size) || length(legend_size) != 1L || is.na(legend_size) ||
      legend_size <= 0)
    stop("`legend_size` must be a positive number.")
}

#' Checks the tip-label offset multiplier
#' @noRd
.emtree_validate_label_offset <- function(label_offset) {
  if (!is.numeric(label_offset) || length(label_offset) != 1L || is.na(label_offset) ||
      label_offset < 0)
    stop("`label_offset` must be a non-negative number.")
}

#' Lane step (inches) that makes the layers of a phylogram touch
#' @noRd
.emtree_lane_step_in <- function(lwd_vec) mean(lwd_vec) / 96 * 1.05

#' Checks the internal-node figure size multiplier
#' @noRd
.emtree_validate_node_size <- function(node_size) {
  if (!is.numeric(node_size) || length(node_size) != 1L || is.na(node_size) || node_size <= 0)
    stop("`node_size` must be a positive number.")
}

#' Size (cex) of the internal-node figures
#' @noRd
.emtree_node_cex <- function(node_size, cex_adj) node_size * max(0.6, cex_adj * 1.6)

#' Color of every internal node in one history
#' @noRd
.emtree_node_colors <- function(ec, edges, nodes) {
  entry <- match(nodes, edges[, 2L])
  fill  <- attr(ec, "node_fill")   # split colors of the unresolved nodes (Fitch)
  vapply(seq_along(nodes), function(m) {
    if (!is.null(fill) && !is.na(fill[nodes[m]])) return(fill[[nodes[m]]])
    if (!is.na(entry[m])) return(ec[[entry[m]]])
    rc <- attr(ec, "root_color")
    if (!is.null(rc)) rc else ec[[which(edges[, 1L] == nodes[m])[1L]]]
  }, character(1))
}

#' Draws the reconstructed state of every internal node as a filled figure
#' @noRd
.emtree_draw_node_states <- function(pos, tree, color_list, pch, cex) {
  if (is.null(pos) || length(pos$nodes) == 0L) return(invisible(NULL))
  N    <- length(color_list)
  cols <- vapply(color_list, .emtree_node_colors, character(length(pos$nodes)),
                 edges = tree$edge, nodes = pos$nodes)
  cols <- matrix(cols, ncol = N)
  px <- pos$x; py <- pos$y

  # Work in inches: tile the figures in a grid centered on the node.
  # ncol = ceiling(sqrt(N)); characters fill it row by row from the top-left
  # (N=2 -> 2x1, N=3/4 -> 2x2, N=5 -> 3x2). An incomplete last row stays
  # centered on the node as a whole (empty cells are simply not drawn).
  usr     <- par("usr"); pin <- par("pin")
  sx      <- (usr[2L] - usr[1L]) / pin[1L]
  sy      <- (usr[4L] - usr[3L]) / pin[2L]
  unit_in <- 0.375 * par("cin")[2L] * 1.05          # figure diameter per unit cex
  step_in <- unit_in * cex
  ncol    <- ceiling(sqrt(N))
  nrow    <- ceiling(N / ncol)
  cxs     <- rowMeans(matrix(px, ncol = N)) / sx
  cys     <- rowMeans(matrix(py, ncol = N)) / sy

  # Shrink the figures when the grids of two nodes would overlap (dense
  # cladograms): the grids are axis-aligned rectangles ncol x nrow cells, so two
  # of them are disjoint when |dx| >= ncol*step or |dy| >= nrow*step.
  n_nodes <- length(cxs)
  if (n_nodes > 1L) {
    dxm <- abs(outer(cxs, cxs, "-")); dym <- abs(outer(cys, cys, "-"))
    room <- pmax(dxm / ncol, dym / nrow)
    diag(room) <- Inf
    room <- min(room)
    if (is.finite(room) && room < step_in) {
      f <- max(0.4, room / step_in)                  # never below 40% of the size
      cex <- cex * f
      step_in <- step_in * f
    }
  }

  if (N > 1L) {
    gx <- ((seq_len(N) - 1L) %% ncol) - (ncol - 1) / 2
    gy <- (nrow - 1) / 2 - ((seq_len(N) - 1L) %/% ncol)   # row 1 on top
    for (m in seq_len(n_nodes)) {
      px[m, ] <- (cxs[m] + gx * step_in) * sx
      py[m, ] <- (cys[m] + gy * step_in) * sy
    }
  }

  old_xpd <- par("xpd"); par(xpd = NA)
  .draw_symbols(as.vector(px), as.vector(py), pch, cex, as.vector(cols), lwd = 0.6)
  par(xpd = old_xpd)
  invisible(NULL)
}


# MAIN FUNCTION

#' Draws several branch-color histories on one phylogeny and saves the figure
#'
#' Overlays N histories (one vector of branch colors each) on a phylogeny as
#' parallel lanes, for a phylogram, cladogram or fan, and writes the result to a
#' PNG (300 dpi) or PDF file in an \code{Exports/} folder of the working directory.
#'
#' @param tree          \code{\link[ape]{read.tree}} object of class \code{phylo}.
#' @param color_list    List of N character vectors (valid R/CSS colors).
#'                      Each vector must have exactly \code{nrow(tree$edge)}
#'                      elements (one per edge).
#' @param filename      Output filename \strong{without extension}.
#'                      The correct extension is added automatically.
#' @param type          Tree topology: \code{"phylogram"} (default),
#'                      \code{"cladogram"} or \code{"fan"}.
#' @param format        Output format: \code{"png"} (default) or \code{"pdf"}.
#' @param lwd           Branch width (default: \code{3}).
#' @param label_offset  Multiplier of the automatic distance between the tip
#'                      endpoints and their labels (2.5\% of the tree depth; in a
#'                      fan, a gap proportional to the label size). \code{1}
#'                      (default) keeps the automatic distance, \code{2}
#'                      doubles it and \code{0} puts the labels against the tips.
#' @param offset_range  Total amplitude of the Y offset range. The vector
#'                      \code{offsets_y} is built as
#'                      \code{seq(-range, range, length.out = N)}.
#'                      With \code{N = 1} the offset is always zero (default: \code{0.1}).
#' @param use_edge_length Logical. When \code{TRUE} (default) the tree is plotted
#'                      with its original branch lengths (if present). When
#'                      \code{FALSE} all edges are drawn with uniform length
#'                      regardless of \code{tree$edge.length}.
#' @param ladderize     Controls tip ordering before rendering. \code{FALSE}
#'                      (default) preserves the original order. \code{TRUE}
#'                      calls \code{ape::ladderize(right = FALSE)} (larger
#'                      subclade at bottom). \code{"right"} calls
#'                      \code{ape::ladderize(right = TRUE)} (larger subclade
#'                      at top). Must match the value used in
#'                      \code{execute_phylogeny()} to ensure export and screen
#'                      render are identical.
#' @param mar            Plot margins as vector \code{c(b, l, t, r)}
#'                       in lines (default: \code{c(1, 1, 1, 4)}).
#' @param width          Device width in inches. \code{NULL} = automatic (proportional to tip count).
#' @param height         Device height in inches. \code{NULL} = automatic.
#' @param legend_by_char Named list \code{character -> list(labels, colors)} for grouped legend.
#'                       When not \code{NULL}, takes precedence over \code{legend_labels} /
#'                       \code{legend_colors} / \code{legend_title}.
#' @param legend_labels  Flat character vector of legend labels (legacy mode).
#' @param legend_colors  Flat character vector of legend colors (legacy mode).
#' @param legend_corner  Corner for the legend: \code{"topleft"}, \code{"topright"},
#'                       \code{"bottomleft"} (default), or \code{"bottomright"}.
#' @param terminal_stretch Multiplier applied only to the terminal (tip) branches,
#'                       so tip labels and colors get more visual space. Without
#'                       real edge lengths internal branches stay at length 1 and
#'                       the topology is preserved; with real lengths the terminal
#'                       ones are multiplied, so the tree is no longer proportional.
#'                       In a cladogram the tips always stay aligned. Default \code{1}.
#' @param tip_end        Style of the free branch ends (any topology),
#'                       \code{"round"} (default), \code{"butt"} or \code{"square"}.
#'                       Only the tips are affected: at internal nodes the
#'                       color bands always meet in closed miter joins
#'                       (cladogram) or a flush butt join (phylogram/fan).
#' @param branch_angle   Cladogram only. Angle of every branch from the horizontal,
#'                       in degrees (10-80; default \code{45}, so siblings meet at
#'                       right angles). 30-60 is recommended: smaller angles move
#'                       the lane corners away from the nodes. \code{NULL}
#'                       stretches the tree to the full canvas width.
#' @param show_labels    Logical. Draw the species names at the tips (default \code{TRUE}).
#' @param label_size     Multiplier of the automatic tip-label size (default \code{1}).
#' @param label_color    Color of the tip labels (default \code{"black"}).
#' @param legend_title   Single legend block title string (legacy mode). \code{NULL} = no title.
#' @param legend_size    Multiplier of the automatic legend size (symbols, state
#'                      names and titles; default \code{1}). The space reserved for
#'                      the legend grows with it.
#' @param legend_layout  Grouped legend: \code{"vertical"} (default) stacks one block
#'                       per character; \code{"horizontal"} places them side by side.
#'                       Symbols, state names and titles are aligned in both.
#' @param overlay_fn     Optional function called after the legend, inside the open device,
#'                       with \code{par("usr")} already set. Receives \code{pp}, \code{cex_adj},
#'                       \code{label_offset_adj}, \code{R_tips}, and \code{gap_u}.
#' @param hide_fan_labels When \code{TRUE}, omits radial tip labels in fan topology,
#'                        delegating their drawing to \code{overlay_fn}.
#' @param header_labels  Optional character vector of column headers that
#'                        \code{overlay_fn} draws above the top tip (rotated 45
#'                        degrees, phylogram / cladogram). Space is reserved at
#'                        the top so they are not clipped.
#' @param node_states    Logical. Draw a figure on every internal node, filled
#'                       with the color of its reconstructed state (or of the
#'                       ambiguity / missing / inapplicable color assigned by the
#'                       algorithm). With several characters one figure per
#'                       character is drawn side by side. Default \code{FALSE}.
#' @param node_shape     Figure for the internal nodes: \code{"circle"} (default),
#'                       \code{"square"}, \code{"diamond"}, \code{"triangle"},
#'                       \code{"triangle_down"}, or a \code{pch} between 21 and 25.
#' @param node_size      Multiplier of the automatic node-figure size (default \code{1}).
#'
#' @return Invisible: full path of the generated file (string).
#'
#' @examples
#' tree <- ape::read.nexus(system.file("extdata", "bats_tre.tre", package = "MultiMapR"))
#' n_edges <- nrow(tree$edge)
#' set.seed(1)
#' history1 <- sample(c("steelblue", "tomato", "gray70"), n_edges, replace = TRUE)
#' history2 <- sample(c("darkorange", "mediumseagreen", "gray70"), n_edges, replace = TRUE)
#'
#' owd <- setwd(tempdir())  # figures are written to ./Exports
#' export_multimapr_tree(tree, list(history1, history2), "bats_phylogram",
#'                       type = "phylogram", format = "png",
#'                       legend_labels = c("A", "B", "Ambiguous"),
#'                       legend_colors = c("steelblue", "tomato", "gray70"))
#' setwd(owd)
#'
#' @export
export_multimapr_tree <- function(tree,
                                  color_list,
                                  filename,
                                  type             = "phylogram",
                                  format           = "png",
                                  lwd              = 3,
                                  label_offset     = 1,
                                  offset_range     = 0.1,
                                  use_edge_length  = TRUE,
                                  ladderize        = FALSE,
                                  terminal_stretch = 1,
                                  tip_end          = "round",
                                  branch_angle     = 45,
                                  show_labels      = TRUE,
                                  label_size       = 1,
                                  label_color      = "black",
                                  mar              = c(1, 1, 1, 4),
                                  width            = NULL,
                                  height           = NULL,
                                  legend_by_char   = NULL,
                                  legend_labels    = NULL,
                                  legend_colors    = NULL,
                                  legend_corner    = "bottomleft",
                                  legend_title     = NULL,
                                  legend_layout    = "vertical",
                                  legend_size      = 1,
                                  overlay_fn       = NULL,
                                  hide_fan_labels  = FALSE,
                                  header_labels    = NULL,
                                  node_states      = FALSE,
                                  node_shape       = "circle",
                                  node_size        = 1) {

  # Validate arguments
  .emtree_validate_tree(tree)
  .emtree_validate_color_list(color_list, nrow(tree$edge))
  .emtree_lend_code(tip_end)   # validates tip_end
  branch_angle <- .emtree_branch_angle(branch_angle)
  .emtree_validate_labels(show_labels, label_size, label_color)
  legend_layout <- match.arg(legend_layout, c("vertical", "horizontal"))
  .emtree_validate_legend_size(legend_size)
  node_pch      <- .emtree_node_pch(node_shape)
  .emtree_validate_node_size(node_size)
  .emtree_validate_filename(filename)
  .emtree_validate_type_format(type, format)

  # 0b. Apply ladderize / edge length BEFORE any rendering
  # These transform the tree object used for ALL subsequent render steps so
  # that the exported file matches what execute_phylogeny() drew on screen.
  if (identical(ladderize, TRUE)) {
    tree <- ladderize(tree, right = FALSE)
  } else if (identical(ladderize, "right")) {
    tree <- ladderize(tree, right = TRUE)
  }
  if (!isTRUE(use_edge_length)) {
    tree$edge.length <- NULL
  }
  tree <- .emtree_stretch_terminals(tree, terminal_stretch, aligned = identical(type, "cladogram"))

  if (!is.numeric(lwd)          || length(lwd) != 1L || lwd <= 0)
    stop("`lwd` must be a positive number.")
  .emtree_validate_label_offset(label_offset)
  if (!is.numeric(offset_range) || length(offset_range) != 1L || offset_range < 0)
    stop("`offset_range` must be a non-negative number.")
  if (!is.numeric(mar) || length(mar) != 4L)
    stop("`mar` must be a numeric vector of length 4.")
  if (!is.null(width)  && (!is.numeric(width)  || length(width)  != 1L || width  <= 0))
    stop("`width` must be a positive number in inches, or NULL.")
  if (!is.null(height) && (!is.numeric(height) || length(height) != 1L || height <= 0))
    stop("`height` must be a positive number in inches, or NULL.")

  # Validate legend parameters
  # Priority: legend_by_char > legend_labels/legend_colors (legacy mode)
  has_grouped_legend <- !is.null(legend_by_char) && length(legend_by_char) > 0L
  has_flat_legend    <- !has_grouped_legend &&
    !is.null(legend_labels) && length(legend_labels) > 0L
  has_legend         <- has_grouped_legend || has_flat_legend

  if (has_grouped_legend) {
    # Only validate structure; space is reserved with expanded xlim/ylim
    # after measuring the legend with .emtree_measure_legend() (Phase 1 -> Phase 2).
    for (nm in names(legend_by_char)) {
      blk <- legend_by_char[[nm]]
      if (!is.list(blk) || is.null(blk$labels) || is.null(blk$colors))
        stop(sprintf(
          "`legend_by_char[[\"%s\"]]` must be a list with `labels` and `colors` elements.", nm))
      if (length(blk$labels) != length(blk$colors))
        stop(sprintf(
          "`legend_by_char[[\"%s\"]]`: `labels` and `colors` must have the same length.", nm))
    }

  } else if (has_flat_legend) {
    if (is.null(legend_colors) || length(legend_colors) != length(legend_labels))
      stop("`legend_colors` must have the same length as `legend_labels`.")
  }

  # 1. Dimension calculation and device opening
  n_tips <- Ntip(tree)
  N      <- length(color_list)

  # Create Exports/ folder if it does not exist and redirect output there
  dir.create("Exports", showWarnings = FALSE, recursive = TRUE)
  filename <- file.path("Exports", basename(filename))

  # Default dimensions
  height_default <- n_tips * 0.25 + 2   # 0.25 inches per tip + base margin
  width_default  <- .emtree_auto_width(type, height_default, branch_angle)

  # Fan: square canvas to avoid polar distortion.
  if (type == "fan") {
    height_default <- max(height_default, width_default)
    width_default  <- height_default
  }

  # Final dimensions: user > automatic
  height_in <- if (!is.null(height)) height else height_default
  width_in  <- if (!is.null(width))  width  else width_default

  # Scale factors relative to the reference size (>1: taller than default).
  # Used to scale cex / label_offset and to compensate the Y offsets.
  scale_h <- height_in / height_default
  scale_w <- width_in  / width_default

  # Render parameters (cex, offsets); computed before opening the final device
  # so the off-screen probe can use them too.
  cex_base   <- max(1 / (1 + n_tips / 50), 0.2)
  cex_adj    <- cex_base * scale_h
  cex_label  <- cex_adj * label_size   # tip labels only

  # Offset proportional to the actual geometric scale of the data (2.5%)
  phy_tmp <- tree
  if (is.null(phy_tmp$edge.length)) phy_tmp$edge.length <- rep(1, nrow(phy_tmp$edge))
  max_depth <- max(node.depth.edgelength(phy_tmp))

  label_offset_adj <- max_depth * 0.025 * scale_w * label_offset

  # Phylogram with the default offset: the lane step follows the branch width
  # (in inches) instead of a data-unit step that depends on the number of tips.
  auto_step_in <- if (offset_range == 0.1 && N > 1L && type == "phylogram")
    .emtree_lane_step_in(lwd * (0.95 ^ (seq_len(N) - 1L)))
  if (offset_range == 0.1 && N > 1L) {
    lwd_factor <- switch(type,
                         "phylogram" = 0.012, "cladogram" = 0.012, "fan" = 0.003, 0.012)
    offset_range <- max(0.05, lwd * lwd_factor)
  }
  adjusted_offset_range <- offset_range / scale_h
  lwd_vec               <- lwd * (0.95 ^ (seq_len(N) - 1L))
  cex_legend            <- max(0.5, min(1.0, 10 / (n_tips + 10))) * legend_size

  mar_base <- c(1, 1, 1, 4)

  # Invisible canvas (edge.color = "transparent") that populates .PlotPhyloEnv
  # and sets par("usr"); used by the probe and by the final render.
  .render_canvas <- function(xlim_extra = NULL, ylim_extra = NULL) {
    if (type == "fan") par(mar = rep(2L, 4L)) else par(mar = mar_base)
    plot(tree,
         type           = type,
         edge.color     = "transparent",
         tip.color      = if (type == "fan") "transparent" else label_color,
         edge.width     = lwd,
         cex            = cex_label,
         label.offset   = label_offset_adj,
         no.margin      = if (type == "fan") FALSE else TRUE,
         show.tip.label = show_labels,
         font           = 3L,
         x.lim          = xlim_extra,
         y.lim          = ylim_extra)
    .PlotPhyloEnv <- .emtree_get_PlotPhyloEnv()
    get("last_plot.phylo", envir = .PlotPhyloEnv)
  }

  # PHASE 1 -- off-screen probe: a temporary pdf(NULL) device gives par("usr")
  # at the final size and lets legend(plot = FALSE) measure the legend.
  xlim_final <- NULL
  ylim_final <- NULL

  has_headers <- type != "fan" && length(header_labels) > 0L

  if (has_legend || has_headers ||
      (type == "fan" && hide_fan_labels && !is.null(overlay_fn))) {
    prev_dev <- dev.cur()
    pdf(NULL, width = width_in, height = height_in)
    tryCatch({
      .render_canvas()   # only to establish par("usr")

      if (has_legend) {
        med <- .emtree_measure_legend(
          corner          = legend_corner,
          legend_by_char  = if (has_grouped_legend) legend_by_char else NULL,
          legend_labels   = if (!has_grouped_legend) legend_labels else NULL,
          legend_title    = if (!has_grouped_legend) legend_title  else NULL,
          cex_legend      = cex_legend,
          legend_layout   = legend_layout
        )
      } else {
        med <- list(dx = 0, dy = 0, on_right = FALSE, going_down = FALSE)
      }

      usr <- par("usr")

      if (type == "fan") {
        expansion <- max(med$dx, med$dy)

        # If the overlay draws rings (hide_fan_labels), the viewport must also fit
        # them plus the species labels: radius_labels = R_max * (1.06 + 0.10 * n_chars),
        # plus the estimated width of the longest label.
        if (hide_fan_labels && !is.null(overlay_fn)) {
          pp_tmp            <- get("last_plot.phylo", envir = .emtree_get_PlotPhyloEnv())
          xx_t              <- pp_tmp$xx[seq_len(n_tips)]
          yy_t              <- pp_tmp$yy[seq_len(n_tips)]
          R_max_overlay     <- max(sqrt(xx_t^2 + yy_t^2))
          n_chars_overlay   <- length(color_list)   # number of characters = number of histories
          radius_labels     <- R_max_overlay * (1.06 + 0.10 * n_chars_overlay +
                                                 0.05 * max(0, label_offset - 1))
          max_nc            <- max(nchar(tree$tip.label))
          label_w_est       <- if (show_labels) max_nc * R_max_overlay * 0.018 * cex_label else 0
          radius_total      <- radius_labels + label_w_est + R_max_overlay * 0.05
          expansion_overlay <- max(0, radius_total - usr[2L])
          expansion         <- max(expansion, expansion_overlay)
        }

        # Symmetric canvas so overlay rings are not clipped in any quadrant.
        xlim_final <- c(usr[1L] - expansion, usr[2L] + expansion)
        ylim_final <- c(usr[3L] - expansion, usr[4L] + expansion)
        if (has_legend && med$dx > 0) {
          if (med$on_right) xlim_final[2L] <- xlim_final[2L] + med$dx
          else              xlim_final[1L] <- xlim_final[1L] - med$dx
        }
      } else {
        if (has_legend) {
          xlim_final <- if (med$on_right) c(usr[1L], usr[2L] + med$dx)
          else              c(usr[1L] - med$dx, usr[2L])
          ylim_final <- if (med$going_down) c(usr[3L], usr[4L] + med$dy)
          else               c(usr[3L] - med$dy, usr[4L])
        }
        if (has_headers) {
          pp_h <- get("last_plot.phylo", envir = .emtree_get_PlotPhyloEnv())
          extra <- .emtree_header_space(header_labels, cex_adj * 0.9,
                                        pp_h$yy[seq_len(n_tips)])
          if (is.null(ylim_final)) ylim_final <- usr[3:4]
          ylim_final[2L] <- ylim_final[2L] + extra
          # Reserve room on the right for the columns of terminal figures
          # (they are drawn beyond the tip labels, which fill the canvas).
          if (!is.null(overlay_fn)) {
            if (is.null(xlim_final)) xlim_final <- usr[1:2]
            xlim_final[2L] <- xlim_final[2L] +
              (0.03 * length(header_labels) + 0.03) * diff(usr[1:2])
          }
        }
      }
    }, finally = .close_device_restore(prev_dev))
  }

  # 4. Open final device and render
  prev_dev <- dev.cur()
  .emtree_open_device(filename, format, width_in, height_in)
  output_path <- paste0(filename, ".", format)

  tryCatch({

    # Definitive canvas: with expanded xlim/ylim if there is a legend, or normal otherwise.
    pp      <- .render_canvas(xlim_extra = xlim_final, ylim_extra = ylim_final)
    offsets <- .emtree_calc_offsets(N, adjusted_offset_range, auto_step_in)

    # 5. Branch rendering by topology
    node_pos <- if (type == "phylogram") {
      .emtree_render_phylogram(pp, tree, color_list, lwd_vec, offsets, tip_end = tip_end)
    } else if (type == "cladogram") {
      .emtree_render_cladogram(pp, tree, color_list, lwd_vec, offsets,
                               tip_end = tip_end, branch_angle = branch_angle)
    } else {
      .emtree_render_fan(pp, tree, color_list, lwd_vec, offsets, tip_end = tip_end)
    }
    if (isTRUE(node_states))
      .emtree_draw_node_states(node_pos, tree, color_list, node_pch,
                               .emtree_node_cex(node_size, cex_adj))

    if (type == "fan") {
      # 5b. Fan tip labels -- exact radius
      xx_tips <- pp$xx[seq_len(n_tips)]
      yy_tips <- pp$yy[seq_len(n_tips)]
      angles  <- atan2(yy_tips, xx_tips)
      R_tips  <- sqrt(xx_tips^2 + yy_tips^2)
      gap_u   <- strwidth("m", cex = cex_adj) * 1.5 * label_offset

      if (!hide_fan_labels && show_labels) {
        old_xpd <- par("xpd")
        par(xpd = NA)
        for (j in seq_len(n_tips)) {
          ang_j      <- angles[j]
          R_j        <- R_tips[j] + gap_u
          right_side <- cos(ang_j) >= 0
          srt_j      <- ang_j * 180 / pi
          adj_j      <- if (right_side) c(0, 0.5) else { srt_j <- srt_j + 180; c(1, 0.5) }
          text(R_j * cos(ang_j),
               R_j * sin(ang_j),
               labels = tree$tip.label[j],
               adj    = adj_j,
               cex    = cex_label,
               col    = label_color,
               font   = 3L,
               srt    = srt_j)
        }
        par(xpd = old_xpd)
      }
    }

    # 6. Legend -- drawn inside the expanded viewport
    if (has_legend) {
      .emtree_draw_legend(
        corner          = legend_corner,
        legend_by_char  = if (has_grouped_legend) legend_by_char else NULL,
        legend_labels   = legend_labels,
        legend_colors   = legend_colors,
        legend_title    = legend_title,
        cex_legend      = cex_legend,
        legend_layout   = legend_layout
      )
    }

    # 7. Optional overlay -- additional figures on top of the render
    if (!is.null(overlay_fn)) {
      # Calculate R_tips and gap_u for fan (NULL for other topologies)
      if (type == "fan") {
        .ov_xx    <- pp$xx[seq_len(n_tips)]
        .ov_yy    <- pp$yy[seq_len(n_tips)]
        .ov_Rtips <- sqrt(.ov_xx^2 + .ov_yy^2)
        .ov_gapu  <- strwidth("m", cex = cex_adj) * 1.5 * label_offset
      } else {
        .ov_Rtips <- NULL
        .ov_gapu  <- NULL
      }
      overlay_fn(pp              = pp,
                 cex_adj          = cex_adj,
                 label_offset_adj = label_offset_adj,
                 R_tips           = .ov_Rtips,
                 gap_u            = .ov_gapu)
    }

    dims_origin <- if (!is.null(width) || !is.null(height)) " [custom]" else " [auto]"
    message(sprintf(
      "[export_multimapr_tree] File generated: %s  (%d tips, %d histories, %.1f \u00d7 %.1f in%s%s)",
      output_path, n_tips, N, width_in, height_in,
      if (format == "png") " @ 300 dpi" else "",
      dims_origin))

  }, error = function(e) {
    stop(sprintf("[export_multimapr_tree] Error during rendering (%s, %s): %s",
                 type, format, conditionMessage(e)))
  }, finally = {
    .close_device_restore(prev_dev)
  })

  invisible(output_path)
}


# SCREEN RENDERING -- ADVANCED ENGINE

#' Renders the multi-history tree directly in R's interactive window
#' @noRd
plot_multimapr_screen <- function(tree,
                                  color_list,
                                  type             = "phylogram",
                                  lwd              = 3,
                                  label_offset     = 1,
                                  offset_range     = 0.1,
                                  use_edge_length  = TRUE,
                                  ladderize        = FALSE,
                                  terminal_stretch = 1,
                                  tip_end          = "round",
                                  branch_angle     = 45,
                                  show_labels      = TRUE,
                                  label_size       = 1,
                                  label_color      = "black",
                                  legend_by_char   = NULL,
                                  legend_labels    = NULL,
                                  legend_colors    = NULL,
                                  legend_corner    = "bottomleft",
                                  legend_title     = NULL,
                                  legend_layout    = "vertical",
                                  legend_size      = 1,
                                  overlay_fn       = NULL,
                                  hide_fan_labels  = FALSE,
                                  header_labels    = NULL,
                                  node_states      = FALSE,
                                  node_shape       = "circle",
                                  node_size        = 1) {

  .emtree_validate_tree(tree)
  .emtree_validate_color_list(color_list, nrow(tree$edge))
  .emtree_lend_code(tip_end)   # validates tip_end
  branch_angle <- .emtree_branch_angle(branch_angle)
  .emtree_validate_labels(show_labels, label_size, label_color)
  .emtree_validate_label_offset(label_offset)
  legend_layout <- match.arg(legend_layout, c("vertical", "horizontal"))
  .emtree_validate_legend_size(legend_size)
  node_pch      <- .emtree_node_pch(node_shape)
  .emtree_validate_node_size(node_size)

  # Apply ladderize / edge length before rendering (mirrors export behavior)
  if (identical(ladderize, TRUE)) {
    tree <- ladderize(tree, right = FALSE)
  } else if (identical(ladderize, "right")) {
    tree <- ladderize(tree, right = TRUE)
  }
  if (!isTRUE(use_edge_length)) {
    tree$edge.length <- NULL
  }
  tree <- .emtree_stretch_terminals(tree, terminal_stretch, aligned = identical(type, "cladogram"))

  n_tips <- Ntip(tree)
  N      <- length(color_list)

  # Ensure a graphics window is open
  if (is.null(dev.list())) dev.new()

  # Neutral scale factors for interactive screen
  scale_h <- 1
  scale_w <- 1

  cex_base   <- max(1 / (1 + n_tips / 50), 0.2)
  cex_adj    <- cex_base * scale_h
  cex_label  <- cex_adj * label_size   # tip labels only

  # Offset proportional to actual tree scale (2.5%)
  phy_tmp <- tree
  if (is.null(phy_tmp$edge.length)) phy_tmp$edge.length <- rep(1, nrow(phy_tmp$edge))
  max_depth <- max(node.depth.edgelength(phy_tmp))
  label_offset_adj <- max_depth * 0.025 * scale_w * label_offset

  adjusted_offset_range <- offset_range / scale_h
  lwd_vec <- lwd * (0.95 ^ (seq_len(N) - 1L))
  auto_step_in <- if (offset_range == 0.1 && N > 1L && type == "phylogram")
    .emtree_lane_step_in(lwd_vec)
  cex_legend <- max(0.5, min(1.0, 10 / (n_tips + 10))) * legend_size

  mar_base <- c(1, 1, 1, 4)

  # Internal function: Blank Canvas to populate .PlotPhyloEnv
  .render_canvas_screen <- function(ylim_extra = NULL) {
    if (type == "fan") par(mar = rep(2L, 4L)) else par(mar = mar_base)
    plot(tree,
         type           = type,
         edge.color     = "transparent",
         tip.color      = if (type == "fan") "transparent" else label_color,
         edge.width     = lwd,
         cex            = cex_label,
         label.offset   = label_offset_adj,
         no.margin      = if (type == "fan") FALSE else TRUE,
         show.tip.label = show_labels,
         font           = 3L,
         y.lim          = ylim_extra)
    pp <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", envir = asNamespace("ape")))
    return(pp)
  }

  # Clear window and render invisible canvas
  plot.new()
  pp      <- .render_canvas_screen()
  if (type != "fan" && length(header_labels) > 0L) {
    extra <- .emtree_header_space(header_labels, cex_adj * 0.9, pp$yy[seq_len(n_tips)])
    if (extra > 0) {
      usr <- par("usr")
      plot.new()
      pp <- .render_canvas_screen(ylim_extra = c(usr[3L], usr[4L] + extra))
    }
  }
  offsets <- .emtree_calc_offsets(N, adjusted_offset_range, auto_step_in)

  # Dispatch to topology-specific geometric renderer
  node_pos <- if (type == "phylogram") {
    .emtree_render_phylogram(pp, tree, color_list, lwd_vec, offsets, tip_end = tip_end)
  } else if (type == "cladogram") {
    .emtree_render_cladogram(pp, tree, color_list, lwd_vec, offsets,
                             tip_end = tip_end, branch_angle = branch_angle)
  } else {
    .emtree_render_fan(pp, tree, color_list, lwd_vec, offsets, tip_end = tip_end)
  }
  if (isTRUE(node_states))
    .emtree_draw_node_states(node_pos, tree, color_list, node_pch,
                             .emtree_node_cex(node_size, cex_adj))

  if (type == "fan") {
    # Manual italic radial labels in fan mode
    xx_tips <- pp$xx[seq_len(n_tips)]
    yy_tips <- pp$yy[seq_len(n_tips)]
    angles  <- atan2(yy_tips, xx_tips)
    R_tips  <- sqrt(xx_tips^2 + yy_tips^2)
    gap_u   <- strwidth("m", cex = cex_adj) * 1.5 * label_offset

    if (!hide_fan_labels && show_labels) {
      old_xpd <- par("xpd"); par(xpd = NA)
      for (j in seq_len(n_tips)) {
        ang_j      <- angles[j]
        R_j        <- R_tips[j] + gap_u
        right_side <- cos(ang_j) >= 0
        srt_j      <- ang_j * 180 / pi
        adj_j      <- if (right_side) c(0, 0.5) else { srt_j <- srt_j + 180; c(1, 0.5) }
        text(R_j * cos(ang_j), R_j * sin(ang_j),
             labels = tree$tip.label[j], adj = adj_j, cex = cex_label,
             col = label_color, font = 3L, srt = srt_j)
      }
      par(xpd = old_xpd)
    }
  }

  # Draw legend if applicable
  has_grouped_legend <- !is.null(legend_by_char) && length(legend_by_char) > 0L
  has_flat_legend    <- !has_grouped_legend && !is.null(legend_labels) && length(legend_labels) > 0L

  if (has_grouped_legend || has_flat_legend) {
    .emtree_draw_legend(
      corner          = legend_corner,
      legend_by_char  = legend_by_char,
      legend_labels   = legend_labels,
      legend_colors   = legend_colors,
      legend_title    = legend_title,
      cex_legend      = cex_legend,
      legend_layout   = legend_layout
    )
  }

  # Optional overlay -- additional figures over the screen render
  if (!is.null(overlay_fn)) {
    if (type == "fan") {
      .ov_xx    <- pp$xx[seq_len(n_tips)]
      .ov_yy    <- pp$yy[seq_len(n_tips)]
      .ov_Rtips <- sqrt(.ov_xx^2 + .ov_yy^2)
      .ov_gapu  <- strwidth("m", cex = cex_adj) * 1.5 * label_offset
    } else {
      .ov_Rtips <- NULL
      .ov_gapu  <- NULL
    }
    overlay_fn(pp              = pp,
               cex_adj          = cex_adj,
               label_offset_adj = label_offset_adj,
               R_tips           = .ov_Rtips,
               gap_u            = .ov_gapu)
  }

  invisible(NULL)
}
