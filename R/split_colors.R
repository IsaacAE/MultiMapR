# Split colors: a polymorphic taxon has no color of its own, it shows the colors
# of its states. A color vector entry such as "#E69F00|#56B4E9" is a split color
# (one part per state, in order); the helpers below draw it as a symbol divided
# into equal sectors or as a branch divided into equal consecutive pieces. A
# plain color is drawn exactly as before.


#' TRUE for the split colors ("a|b") of a color vector
#' @noRd
.is_split_color <- function(x) {
  out <- grepl("|", x, fixed = TRUE)
  out[is.na(out)] <- FALSE
  out
}

#' Parts of one split color
#' @noRd
.split_color_parts <- function(x) strsplit(x, "|", fixed = TRUE)[[1L]]

#' First part of every color (a plain color is returned unchanged)
#' @noRd
.first_color <- function(x) sub("\\|.*$", "", x)

#' Last part of every color (a plain color is returned unchanged)
#' @noRd
.last_color <- function(x) sub("^.*\\|", "", x)

#' Joins state colors into one split color (a single distinct color stays plain)
#' @noRd
.join_split_color <- function(cols) {
  if (length(unique(cols)) == 1L) cols[1L] else paste(cols, collapse = "|")
}


# Symbols

#' Outline of an R plotting symbol (pch 21-25) in inches, centered on its point
#'
#' Same geometry as R's own symbols (engine.c: radius 0.375 times half a character
#' height), so the divided symbol covers exactly the area of the plain one.
#' @noRd
.symbol_outline <- function(pch, cex) {
  r0 <- 0.375 * 0.5 * cex * par("cin")[2L]
  switch(as.character(pch),
    "22" = { h <- r0 * 0.88622692545275801364
             list(x = c(-h, h, h, -h), y = c(-h, -h, h, h)) },
    "23" = { h <- r0 * 1.25331413731550025119
             list(x = c(0, h, 0, -h), y = c(h, 0, -h, 0)) },
    "24" = list(x = c(0, r0 * 1.34677368708859836060, -r0 * 1.34677368708859836060),
                y = c(r0 * 1.55512030155621416073, -r0 * 0.77756015077810708036,
                      -r0 * 0.77756015077810708036)),
    "25" = list(x = c(0, r0 * 1.34677368708859836060, -r0 * 1.34677368708859836060),
                y = c(-r0 * 1.55512030155621416073, r0 * 0.77756015077810708036,
                      r0 * 0.77756015077810708036)),
    { th <- seq(0, 2 * pi, length.out = 91L)[-91L]       # circle (21)
      list(x = r0 * cos(th), y = r0 * sin(th)) })
}

#' Distance from the center to the outline of a convex polygon along angle `a`
#' @noRd
.outline_radius <- function(poly, a) {
  n  <- length(poly$x)
  x0 <- poly$x; y0 <- poly$y
  x1 <- c(poly$x[-1L], poly$x[1L]); y1 <- c(poly$y[-1L], poly$y[1L])
  dx <- cos(a); dy <- sin(a)
  ex <- x1 - x0; ey <- y1 - y0
  den <- dx * ey - dy * ex
  t <- (x0 * ey - y0 * ex) / den
  u <- (x0 * dy - y0 * dx) / den
  ok <- abs(den) > 1e-12 & t > 0 & u >= -1e-9 & u <= 1 + 1e-9
  min(t[ok])
}

#' Polygon of the sector of an outline between angles `a0` and `a1`
#' @noRd
.sector_polygon <- function(poly, a0, a1) {
  grid <- seq(a0, a1, length.out = max(3L, ceiling(abs(a1 - a0) / (pi / 90)) + 1L))
  va   <- atan2(poly$y, poly$x)
  extra <- unlist(lapply(va, function(v) {
    k <- ceiling((a0 - v) / (2 * pi))
    w <- v + 2 * pi * k
    if (w > a0 + 1e-9 && w < a1 - 1e-9) w
  }))
  ang <- sort(c(grid, extra))
  r   <- vapply(ang, function(a) .outline_radius(poly, a), numeric(1))
  list(x = c(0, r * cos(ang)), y = c(0, r * sin(ang)))
}

#' Draws filled plotting symbols; split colors become equal sectors
#'
#' Plain colors go through \code{points()} as before. A split color is divided
#' into one sector per part, counterclockwise from the top (two parts: left and
#' right halves), with thin dividers and the usual black outline.
#' @noRd
.draw_symbols <- function(x, y, pch, cex, bg, lwd = 1) {
  split <- .is_split_color(bg)
  if (!any(split)) {
    points(x, y, pch = pch, bg = bg, col = "black", cex = cex, lwd = lwd)
    return(invisible(NULL))
  }
  if (any(!split))
    points(x[!split], y[!split], pch = pch, bg = bg[!split], col = "black",
           cex = cex, lwd = lwd)
  usr <- par("usr"); pin <- par("pin")
  sx  <- (usr[2L] - usr[1L]) / pin[1L]
  sy  <- (usr[4L] - usr[3L]) / pin[2L]
  poly <- .symbol_outline(pch, cex)
  for (i in which(split)) {
    parts <- .split_color_parts(bg[i])
    n     <- length(parts)
    ang   <- pi / 2 + (seq_len(n + 1L) - 1L) * 2 * pi / n
    for (k in seq_len(n)) {
      sec <- .sector_polygon(poly, ang[k], ang[k + 1L])
      polygon(x[i] + sec$x * sx, y[i] + sec$y * sy, col = parts[k], border = NA)
    }
    for (a in ang[seq_len(n)]) {
      r <- .outline_radius(poly, a)
      segments(x[i], y[i], x[i] + r * cos(a) * sx, y[i] + r * sin(a) * sy,
               col = "black", lwd = 0.6 * lwd)
    }
    polygon(x[i] + poly$x * sx, y[i] + poly$y * sy, col = NA, border = "black", lwd = lwd)
  }
  invisible(NULL)
}


# Branches

#' Draws line segments; a split color is cut into equal consecutive pieces
#'
#' Only the last piece takes the requested line end, so the pieces butt together.
#' @noRd
.edge_segments <- function(x0, y0, x1, y1, col, lwd, lend) {
  split <- .is_split_color(col)
  if (any(!split))
    segments(x0[!split], y0[!split], x1[!split], y1[!split], col = col[!split],
             lwd = lwd, lend = lend)
  for (i in which(split)) {
    parts <- .split_color_parts(col[i])
    n     <- length(parts)
    f     <- (seq_len(n + 1L) - 1L) / n
    for (k in seq_len(n))
      segments(x0[i] + (x1[i] - x0[i]) * f[k],     y0[i] + (y1[i] - y0[i]) * f[k],
               x0[i] + (x1[i] - x0[i]) * f[k + 1L], y0[i] + (y1[i] - y0[i]) * f[k + 1L],
               col = parts[k], lwd = lwd, lend = if (k == n) lend else 1L)
  }
  invisible(NULL)
}

#' Draws a branch band (4 corners: start low, end low, end high, start high);
#' a split color is cut across the band into equal consecutive pieces
#' @noRd
.band_polygon <- function(px, py, col) {
  if (!.is_split_color(col)) {
    polygon(px, py, col = col, border = NA)
    return(invisible(NULL))
  }
  parts <- .split_color_parts(col)
  n     <- length(parts)
  f     <- (seq_len(n + 1L) - 1L) / n
  lo <- function(g, v) v[1L] + (v[2L] - v[1L]) * g       # start low -> end low
  hi <- function(g, v) v[4L] + (v[3L] - v[4L]) * g       # start high -> end high
  for (k in seq_len(n)) {
    polygon(c(lo(f[k], px), lo(f[k + 1L], px), hi(f[k + 1L], px), hi(f[k], px)),
            c(lo(f[k], py), lo(f[k + 1L], py), hi(f[k + 1L], py), hi(f[k], py)),
            col = parts[k], border = NA)
  }
  invisible(NULL)
}

#' Draws, over a tree just plotted by ape, the terminal branches that have a split color
#'
#' ape cannot draw them, so the plot gets their first part and the branch is
#' redrawn here in equal pieces (same geometry as ape for each topology).
#' @noRd
.overlay_split_tip_edges <- function(tree, edge_col, type, lwd, lend) {
  tip_edge <- tree$edge[, 2L] <= Ntip(tree)
  idx <- which(.is_split_color(edge_col) & tip_edge)
  if (length(idx) == 0L) return(invisible(NULL))
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  p  <- tree$edge[idx, 1L]; h <- tree$edge[idx, 2L]
  if (identical(type, "fan")) {
    th  <- atan2(pp$yy[h], pp$xx[h])
    Rp  <- sqrt(pp$xx[p]^2 + pp$yy[p]^2); Rh <- sqrt(pp$xx[h]^2 + pp$yy[h]^2)
    x0 <- Rp * cos(th); y0 <- Rp * sin(th); x1 <- Rh * cos(th); y1 <- Rh * sin(th)
  } else if (identical(type, "phylogram")) {
    x0 <- pp$xx[p]; y0 <- pp$yy[h]; x1 <- pp$xx[h]; y1 <- pp$yy[h]
  } else {
    x0 <- pp$xx[p]; y0 <- pp$yy[p]; x1 <- pp$xx[h]; y1 <- pp$yy[h]
  }
  old <- par(xpd = TRUE); on.exit(par(old))
  .edge_segments(x0, y0, x1, y1, edge_col[idx], lwd, lend)
}
