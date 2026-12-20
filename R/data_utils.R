# Side-effect-free helpers: color validation, state sorting, tree/data alignment,
# font size adjustment and legend data construction.


# Utility operator

#' Null-coalescing operator: returns x if not NULL, otherwise y
#' @noRd
`%||%` <- function(x, y) if (!is.null(x)) x else y


# Validation and transformation

#' Validates whether a string is a color recognised by R
#' @noRd
is_valid_color <- function(color) {
  color %in% colors() || grepl("^#(?:[0-9a-fA-F]{3}){1,2}$", color, perl = TRUE)
}

#' Sorts the unique states of a character (letters -> numbers -> other)
#' @noRd
sort_states <- function(states) {
  states <- as.character(states)
  states_letters <- states[grep("^[A-Za-z]+$", states)]
  states_numbers <- states[grep("^[0-9]+$",    states)]
  states_other   <- setdiff(states, c(states_letters, states_numbers))
  # Numbers are ordered by value but kept as written ("02" must not become "2")
  sorted <- c(sort(states_letters),
              states_numbers[order(as.numeric(states_numbers), states_numbers)],
              sort(states_other))
  sorted[!is.na(sorted)]
}

#' Components of a polymorphic state
#'
#' A polymorphism is written with a separator ("0/1", "a,b", "a&b", "a|b") or as
#' concatenated digits in ascending order ("01", "012"). Digits that are not
#' strictly ascending ("10", "11") are a single multi-digit state, not a polymorphism.
#' Returns the components, or NULL when `x` is a single state, "?" or "-".
#' @noRd
.parse_polymorphism <- function(x) {
  x <- trimws(as.character(x))
  if (length(x) != 1L || is.na(x) || x %in% c("", "?", "-")) return(NULL)
  parts <- if (grepl("[,/&|]", x)) {
    trimws(strsplit(x, "[,/&|]")[[1L]])
  } else if (grepl("^[0-9]{2,}$", x)) {
    d <- strsplit(x, "")[[1L]]
    if (is.unsorted(d, strictly = TRUE)) NULL else d
  }
  if (is.null(parts)) return(NULL)
  unique(parts[nzchar(parts)])
}

#' TRUE for the cells that hold a polymorphism of two or more states
#' @noRd
.is_polymorphic <- function(x) {
  vapply(as.character(x), function(v) length(.parse_polymorphism(v)) > 1L,
         logical(1), USE.NAMES = FALSE)
}

#' Canonical text of a polymorphism: sorted components joined with "/"
#' @noRd
.polymorphism_label <- function(parts) paste(sort_states(parts), collapse = "/")

#' Single states of a character: the polymorphisms are split into their components
#' (missing "?", inapplicable "-", blank and NA cells are left out), sorted
#' @noRd
.single_states <- function(x) {
  x   <- trimws(as.character(x))
  x   <- x[!is.na(x) & !x %in% c("", "?", "-")]
  out <- unlist(lapply(unique(x), function(v) {
    p <- .parse_polymorphism(v)
    if (is.null(p)) v else p
  }))
  sort_states(unique(out))
}

#' Number of taxa that show a state (alone or inside a polymorphism)
#' @noRd
.count_with_state <- function(x, state) {
  x <- trimws(as.character(x))
  sum(vapply(x, function(v) {
    p <- .parse_polymorphism(v)
    if (is.null(p)) identical(v, state) else state %in% p
  }, logical(1)), na.rm = TRUE)
}

#' States offered for coloring: the single states, plus "?" / "-" when present
#'
#' Polymorphisms are not states of their own: they are drawn with the colors of
#' the states they are made of.
#' @noRd
.state_choices <- function(x) {
  x <- trimws(as.character(x))
  sort_states(c(.single_states(x), intersect(c("?", "-"), x)))
}

#' Aligns character data with the tip order of the phylogeny
#' @noRd
align_tree_data <- function(phylogeny, char_data) {
  order_tips <- phylogeny$tip.label
  aligned    <- char_data[match(order_tips, char_data$Species), ]
  if (any(is.na(aligned$Species))) {
    stop("Species names do not match between the tree and the character data.")
  }
  # Data frames given directly (not read from a file) may still carry
  # polymorphisms in other notations: write them all as "0/1"
  states <- setdiff(colnames(aligned), "Species")
  aligned[states] <- lapply(aligned[states], function(col)
    .normalize_polymorphism(as.character(col)))
  aligned
}


# Font size adjustment

#' Adjusts font size (cex) based on the number of tips of the phylogeny
#' @noRd
adjust_cex <- function(phylogeny, min_cex = 0.2, config = NULL) {
  n_tips <- Ntip(phylogeny)
  cex    <- max(1 / (1 + n_tips / 50), min_cex)

  # Scale text with a custom canvas height so it is not tiny in the exported file.
  if (!is.null(config) && !is.null(config$height)) {
    height_default <- n_tips * 0.25 + 2

    if (!is.null(config$tree_type) && config$tree_type == "fan") {
      width_default  <- 12
      height_default <- max(height_default, width_default)
    }
    scale_h <- config$height / height_default
    cex     <- cex * scale_h
  }

  return(cex)
}


# Legend data construction

#' Builds structured legend data grouped by character for export
#' @noRd
.build_legend_data <- function(colors_by_char, characters) {
  by_char    <- list()
  all_labels <- character(0)
  all_colors <- character(0)

  for (char in characters) {
    char_state_colors  <- colors_by_char[[char]]
    states <- names(char_state_colors)
    by_char[[char]] <- list(labels = states, colors = unname(char_state_colors))
    all_labels <- c(all_labels, states)
    all_colors <- c(all_colors, unname(char_state_colors))
  }

  list(by_char = by_char, labels = all_labels, colors = all_colors)
}
