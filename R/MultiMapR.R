# Package-level imports (written to NAMESPACE by roxygen).

#' @importFrom grDevices adjustcolor colors dev.cur dev.list dev.new dev.off dev.set dev.size pdf png
#' @importFrom graphics  axis barplot grconvertX grconvertY legend lines mtext par plot plot.new plot.window points polygon rect segments strheight strwidth text
#' @importFrom stats     setNames
#' @importFrom utils     head read.csv
#' @import ape
"_PACKAGE"

#' Opens a graphics device, evaluates an expression, and closes the device
#' @noRd
.export_device <- function(filename, format, phylogeny, tree_type, expr,
                           width = NULL, height = NULL) {
  n_tips         <- Ntip(phylogeny)
  height_default <- n_tips * 0.25 + 2
  width_default  <- 12
  if (tree_type == "fan") {
    height_default <- max(height_default, width_default)
    width_default  <- height_default
  }
  height_in <- if (!is.null(height)) height else height_default
  width_in  <- if (!is.null(width))  width  else width_default

  dir.create("Exports", showWarnings = FALSE, recursive = TRUE)
  path <- file.path("Exports", paste0(basename(filename), ".", format))
  prev_dev <- dev.cur()
  if (format == "pdf") {
    pdf(file = path, width = width_in, height = height_in)
  } else {
    png(filename = path,
        width    = width_in,
        height   = height_in,
        units    = "in",
        res      = 300,
        bg       = "white")
  }
  tryCatch(
    force(expr),
    error   = function(e) stop(sprintf("[MultiMapR] Error exporting %s: %s",
                                       toupper(format), conditionMessage(e))),
    finally = .close_device_restore(prev_dev)
  )
  dims_origin <- if (!is.null(width) || !is.null(height)) " [custom]" else " [auto]"
  message(sprintf("[MultiMapR] File exported: %s  (%.1f \u00d7 %.1f in%s%s)",
                  path, width_in, height_in,
                  if (format == "png") " @ 300 dpi" else "",
                  dims_origin))
  invisible(path)
}

#' Closes the current device and re-activates a previously active one
#' @noRd
.close_device_restore <- function(prev) {
  dev.off()
  if (prev > 1L && prev %in% dev.list()) dev.set(prev)
  invisible(NULL)
}

#' Prepares the tree for a configured mapping and draws it
#' @noRd
.render_configured_mapping <- function(phylogeny, config,
                                       branch_width     = 2,
                                       use_edge_length  = NULL,
                                       ladderize        = TRUE,
                                       terminal_stretch = 1,
                                       tip_end          = "round",
                                       branch_angle     = 45,
                                       show_labels      = TRUE,
                                       label_size       = 1,
                                       label_color      = "black",
                                       label_offset     = 1,
                                       show_legend      = TRUE,
                                       legend_layout    = "vertical",
                                       legend_size      = 1,
                                       missing_colors   = NULL,
                                       show_nodes       = FALSE,
                                       node_shape       = "circle",
                                       node_size        = 1) {
  if (!tip_end %in% c("round", "butt", "square"))
    stop("`tip_end` must be one of \"round\", \"butt\" or \"square\".")
  config$tip_end <- tip_end
  # NA (not NULL) marks the stretched layout, so `%||% 45` downstream keeps it
  config$branch_angle <- .emtree_branch_angle(branch_angle) %||% NA_real_
  .emtree_validate_labels(show_labels, label_size, label_color)
  .emtree_validate_label_offset(label_offset)
  config$label_offset_mult <- label_offset
  config$show_labels <- show_labels
  config$label_size  <- label_size
  config$label_color <- label_color
  config$show_legend <- isTRUE(show_legend)
  config$legend_layout <- match.arg(legend_layout, c("vertical", "horizontal"))
  .emtree_validate_legend_size(legend_size)
  config$legend_size <- legend_size
  # Internal-node figures (ancestral reconstruction only)
  config$show_nodes <- isTRUE(show_nodes)
  config$node_shape <- .emtree_node_pch(node_shape)
  .emtree_validate_node_size(node_size)
  config$node_size  <- node_size
  # NULL keeps what the config already carries (e.g. set by the interface)
  if (!is.null(missing_colors))
    config$missing_colors <- .normalize_missing_colors(missing_colors, config$characters)

  # Branch width (parameter overrides menu default of 2)
  if (!is.numeric(branch_width) || length(branch_width) != 1L || branch_width <= 0)
    stop("`branch_width` must be a positive number.")
  config$branch_width <- branch_width
  offset_factor <- switch(config$tree_type %||% "phylogram",
                          "phylogram" = 0.012, "cladogram" = 0.012, "fan" = 0.003, 0.012)
  config$offset_range <- max(0.05, branch_width * offset_factor)

  # Branch lengths
  # use_edge_length = NULL  -> respect menu choice stored in config
  # use_edge_length = TRUE  -> always use lengths if present
  # use_edge_length = FALSE -> always strip lengths (uniform branches)
  if (!is.null(use_edge_length)) {
    config$use_edge_length <- isTRUE(use_edge_length)
  }
  working_tree <- phylogeny
  if (isFALSE(config$use_edge_length)) {
    working_tree$edge.length <- NULL
  }

  # Ladderize
  # ladderize = TRUE    -> ape::ladderize(right = FALSE) [larger clade bottom]
  # ladderize = "right" -> ape::ladderize(right = TRUE)  [larger clade top]
  # ladderize = FALSE   -> no reordering
  if (identical(ladderize, TRUE)) {
    working_tree <- ladderize(working_tree, right = FALSE)
  } else if (identical(ladderize, "right")) {
    working_tree <- ladderize(working_tree, right = TRUE)
  }
  config$ladderize <- ladderize   # propagate to renderers for export consistency

  # Terminal-branch stretch (simple mapping and every ancestral mode): applied once
  # here, so the renderers and the label offset below see the stretched tree
  working_tree <- .emtree_stretch_terminals(working_tree, terminal_stretch,
                                            aligned = identical(config$tree_type, "cladogram"))

  # Calculate tree geometric depth to assign a proportional 2.5% offset
  phy_tmp <- working_tree
  if (is.null(phy_tmp$edge.length)) {
    phy_tmp$edge.length <- rep(1, nrow(phy_tmp$edge))
  }
  max_depth <- max(node.depth.edgelength(phy_tmp))
  config$label_offset <- max_depth * 0.025 * label_offset

  # Dispatch to the graphics controller (core_render.R); plot_ancestral_reconstruction()
  # handles multi_function (1 = branch overlay, 2 = reconstruction + tip figures).
  if (config$mapping_type == 1) {
    plot_simple_mapping(working_tree, config)
  } else {
    plot_ancestral_reconstruction(working_tree, config)
  }

  invisible(config)
}


# Main entry point

#' Map discrete characters on a phylogeny (interactive console workflow)
#'
#' Supports argument polymorphism: if `phylogeny` and `character_data`
#' are strings (file paths on disk), the data are loaded automatically
#' through `load_data()` before configuring the mapping.
#'
#' @param phylogeny          phylo object -- OR -- string path to the tree file.
#' @param character_data     Data.frame with a "Species" column -- OR -- string path
#'                           to the character matrix (CSV, TNT \code{xread} or
#'                           NEXUS; the format is detected automatically).
#' @param branch_width       Branch width in points (default \code{2}).
#'                           Reference values: thin \eqn{\approx} 1, normal = 2,
#'                           thick \eqn{\approx} 4, very thick \eqn{\approx} 8.
#' @param use_edge_length    Logical. When \code{TRUE} (default) and the tree
#'                           carries branch lengths, they are used for proportional
#'                           rendering (phylogram / fan). When \code{FALSE} all
#'                           branches are drawn with uniform length (cladogram
#'                           style), regardless of whether \code{edge.length} is
#'                           when \code{NULL} the menu asks the user, but only if the tree has
#'                           branch lengths and the topology supports them.
#' @param ladderize          Controls whether the tree is ladderized before
#'                           plotting. \code{TRUE} (default) sorts clades so the
#'                           larger subclade is always at the bottom
#'                           (\code{ape::ladderize(tree, right = FALSE)}).
#'                           \code{FALSE} leaves the tree in the original tip
#'                           order. \code{"right"} ladderizes in the opposite
#'                           direction (larger subclade at the top).
#' @param label_offset       Multiplier of the automatic distance between the tips
#'                           and their labels (default \code{1}; \code{2} doubles
#'                           it, \code{0} puts the labels against the tips). In a
#'                           fan it scales the gap before the labels.
#' @param sep                CSV field separator (default ",").
#'                           Only used when file paths are passed.
#' @param species_col        Species column in the CSV: integer index or column
#'                           name (default 1).
#'                           Only used when file paths are passed.
#' @param normalize_spaces   If TRUE converts spaces to "_" in species names in
#'                           the CSV (useful when the tree uses "_" and the CSV
#'                           uses spaces). Default FALSE.
#'                           Only used when file paths are passed.
#' @param tree_format        Tree file format: "auto" (default), "newick" or "nexus".
#'                           Only used when file paths are passed.
#' @param strict             If TRUE raises an error on tree/CSV discrepancies;
#'                           if FALSE (default) only warns.
#'                           Only used when file paths are passed.
#' @param use_palettes       Logical. If \code{TRUE}, color prompts are skipped and
#'                           built-in palettes are assigned automatically.
#' @param palette            Optional character vector of colors (e.g.
#'                           \code{c("red", "blue", "green")}) or a single string
#'                           naming a predefined palette (\code{"wc"} for Winclada
#'                           or \code{"MM1"} for MultiMapR). When provided, color
#'                           prompts are skipped and an error is raised if the
#'                           palette has fewer colors than selected states.
#' @param ambiguity_color    Color for ambiguous/missing branches in Fitch
#'                           reconstructions. Defaults to magenta
#'                           (\code{"#FF00FF"}) when NULL.
#' @param terminal_stretch   Multiplier for the terminal (tip) branches, in simple
#'                           mapping and in every ancestral reconstruction mode,
#'                           so tip labels and colors get more visual space.
#'                           Without real edge lengths (the usual case for
#'                           character-mapping cladograms) internal branches
#'                           stay at length 1 and the topology is preserved;
#'                           with real lengths the terminal ones are multiplied,
#'                           so the tree stops being proportional. In a cladogram
#'                           the tips always stay aligned.
#'                           Default \code{1} (no change).
#' @param tip_end            Style of the free branch ends (any topology),
#'                           \code{"round"} (default), \code{"butt"} (flat) or
#'                           \code{"square"}. Only the tips are affected: at
#'                           internal nodes the branches always meet in a
#'                           closed joint.
#' @param branch_angle       Cladogram only (ancestral reconstruction modes).
#'                           Angle of every branch from the horizontal, in
#'                           degrees (10-80). The default \code{45} makes sibling
#'                           branches meet at right angles; 30-60 is the
#'                           recommended range, since smaller angles move the
#'                           color lanes' corners away from the nodes.
#'                           \code{NULL} stretches the tree to the full width of
#'                           the figure.
#' @param show_labels        Logical. Draw the species names at the tips
#'                           (default \code{TRUE}).
#' @param label_size         Multiplier of the automatic tip-label size
#'                           (default \code{1}; e.g. \code{1.5} draws them half
#'                           again as large).
#' @param label_color        Color of the tip labels (default \code{"black"}).
#' @param show_legend        Logical. Draw the legend of character states
#'                           (default \code{TRUE}). When \code{FALSE} no space
#'                           is reserved for it.
#' @param legend_layout      Arrangement of the per-character legend blocks:
#'                           \code{"vertical"} (default, stacked) or
#'                           \code{"horizontal"} (side by side). Symbols, state
#'                           names and titles are aligned in both.
#' @param legend_size        Multiplier of the automatic legend size (symbols,
#'                           state names and titles; default \code{1}). The space
#'                           reserved for the legend grows with it.
#' @param missing_colors     Colors for missing (\code{"?"}) and inapplicable
#'                           (\code{"-"}) tips in simple mapping and in the
#'                           ancestral reconstruction with the default
#'                           (depth-weighted majority) algorithm: a vector
#'                           named \code{"?"} and/or \code{"-"} applied to
#'                           every character, e.g.
#'                           \code{c("?" = "grey80", "-" = "black")}, or a list
#'                           named by character to give each one its own
#'                           colors. In simple mapping they color the tip
#'                           figures (or terminal branches); in the
#'                           reconstruction they also take part in the
#'                           branch coloring. In both they appear in the
#'                           legend. \code{NULL} (default) keeps them gray.
#'                           Fitch ignores it: there \code{"?"} and \code{"-"}
#'                           always take \code{ambiguity_color}.
#' @param show_nodes         Logical. Ancestral reconstruction only: draw a
#'                           figure on every internal node filled with the
#'                           color of its reconstructed state -- or, depending
#'                           on the algorithm, the ambiguity color (Fitch) or the
#'                           missing / inapplicable color (depth-weighted
#'                           majority). With several characters one figure per
#'                           character is drawn side by side. Default
#'                           \code{FALSE}. Applies to the plot and the export.
#' @param node_shape         Figure for the internal nodes: \code{"circle"}
#'                           (default), \code{"square"}, \code{"diamond"},
#'                           \code{"triangle"}, \code{"triangle_down"}, or a
#'                           \code{pch} between 21 and 25.
#' @param node_size          Multiplier of the automatic node-figure size
#'                           (default \code{1}).
#' @return Invisible NULL.
#' @examples
#' if (interactive()) {
#'   tree <- system.file("extdata", "bats_tre.tre", package = "MultiMapR")
#'   chars <- system.file("extdata", "bats_matrix.csv", package = "MultiMapR")
#'   execute_phylogeny(tree, chars)
#' }
#' @export
execute_phylogeny <- function(phylogeny, character_data,
                              branch_width         = 2,
                              use_edge_length      = NULL,
                              ladderize            = TRUE,
                              label_offset         = 1,
                              sep                  = ",",
                              species_col          = 1,
                              normalize_spaces     = FALSE,
                              tree_format          = "auto",
                              strict               = FALSE,
                              use_palettes         = FALSE,
                              palette              = NULL,
                              ambiguity_color      = NULL,
                              terminal_stretch     = 1,
                              tip_end              = "round",
                              branch_angle         = 45,
                              show_labels          = TRUE,
                              label_size           = 1,
                              label_color          = "black",
                              show_legend          = TRUE,
                              legend_layout        = "vertical",
                              legend_size          = 1,
                              missing_colors       = NULL,
                              show_nodes           = FALSE,
                              node_shape           = "circle",
                              node_size            = 1) {
  tryCatch({

    # If file paths were passed, load the data first
    if (is.character(phylogeny) && is.character(character_data)) {
      cat("\n[MultiMapR] File paths detected. Loading data automatically...\n")
      loaded_data      <- load_data(tree_path        = phylogeny,
                                    csv_path         = character_data,
                                    sep              = sep,
                                    species_col      = species_col,
                                    normalize_spaces = normalize_spaces,
                                    tree_format      = tree_format,
                                    strict           = strict)
      phylogeny        <- loaded_data$tree
      character_data   <- loaded_data$characters
    }

    # Resolve named palette if the user passed a single string
    if (is.character(palette) && length(palette) == 1L &&
        exists("PRESET_PALETTES", mode = "list") &&
        palette %in% names(PRESET_PALETTES)) {
      palette <- PRESET_PALETTES[[palette]]
    }

    # Validate the user-supplied ambiguity color, if any (applies to missing
    # "?", inapplicable "-" and ambiguous nodes alike under Fitch).
    if (!is.null(ambiguity_color)) {
      if (!is.character(ambiguity_color) || length(ambiguity_color) != 1L ||
          !is_valid_color(ambiguity_color)) {
        stop("`ambiguity_color` must be a single valid R color name or hex code.")
      }
    }

    # Keep an untouched copy of the tree: each loop iteration re-derives its
    # working copy from here so that ladderizing / stripping edge lengths on
    # one pass never leaks into the next (e.g. after switching algorithms).
    original_phylogeny <- phylogeny

    config <- NULL  # NULL forces a full setup_mapping_config() run

    # Session loop: after each plot the user can restart the CLI, switch the ancestral
    # algorithm keeping the configuration, or exit.
    repeat {

      if (is.null(config)) {
        config <- setup_mapping_config(original_phylogeny, character_data, use_palettes,
                                       user_palette = palette,
                                       ambiguity_color = ambiguity_color)
        if (is.null(config)) return(invisible(NULL))
      }

      config <- .render_configured_mapping(original_phylogeny, config,
                                           branch_width     = branch_width,
                                           use_edge_length  = use_edge_length,
                                           ladderize        = ladderize,
                                           terminal_stretch = terminal_stretch,
                                           tip_end          = tip_end,
                                           branch_angle     = branch_angle,
                                           show_labels      = show_labels,
                                           label_size       = label_size,
                                           label_color      = label_color,
                                           label_offset     = label_offset,
                                           show_legend      = show_legend,
                                           legend_layout    = legend_layout,
                                           legend_size      = legend_size,
                                           missing_colors   = missing_colors,
                                           show_nodes       = show_nodes,
                                           node_shape       = node_shape,
                                           node_size        = node_size)

      # What next?
      next_action <- prompt_post_run_menu(allow_algorithm_change = (config$mapping_type == 2))

      if (next_action == "exit") {
        break
      } else if (next_action == "new") {
        config <- NULL   # forces a full setup_mapping_config() on next loop
      } else if (next_action == "algorithm") {
        algo_result <- prompt_ancestral_algorithm()
        if (is.null(algo_result)) break
        config$algorithm  <- algo_result$algorithm
        config$fitch_mode <- algo_result$fitch_mode
      }
    }

  }, error = function(e) {
    cat("Critical error during execution:", e$message, "\n")
    return(invisible(NULL))
  })
}
