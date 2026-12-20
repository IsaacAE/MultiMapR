# Ancestral state reconstruction by Sankoff (1975) two-pass parsimony with a 0/1
# cost matrix (equivalent to Fitch for unordered characters), providing ACCTRAN,
# DELTRAN and unambiguous optimizations. Entry point:
#   external_algorithm(tree, tip_colors, edge_colors, config) -> edge_colors
# Ambiguous / missing states (?, -, unresolved nodes) are always drawn in
# FITCH_AMBIG_COLOR, whatever palette the user chose.
#
# Reference: Sankoff, D. (1975). Minimal mutation trees of sequences.
# SIAM Journal on Applied Mathematics 28(1): 35-42.

FITCH_AMBIG_COLOR <- "#FF00FF"   # magenta

# DOWNPASS (tips -> root): Sankoff cost matrix S[node, state].
# Returns $sets = F (downpass-only MPR sets, used by ACCTRAN) alongside the
# raw cost matrix $S (needed by the uppass) and bookkeeping fields.
.fitch_downpass <- function(phylo, tip_states) {
  n_tips      <- Ntip(phylo)
  n_nodes     <- phylo$Nnode
  total_nodes <- n_tips + n_nodes

  # Single states only: a polymorphism ("0/1") is the set of its components
  alphabet <- sort(.single_states(tip_states))
  k <- length(alphabet)

  S <- matrix(Inf, nrow = total_nodes, ncol = k, dimnames = list(NULL, alphabet))

  for (i in seq_len(n_tips)) {
    st <- tip_states[i]
    if (is.na(st) || st == "?" || st == "-" || trimws(st) == "") {
      S[i, ] <- 0
    } else {
      poly <- .parse_polymorphism(st) %||% st
      S[i, ] <- 1
      S[i, alphabet %in% poly] <- 0
    }
  }

  internal_nodes <- (n_tips + 1):total_nodes
  count_desc <- function(nd) {
    if (nd <= n_tips) return(1L)
    children <- phylo$edge[phylo$edge[, 1] == nd, 2]
    sum(sapply(children, count_desc))
  }
  desc_counts   <- sapply(internal_nodes, count_desc)
  postorder_seq <- internal_nodes[order(desc_counts)]

  operations <- character(total_nodes)
  operations[seq_len(n_tips)] <- "terminal"

  for (nd in postorder_seq) {
    children <- phylo$edge[phylo$edge[, 1] == nd, 2]
    acc <- numeric(k)
    for (h in children) {
      m1      <- min(S[h, ])
      contrib <- ifelse(S[h, ] == m1, m1, m1 + 1)
      acc     <- acc + contrib
    }
    S[nd, ] <- acc
    operations[nd] <- if (sum(S[nd, ] == min(S[nd, ])) == 1) "inter" else "union"
  }

  F_sets <- vector("list", total_nodes)
  for (nd in seq_len(total_nodes)) F_sets[[nd]] <- alphabet[S[nd, ] == min(S[nd, ])]

  list(sets = F_sets, S = S, alphabet = alphabet, operations = operations,
       n_tips = n_tips, n_nodes = n_nodes)
}


# Uppass (root -> tips): G[node, state] is the minimal cost outside the node's
# subtree given node = state. Returns $sets = M, the true MPR set (states in at
# least one most-parsimonious reconstruction), used by DELTRAN and Unambiguous.
.fitch_uppass <- function(phylo, down_result) {
  S        <- down_result$S
  alphabet <- down_result$alphabet
  n_tips   <- down_result$n_tips
  total    <- n_tips + down_result$n_nodes
  root     <- n_tips + 1L
  k        <- length(alphabet)

  G <- matrix(0, nrow = total, ncol = k, dimnames = list(NULL, alphabet))

  preorder_int <- function(nd) {
    res      <- nd
    children <- phylo$edge[phylo$edge[, 1] == nd, 2]
    for (h in children) if (h > n_tips) res <- c(res, preorder_int(h))
    res
  }
  preorder_seq <- preorder_int(root)

  for (nd in preorder_seq[-1]) {
    parent   <- phylo$edge[phylo$edge[, 2] == nd, 1][1]
    siblings <- setdiff(phylo$edge[phylo$edge[, 1] == parent, 2], nd)

    h_vec <- G[parent, ]
    for (sib in siblings) {
      m1    <- min(S[sib, ])
      h_vec <- h_vec + ifelse(S[sib, ] == m1, m1, m1 + 1)
    }
    hmin    <- min(h_vec)
    G[nd, ] <- pmin(h_vec, hmin + 1)
  }

  full <- S + G
  M_sets <- vector("list", total)
  for (nd in seq_len(total)) M_sets[[nd]] <- alphabet[full[nd, ] == min(full[nd, ])]

  list(sets = M_sets, G = G)
}


# Optimization (ACCTRAN / DELTRAN / Unambiguous): one state per node, from s_down (F) and s_up (M).
.fitch_optimize <- function(phylo, down_result, up_result, tip_states, config = NULL) {
  s_down  <- down_result$sets
  s_up    <- up_result$sets
  n_tips  <- down_result$n_tips
  n_nodes <- down_result$n_nodes
  total   <- n_tips + n_nodes
  root    <- n_tips + 1L

  current_mode <- tolower(config$fitch_mode %||% "deltran")

  # DELTRAN needs ACCTRAN's per-node values as its fallback (see below), so
  # compute ACCTRAN first regardless of which mode was requested.
  acc_vals <- local({
    opt <- character(total)
    opt[seq_len(n_tips)] <- tip_states
    opt[root] <- sort(s_up[[root]])[1]

    preorder_int <- function(nd) {
      res      <- nd
      children <- phylo$edge[phylo$edge[, 1] == nd, 2]
      for (h in children) if (h > n_tips) res <- c(res, preorder_int(h))
      res
    }
    preorder_seq <- preorder_int(root)

    for (nd in preorder_seq[-1]) {
      parent    <- phylo$edge[phylo$edge[, 2] == nd, 1][1]
      st_parent <- opt[parent]
      c_nd_down <- s_down[[nd]]

      if (length(c_nd_down) == 1L) {
        opt[nd] <- c_nd_down[1]
      } else if (!is.na(st_parent) && st_parent %in% c_nd_down) {
        opt[nd] <- st_parent
      } else {
        opt[nd] <- sort(c_nd_down)[1]
      }
    }
    opt
  })

  calc_mode <- function(m) {
    if (m == "acctran") return(acc_vals)

    opt <- character(total)
    opt[seq_len(n_tips)] <- tip_states
    opt[root] <- sort(s_up[[root]])[1]

    preorder_int <- function(nd) {
      res      <- nd
      children <- phylo$edge[phylo$edge[, 1] == nd, 2]
      for (h in children) if (h > n_tips) res <- c(res, preorder_int(h))
      res
    }
    preorder_seq <- preorder_int(root)

    for (nd in preorder_seq[-1]) {
      parent    <- phylo$edge[phylo$edge[, 2] == nd, 1][1]
      st_parent <- opt[parent]
      c_nd_up   <- s_up[[nd]]

      if (length(c_nd_up) == 1L) {
        opt[nd] <- c_nd_up[1]
      } else if (!is.na(st_parent) && st_parent %in% c_nd_up) {
        # DELTRAN can delay the change: adopt the parent's state.
        opt[nd] <- st_parent
      } else {
        # Delaying isn't possible here (the state can't have persisted this
        # far down without an extra step) -- fall back to this node's own
        # ACCTRAN value, which is guaranteed to be a valid MPR member here.
        opt[nd] <- acc_vals[nd]
      }
    }
    opt
  }

  if (current_mode %in% c("acctran", "deltran")) {
    return(calc_mode(current_mode))
  }

  # UNAMBIGUOUS: a node is unambiguous iff its MPR set (s_up) has exactly one member.
  # It must not be defined as ACCTRAN == DELTRAN: DELTRAN falls back to ACCTRAN's value
  # when it cannot inherit the parent's state, so the two can coincide on nodes whose
  # MPR set still has 2+ members.
  opt_unamb <- character(total)
  opt_unamb[seq_len(n_tips)] <- tip_states
  for (nd in (n_tips + 1L):total) {
    opt_unamb[nd] <- if (length(s_up[[nd]]) == 1L) s_up[[nd]][1] else NA_character_
  }
  attr(opt_unamb, "sets") <- s_up      # MPR sets, to draw the unresolved nodes
  opt_unamb
}


# Public entry point
external_algorithm <- function(tree, tip_colors, edge_colors, config = NULL) {
  n_tips <- Ntip(tree)
  tip_states <- names(tip_colors)

  if (!is.null(tip_states)) {
    tip_states[tip_states == "-"] <- "?"
    names(tip_colors) <- tip_states
    palette <- setNames(as.character(tip_colors), tip_states)
    palette <- palette[!duplicated(names(palette))]
    palette <- palette[names(palette) != "?"]
    # A state that only occurs inside polymorphisms ("0/1") still needs its color:
    # take it from the split color of the polymorphic tips.
    for (nm in names(palette)) {
      comp <- .parse_polymorphism(nm)
      if (length(comp) < 2L) next
      parts <- if (.is_split_color(palette[[nm]])) .split_color_parts(palette[[nm]])
               else rep(palette[[nm]], length(comp))
      if (length(parts) != length(comp)) next
      new <- !comp %in% names(palette)
      palette <- c(palette, stats::setNames(parts[new], comp[new]))
    }
    ambiguity_color <- config$ambiguity_color %||% FITCH_AMBIG_COLOR
  } else {
    unique_colors   <- unique(tip_colors[tip_colors != "gray70"])
    state_labels    <- as.character(seq_len(length(unique_colors)) - 1L)
    palette         <- setNames(unique_colors, state_labels)
    color_to_state  <- setNames(state_labels, unique_colors)
    tip_states      <- vapply(tip_colors, function(col) {
      if (col == "gray70" || is.na(col)) "?"
      else color_to_state[col]
    }, character(1))
    names(tip_states) <- NULL
    ambiguity_color   <- config$ambiguity_color %||% FITCH_AMBIG_COLOR
  }

  down_result <- .fitch_downpass(tree, tip_states)
  up_result   <- .fitch_uppass(tree, down_result)
  states      <- .fitch_optimize(tree, down_result, up_result, tip_states, config = config)

  for (i in seq_len(nrow(tree$edge))) {
    child       <- tree$edge[i, 2]
    child_state <- states[child]
    if (!is.na(child_state) && child_state %in% names(palette)) {
      edge_colors[i] <- palette[child_state]
    } else {
      edge_colors[i] <- ambiguity_color
    }
  }

  # Nodes left unresolved (Unambiguous mode): their figure is divided into the
  # colors of the states in their MPR set
  sets <- attr(states, "sets")
  if (!is.null(sets)) {
    node_fill <- rep(NA_character_, length(states))
    for (nd in (n_tips + 1L):length(states)) {
      if (!is.na(states[nd]) || length(sets[[nd]]) < 2L) next
      cols <- vapply(sort(sets[[nd]]), function(s)
        if (s %in% names(palette)) palette[[s]] else "gray70", character(1))
      node_fill[nd] <- .join_split_color(cols)
    }
    attr(edge_colors, "node_fill") <- node_fill
  }

  # Root's own state has no incoming edge to live in; expose it as an
  # attribute so the rendering functions can paint the root's vertical
  # connector with the root's own state instead of borrowing a child's color.
  root       <- n_tips + 1L
  root_state <- states[root]
  attr(edge_colors, "root_color") <- if (!is.na(root_state) && root_state %in% names(palette)) {
    unname(palette[root_state])
  } else {
    ambiguity_color
  }

  edge_colors
}
