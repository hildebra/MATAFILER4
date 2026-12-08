# Plot an MGS phylogeny and automatically annotate phylum-level clades.
#
# Three pages: (1) branches coloured by phylum, with MGS IDs; (2) phylum clades shaded,
# with species names; (3) an overview with the phylum names around the tree.
# The page grows with the number of tips and every font follows the space it gets,
# so the tree fills the page however many MGS there are. A few very long branches
# (e.g. a lone archaeal MGS) would squeeze all other MGS into the centre: they are
# drawn shortened and dashed, which the page caption reports.

suppressPackageStartupMessages({
  library("ape")
  library("ggplot2")
  library("ggtree")
  library("phytools")
})

stop_with_usage <- function() {
  stop(
    "Usage: MGSTree_visual.R <MGS.matL7.txt> <tree file> <output PDF>",
    call. = FALSE
  )
}

read_taxonomy <- function(path, tip_labels) {
  raw <- tryCatch(
    read.delim(
      path,
      header = TRUE,
      row.names = 1L,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) {
      stop(sprintf("Could not read metadata '%s': %s", path, conditionMessage(e)), call. = FALSE)
    }
  )

  taxonomy_names <- c(
    "superkingdom", "phylum", "class", "order",
    "family", "genus", "species", "MGS"
  )
  fields <- strsplit(rownames(raw), ";", fixed = TRUE)
  valid <- lengths(fields) == length(taxonomy_names)
  if (!all(valid)) {
    warning(sprintf(
      "Ignoring %d metadata row(s) that do not contain exactly eight semicolon-separated taxonomy fields.",
      sum(!valid)
    ), call. = FALSE)
    fields <- fields[valid]
  }
  if (!length(fields)) {
    stop("The metadata contains no valid eight-rank taxonomy rows.", call. = FALSE)
  }

  metadata <- as.data.frame(
    do.call(rbind, fields),
    stringsAsFactors = FALSE
  )
  names(metadata) <- taxonomy_names
  metadata[] <- lapply(metadata, trimws)

  metadata <- metadata[grepl("^MGS", metadata$MGS) & nzchar(metadata$phylum), , drop = FALSE]
  if (!nrow(metadata)) {
    stop("The metadata contains no MGS rows with a phylum assignment.", call. = FALSE)
  }

  duplicated_mgs <- duplicated(metadata$MGS)
  if (any(duplicated_mgs)) {
    warning(sprintf(
      "Ignoring %d duplicate MGS metadata row(s); the first assignment is used.",
      sum(duplicated_mgs)
    ), call. = FALSE)
    metadata <- metadata[!duplicated_mgs, , drop = FALSE]
  }

  metadata <- metadata[metadata$MGS %in% tip_labels, , drop = FALSE]
  if (!nrow(metadata)) {
    stop("None of the MGS identifiers in the metadata match a tree tip.", call. = FALSE)
  }

  missing_metadata <- setdiff(tip_labels, metadata$MGS)
  if (length(missing_metadata)) {
    warning(sprintf(
      "%d of %d tree tips have no matching MGS metadata and will remain unannotated.",
      length(missing_metadata), length(tip_labels)
    ), call. = FALSE)
  }

  metadata$species[metadata$species %in% c("", "?")] <- paste(
    metadata$genus[metadata$species %in% c("", "?")],
    "unclass"
  )
  # ggtree's `%<+%` joins metadata onto the tree by renaming the *first*
  # column of this data frame to "label" and matching it against the tree's
  # tip labels. The identifier column (MGS) must therefore come first; and
  # since that rename creates a "label" column itself, we must not also keep
  # a separately-named "label" column, or dplyr::rename() fails with
  # "Names must be unique" (duplicate "label" columns).
  metadata <- metadata[, c("MGS", setdiff(names(metadata), "MGS"))]
  metadata
}

# Returns list(tree, how): the rooted tree and a short description of the rooting.
root_tree <- function(tree, metadata) {
  # Group tip labels by superkingdom (e.g. Archaea vs Bacteria) so we can try
  # rooting the tree between whichever superkingdoms are actually present,
  # rather than assuming a single fixed outgroup taxon.
  by_superkingdom <- split(metadata$MGS, metadata$superkingdom)
  by_superkingdom <- lapply(by_superkingdom, intersect, tree$tip.label)
  by_superkingdom <- by_superkingdom[lengths(by_superkingdom) > 0L]

  if (length(by_superkingdom) >= 2L) {
    message(sprintf(
      "Detected %d superkingdom(s) among the tips: %s.",
      length(by_superkingdom), paste(names(by_superkingdom), collapse = ", ")
    ))

    # Try the smallest superkingdom group as the outgroup first (most likely
    # to be genuinely monophyletic and gives the best-supported root
    # placement between the represented superkingdoms); if it isn't
    # monophyletic or rooting otherwise fails, fall through to the next
    # smallest superkingdom.
    ordered <- by_superkingdom[order(lengths(by_superkingdom))]
    for (name in names(ordered)) {
      outgroup <- ordered[[name]]
      if (length(outgroup) >= length(tree$tip.label)) {
        next
      }

      is_mono <- length(outgroup) == 1L || isTRUE(ape::is.monophyletic(tree, outgroup))
      if (!is_mono) {
        warning(sprintf(
          "%s tips are not monophyletic; trying another superkingdom split.",
          name
        ), call. = FALSE)
        next
      }

      rooted <- tryCatch(
        ape::root(tree, outgroup = outgroup, resolve.root = TRUE),
        error = function(e) {
          warning(sprintf(
            "Could not root between superkingdoms using %s as the outgroup (%s).",
            name, conditionMessage(e)
          ), call. = FALSE)
          NULL
        }
      )
      if (!is.null(rooted)) {
        message(sprintf(
          "Tree rooted between superkingdoms using %d %s tip(s) as the outgroup.",
          length(outgroup), name
        ))
        return(list(tree = rooted, how = sprintf("rooted on %s", name)))
      }
    }

    warning(
      "Could not root between the represented superkingdoms; using midpoint rooting instead.",
      call. = FALSE
    )
  }

  message("Tree rooted using midpoint rooting.")
  list(tree = phytools::midpoint.root(tree), how = "midpoint rooted")
}

# The phylum shared by all annotated descendant tips of every node (tips first, then
# internal nodes); NA where phyla mix or a tip has no annotation.
node_phylum <- function(tree, metadata) {
  tip_count <- length(tree$tip.label)
  node_count <- tip_count + tree$Nnode
  purity <- rep(NA_character_, node_count)
  purity[match(metadata$MGS, tree$tip.label)] <- metadata$phylum

  children <- split(tree$edge[, 2L], tree$edge[, 1L])
  parent <- rep(NA_integer_, node_count)
  parent[tree$edge[, 2L]] <- tree$edge[, 1L]
  remaining <- integer(node_count)
  parent_nodes <- as.integer(names(children))
  remaining[parent_nodes] <- lengths(children)

  # Process tips upward. An internal node is queued only after all of its
  # children have been evaluated, so this works for binary and multifurcating trees.
  queue <- integer(node_count)
  queue[seq_len(tip_count)] <- seq_len(tip_count)
  queue_length <- tip_count
  cursor <- 1L
  while (cursor <= queue_length) {
    node <- queue[[cursor]]
    cursor <- cursor + 1L
    ancestor <- parent[[node]]
    if (is.na(ancestor)) {
      next
    }

    remaining[[ancestor]] <- remaining[[ancestor]] - 1L
    if (remaining[[ancestor]] == 0L) {
      child_values <- purity[children[[as.character(ancestor)]]]
      if (all(!is.na(child_values)) && length(unique(child_values)) == 1L) {
        purity[[ancestor]] <- child_values[[1L]]
      }
      queue_length <- queue_length + 1L
      queue[[queue_length]] <- ancestor
    }
  }
  purity
}

# Return maximal subtrees whose annotated descendant tips all have the same
# phylum. This naturally splits paraphyletic/polyphyletic phyla and avoids the
# overlapping-MRCA loops that previously failed on ordinary tree topologies.
find_pure_clades <- function(tree, purity) {
  parent <- rep(NA_integer_, length(purity))
  parent[tree$edge[, 2L]] <- tree$edge[, 1L]
  pure_nodes <- which(!is.na(purity))
  maximal <- vapply(
    pure_nodes,
    function(node) {
      ancestor <- parent[[node]]
      is.na(ancestor) || is.na(purity[[ancestor]]) || purity[[ancestor]] != purity[[node]]
    },
    logical(1L)
  )

  data.frame(
    clade = unname(purity[pure_nodes[maximal]]),
    node = pure_nodes[maximal],
    stringsAsFactors = FALSE
  )
}

# Shortens the few branches that reach far beyond the other tips, so that the tips
# reach at most `factor` times the 95% quantile of tip depths. Each round takes the
# deepest tip and shortens the longest branch on its path. Returns list(tree, nodes):
# the tree to draw, and the child nodes of the shortened branches.
shorten_long_branches <- function(tree, factor = 1.3) {
  tip_count <- length(tree$tip.label)
  limit <- factor * stats::quantile(ape::node.depth.edgelength(tree)[seq_len(tip_count)], 0.95)
  root <- setdiff(tree$edge[, 1L], tree$edge[, 2L])[[1L]]
  shortened <- logical(nrow(tree$edge))
  for (round in seq_len(3L * nrow(tree$edge))) {
    depth <- ape::node.depth.edgelength(tree)[seq_len(tip_count)]
    tip <- which.max(depth)
    excess <- depth[[tip]] - limit
    if (!is.finite(excess) || excess <= 1e-9 * limit) {
      break
    }
    path <- ape::nodepath(tree, root, tip)
    edges <- match(path[-1L], tree$edge[, 2L])
    edge <- edges[[which.max(tree$edge.length[edges])]]
    tree$edge.length[[edge]] <- tree$edge.length[[edge]] - min(excess, 0.9 * tree$edge.length[[edge]])
    shortened[[edge]] <- TRUE
  }
  list(tree = tree, nodes = tree$edge[shortened, 2L])
}

# Width in inches of each label at 10 pt (the pdf device's Helvetica metrics).
text_width10 <- function(labels) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  vapply(labels, function(label) {
    grid::convertWidth(
      grid::grobWidth(grid::textGrob(label, gp = grid::gpar(fontsize = 10))),
      "inches", valueOnly = TRUE
    )
  }, numeric(1L), USE.NAMES = FALSE)
}

# Height in pt of text that fills `fill` of the arc that `count` of `n` tips span on a
# circle of radius `r` inches.
arc_pt <- function(r, count, n, fill = 0.85) {
  fill * 2 * pi * r * 72 * count / n
}

# ggtree's circular layout (coord_polar) draws its radius over 0.4 of the panel side,
# so a tree of radius r inches in a panel of side `side` needs this x-axis maximum.
# Labels must start inside that radius (data outside the limits is dropped) and may
# run on into the rest of the panel; label_radius() leaves them a little slack.
x_max_for <- function(tree_x, r, side) {
  tree_x * 0.4 * side / r
}
label_radius <- function(side) {
  0.4 * side - 0.03
}

# Tree radius and font size for labels written outward from a ring `gap` inches beyond
# the tips. The font fills the arc each tip gets; the radius leaves room for the
# longest label inside the panel (radius side/2 minus `margin`).
fit_tip_labels <- function(side, n, width10, gap = 0.06, margin = 0.12,
                           min_pt = 1, max_pt = 8) {
  panel_r <- side / 2 - margin
  per_inch <- arc_pt(1, 1, n)
  inch_per_pt <- max(width10) / 10
  r <- min(label_radius(side) - gap, (panel_r - gap) / (1 + inch_per_pt * per_inch))
  pt <- min(max(per_inch * r, min_pt), max_pt)
  r <- min(label_radius(side) - gap, panel_r - gap - inch_per_pt * pt)
  list(r = r, pt = pt, gap = gap)
}

# Tree radius and a font size per label on a ring `gap` inches beyond the tips, for
# labels centred at tip positions `centres` (of n). Each label is at most as tall as
# the arc to its nearest neighbouring label, so neighbours never overlap; `fits` is
# FALSE for a label that would need less than `min_pt` for that.
fit_ring_labels <- function(side, n, centres, width10, gap = 0.12, margin = 0.12,
                            min_pt = 3, max_pt = 11) {
  panel_r <- side / 2 - margin
  room <- rep(n, length(centres))
  if (length(centres) > 1L) {
    sorted <- order(centres)
    step <- diff(c(centres[sorted], centres[sorted][[1L]] + n))
    room[sorted] <- pmin(step, c(step[[length(step)]], step[-length(step)]))
  }
  r <- label_radius(side) - gap
  for (iteration in 1:3) {
    pt <- pmin(pmax(arc_pt(r + gap, room, n), min_pt), max_pt)
    r <- min(label_radius(side) - gap, panel_r - gap - max(width10 / 10 * pt))
  }
  list(r = r, pt = pt, gap = gap, fits = arc_pt(r + gap, room, n) >= min_pt)
}

# Text angle and justification that keep labels at `angle` (ggtree's circular angle,
# degrees) readable: the left half is turned by 180 degrees and right-aligned.
readable_angle <- function(angle) {
  flip <- angle > 90 & angle < 270
  list(angle = ifelse(flip, angle + 180, angle), hjust = ifelse(flip, 1, 0))
}

# A circular ggtree of the drawn tree with the columns every page uses.
base_plot <- function(tree, metadata, purity, shortened_nodes, linewidth, mapping) {
  plot <- ggtree(tree, mapping = mapping, layout = "circular", linewidth = linewidth) %<+% metadata
  plot$data$branch_phylum <- purity[plot$data$node]
  plot$data$shortened <- plot$data$node %in% shortened_nodes
  plot
}

page_theme <- function(legend_text_pt) {
  theme(
    legend.position = "right",
    legend.title = element_text(size = legend_text_pt + 1),
    legend.text = element_text(size = legend_text_pt),
    legend.key.size = grid::unit(legend_text_pt * 1.6, "pt"),
    legend.key = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(4, "pt"),
    plot.title = element_text(size = 11),
    plot.caption = element_text(size = 8, colour = "grey30"),
    plot.margin = margin(6, 6, 6, 6)
  )
}

main <- function(args) {
  if (length(args) < 3L) {
    stop_with_usage()
  }

  in_meta <- args[[1L]]
  in_tree <- args[[2L]]
  out_pdf <- args[[3L]]
  if (!file.exists(in_meta)) {
    stop(sprintf("Metadata file does not exist: %s", in_meta), call. = FALSE)
  }
  if (!file.exists(in_tree)) {
    stop(sprintf("Tree file does not exist: %s", in_tree), call. = FALSE)
  }

  tree <- tryCatch(
    ape::read.tree(in_tree),
    error = function(e) stop(sprintf("Could not read tree '%s': %s", in_tree, conditionMessage(e)), call. = FALSE)
  )
  if (inherits(tree, "multiPhylo")) {
    stop("The input must contain exactly one tree.", call. = FALSE)
  }
  if (is.null(tree) || !inherits(tree, "phylo") || length(tree$tip.label) < 2L) {
    stop("The input does not contain a valid tree with at least two tips.", call. = FALSE)
  }
  if (anyDuplicated(tree$tip.label)) {
    stop("Tree tip labels must be unique.", call. = FALSE)
  }

  metadata <- read_taxonomy(in_meta, tree$tip.label)
  rooted <- root_tree(tree, metadata)
  drawn <- shorten_long_branches(rooted$tree)
  tree <- drawn$tree
  purity <- node_phylum(tree, metadata)
  clades <- find_pure_clades(tree, purity)
  if (!nrow(clades)) {
    stop("No annotated clades could be identified in the tree.", call. = FALSE)
  }

  n <- length(tree$tip.label)
  phyla <- sort(unique(metadata$phylum))
  palette <- stats::setNames(grDevices::hcl.colors(length(phyla), "Dark 3"), phyla)
  caption <- sprintf("%d MGS, %s", n, rooted$how)
  if (length(drawn$nodes)) {
    caption <- sprintf("%s; %d very long branch%s drawn shortened (dashed)", caption,
                       length(drawn$nodes), if (length(drawn$nodes) == 1L) "" else "es")
  }

  # page: a square panel that grows with the tips, plus the legend on the right
  side <- min(max(0.62 * sqrt(n), 8), 40)
  legend_pt <- 8
  legend_rows <- max(1L, floor((side - 1) / (legend_pt * 1.9 / 72)))
  legend_columns <- ceiling(length(phyla) / legend_rows)
  legend_width <- legend_columns * (max(text_width10(phyla)) * legend_pt / 10 + 0.45) + 0.3
  page_width <- side + legend_width
  page_height <- side + 0.65
  linewidth <- min(0.5, max(0.12, 0.35 * sqrt(300 / n)))
  linetypes <- scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none")

  # pages 1 and 2: labels at every tip, aligned on one ring
  species <- ifelse(is.na(metadata$species), metadata$MGS, metadata$species)
  tip_species <- species[match(tree$tip.label, metadata$MGS)]
  tip_species[is.na(tip_species)] <- tree$tip.label[is.na(tip_species)]
  tip_species <- ifelse(nchar(tip_species) > 45, paste0(substr(tip_species, 1, 44), "~"), tip_species)

  tip_page <- function(labels, plot, title) {
    fit <- fit_tip_labels(side, n, text_width10(labels))
    tree_x <- max(plot$data$x)
    tips <- as.data.frame(plot$data[plot$data$isTip, c("x", "y", "angle", "label")])
    tips$text <- labels[match(tips$label, tree$tip.label)]
    turned <- readable_angle(tips$angle)
    tips$text_angle <- turned$angle
    tips$hjust <- turned$hjust
    tips$text_x <- tree_x * (fit$r + fit$gap) / fit$r
    tips$guide_end <- tree_x * (fit$r + 0.5 * fit$gap) / fit$r
    plot +
      # light dotted guides from each tip to its label on the ring
      geom_segment(data = tips, mapping = aes(x = x, xend = guide_end, y = y, yend = y),
                   colour = "grey82", linewidth = 0.1, linetype = "dotted", inherit.aes = FALSE) +
      geom_text(data = tips, mapping = aes(x = text_x, y = y, label = text, angle = text_angle,
                                           hjust = hjust),
                size = fit$pt / ggplot2::.pt, vjust = 0.5, inherit.aes = FALSE) +
      scale_x_continuous(limits = c(0, x_max_for(tree_x, fit$r, side)), expand = c(0, 0)) +
      linetypes +
      labs(title = title, caption = caption) +
      page_theme(legend_pt)
  }

  plot1 <- tip_page(
    tree$tip.label,
    base_plot(tree, metadata, purity, drawn$nodes, linewidth,
              aes(colour = branch_phylum, linetype = shortened)) +
      scale_colour_manual(values = palette, breaks = phyla, na.value = "grey45", name = "Phylum",
                          guide = guide_legend(ncol = legend_columns,
                                               override.aes = list(linewidth = 1.5))),
    "Phylogeny of the MGS: branches coloured by phylum"
  )

  plot2 <- tip_page(
    tip_species,
    base_plot(tree, metadata, purity, drawn$nodes, linewidth, aes(linetype = shortened)) +
      geom_highlight(data = clades, mapping = aes(node = node, fill = clade),
                     align = "right", alpha = 0.3, show.legend = TRUE) +
      scale_fill_manual(values = palette, breaks = phyla, name = "Phylum",
                        guide = guide_legend(ncol = legend_columns)),
    "Phylogeny of the MGS: phylum clades and species"
  )

  # page 3: phylum names around the tree. Every phylum is named at its largest clade,
  # other clades of it when they hold at least 2% of the MGS.
  plot3 <- base_plot(tree, metadata, purity, drawn$nodes, linewidth, aes(linetype = shortened))
  tips <- plot3$data[plot3$data$isTip, c("node", "y", "angle")]
  clade_tips <- lapply(clades$node, function(node) {
    if (node <= n) node else intersect(phytools::getDescendants(tree, node), tips$node)
  })
  clades$tips <- lengths(clade_tips)
  clades$y <- vapply(clade_tips, function(below) mean(tips$y[tips$node %in% below]), numeric(1L))
  clades$angle <- vapply(clade_tips, function(below) mean(tips$angle[tips$node %in% below]), numeric(1L))
  # neighbouring clades get alternating shades
  clades$shade <- ""
  clades$shade[order(clades$y)] <- rep_len(c("grey88", "grey78"), nrow(clades))
  largest <- clades$tips == stats::ave(clades$tips, clades$clade, FUN = max)
  named <- clades[largest | clades$tips >= 0.02 * n, , drop = FALSE]
  named$width10 <- text_width10(named$clade)
  # where small clades crowd, the smallest go unnamed until the rest fit
  repeat {
    ring <- fit_ring_labels(side, n, named$y, named$width10)
    if (all(ring$fits)) {
      break
    }
    crowded <- which(!ring$fits)
    named <- named[-crowded[[which.min(named$tips[crowded])]], , drop = FALSE]
  }
  tree_x <- max(plot3$data$x)
  turned <- readable_angle(named$angle)
  named$text_angle <- turned$angle
  named$hjust <- turned$hjust
  named$x <- tree_x * (ring$r + ring$gap) / ring$r
  named$size <- ring$pt / ggplot2::.pt
  plot3 <- plot3 +
    geom_highlight(data = clades, mapping = aes(node = node, fill = I(shade)),
                   align = "right", alpha = 1, extend = 0.6 * ring$gap * tree_x / ring$r) +
    geom_tree(aes(linetype = shortened), linewidth = linewidth) +
    geom_text(data = named, mapping = aes(x = x, y = y, label = clade, angle = text_angle,
                                          hjust = hjust, size = I(size)),
              vjust = 0.5, inherit.aes = FALSE) +
    scale_x_continuous(limits = c(0, x_max_for(tree_x, ring$r, side)), expand = c(0, 0)) +
    linetypes +
    labs(title = "Phylogeny of the MGS: phyla", caption = caption) +
    page_theme(legend_pt) +
    theme(legend.position = "none")

  output_dir <- dirname(out_pdf)
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
    stop(sprintf("Could not create output directory: %s", output_dir), call. = FALSE)
  }

  grDevices::pdf(out_pdf, width = page_width, height = page_height)
  device_number <- grDevices::dev.cur()
  on.exit({
    if (device_number %in% grDevices::dev.list()) {
      grDevices::dev.off(device_number)
    }
  }, add = TRUE)
  print(plot1)
  print(plot2)
  # page 3 has no legend: the square panel needs no extra width
  print(plot3)
  grDevices::dev.off(device_number)
  message(sprintf("Wrote phylogeny plots (%.1f x %.1f in) to %s", page_width, page_height, out_pdf))
}

main(commandArgs(trailingOnly = TRUE))
