# Helpers that render a ggplot and write everything needed to compare it with
# the Python output: PNG, SVG, the built layer data, panel parameters and the
# gtable geometry in inches.

suppressMessages({
  library(ggplot2)
  library(grid)
  library(gtable)
  library(jsonlite)
})

unit_inches <- function(u, horizontal = TRUE) {
  vapply(seq_along(u), function(i) {
    ui <- u[i]
    if (identical(unitType(ui), "null")) return(NA_real_)
    if (horizontal) convertWidth(ui, "in", valueOnly = TRUE) else convertHeight(ui, "in", valueOnly = TRUE)
  }, numeric(1))
}

null_values <- function(u) {
  vapply(seq_along(u), function(i) {
    ui <- u[i]
    if (identical(unitType(ui), "null")) as.numeric(ui) else NA_real_
  }, numeric(1))
}

gp_list <- function(gp) {
  if (is.null(gp)) return(NULL)
  out <- lapply(unclass(gp), function(v) if (is.numeric(v) || is.character(v)) head(v, 20) else NULL)
  out[!vapply(out, is.null, logical(1))]
}

describe_grob <- function(g, depth = 0) {
  out <- list(class = class(g)[1], name = g$name)
  if (inherits(g, "gtable")) {
    out$widths_in <- unit_inches(g$widths, TRUE)
    out$heights_in <- unit_inches(g$heights, FALSE)
    out$widths_null <- null_values(g$widths)
    out$heights_null <- null_values(g$heights)
    out$widths_unit <- as.character(g$widths)
    out$heights_unit <- as.character(g$heights)
    lay <- g$layout
    out$layout <- lapply(seq_len(nrow(lay)), function(i) as.list(lay[i, c("name", "t", "l", "b", "r", "z", "clip")]))
    if (depth < 6) out$grobs <- lapply(g$grobs, describe_grob, depth = depth + 1)
  } else if (inherits(g, "gTree")) {
    if (!is.null(g$widths)) out$widths_in <- tryCatch(unit_inches(g$widths, TRUE), error = function(e) NULL)
    if (!is.null(g$heights)) out$heights_in <- tryCatch(unit_inches(g$heights, FALSE), error = function(e) NULL)
    if (depth < 6) out$children <- lapply(g$children, describe_grob, depth = depth + 1)
  }
  if (inherits(g, "text")) {
    out$label <- as.character(g$label)
    out$x <- as.character(g$x)
    out$y <- as.character(g$y)
    out$hjust <- g$hjust
    out$vjust <- g$vjust
    out$rot <- g$rot
  }
  if (!is.null(g$gp)) out$gp <- gp_list(g$gp)
  if (!is.null(g$vp) && inherits(g$vp, "viewport")) {
    out$vp <- list(x = as.character(g$vp$x), y = as.character(g$vp$y),
                   width = as.character(g$vp$width), height = as.character(g$vp$height),
                   just = g$vp$valid.just)
  }
  out
}

panel_info <- function(b) {
  lapply(b$layout$panel_params, function(pp) {
    ax <- function(v) {
      br <- v$breaks
      keep <- !is.na(br)
      list(range = v$continuous_range, breaks = br[keep], labels = as.character(v$get_labels())[keep],
           discrete = v$is_discrete())
    }
    list(x = ax(pp$x), y = ax(pp$y))
  })
}

dump_plot <- function(p, name, out_dir, width = 7, height = 5, res = 100) {
  # Set SEURATPLOT_ONLY to a regular expression to redo only the plots whose name matches it.
  only <- Sys.getenv("SEURATPLOT_ONLY", "")
  if (nzchar(only) && !grepl(only, name)) return(invisible(NULL))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  base <- file.path(out_dir, name)

  force(p)
  # ggplot2 4.0 draws the seed of jittered points from R's random stream each
  # time a plot is built. Putting the stream back before every build makes all
  # the files below show what the first print of the plot shows.
  rng_state <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  rewind <- function() {
    if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = globalenv())
  }

  ragg::agg_png(paste0(base, ".png"), width = width, height = height, units = "in", res = res)
  print(p)
  dev.off()

  rewind()
  svglite::svglite(paste0(base, ".svg"), width = width, height = height)
  print(p)
  dev.off()

  # R's own PDF device, written uncompressed so text positions can be read back.
  rewind()
  grDevices::pdf(paste0(base, ".pdf"), width = width, height = height, compress = FALSE)
  print(p)
  dev.off()

  # Geometry has to be measured with a device open so font metrics resolve.
  ragg::agg_png(tempfile(fileext = ".png"), width = width, height = height, units = "in", res = res)
  info <- list(name = name, width = width, height = height, res = res)
  info$patchwork <- inherits(p, "patchwork")
  info$n_patches <- if (inherits(p, "patchwork")) length(p$patches$plots) + 1 else 1
  if (info$n_patches == 1) {
    rewind()
    b <- ggplot_build(p)
    g <- ggplot_gtable(b)
    info$panels <- panel_info(b)
    labs <- b$plot$labels
    info$labels <- lapply(labs, function(v) if (is.null(v)) NULL else as.character(v))
    for (i in seq_along(b$data)) {
      d <- b$data[[i]]
      keep <- vapply(d, function(col) is.atomic(col), logical(1))
      write.csv(d[, keep, drop = FALSE], sprintf("%s_layer%d.csv", base, i), row.names = FALSE)
    }
    info$layers <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
    # Legends are ordered by a hash, so record it with the exact scale limits.
    gd <- b$plot$guides
    if (!is.null(gd$params)) {
      info$guides <- lapply(seq_along(gd$params), function(i) {
        pr <- gd$params[[i]]
        list(class = class(gd$guides[[i]])[1], hash = pr$hash, title = as.character(pr$title),
             labels = as.character(pr$key$.label), aesthetic = as.character(pr$aesthetic),
             limits_hex = if (!is.null(pr$decor$value)) sprintf("%a", pr$decor$value[c(1, nrow(pr$decor))]) else NULL)
      })
    }
    info$rlang <- as.character(packageVersion("rlang"))
  }
  if (info$patchwork) {
    full <- patchwork::patchworkGrob(p)
    info$gtable_full <- describe_grob(full)
    if (info$n_patches > 1) g <- full
  }
  info$gtable <- describe_grob(g)
  dev.off()
  # The same geometry as R's PDF device measures it.
  grDevices::pdf(NULL, width = width, height = height)
  full_pdf <- if (info$patchwork) patchwork::patchworkGrob(p) else ggplot_gtable(ggplot_build(p))
  info$gtable_pdf <- describe_grob(full_pdf, depth = 5)
  dev.off()
  write_json(info, paste0(base, ".json"), auto_unbox = TRUE, digits = NA, null = "null", na = "null")
  invisible(NULL)
}
