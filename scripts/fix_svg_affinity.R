# Make svglite SVG files display correctly in Affinity.
#
# svglite stores default styles (fill: none, black stroke) in one stylesheet.
# Affinity appears to ignore it, so these functions copy the defaults onto
# each shape. Needs: ggplot2, svglite, xml2, purrr, stringr.

library(xml2)
library(purrr)
library(stringr)

#' Fix one SVG file written by svglite
#'
#' @param path SVG file to fix.
#' @param out  Output file. Defaults to overwriting `path`.
#' @param drop_clipping TRUE removes clipping groups for tidier layers. Data
#'   outside the axis limits (e.g. with coord_cartesian()) will then show.
fix_svg_affinity <- function(path, out = path, drop_clipping = FALSE) {
  svg <- read_xml(path)

  # XPath that ignores the SVG namespace
  find <- function(x) xml_find_all(svg, x)
  tag <- function(name) str_c("*[local-name()='", name, "']")

  sheet <- find(str_c("//", tag("style")))
  if (!any(str_detect(xml_text(sheet), fixed(".svglite")))) {
    message("No svglite stylesheet, left unchanged: ", path)
    if (out != path) file.copy(path, out, overwrite = TRUE)
    return(invisible(out))
  }

  # Write each property only once: Affinity appears to use the first value it
  # reads, so the shape's own value must replace the default, not follow it
  merge_style <- function(defaults, own) {
    parts <- str_split_1(str_c(defaults, ";", own), ";") |>
      str_trim() |>
      keep(\(x) str_detect(x, ":"))
    names(parts) <- str_trim(str_extract(parts, "^[^:]+"))
    parts <- parts[!duplicated(names(parts), fromLast = TRUE)]
    str_c(str_c(parts, collapse = "; "), ";")
  }

  add_style <- function(nodes, defaults) {
    walk(nodes, \(node) {
      own <- xml_attr(node, "style", default = "")
      xml_set_attr(node, "style", merge_style(defaults, own))
    })
  }

  shape_names <- c("line", "polyline", "polygon", "path", "rect", "circle")
  shapes <- str_c("self::", map_chr(shape_names, tag), collapse = " or ")

  # Skip clip rectangles (never drawn) and text glyphs (handled below)
  add_style(
    find(str_c("//*[(", shapes, ") and not(ancestor::", tag("clipPath"), ")",
               " and not(ancestor::*[@class='glyphgroup'])]")),
    str_c("fill: none; stroke: #000000; stroke-linecap: round; ",
          "stroke-linejoin: round; stroke-miterlimit: 10.00;")
  )
  add_style(find(str_c("//*[@class='glyphgroup']//", tag("path"))),
            "fill: inherit; stroke: none;")
  add_style(find(str_c("//", tag("text"))), "white-space: pre;")

  xml_remove(sheet)

  if (drop_clipping) {
    walk(find("//*[@clip-path]"), \(node) xml_set_attr(node, "clip-path", NULL))
    xml_remove(find(str_c("//", tag("clipPath"))))
  }

  # Remove empty groups, which show up as empty layers
  xml_remove(find(str_c("//", tag("g"), "[not(*)]")))

  write_xml(svg, out)
  invisible(out)
}

#' Use in place of ggsave() for SVG figures
#' `device` is accepted and ignored, so existing ggsave() calls still work.
ggsave_affinity <- function(filename, plot = ggplot2::last_plot(), ...,
                            device = NULL, drop_clipping = FALSE) {
  ggplot2::ggsave(filename, plot = plot, device = svglite::svglite, ...)
  fix_svg_affinity(filename, drop_clipping = drop_clipping)
}

#' Fix every SVG in a folder. Copies go to a new folder; originals are kept.
fix_svg_folder <- function(folder, out_folder = file.path(folder, "affinity")) {
  dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)
  files <- list.files(folder, pattern = "\\.svg$", full.names = TRUE)
  walk(files, \(f) fix_svg_affinity(f, file.path(out_folder, basename(f))))
}
