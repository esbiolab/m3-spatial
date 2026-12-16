# =============================================================================
# fonts_m3.R - typeface (Arial) and minimum glyph size for all figures
#   source(file.path(Sys.getenv("M3_ROOT"), "code/_shared/fonts_m3.R"))
# Text 6-12 pt at print size, drawn lines >= 0.5 pt; every glyph, including
# super- and subscripts, at least M3_MIN_PT.
#   ggplot     : theme_*(base_family = M3_FONT); geoms inherit the family
#   ggtext     : superscripts via md_sup()/md_sub()
#   base/grid  : par(family = M3_FONT) / gpar(fontfamily = M3_FONT)
#   PDF device : m3_cairo_pdf (sets family and the plotmath symbol font to Arial)
# =============================================================================
M3_FONT <- "Arial"
M3_MIN_PT <- 6
m3_cairo_pdf <- function(filename, width = 7, height = 7, ...)
  grDevices::cairo_pdf(filename, width = width, height = height, family = M3_FONT,
                       symbolfamily = grDevices::cairoSymbolFont(M3_FONT, usePUA = FALSE), ...)
# ggtext super/subscript that stays at >= M3_MIN_PT
md_sup <- function(x, pt = M3_MIN_PT) paste0("<sup><span style='font-size:", pt, "pt'>", x, "</span></sup>")
md_sub <- function(x, pt = M3_MIN_PT) paste0("<sub><span style='font-size:", pt, "pt'>", x, "</span></sub>")
# log2 / log10 axis words in markdown: md_log(2) -> "log<sub>2</sub>"
md_log <- function(base = 2, pt = M3_MIN_PT) paste0("log", md_sub(base, pt))
# Convert any Unicode super/subscript run in a string to markdown markup
md_unicode_scripts <- function(s, pt = M3_MIN_PT) {
  sup_from <- "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207b\u207a"
  sup_to <- "0123456789\u2212+"
  sub_from <- "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089"
  vapply(s, function(z) {
    z <- gsub("([\u2070\u00b9\u00b2\u00b3\u2074-\u2079\u207a\u207b]+)", "\001\\1\002", z, perl = TRUE)
    z <- gsub("([\u2080-\u2089]+)", "\003\\1\004", z, perl = TRUE)
    m <- gregexpr("\001[^\002]*\002", z)[[1]]
    if (m[1] > 0) for (k in rev(seq_along(m))) { seg <- substr(z, m[k] + 1, m[k] + attr(m, "match.length")[k] - 2)
      z <- paste0(substr(z, 1, m[k] - 1), md_sup(chartr(sup_from, sup_to, seg), pt), substr(z, m[k] + attr(m, "match.length")[k], nchar(z))) }
    m <- gregexpr("\003[^\004]*\004", z)[[1]]
    if (m[1] > 0) for (k in rev(seq_along(m))) { seg <- substr(z, m[k] + 1, m[k] + attr(m, "match.length")[k] - 2)
      z <- paste0(substr(z, 1, m[k] - 1), md_sub(chartr(sub_from, "0123456789", seg), pt), substr(z, m[k] + attr(m, "match.length")[k], nchar(z))) }
    z }, character(1), USE.NAMES = FALSE)
}
invisible(TRUE)
