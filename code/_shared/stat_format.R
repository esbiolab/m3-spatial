# =============================================================================
# stat_format.R - formatting of statistics in figures
#   source(file.path(Sys.getenv("M3_ROOT"), "code/_shared/stat_format.R"))
# P value: P >= 0.1 -> 2 decimals; 0.001 <= P < 0.1 -> 2 significant digits;
#   P < 0.001 -> d.d x 10^n
# estimates (Spearman rho): signed, 2 decimals, typographic minus (U+2212)
# test names: spelled out in full, en dash between surnames
# exponents: Unicode superscripts in fmt_p (console), plotmath in expr_p (base
#   graphics), ggtext markup in md_p (ggplot; see fonts_m3.R)
# =============================================================================
SYM_RHO   <- "\u03c1"        # Spearman correlation
SYM_MINUS <- "\u2212"        # typographic minus
SYM_TIMES <- "\u00d7"        # multiplication sign
SYM_DASH  <- "\u2013"        # en dash, for ranges and compound test names

# Test names, used as TEST[["jt"]]
TEST <- c(
  jt        = paste0("Jonckheere", SYM_DASH, "Terpstra"),
  mwu       = paste0("Mann", SYM_DASH, "Whitney"),
  wilcoxon  = "Wilcoxon signed-rank",
  kw        = paste0("Kruskal", SYM_DASH, "Wallis"),
  logrank   = "log-rank",
  spearman  = "Spearman",
  kendall   = "Kendall",
  fisher    = "Fisher exact",
  cox       = "Cox",
  lrt       = "likelihood-ratio"
)

## ---- helpers ---------------------------------------------------------------
# unicode superscript for an integer exponent
.sup <- function(n) {
  digits <- c("\u2070","\u00b9","\u00b2","\u00b3","\u2074",
              "\u2075","\u2076","\u2077","\u2078","\u2079")
  s <- as.character(abs(as.integer(n)))
  out <- paste0(digits[as.integer(strsplit(s, "")[[1]]) + 1], collapse = "")
  if (as.integer(n) < 0) paste0("\u207b", out) else out
}

# Mantissa and exponent of a positive double, rounded half-up
.sci_round <- function(q, digits) {
  s <- as.character(q)                                # shortest decimal
  ee <- 0L
  if (grepl("e", s, fixed = TRUE)) {
    sp <- strsplit(s, "e", fixed = TRUE)[[1]]
    s <- sp[1]; ee <- as.integer(sp[2])
  }
  ip   <- sub("\\..*$", "", s)
  fp   <- if (grepl(".", s, fixed = TRUE)) sub("^[^.]*\\.", "", s) else ""
  digs <- paste0(ip, fp)
  e    <- nchar(ip) - 1L + ee                         # exponent of first digit
  nz   <- regexpr("[1-9]", digs)                      # drop leading zeros
  digs <- substring(digs, nz)
  e    <- e - (nz - 1L)
  keep <- digits + 1L
  digs <- paste0(digs, strrep("0", max(0L, keep + 1L - nchar(digs))))
  head <- as.numeric(substr(digs, 1, keep))
  if (as.integer(substr(digs, keep + 1L, keep + 1L)) >= 5) head <- head + 1
  if (head >= 10^keep) { head <- head / 10; e <- e + 1L }
  list(mantissa = sprintf(paste0("%.", digits, "f"), head / 10^digits), exp = e)
}

#' Format a P value as a bare number, without the leading "P = ".
fmt_p <- function(p, digits_sci = 1) {
  vapply(p, function(q) {
    if (!is.finite(q))      return("NA")
    if (q >= 0.1)           return(sprintf("%.2f", q))
    if (q < 1e-300)         return(paste0("< 1 ", SYM_TIMES, " 10", .sup(-300)))
    r <- .sci_round(q, digits_sci)
    if (r$exp >= -3) {
      # Two significant digits
      return(sprintf(paste0("%.", digits_sci - r$exp, "f"),
                     as.numeric(r$mantissa) * 10^r$exp))
    }
    sprintf("%s %s 10%s", r$mantissa, SYM_TIMES, .sup(r$exp))
  }, character(1), USE.NAMES = FALSE)
}

#' A signed estimate with the typographic minus: "-0.31" -> "\u22120.31".
fmt_signed <- function(x, digits = 2) {
  s <- sprintf(paste0("%+.", digits, "f"), x)
  sub("^-", SYM_MINUS, sub("^\\+", "", s))
}

#' Sample-size annotation, e.g. "n = 1,234 cells".
lab_n <- function(n, unit = NULL)
  paste0("n = ", format(n, big.mark = ",", trim = TRUE),
         if (!is.null(unit)) paste0(" ", unit) else "")

## ---- italic variants, for text drawn on a ggplot panel ---------------------
# P and the Greek estimate symbols are set in italic. Renderers:
#   ggplot        md_p(), md_rho() - markdown, rendered by
#                 ggtext::element_markdown() or ggtext::geom_richtext()
#   base graphics expr_p()         - plotmath expression
#   console       fmt_p()          - no markup

#' "*P* = 1.4 x 10^-5" as markdown, for ggtext-rendered panel text.
md_p <- function(p, prefix = "P", sep = " = ") {
  if (!exists("md_unicode_scripts", mode = "function"))
    source(file.path(Sys.getenv("M3_ROOT"), "code/_shared/fonts_m3.R"))
  paste0("*", prefix, "*", sep, md_unicode_scripts(fmt_p(p)))
}

#' Markdown-italic Spearman rho.
md_rho   <- function(r, digits = 2) paste0("*", SYM_RHO,   "* = ", fmt_signed(r, digits))

#' Theme elements that render md_*() output in subtitle, axis titles and strips.
theme_stat_md <- function(...) {
  if (!requireNamespace("ggtext", quietly = TRUE))
    stop("theme_stat_md() needs the ggtext package", call. = FALSE)
  ggplot2::theme(
    plot.subtitle = ggtext::element_markdown(...),
    plot.title    = ggtext::element_markdown(...),
    axis.title.x  = ggtext::element_markdown(),
    axis.title.y  = ggtext::element_markdown(),
    strip.text    = ggtext::element_markdown()
  )
}

#' The same P value as a plotmath expression, for base-graphics panels.
#'
#' Uses the rounding of fmt_p().
#'
#' @param p a P value.
#' @param floor_at report "P < floor_at" below this value (double-precision
#'   limit of R test statistics).
expr_p <- function(p, floor_at = 2.2e-16) {
  if (!is.finite(p)) return(expression(italic(P) == NA))
  if (p < floor_at) {
    e <- floor(log10(floor_at)); m <- signif(floor_at / 10^e, 2)
    return(bquote(italic(P) < .(m) %*% 10^.(e)))
  }
  s <- fmt_p(p)
  if (!grepl(SYM_TIMES, s, fixed = TRUE)) return(bquote(italic(P) == .(s)))
  parts <- strsplit(s, paste0(" ", SYM_TIMES, " 10"), fixed = TRUE)[[1]]
  sup <- chartr("\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207b",
                "0123456789-", parts[2])
  bquote(italic(P) == .(parts[1]) %*% 10^.(as.integer(sup)))
}

invisible(TRUE)
