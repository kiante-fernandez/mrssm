# Draws the hex sticker: man/figures/logo.svg and logo.png.
# Four simulated accumulators rise to a threshold; the first three to reach
# it are numbered in the order they finish, and the fourth is still racing.
# 518 x 600 units, pointy top (the size hexSticker writes). Colours are the
# Nature palette of ggsci, pal_npg("nrc"). Needs rsvg-convert and, for the
# same letters, the font Avenir Next; the text is saved as outlines.
# Run from the package root: Rscript data-raw/logo.R

blue <- "#3C5488"
finished <- c("#E64B35", "#00A087", blue)
racing <- "#B09C85"
threshold <- "#8491B4"

steps <- 64
simulate <- function(seed) {
  set.seed(seed)
  drift <- c(2.9, 1.9, 1.3, 0.5)
  lapply(drift, function(v) {
    x <- c(0, cumsum(v / steps + 0.5 * sqrt(1 / steps) * rnorm(steps)))
    hit <- which(x >= 1)[1]
    if (!is.na(hit)) {
      x <- x[seq_len(hit)]
      x[hit] <- 1
    }
    list(x = x, hit = (hit - 1) / steps)
  })
}
# seed 2425: the three finish well apart and the fourth stays clear of the name
p <- simulate(2425)

X <- function(t) 80 + 362 * t
Y <- function(evidence) 372 - 200 * evidence
points <- function(a) {
  paste(sprintf("%.1f,%.1f", X((seq_along(a$x) - 1) / steps), Y(a$x)),
        collapse = " ")
}
font <- paste0("font-family=\"Avenir Next, Helvetica Neue, Helvetica, Arial, ",
               "sans-serif\" font-weight=\"700\" text-anchor=\"middle\"")
line <- function(a, colour, width) {
  sprintf(paste0("<polyline points=\"%s\" fill=\"none\" stroke=\"%s\" ",
                 "stroke-width=\"%d\" stroke-linejoin=\"round\" ",
                 "stroke-linecap=\"round\"/>"), points(a), colour, width)
}
badge <- function(i) {
  c(sprintf(paste0("<circle cx=\"%.1f\" cy=\"172\" r=\"30\" fill=\"%s\" ",
                   "stroke=\"#FBFAF7\" stroke-width=\"6\"/>"),
            X(p[[i]]$hit), finished[i]),
    sprintf("<text x=\"%.1f\" y=\"187.5\" %s font-size=\"44\" fill=\"#FFFFFF\">%d</text>",
            X(p[[i]]$hit), font, i))
}
svg <- c(
  "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 518 600\" width=\"518\" height=\"600\">",
  sprintf(paste0("<polygon points=\"259,7 511,152.5 511,447.5 259,593 7,447.5 ",
                 "7,152.5\" fill=\"#FBFAF7\" stroke=\"%s\" stroke-width=\"13\" ",
                 "stroke-linejoin=\"round\"/>"), blue),
  sprintf(paste0("<line x1=\"62\" y1=\"172\" x2=\"456\" y2=\"172\" stroke=\"%s\" ",
                 "stroke-width=\"6\" stroke-dasharray=\"16 12\" ",
                 "stroke-linecap=\"round\"/>"), threshold),
  line(p[[4]], racing, 7),
  unlist(lapply(3:1, function(i) c(line(p[[i]], finished[i], 9), badge(i)))),
  sprintf("<text x=\"259\" y=\"462\" %s font-size=\"88\" fill=\"%s\">mrssm</text>",
          font, blue),
  "</svg>"
)
drawing <- tempfile(fileext = ".svg")
writeLines(svg, drawing)
system2("rsvg-convert", c("-f", "svg", drawing, "-o", "man/figures/logo.svg"))
# the size usethis::use_logo() writes; a README shows it 139 px tall
system2("rsvg-convert", c("-w", "240", "-h", "278", drawing, "-o",
                          "man/figures/logo.png"))
