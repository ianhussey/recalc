# This script draws man/figures/logo.png and the website's favicons; run from
# the package root. The name is drawn from a bitmap, so no font is needed.
#
# A pocket calculator in the manner of Braun: an off-white body on orange, round
# keys without labels, and one key picked out in the colour of the background.
# That key sits where "=" usually is: recalc presses it again on numbers that
# have already been reported. The LCD spells the name in dot-matrix letters.

background <- "#e8501e"
border <- "#a93410"
body <- "#f1eee6"
key_dark <- "#2c2c2e"
key_grey <- "#8a8a86"
frame <- key_dark
lcd_top <- "#b4b9b3"
lcd_bottom <- "#cbcfc8"
ink <- "#111312"

pts <- function(x, y) paste(sprintf("%.1f,%.1f", x, y), collapse = " ")
hexs <- pts(
  c(260, 520, 520, 260, 0, 0),
  c(0, 150, 450, 600, 450, 150)
)

rounded <- function(x, y, width, height, rx, fill, extra = "") {
  sprintf(
    '<rect x="%g" y="%g" width="%g" height="%g" rx="%g" fill="%s" %s/>',
    x,
    y,
    width,
    height,
    rx,
    fill,
    extra
  )
}

# The body is as wide as it can be with its corners clear of the border. A soft
# shadow falls just below it.
calculator <- c(
  rounded(
    112,
    116,
    296,
    380,
    30,
    "#000",
    'fill-opacity="0.35" filter="url(#shadow)"'
  ),
  rounded(112, 110, 296, 380, 30, body)
)

# The display is as wide as the keypad. The frame is thin, to leave as much of
# the screen as possible for the name.
display <- c(
  rounded(134, 130, 252, 96, 9, frame),
  rounded(139, 135, 242, 86, 5, "url(#lcd)")
)

# The name is in the 5x7 dot matrix of a character LCD, which can spell it in
# lowercase; seven segments can't. The dots nearly touch, so that the letters
# hold together at README size.
font <- list(
  r = c(".....", ".....", "X.XX.", "XX..X", "X....", "X....", "X...."),
  e = c(".....", ".....", ".XXX.", "X...X", "XXXXX", "X....", ".XXX."),
  c = c(".....", ".....", ".XXX.", "X....", "X....", "X...X", ".XXX."),
  a = c(".....", ".....", ".XXX.", "....X", ".XXXX", "X...X", ".XXXX"),
  l = c(".XX..", "..X..", "..X..", "..X..", "..X..", "..X..", ".XXX.")
)

dot_pitch <- 6.8
dot_size <- 0.97 * dot_pitch
name_y <- 174 # the middle of the letters, slightly above that of the screen

# The dots of each letter, as rows and columns counted from its own left edge.
# A real display gives every letter five columns, but that would leave gaps on
# both sides of the narrow l.
letter_dots <- lapply(font[strsplit("recalc", "")[[1]]], function(rows) {
  on <- which(do.call(rbind, strsplit(rows, "")) == "X", arr.ind = TRUE)
  data.frame(row = on[, "row"] - 1, col = on[, "col"] - min(on[, "col"]))
})
widths <- vapply(letter_dots, function(d) max(d$col) + 1, numeric(1))
starts <- cumsum(c(0, widths[-length(widths)] + 1)) # one empty column between
name_width <- sum(widths) + length(widths) - 1

name <- unlist(Map(
  function(dots, start) {
    sprintf(
      '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s"/>',
      260 + (start + dots$col - name_width / 2) * dot_pitch,
      name_y + (dots$row - 7 / 2) * dot_pitch,
      dot_size,
      dot_size,
      ink
    )
  },
  letter_dots,
  starts
))

# The keys: digits dark, operators grey, and "=" in the background's orange
keys <- expand.grid(col = 0:3, row = 0:2)
keys$fill <- ifelse(keys$col == 3, key_grey, key_dark)
keys$fill[keys$col == 3 & keys$row == 2] <- background
keypad <- sprintf(
  '<circle cx="%g" cy="%g" r="27" fill="%s"/>',
  161 + 66 * keys$col,
  292 + 66 * keys$row,
  keys$fill
)

svg <- c(
  paste(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600"',
    'width="520" height="600">'
  ),
  "<defs>",
  sprintf('<clipPath id="hex"><polygon points="%s"/></clipPath>', hexs),
  '<filter id="shadow" x="-40%" y="-40%" width="180%" height="190%">',
  '<feGaussianBlur stdDeviation="4"/>',
  "</filter>",
  '<linearGradient id="lcd" x1="0" y1="0" x2="0" y2="1">',
  sprintf('<stop offset="0" stop-color="%s"/>', lcd_top),
  sprintf('<stop offset="1" stop-color="%s"/>', lcd_bottom),
  "</linearGradient>",
  "</defs>",
  '<g clip-path="url(#hex)">',
  sprintf('<rect width="520" height="600" fill="%s"/>', background),
  calculator,
  display,
  name,
  keypad,
  # the clip hides the outer half of the stroke and keeps the corners sharp
  sprintf(
    '<polygon points="%s" fill="none" stroke="%s" stroke-width="42"/>',
    hexs,
    border
  ),
  "</g>",
  "</svg>"
)

# Write logo to disk: logo.png at the size of usethis::use_logo(), which ships
# with the package, and logo-large.png for print, which .Rbuildignore keeps out
svg_path <- tempfile(fileext = ".svg")
writeLines(svg, svg_path)
rsvg::rsvg_png(svg_path, "man/figures/logo.png", width = 240)
rsvg::rsvg_png(svg_path, "man/figures/logo-large.png", width = 1040)

# The favicons, under the names that pkgdown links to. They are drawn here and
# not with pkgdown::build_favicons(), which uploads the logo to a web service.
favicon_dir <- "pkgdown/favicon"
dir.create(favicon_dir, recursive = TRUE, showWarnings = FALSE)

# The hex centred on a square. Phones put app icons on a background and may crop
# them to a circle, so there the hex is smaller and the square is white.
favicon <- function(size, scale = 1, color = "none") {
  hex <- rsvg::rsvg_png(svg_path, height = round(size * scale))
  magick::image_composite(
    magick::image_blank(size, size, color = color),
    magick::image_read(hex),
    operator = "over", # the default would draw nothing on a transparent square
    gravity = "center"
  )
}
write_favicon <- function(image, file, format = "png") {
  path <- file.path(favicon_dir, file)
  magick::image_write(image, path, format = format, depth = 8)
}

writeLines(svg, file.path(favicon_dir, "favicon.svg"))
write_favicon(favicon(96), "favicon-96x96.png")
write_favicon(
  c(favicon(16), favicon(32), favicon(48)),
  "favicon.ico",
  format = "ico"
)
write_favicon(favicon(180, 0.9, "white"), "apple-touch-icon.png")
write_favicon(favicon(192, 0.8, "white"), "web-app-manifest-192x192.png")
write_favicon(favicon(512, 0.8, "white"), "web-app-manifest-512x512.png")
