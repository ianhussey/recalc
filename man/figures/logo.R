# This script draws man/figures/logo.png and the website's favicons; run from
# the package root. The keys are labelled in Space Grotesk, an open font. Before
# drawing, install it.
#
# The hex is the face of a pocket calculator, after the Braun ET66 and the iOS
# calculator that descends from it: round domed keys on a dark case, below a
# display that spells the name in dot-matrix letters. Recalculating is what the
# package does, and the orange "=" is the key that does it.

# rsvg falls back to another font without a word, so check it is installed
stopifnot("Space Grotesk" %in% systemfonts::system_fonts()$family)

case_light <- "#3a404a"
case_dark <- "#1d2126"
border <- "#a34a2c"
shade <- "#0f1215"
key_light <- "#fbf5e6"
key_dark <- "#e0d5bd"
key_ink <- "#23272e"
accent_light <- "#f6a865"
accent_dark <- "#dd7a38"
lcd <- "#b9c6a2"
dot_on <- "#1f2619"
dot_off <- "#b0bd99"

pts <- function(x, y) paste(sprintf("%.1f,%.1f", x, y), collapse = " ")

# The display is a 5x7 dot matrix, as on a character LCD, so it can spell the
# name in lowercase. Seven segments cannot draw an "r" in capitals, and the
# mixed-case word they force is hard to read at small sizes.
font <- list(
  r = c(".....", ".....", "X.XX.", "XX..X", "X....", "X....", "X...."),
  e = c(".....", ".....", ".XXX.", "X...X", "XXXXX", "X....", ".XXX."),
  c = c(".....", ".....", ".XXX.", "X....", "X....", "X...X", ".XXX."),
  a = c(".....", ".....", ".XXX.", "....X", ".XXXX", "X...X", ".XXXX"),
  l = c(".XX..", "..X..", "..X..", "..X..", "..X..", "..X..", ".XXX.")
)

dot_pitch <- 8.6
dot_size <- 7.6
char_pitch <- 51
char_w <- 4 * dot_pitch + dot_size
char_h <- 6 * dot_pitch + dot_size

# As wide as the slanted edges allow at this height
lcd_w <- 324
lcd_h <- 92
lcd_x <- 260 - lcd_w / 2
lcd_y <- 142

char_x <- 260 - (5 * char_pitch + char_w) / 2 + char_pitch * 0:5
char_y <- lcd_y + (lcd_h - char_h) / 2

character <- function(x0, y0, ch) {
  on <- do.call(rbind, strsplit(font[[ch]], "")) == "X"
  rc <- expand.grid(row = 1:7, col = 1:5)
  sprintf(
    '<rect x="%.1f" y="%.1f" width="%g" height="%g" rx="0.6" fill="%s"/>',
    x0 + (rc$col - 1) * dot_pitch,
    y0 + (rc$row - 1) * dot_pitch,
    dot_size,
    dot_size,
    ifelse(on[cbind(rc$row, rc$col)], dot_on, dot_off)
  )
}

display <- c(
  sprintf(
    '<rect x="%g" y="%g" width="%g" height="%g" rx="10" fill="%s"/>',
    lcd_x - 7,
    lcd_y - 7,
    lcd_w + 14,
    lcd_h + 14,
    shade
  ),
  sprintf(
    '<rect x="%g" y="%g" width="%g" height="%g" rx="4" fill="%s"/>',
    lcd_x,
    lcd_y,
    lcd_w,
    lcd_h,
    lcd
  ),
  unlist(Map(character, char_x, char_y, strsplit("recalc", "")[[1]]))
)

# The keypad narrows with the hex: three full rows, then only the middle two
# keys of the fourth, where "=" is picked out in orange.
# fmt: skip
labels <- c(
  "7", "8", "9", "×",
  "4", "5", "6", "−",
  "1", "2", "3", "+",
       "0", "="
)
key_col <- c(rep(0:3, 3), 1:2)
key_row <- c(rep(0:2, each = 4), 3, 3)
key_r <- 30
key_x <- 260 + (key_col - 1.5) * 80
key_y <- 287 + key_row * 71

# The signs are small for their font size, so they are set larger than digits
label_size <- ifelse(labels %in% 0:9, 34, 46)

keypad <- c(
  sprintf(
    '<circle cx="%g" cy="%g" r="%g" fill="%s"/>',
    key_x,
    key_y + 4,
    key_r,
    shade
  ),
  sprintf(
    '<circle cx="%g" cy="%g" r="%g" fill="url(#%s)"/>',
    key_x,
    key_y,
    key_r,
    ifelse(labels == "=", "equals", "key")
  ),
  sprintf(
    paste(
      '<text x="%g" y="%g" text-anchor="middle"',
      'font-family="Space Grotesk, sans-serif" font-weight="bold"',
      'font-size="%g" fill="%s">%s</text>'
    ),
    key_x,
    key_y + 0.35 * label_size,
    label_size,
    key_ink,
    labels
  )
)

hexs <- pts(
  c(260, 520, 520, 260, 0, 0),
  c(0, 150, 450, 600, 450, 150)
)

# Light from above, on the case and on each domed key
gradient <- function(id, from, to) {
  sprintf(
    paste(
      '<linearGradient id="%s" x1="0" y1="0" x2="0" y2="1">',
      '<stop offset="0" stop-color="%s"/>',
      '<stop offset="1" stop-color="%s"/></linearGradient>'
    ),
    id,
    from,
    to
  )
}

defs <- c(
  "<defs>",
  gradient("case", case_light, case_dark),
  gradient("key", key_light, key_dark),
  gradient("equals", accent_light, accent_dark),
  sprintf('<clipPath id="hex"><polygon points="%s"/></clipPath>', hexs),
  "</defs>"
)

svg <- c(
  paste(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600"',
    'width="520" height="600">'
  ),
  defs,
  '<g clip-path="url(#hex)">',
  '<rect width="520" height="600" fill="url(#case)"/>',
  display,
  keypad,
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
