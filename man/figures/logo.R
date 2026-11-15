# This script draws man/figures/logo.png; run from the package root. It needs
# recalc itself (or devtools, to load it from source). The keys are labelled in
# Space Grotesk and the tape is printed in Ubuntu Mono, both open fonts. Before
# drawing, install them, or the text falls back to generic fonts.
#
# A printing calculator, its display spelling the name in dot-matrix letters. It
# has recalculated a reported Cohen's d across the multiverse of rounding and
# analytic choices and printed every result on its tape. Like an adding
# machine, it prints the total in red: not one number but an interval.

background <- "#d9a43c"
border <- "#8f6418"
body_dark <- "#23272e"
body_light <- "#3a404a"
key <- "#efe6d2"
key_ink <- "#23272e"
accent <- "#e8955a"
lcd <- "#b9c6a2"
dot_on <- "#1f2619"
dot_off <- "#b3c09c"
paper <- "#fbf7ec"
ink <- "#3a3a3a"
red <- "#c0392b"

pts <- function(x, y) paste(sprintf("%.1f,%.1f", x, y), collapse = " ")

# The d multiverse of the README example: d = 0.55 reported for M = 10.3 vs
# 8.7, SD = 3.1 vs 2.8, n = 50 vs 48, all rounded to one decimal.
if (!requireNamespace("recalc", quietly = TRUE)) {
  devtools::load_all(quiet = TRUE)
}

out <- recalc::recalc_independent_t_d(
  m1 = 10.3,
  m2 = 8.7,
  sd1 = 3.1,
  sd2 = 2.8,
  n1 = 50,
  n2 = 48,
  m_digits = 1,
  sd_digits = 1,
  d = 0.55,
  d_digits = 2
)

d_all <- out$d_results$d_unrounded
d_all <- round(d_all, 3)
d_all <- unique(d_all)

interval <- sprintf(
  "[%.2f, %.2f]",
  out$reproduced$min_d_rounded,
  out$reproduced$max_d_rounded
)

# The tape runs from the printer slot up and off the top of the hex. The newest
# line is printed last, just above the slot: the interval in red, under a rule.
# Above it, recalculated values drawn at random from the multiverse.
tape_x <- 188
tape_w <- 144
slot_y <- 232
line_h <- 17
n_values <- 7

set.seed(2)

values <- sample(d_all, n_values)
values_y <- slot_y - 26 - 2 * line_h - line_h * (n_values - 1):0

tape <- c(
  # a soft shadow on the background, cast to the right
  sprintf(
    '<rect x="%g" y="-10" width="%g" height="%g" fill="#000" fill-opacity="0.22"/>',
    tape_x + 6,
    tape_w,
    slot_y + 10
  ),
  sprintf(
    '<rect x="%g" y="-10" width="%g" height="%g" fill="%s"/>',
    tape_x,
    tape_w,
    slot_y + 10,
    paper
  ),
  sprintf(
    paste(
      '<g font-family="Ubuntu Mono, DejaVu Sans Mono, monospace"',
      'font-size="16" text-anchor="end">'
    )
  ),
  sprintf(
    '<text x="%g" y="%g" fill="%s">%.3f</text>',
    tape_x + tape_w - 18,
    values_y,
    ink,
    values
  ),
  sprintf(
    '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="%s" stroke-width="1.5" stroke-dasharray="4 3"/>',
    tape_x + 14,
    slot_y - 26 - line_h - 4,
    tape_x + tape_w - 14,
    slot_y - 26 - line_h - 4,
    ink
  ),
  sprintf(
    '<text x="%g" y="%g" fill="%s" font-weight="bold">%s</text>',
    tape_x + tape_w - 18,
    slot_y - 18,
    red,
    interval
  ),
  "</g>"
)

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

dot_pitch <- 5.8
dot_size <- 5
char_pitch <- 36
char_w <- 4 * dot_pitch + dot_size
char_h <- 6 * dot_pitch + dot_size

lcd_x <- 150
lcd_y <- 250
lcd_w <- 220
lcd_h <- 72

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
    '<rect x="%g" y="%g" width="%g" height="%g" rx="6" fill="#15181d"/>',
    lcd_x - 6,
    lcd_y - 6,
    lcd_w + 12,
    lcd_h + 12
  ),
  sprintf(
    '<rect x="%g" y="%g" width="%g" height="%g" rx="3" fill="%s"/>',
    lcd_x,
    lcd_y,
    lcd_w,
    lcd_h,
    lcd
  ),
  unlist(Map(character, char_x, char_y, strsplit("recalc", "")[[1]]))
)
# The keypad: four rows of round keys, with "=" picked out in orange.
labels <- c(
  "7",
  "8",
  "9",
  "÷",
  "4",
  "5",
  "6",
  "×",
  "1",
  "2",
  "3",
  "−",
  "0",
  ".",
  "=",
  "+"
)

keys_grid <- expand.grid(col = 0:3, row = 0:3)
key_x <- 260 + (keys_grid$col - 1.5) * 47
key_y <- 360 + keys_grid$row * 37
key_fill <- ifelse(labels == "=", accent, key)

keypad <- c(
  sprintf(
    '<circle cx="%g" cy="%g" r="15.5" fill="#15181d"/>',
    key_x,
    key_y + 2.5
  ),
  sprintf(
    '<circle cx="%g" cy="%g" r="15.5" fill="%s"/>',
    key_x,
    key_y,
    key_fill
  ),
  sprintf(
    paste(
      '<text x="%g" y="%g" text-anchor="middle"',
      'font-family="Space Grotesk, sans-serif" font-weight="bold"',
      'font-size="17" fill="%s">%s</text>'
    ),
    key_x,
    key_y + 6,
    key_ink,
    labels
  )
)

calculator <- c(
  # body, with a lighter top face over a darker edge for some depth
  '<rect x="138" y="226" width="244" height="284" rx="24" fill="#15181d"/>',
  sprintf(
    '<rect x="138" y="222" width="244" height="280" rx="24" fill="url(#body)"/>'
  ),
  # the printer slot that the tape comes out of
  sprintf(
    '<rect x="%g" y="%g" width="%g" height="10" rx="5" fill="#0b0d10"/>',
    tape_x - 10,
    slot_y - 6,
    tape_w + 20
  ),
  display,
  keypad
)

hexs <- pts(
  c(260, 511.1, 511.1, 260, 8.9, 8.9),
  c(10, 155, 445, 590, 445, 155)
)

defs <- c(
  "<defs>",
  sprintf(
    paste(
      '<linearGradient id="body" x1="0" y1="0" x2="0" y2="1">',
      '<stop offset="0" stop-color="%s"/>',
      '<stop offset="1" stop-color="%s"/></linearGradient>'
    ),
    body_light,
    body_dark
  ),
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
  sprintf('<rect width="520" height="600" fill="%s"/>', background),
  tape,
  calculator,
  "</g>",
  sprintf(
    paste(
      '<polygon points="%s" fill="none" stroke="%s" stroke-width="16"',
      'stroke-linejoin="round"/>'
    ),
    hexs,
    border
  ),
  "</svg>"
)

# Write logo to disk
svg_path <- tempfile(fileext = ".svg")
writeLines(svg, svg_path)
rsvg::rsvg_png(svg_path, "man/figures/logo.png", width = 1040)
