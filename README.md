# Highway 61 Revisited

The **Highway 61 Revisited** family of fonts is a faithful revival of the
[1961 Standard Alphabets for Highway Signs](https://www.trafficsign.us/oldmutcd/oldstds/stdalphabets1961.pdf), including the long-forgotten Series A,
and of the [1966 Standard Lower Case Alphabets for Highway Signs](https://archive.org/details/standard-alphabets-for-highway-signs-1966/page/n29/mode/2up),
with the addition of a pleasing, consistent generalization of the
1966 lower case to the widths and weights of the rest of the series. The "/" character comes from the [1958 Manual for Signing and Pavement Marking of the National System of Interstate and Defense Highways](https://mutcd.kittelson.com/wp-content/uploads/2022/11/1958InterstateSignsMarkings-1.pdf).

![A line of each Highway 61 Revisited font: capitals, lower case, figures and punctuation](specimen/specimen-lines-h61.png)

It is a protest against the ugly and inconsistent lower case and punctuation
of the narrow widths of the [2000 Standard Alphabets for Traffic Control Devices](https://mutcd.fhwa.dot.gov/shse/alphabets.pdf),
which since 2009 have been required on American street name signs.

![A line of each FHWA 2000 Standard Alphabets font: capitals, lower case, figures and punctuation](specimen/specimen-lines-fhwa.png)

The 1961 and 1966 letterforms are spaced and kerned as specified in
the original documents; the other lower cases have tighter spacing
like those from 2000.

----------

| Font | Files |
|---|---|
| Highway 61 Revisited A, B, C, D, E, F | `otf/Highway61Revisited-{A,B,C,D,E,F}.otf` / `ttf/….ttf` |
| Highway 61 Revisited E(M) | `otf/Highway61Revisited-EM.otf` / `ttf/Highway61Revisited-EM.ttf` |

A Matched version of the lower case's widths and spacing can also be built; its fonts are not in the repository at
present. See [The Matched version of the lower case](#the-matched-version-of-the-lower-case).

The `.otf` files are the exact versions: cubic Béziers with fractional coordinates. The `.ttf` files are
quadratic with integer coordinates. Each font has A–Z, a–z, 0–9, `. , ! ' " ‘ ’ “ ” - / $` and the space.

Font units: 1000 per em. Cap height 690 (an 8-inch letter, so 1 inch = 86.25 units), x-height 517.5, ascender 690,
descenders about −200 to −260.

Specimens, in `specimen/`: `specimen-lc-series.png` (all seven series), `specimen-lc-versions.png` (each series'
lower case beside the FHWA 2000 font's, and the Matched version's if it has been built), `comparison-1966-vs-2000.png` (against
the FHWA 2000 fonts), and `specimen-lines-h61.png` / `specimen-lines-fhwa.png` (a line of each font, ours and
FHWA's).  The fonts are in `otf/` and `ttf/`; everything used to make them and the specimens is under `highway61/`. The detailed working history, with
every construction decision, is in `highway61/HANDOFF.md`.

## How the letterforms are represented

Paths in this section are relative to `highway61/`.

### Capitals and figures: the 1961 dimensioned drawings

The 1961 book draws every capital and figure of Series A–F as straight lines and circular arcs joined by tangency.
Each drawing has a table of dimensions for 8-, 12- and 18-inch letters. All six series, A to F, are reconstructed here.

- **One construction per glyph** (`work/dim<S><page>.py`, e.g. `dimD3.py` for page 3 of Series D, registered in
  `work/series<S>1961.py`). Each is a short program that reads the page's table (inches × 690/8 or × 690/18). It
  builds the letter from half-planes, disks, sectors and polygons, combined with set operations, following the
  book's rules: tangents and major arcs first, shorter connecting arcs fitted afterwards. Unlabelled centres follow
  from tangency to their neighbours, and round tops and bottoms overshoot by about 10.8 units.
- **Vector back end** (`work/vgeom.py`): the coordinates are linear expressions, so a comparison such as `g.X < 120`
  is an exact half-plane. Regions are shapely geometry.
- **Exact outlines** (`work/outline.py`): the lines and circular arcs are recovered from the region's boundary, and
  arcs are drawn as cubic Béziers of at most 45°. The maximum deviation from the construction is 0.012 units.
- **Checks**:
  - `work/scanfit.py` fits each construction onto its page scan (`work/p1961/`). Every glyph is within about 1–5 units
    at the 95th percentile, most within 1–2.
  - `work/tancheck.py` lists joins that are not tangent.
- **Table corrections**: where a printed dimension cannot be tangent to its neighbours, the shorter connecting arc
  is refitted and the extreme point the table fixes is kept. Every refit is listed in `HANDOFF.md`.

### Lower case: the 1966 grid sheets

The 1966 edition gives the Series E(M) lower case only as letters drawn on a grid of 1-inch squares (pp. 33–35, in
`work/lc1966/`), with no dimensions. Each letter is therefore a parametric construction fitted to the scans.

- **Grid** (`work/lcgrid.py`, `work/lcscan.py`): every printed grid line is fitted, so scan points map to
  grid squares. One square is 86.25 units, and the x-height is 6 squares.
- **Curve primitive: the quad oval** (`work/lcgeom.py`). Four axis-aligned quarter-ellipses are joined at their axis
  points, so the curve is tangent-continuous. It is fixed by its left, right, top and bottom extreme points; an
  ordinary ellipse is the special case. Stems, slanted ascender tops, descender ends, terminal cuts and diagonals
  are straight lines.
- **One construction per letter** (`work/lcE.py`), with parameters in grid squares:
  - **n h m r u**: stems and a shoulder of two quarter-ellipses, with a counter tangent to both stems.
  - **a b d g p q**: a bowl of two quad ovals, and a counter ellipse cut by the stem.
  - **t f j**: one hook construction, mirrored.
  - **s**: two outer quad ovals, with counters that rest tangentially on the spine.
  - **k v w x y z**: straight-line polygons (`work/lc1966/poly.json`).
- **Fitting** (`work/lcfitall.py`): a two-sided distance between the model and the scan outline, allowing 1.5 units
  of printing gain per side. The adopted values (`lcE.dims()`) are the fits in `work/lc1966/fit.json`, snapped to
  1/32 square and angles to 0.5°. Most letters fit within 2–4 units at the 95th percentile.
- **Adjustments made after review**, applied on top of the fits:
  - the bowls of b d p q are lightened to the o's thickness (`lcE.BOWL_T`);
  - the w's strokes are thinned (`build1961.W_LIGHT`).
- **Exact outlines** (`work/lcoutline.py`): every boundary edge is classified as straight or as lying on one of the
  recorded quarter-ellipses. Elliptical arcs are drawn as cubic Béziers of at most 45° of parameter.

### Punctuation

The punctuation is derived from each font's own letters, so it follows the series' stroke (`work/punct.py`):

| Glyph | Made from |
|---|---|
| period | the i's dot, on the baseline |
| comma | the y's tail |
| apostrophe, closing single quote | the comma, raised to the cap line |
| opening single quote | the comma turned 180° |
| exclamation point | the i turned upside down, its stem running to the cap line |
| double quotes | two single quotes, half a stroke apart |
| hyphen | the H's crossbar |
| dollar sign | the lower-case s (symmetric, as the capital S is not), as it is, raised to be centred on the I, with a stub of its stroke above and below running to the cap line and the baseline and none through the middle, so its counters stay open, as in FHWA's (`work/dollar.py`); spaced with the S's side bearings |

## Extrapolation to other widths and weights

The 1961 drawings give capitals for Series A–F but no E(M) weight, and the 1966 sheets give the lower case only in
E(M). The missing combinations are derived with one exact geometric operation, the stroke offset (`work/strokeop.py`):

- Every segment moves sideways by d. Lines move along their normal. Circular and elliptical arcs become the
  concentric arc whose radius or semi-axes change by d.
- Corners are re-intersected, with a mitre limit of 4 and bevels beyond it. Segments that vanish are dropped.
- A piecewise-linear vertical map then puts the baseline, x-height, cap line and descenders back on their lines.

Arcs therefore stay exact axis-aligned ellipses, and the outlines stay exact.

**E(M) capitals.** The 1966 sheets ask for "Series E uppercase, but with the stroke width widened to approximately
one-fifth of the letter height". The Series E constructions are offset outward by d = (690/5 − 118.59)/2 = 9.70.
They are then squeezed back to the baseline and cap line by 690/(690 + 2d) (`build1961.py EM`). The Q's tail is the one exception to
the rule: it is placed, angled and weighted as in the 1983 E(M) drawings: further left, a little heavier, and
leaning 32.6° rather than 28.7° (`build1961.EM_Q_TAIL`).

**Series B, C, D, E and F lower case.** These come from the E(M) constructions by the rule the 1961 capitals follow
(`work/lccondense.py`, `strokeop.condense2`). The width less the stroke scales by a width factor f. The stroke steps
with the series and is the capitals' table stroke:

1. Scale x by f.
2. Offset horizontally by (T − V·f)/2, which brings the vertical strokes to the series stroke T (V is the E(M)
   stem, 134.8).
3. Offset vertically by −(V − T)/2, with a stretch that lands the baseline and x-height back on their lines, which
   brings the horizontal strokes to T.

In practice the three are applied together, edge by edge (`strokeop._proportional`): each edge moves along its own
normal by what the stroke across it needs, measured on the narrowed and stretched letter, so diagonals and curves come
out the same weight as stems and bars.

| Series | Capital stroke (1961 table) | Lower-case stroke T | Capitals' width factor | Lower-case width factor |
|---|---|---|---|---|
| A | 64.69 | 61.07 | 0.450 | 0.521 |
| B | 86.25 | 81.42 | 0.475 | 0.55 |
| C | 97.03 | 97.03 | 0.65 | 0.82 |
| D | 107.81 | 107.81 | 0.825 | 0.919 |
| E | 118.59 | 106.73 | 1 | 1 |
| E(M) | 138 (one-fifth of 690) | 134.8 | — | 1 (as constructed) |
| F | 129.38 | 129.38 | 1.175 | 1.124 |

- **Series A** was dropped in 1966 and never had a lower case or an FHWA digital font. Its lower case follows the
  same rule: B's fraction of the capitals' stroke 64.69, and a width factor keeping Series B's ratio of lower-case to capital factor.
  Its punctuation and space are spaced as Series B's, with every side bearing scaled by 0.766 and the space by 0.814:
  across B to F the capitals' mean side bearing is linear in the stroke, and that is its value at Series A's stroke.
  Letters and figures follow the spacing tables like the other series (below).
- **Width factors.** The capitals' factors are measured from the 1961 capitals. The lower-case factors
  (`lccondense.F_LC`) are solved by `work/lcwidth.py` so that each lower-case alphabet (the sum of the a–z
  advances, in cap heights) is as wide as the FHWA 2000 font's. This opens up Series B noticeably. Series E is
  the exception: its factor is 1, so that its lower case has E(M)'s forms exactly (as its capitals have), and its
  letterspacing makes up the alphabet width instead.
- **Horizontal strokes keep the series weight.** A series' lower case is the E(M) construction scaled across, with
  every stroke thinned to the series' weight and the x-height band then stretched back to the baseline and x-height.
  The stretch also thickens the horizontal strokes, so the thinning is made deeper (by 1/(1 − stroke/x-height)) so
  that they come out at the series weight too: before, they were 2·e·t/X too heavy (e the thinning, t the E(M)
  stroke, X the x-height), up to 39% heavier than the stems in Series A (the z's bars against the Z's). The strokes
  above the x-height and below the baseline, which are not stretched, are thickened in the construction to match
  (`lcE.outer_bands`).
- **Even strokes, the capitals' weight.** Every lower-case stroke comes out the series' lower-case stroke T, the capital stroke (lighter in A, B and E, below): stems, bars,
  bowls, arches and diagonals alike (the z's diagonal had been 0.72 of the stem in Series A). E(M)'s lower case is
  drawn 3.2 units lighter than its capitals (134.8 against 138), and its strokes vary a little among themselves (l
  132, n 137.5); in the other series strokes within 0.9–1.15 of the E(M) stem are all brought to the capital
  stroke. The thinning where a curve meets a stem (a b d g h m n p q r u) keeps its proportion. E(M) itself is as
  drawn. (`lccondense.LC_CAPS`; off, the lower case keeps E(M)'s 3.2-unit difference.)
- **Terminal cuts and slanted stem ends keep their angles.** Each letter is also built without its cuts
  (`lcE.build(c, nocut=True)`), with a short stub beyond each cut. The whole letter is condensed, and each cut is then
  remade at its original angle through the mapped edge point. The diagonals of v w x y z change angle, as the
  capitals' diagonals do from series to series.
- **Dots** of i and j scale with the stroke, and sit the same distance above the x-height in every series, E(M)
  included: 62.9 units, FHWA Series E Modified 2000's at equal cap height (`lcE.DOT_GAP`). With their tops kept on
  the ascender line, as before, the gap had run from 97 units in Series A down to 22 in E(M): the dots looked too
  high in the narrow series and too low in the wide ones. The wide series' dots now rise above the ascender line
  (E(M)'s top 726), as FHWA's do above the cap line. This moves the E(M) dot from where the 1966 sheet draws it
  (21.6 units above the x-height).
- **Lighter lower case in Series A, B and E.** With the capitals' stroke, A, B and E's lower cases came out darker
  against their capitals (ink per advance, a–z against A–Z: 1.40, 1.39 and 1.44) than C, D and F's (1.31–1.33), and
  read heavy. Their lower-case stroke is a fraction of the capitals' (`lccondense.LC_LIGHT`, solved by
  `work/lccolor.py`): B 0.944 and E 0.900, which bring them to 1.32; A takes B's. Series E's lower case is
  therefore no longer just the E(M) lower case lightened as the E(M) capitals were darkened, but lighter still; its
  s keeps its spine's angle and proportion.
- **The s follows its capital S in the condensed series.** Its width over the o's moves from Series E's as the
  capital S's width over the O's does (A 5.4%, B 5.1%, C and D about 2% narrower, `lccondense.S_NARROW`). Its spine
  is steepened half way towards the capital S's angle (A 44° → 50°, B 41° → 48°, C 30° → 37°, D 30° → 31.5°); the
  whole way made a zigzag of it. The spine keeps its thickness (`S_SPINE`, `S_THIN`).
- **The f's top overshoots the ascender line** as the o's overshoots the x-height (8 units), instead of stopping
  2.7 units short of it below the l's flat top: its hook is raised whole by 10.8 units (`lccondense.F_RAISE`). E(M)
  keeps the 1966 drawing's.
- **The e's bar and the a's bowl top** get heavier with condensation (`lcE.condensed_ae`). In E(M) they are
  lighter than the top and bottom strokes, as drawn in 1966. Two early-1960s Series C signs on the Oregon Expressway
  in Palo Alto (Bayshore Fwy, Business District) have them as heavy as the other strokes. The extra weight goes into
  the e's lower opening and into the a's gap under the arch, with a slight further move down for the bar and up for
  the bowl top; the e's eye and the a's bowl counter keep their size. The change is in proportion to the condensation
  (1 − the lower-case width factor), full at Series C's, and never heavier than the stroke. Series E, E(M) and F are
  unchanged.
- **Spacing** follows the spacing tables of the 1966 and 1983 *Standard Alphabets* (`work/spacingcheck.py` has
  them). For capitals and figures, Tables I and II give a code (1–4) from the preceding character and the group of
  the following one (B D E F H I K L M N P R U | C G O Q S X Z | A J T V W Y, and 1 5 | 2 3 6 8 9 0 | 4 7); Table VI
  gives the space for each code, between the two characters' extreme edges, as the series stroke times 1.5, 1.2,
  0.8 or 0.4. E(M) uses Series E's spaces, as both editions do, and Series A, which has no table, uses the same
  factors of its own stroke. For the lower case, the 1966 table (p. 36) gives the space from the preceding character
  (capital or lower case, in 22 classes) and the following lower-case class (a c d e g o q | b h i k l m n p r u |
  f w | j | s t | v y | x | z), in inches for loop heights of 10, 12, 15 and 18 inches; each space is taken as its
  least-squares proportion of the loop height over the four sizes. (The 1983 table is the 15-inch column in
  millimetres, but labelled for a 375 mm loop height rather than 381 mm, so its spaces are 1.6% too wide.) It is
  for E(M), whose lower case follows it as it stands. The other series get it
  scaled by their lower-case stroke over E(M)'s and then tightened (`spacing.LC_TIGHT`, 0.68–0.83) so
  that each lower-case alphabet (the sum of the a–z advances) is as wide as the FHWA 2000 font's, as the
  lower-case widths are. The tightening counts each letter's open sides as part of the space: a side's *allowance*
  is half its mean depth, over the x-height band, from its extreme edge in to the ink (each depth at most 130 units;
  v about 43 units a side, o 20, n and l 0). The table space plus the two allowances is what is scaled, and the
  series' own allowances are then taken off again (`spacing.ALLOW_W`, `allowances`). Tightening the table spaces
  alone had left the open letters (v w x y z, and the rounds) loose and straight-sided pairs tight, since the open
  area beside a diagonal does not shrink with the spaces; E(M), not tightened, keeps the table exactly. The
  allowances cannot see where two letters' openings fall (the r's lies under its arm, the v's beside its foot, but
  both reach their edges at the x-height), so there is also a floor: no lower-case pair may come closer, ink to ink,
  than the 1966 table brings any pair in E(M) (r–t), 0.33 of the n–n distance, as a fraction of the series' own n–n
  distance (`spacing.CLEAR_FLOOR`). Series A, which has no FHWA font, keeps the a–z length it had with Series B's
  factor (`lcwidth.A_TOTAL`); set in text, a line of lower case runs the same length as in the official font, so these
  can stand in for it. The spaces before a j are the
  exception: the table measures them to the end of the j's tail, which does not shrink with the spaces, so for the
  j the scaled quantity is E(M)'s gap to the j's stem instead (descenders keep at least the scaled space).

  The tables are not additive, so they are met with side bearings and class kerning (`work/spacing.py`): each
  character gets its own right side bearing, every character of a following class the same left side bearing,
  chosen by least squares (pulled weakly towards the earlier bearings), and what remains for each (character,
  following class) pair is a GPOS `kern` value. All 2128 table pairs of each font come out within a unit of the
  table, as scaled (`python3 spacingcheck.py`). Pairs the tables do not cover (a lower-case letter before a capital, letters
  next to figures, punctuation, the space) are spaced by the side bearings alone. Punctuation keeps its side
  bearings from the matching Highway Even 1966 font (`highway61/outputs/HighwayEven1966-<S>.ttf`, for E(M)
  `highway61/outputs/Highway1966-EM-Constructed.ttf`), the earlier traced fonts of this project.

## The Matched version of the lower case

*Not built at present:* the code and its factors (`work/matched.json`) are kept, but the Matched fonts are not in
the repository while the decision about metric matching is open. `python3 build1961.py <S> matched` (A–F and EM)
builds them into `otf/` and `ttf/`.

The main fonts set each series' lower-case width factor and spacing so that the whole a–z is as long as in the FHWA
2000 font. The Matched version (`Highway 61 Revisited Matched`, `work/variant.py`) differs only in those two numbers
per series. It follows FHWA's totals for ink width and for advances, separately. One width factor per series makes
our a–z ink widths add up to the FHWA 2000 font's, at equal cap height. One spacing factor (on the stroke-scaled
1966 table, as `LC_TIGHT` is) then makes our a–z advances add up to FHWA's. The s and w are left out of both totals.
Every letter is narrowed the same way, s and w included: FHWA draws its s narrower and its w wider than the rest,
and those are not followed. Single letters still differ from FHWA's, because FHWA doesn't narrow every letter by the
same amount. Series A, which has no FHWA font, takes Series B's factors in proportion to the capitals' (as the main
fonts do). `work/lcmatch.py` solves the factors into `work/matched.json`.

| Series | Main: width / spacing | Matched: width / spacing |
|---|---|---|
| A | 0.521 / 0.572 | 0.533 / 0.558 |
| B | 0.550 / 0.572 | 0.563 / 0.558 |
| C | 0.820 / 0.587 | 0.815 / 0.581 |
| D | 0.919 / 0.691 | 0.971 / 0.564 |
| E | 1.000 / 0.473 | 0.995 / 0.482 |
| F | 1.124 / 0.765 | 1.208 / 0.613 |
| E(M) | 1 / 1 | 1.051 / 1.031 |

(Spacing: the multiplier on the stroke-scaled 1966 table, as `LC_TIGHT`; 1 would be the table scaled by the stroke
alone. In Main and Matched, Series A takes B's, with its width factor in proportion to the capitals'.)

Matched E(M) is matched to FHWA's Series E
Modified 2000 in the same way, keeping E(M)'s strokes as drawn: its lower case is widened by direction alone
(`lccondense.PROP`), not evened to a series weight, so at a factor of 1 it would be E(M) itself. The 1998–2000
digital ModE lower case is 3.3% wider than the 1966 drawings; Matched E(M) takes that width. Its capitals are
E(M)'s.

## Regenerating the fonts

Requirements: Python 3.10 or later (tested with 3.13) and

```
pip install fonttools shapely numpy scipy pillow opencv-python-headless scikit-image
```

These versions were used: fontTools 4.67, shapely 2.2, numpy 2.5, scipy 1.18, Pillow 12.3, OpenCV 5.0 (scikit-image
only for the scan scripts, `lcscan.py` and those that use it, such as `lcverify.py`). The
specimens use the DejaVu Sans font for their labels (`/usr/share/fonts/truetype/dejavu/`).

All scripts run from `highway61/work/`.  The fonts are written to `otf/` and `ttf/`, the headline specimens to
`specimen/`, and other specimens and checks to `highway61/outputs/`:

```
cd highway61/work
for S in A B C D E EM F; do python3 build1961.py $S; done     # about 15–60 s per series; they can run in parallel
for S in A B C D E EM F; do python3 strokecheck.py $S; done   # every glyph must be a valid shape (no INVALID lines)
python3 spacingcheck.py                                        # every table pair within a unit of the standard
```

The Matched version: `python3 build1961.py <S> matched` writes `Highway61RevisitedMatched-<S>`;
`strokecheck.py <S> matched` and `spacingcheck.py matched` check it the same way.

`build1961.py <S>` writes `otf/Highway61Revisited-<S>.otf` and `ttf/Highway61Revisited-<S>.ttf`. The fonts' version (the `head`
revision and the name table's version string) is `VERSION` near the top of `build1961.py`: raise it for each
release, or Font Book and other font managers will treat the new fonts as duplicates of installed ones. Rebuilding from a fresh clone reproduces the
committed fonts exactly, apart from the timestamp in the `head` table.

The build reads these inputs, all in the repository:

- the construction modules: `dim*.py`, `series*1961.py`, `vgeom.py`, `lcE.py`, `lccondense.py`, `punct.py`, `strokeop.py`,
  and `spacing.py` with the tables in `spacingcheck.py`
- the lower-case parameters: `work/lc1966/fit.json` and `poly.json`
- the base fonts for glyph order and the punctuation's side bearings: `highway61/outputs/HighwayEven1966-{B,C,D,E,F}.ttf` and
  `highway61/outputs/Highway1966-EM-Constructed.ttf`

The scans (`work/p1961/`, `work/lc1966/p3?.jpg`) are needed only for refitting and checking.

Everything in `highway61/outputs/` is either one of these base fonts or the output of a current script:
`specimen1961.py` (`specimen-1961-<S>.png`), `lcspecimen.py` (`specimen-lc-E.png`), `emverify.py`
(`verify-EM-caps.png`), `lcverify.py` (`verify-EM-lc.png`: the E(M) lower case in red over the 1966 sheets) and `fhwacompare.py` (`compare-fhwa2000.png`). The base fonts come from the project's
earlier traced fonts and are not regenerated by the current process.

Specimens:

```
python3 lcseries.py          # specimen/specimen-lc-series.png: all seven series
python3 versionspecimen.py   # specimen/specimen-lc-versions.png: each series' lower case in both versions
                             # (and FHWA 2000's, if fhwa2otf.py has made its fonts)
python3 specimen1961.py D    # highway61/outputs/specimen-1961-D.png: one series' capitals and figures
```

Refitting and retuning, only when changing the designs:

```
python3 lcfitall.py nhm      # refit the named lower-case letters to the 1966 scans (rewrites lc1966/fit.json)
python3 lcwidth.py B         # solve a series' lower-case width factor; copy the result into lccondense.F_LC
python3 lccolor.py B         # a series' lower-case stroke against its capitals; copy into lccondense.LC_LIGHT
python3 lcspace.py B         # then its lower-case spacing factor; copy the result into spacing.LC_TIGHT
python3 lcmatch.py B         # the Matched version's two factors for a series (rewrites its entry in matched.json)
```

### Comparison with the FHWA 2000 fonts

The 2000 FHWA *Standard Highway Signs* alphabets publication embeds its fonts (Series B–F 2000 and Series E Modified
2000) as Type 1 font resources. Given the publication converted to PostScript (for example with `pdftops`):

```
python3 fhwa2otf.py Alphabets.ps   # extracts highway61/fhwa2000/*.pfa verbatim and converts them to .otf
python3 fhwaspecimen.py            # specimen/comparison-1966-vs-2000.png: two-column specimen at equal cap height
python3 fhwacompare.py             # highway61/outputs/compare-fhwa2000.png: per-glyph overlays
python3 linespecimen.py            # specimen/specimen-lines-{h61,fhwa}.png: a line per font
```

The repository does not include these fonts (`highway61/fhwa2000/` is git-ignored). They are part of the official
publication, and `fhwa2otf.py` recreates them from it. Run it before `fhwaspecimen.py`, `fhwacompare.py`, `linespecimen.py`, `versionspecimen.py`,
`lcwidth.py`, `lcspace.py` or `lcmatch.py`, which need them.
