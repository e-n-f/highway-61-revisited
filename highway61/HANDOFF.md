# Highway Gothic 1966 / 1961 font project — handoff

Exported 2026-10-15 from a claude.ai session so work can continue in Claude Code.

> **2026-10-16 reorganisation:** this directory was renamed from `highway1966/` to `highway61/`, and the
> Highway 61 Revisited fonts (`Highway61Revisited-*.otf/.ttf`) and the specimens `specimen-lc-series.png` and
> `comparison-1966-vs-2000.png` moved to the repository's top level, where the scripts now write them.  References
> below to `outputs/Highway61Revisited-*` and to those two specimens mean the top-level files.
>
> **2026-10-16 cleanup:** the files in `outputs/` left over from earlier stages (superseded fonts, specimens and
> overlays that no current script makes) were deleted, as were the committed copies of the FHWA 2000 fonts
> (`outputs/fhwa2000/`, `work/ps/`); `work/fhwa2otf.py` recreates those from the publication.  `outputs/` now holds
> only the base fonts the build reads and the outputs of current scripts.  Older files named below are in git history.

## Layout of this archive

```
work/                 every script and data file from the working directory (/home/claude/w)
  p1961/              the 1961 "Standard Alphabets for Highway Signs" page scans (from 1961.zip)
  ps/                 Type 1 fonts extracted from the 2000 FHWA PostScript file (.pfa)
  *.pkl               bitmaps and parameters (glyph bitmaps are numpy uint8 arrays, 1 px = 1 font unit)
outputs/              everything delivered so far (fonts, specimens, comparison sheets)
transcripts/          full conversation transcripts from the claude.ai sessions (read these for decisions/history)
```

Not included (regenerable or already yours): `work/hr/` (76 MB of PNG conversions of the hi-res JP2
scans, made by `hires.py` from the `Image063017043007_00NN.jp2` uploads) and the original uploaded scans.
Scripts that reference `/mnt/user-data/uploads/...` or `hr/...` need those paths pointed at your copies.

Font units: cap height 690, x-height 525, ascender 700, descender about -260. 1000 units/em.

## Part 1 — 1966-based fonts (finished, delivered)

Fonts in `outputs/`: `HighwayEven1966-{B,C,D,E,F}.ttf`, `Highway1966-EM-Constructed.ttf`
(plus older traced references `Highway1966-E-Reference.ttf`, `Highway1966-EM.ttf`).
Capitals/figures are traced from the 1966 sheets (`caps_*.pkl`); lowercase is geometrically constructed.

Lowercase construction (dispatch in `assemble.py`, `SRC` dict):
- `geomc2.py` o, e(old) brush ring · `geomc3.py` straight letters + Canvas · `geomc4.py` j (two-ellipse rings)
- `geomc5.py` bowls b d p q (inner ellipse + outward pen profile; `right_to` widens only the counter)
- `geomc6.py` c n m h r u · `geomc7.py` e · `geomc8.py` g · `geomc9.py` t f a · s is traced (`master_mk.pkl`)
- Series parameters in `narrowmk.SER` (width factor f, stroke T): B .542/82, C .78/102, D .89/110, E 1.0/123, E(M) 1.0/140, F 1.10/132
- Pipeline: regenerate letters into `lcE_<series>.pkl` → `buildfam.py <series>` → `fitspace.py <series>`
  (spacing matched to the 2000 FHWA alphabet totals, deltas in `spacing_delta.json`)
- Last changes: a's bowl outline drawn from the original (unwidened) counter so the notch at the stem shows;
  t terminal shift reduced to (TM-T)/3 (in output units) so Series B's tail is longer.

## Part 2 — 1961 dimensioned drawings (in progress)

Goal: capitals and figures built exactly from the 1961 dimension tables (lines + circular arcs), for
Series A (dropped by 1966), B, C, D, E, F.

Page files `p1961/stdalphabets1961-NNN.png`: 000 cover, 008 intro text, then 6 pages per series:
A 010 021 028 036 043 050 · B 058 066 072 079 087 095 · C 102 108 114 121 128 134 ·
D 141 146 152 160 166 173 · E 180 186 193 201 209 216 · F 223 227 235 242 249 255.
Page order within a series: 1 A–F, 2 G–L, 3 M–R, 4 S–X, 5 Y Z 1–4, 6 5–9 0
(check: some series' pages may group differently).

### Series E — complete (all 26 capitals + 10 figures)
- `dim1961.py` page E-5 (Y Z 1 2 3 4) + shared `Grid` (mask raster, 1 unit/px), `raster()` for polygons
- `dimE1.py` A–F · `dimE2.py` G–L · `dimE3.py` M–R (+ `strip`, `cross_solve` helpers) · `dimE4.py` S–X (+ `arc`, `internal_tangent`) · `dimE6.py` 5–9 0 (+ `oval` four-centre oval, `poly_mask`)
- `seriesE1961.py` registry `REG[char]() -> (bitmap, x_left, baseline_row)`; results cached in `seriesE1961.pkl`
- `dimcheck.py` overlays against the 1966 tracing (`caps_E.pkl`) and reports % area difference
- Outputs: `seriesE-1961-constructed.png`, `seriesE-1961-vs-1966-overlay.png`, `pilot-1961-vs-traced.png`

Each page file holds that page's table (8-inch and/or 18-inch row, inches) → font units (×690/8 or ×690/18).

### Conventions learned (apply to the other series)
- The intro (page 008): tangents, major arcs and control points first; connecting arcs of shorter radius
  fitted afterwards — their radii/centres are approximate ("found by experiment"). Stroke uniform unless indicated.
- Curves are circular arcs joined by tangency; most unlabelled centres follow from tangency to neighbours.
- Overshoot (letter J or T or N on a page, about 10.8 units) above cap height / below baseline for round tops/bottoms.
- Heights such as N, F, R, T, H on curved figures are measured from the overshoot lines, not baseline/cap height.
- Large arcs are often centred on the opposite overshoot line (5's E/C arcs, 6/9's L arcs, 2's spine L at the baseline).
- Recurring construction lines (e.g. x = D−O = 275.5 and x = P = 323.4 in Series E); terminals usually cut along the radius.
- Dimension letters are per page; the same letter means different things on different pages.
- Not every stroke is A: L's foot and T's bar use their own dimension.

### Decisions made with the user (Series E)
- 3: bar has a rectangular end at x=P extended as a rectangle to the construction line x=275.5 (no serif-like vertical).
  Its right-side notch: arcs' natural crossing kept (R fits when measured from the overshoot line; J ~13 units off — table error).
- 5: notch where the sloping stem foot meets the bowl's inner E−A arc; lower terminal tip on the left edge (H is ~7 units off).
- N: diagonal's lower edge runs straight to (D−F, 0) and trims the right stem's foot.
- K: arm's lower edge from the stem at height J to the top-right corner (O−N, cap), passing the crotch at cap−M.
- W: Q is the height of the middle counter's apex; middle strokes rise from the bottom flats to it.
- Q: tail rectangle F wide, from (W/2+L, BOT+K) to (W/2+O, BOT−P).
- 6/9 (9 = 6 rotated 180°): tail made a connecting arc tangent to the bowl's N arc at the left edge, centred level
  with the N centres, flat end on the cap line (6) / baseline (9) at M from the side → radius 492 instead of L=420.5.
  This removed the 9's notch; the 6 now sits ~15 units inside the 1966 tracing on its upper left (open question:
  alternative is radius L, tangent, tail 12–16 units wider than B).

### Exact outlines and the 1961 Series E font (done, Claude Code session 2026-10-15)
- `vgeom.py`: vector back end. `VGrid` has the raster `Grid`'s interface, but `g.X`/`g.Y` are linear expressions whose
  comparisons give half-planes, and disks/sectors/polygons are shapely regions combined with & | ~. `install()` patches
  dim1961/dimE1–6 to use it and returns {char: shapely geometry} (K and 9 re-expressed: K's sign-test band as a strip,
  9 as the 6 rotated). The construction code itself is unchanged and still produces the bitmaps (`seriesE1961.pkl`).
- `outline.py`: recovers lines and circular arcs from the polygon vertices (concyclic runs of short chords), draws arcs
  as cubic Béziers of ≤45° each. Max deviation from the exact construction 0.012 units.
- `tancheck.py`: lists joins that aren't tangent (arc pairs by their centre/radius gap, others by angle). Clean now.
- `build1961.py E` → `outputs/Highway61Revisited-E.otf` (font "Highway 61 Revisited E", after the Dylan album) (cubic, fractional coordinates: the exact version) and `.ttf`
  (quadratic, integer). Capitals and figures from the constructions, keeping the 1966 E glyphs' side bearings; lowercase
  and punctuation copied from `HighwayEven1966-E.ttf`. `specimen1961.py E` → `outputs/specimen-1961-E.png`.
- Tangency fixes, found once the outlines were exact (the raster hid them). Following the 1961 note that shorter
  connecting arcs were fitted afterwards, the shorter arc was refitted and the extreme point the table fixes was kept:
  - O/Q (`dimE3._O`): top/bottom radius H 274.9 → 274.3 (the table's H crossed the side arcs with a 2.3° kink).
  - 0 (`dimE6.fig0`): top/bottom radius V 269.5 → 273.1 (missed the side arcs by 2.5 units).
  - 6/9 (`dimE6.bowl6`): bowl side arcs N 194.1 → 192.7 (left), 198.6 (right); the off-centre L arcs (centred at
    x = B−V) can't be tangent to equal side arcs at x = 0 and x = B.
  Inner arcs stay concentric, so the stroke stays A.

### Series D — complete (Claude Code session 2026-10-15)
- `dimD1.py`..`dimD6.py` (pages 141 146 152 160 166 173), written directly against the vector grid (`vgeom.VGrid`);
  `seriesD1961.py` registry; `vgeom.series('D')`; `build1961.py D` → `outputs/Highway61Revisited-D.otf/.ttf`;
  `specimen1961.py D` → `outputs/specimen-1961-D.png`. Tables read for the 8, 12 and 18-inch rows; `dimtab.check`
  finds no row disagreements. Dimensions taken from the 18-inch row.
- `scanfit.py`: fits a construction onto its 1961 drawing (the pages draw outlines) and reports the distance from the
  construction to the drawn lines in font units, with an overlay. Every Series D glyph: p95 ≤ 3.3 units (most ≤ 1.2).
  Series E calibration: p95 ≈ 1.2. Use it for the remaining series; letter boxes on the page are in pixels.
- Constructions that differ from Series E, confirmed by the table and the scan:
  - B: outer bowls H and I both centred on x = D−F−H = D−I, tangent to the cap line/baseline; they cross at the crotch
    (G). Counter ends: arcs K, J level with those centres (which makes them tangent to the middle bar exactly), then
    the outer arcs' offsets H−A, I−A towards the top/bottom bars (tangent to them; they share K's and J's right
    extremes, so the joins are smooth and the stroke there is A). Corrected after review: K, J alone left corners.
  - C: upper arc N and lower arc O differ. G: big arc C = the letter height. O/0 (same dimensions): side arcs 690.
  - S: top arc C and upper bowl D share a centre height (touch on the left); lower bowl C and bottom arc E share a
    centre x (touch at the bottom). Lower tip at x=1.3.
  - 2: spine N centred on the baseline at x=N; bowl P touches the right side, externally tangent to the spine (centre
    height 487.3, drawing ≈489); M, L by tangency, terminal at the left edge O below the overshoot line.
  - 3: notch where bowls S and T cross = 376.7 vs table X 377.3; inner arc V level with T's centre, tangent to T−A and
    to the bar; fillet K above the bar (label read as K).
  - 4: diagonal and crossbar I (97) thick, not A. 1: flag arc I.
  - 6: four-centre oval bowl (B × O) with a tail arc K centred on its centre line; 9 = 6 rotated.
  - 7: stem ring centred on the baseline (computed centre y 0.9). 8: two four-centre ovals, the upper one's side arcs
    S centred above its top arc's centre, the lower one's side arcs R below its bottom arc's centre; notch
    (381.8, 378.2) vs table (382.1, 377.3).
  - W: the steep inner strokes poked 14 units past the feet; the letter is clipped to the outer strokes' edges.
- Decisions taken by analogy with Series E (to confirm): G's jaw at the lower arc's right edge (460.8; B = 463.6 is
  nominal); O/Q/0 top/bottom arcs refitted for tangency 220.4 → 223.4; 6/9 side arcs 198.9 → 195.9; 5's lower
  terminal tip on the left edge (y 23.4 vs the table's I above the overshoot line, 27.6).

### Series C — complete (Claude Code session 2026-10-16)
- `dimC1.py`..`dimC6.py` (pages 102 108 114 121 128 134), `seriesC1961.py`; `build1961.py C` →
  `outputs/Highway61Revisited-C.otf/.ttf`; `specimen1961.py C`. Every glyph fits its drawing with p95 ≤ 1.2 units
  (W: 5.7, its drawing is ~3% wider than its own table's M; the table is followed). Tables agree across rows except
  C-5 N (167–170, 18-inch used) and C-5 D, whose 18-inch entry prints 9 7/8 (9 27/32 used, as the other rows).
- `scanfit.edge_samples` snaps a model's boundary to the drawn lines so the drawing's own arcs can be fitted
  (used to settle the 3 and 8).
- Series C idioms: horizontal terminal cuts at an arc's centre height (C, G, S, 2, 3 lower), with a straight run
  up to a dimensioned height where one is given (C lower: N; S lower: F); two arcs on one centre line touching at a
  side extreme (S, 3, 8, 5); flat-topped bowls with corner arcs whose counters are the bowl offset by A (B, P, R:
  `dimC1._counter_end`).
- Specific constructions: B middle bar centred on the crotch height J; G bar top F above the bottom overshoot line
  (scan); K arm to (L, cap), leg to (B, 0); 2 spine M centred on the baseline at x=M, bowl R by tangency (top 1.6
  above the overshoot line); 3: upper N+L, lower R+Q, T from Q to the notch on L at height D (U then reads 6 units
  wider than drawn), fillets G at the bar; 5: D, F, E arcs, F centred at height G; 6/9: oval with the tail on the
  left side arc M; 7: ring centred on the baseline through (P, 0) (inner edge reaches the bar corner at 377.4 vs B
  377.3); 8: upper circle S + side arcs W, lower R sides + S bottom (refitted 177.8 → 180.7), counters: lower R−A /
  S−A / T, upper a V-stadium whose bottom is A above the lower counter (scan); notch (312.1, 377.6) vs table
  (312.7, 377.3); 0 = O.
- Tangency refits (by the Series E convention): O/Q/0 top arcs 174.9 → 175.3; 6/9 top/bottom arcs L 189.3 → 187.7;
  8 bottom arc 177.8 → 180.7. Unexplained label: 8's D (183.3; the upper centre is TOP−S = 522.9, not TOP−D 517.5).

### Series B — complete (Claude Code session 2026-10-16)
- `dimB1.py`..`dimB6.py` (pages 058 066 072 079 087 095), `seriesB1961.py`, `build1961.py B` →
  `outputs/Highway61Revisited-B.otf/.ttf`. Every glyph fits its drawing with p95 ≤ 2.4 units. Same idioms as Series C.
  Page B-6's 18-inch row is partly illegible: B-6 uses the 12-inch row (agrees with the 8-inch row).
- Differences and decisions: M's diagonals meet at height L (not the baseline); P/R bowl side arc C centred on the
  stem's left edge on the line K below the cap (corners therefore uneven); B counter corners H−A equal the table's I
  (confirms the offset reading); S spine: C and D−A overlapped by 1.6 (an 8.6° kink), C refitted 274.3 → 270.3;
  2: spine centre raised 4.6 above the baseline so the bowl sits on the overshoot line, stays tangent and the spine
  stays vertical at the corner (best fit of four variants); 3: N/Q and R/Q pairs on different centre lines (S, T),
  K joins lower Q to the notch, fillets H; 4: top flat F wider than the stem, diagonal and crossbar V; 1: flag drop I,
  depth H (from the scan; the labels are ambiguous); 7: right edge reaches the bar 5 units past B (clipped at B);
  O/Q/0 top arcs 134.2 → 136.9; 6/9 top arcs 140.2 → 140.6; 8 notch (246.8, 372.9) vs table (237.2, 366.6).
- `dimE6.oval` now samples arcs at 0.25 units (small arcs were partly faceted); all four series rebuilt.

### Series F — complete (Claude Code session 2026-10-16)
- `dimF1.py`..`dimF6.py` (pages 223 227 235 242 249 255), `seriesF1961.py`, `build1961.py F` →
  `outputs/Highway61Revisited-F.otf/.ttf`. Every glyph fits its drawing with p95 ≤ 4.7 units, except M (9.3: its
  drawing is ~1.4% wider than the table; the table is followed). F-2/F-3 use the 12-inch row and F-5 the 8-inch row
  (the scan cuts off the 18-inch row); the rows agree.
- Constructions: B as the Series D B (counter arcs H, G tangent to the bar, outer offsets E−A, F−A); C a ring of
  radius L = half the overshoot height; D, P, R semicircular bowls; O a circle; G jaw at the lower arc's extreme,
  clipped to that arc below its centre (the bar's foot lies lower); S as Series E (top D, bottom C, bowls I, H,
  internal-tangent spine); 2: top O on the axis x=Q, bowl K tangent to it, spine N at (N, 0), straight spine edges
  (internal tangents; the bowl and spine stand 10.8 apart); 3: O arcs top and bottom on x=D−Q, bowls T (I in) and K,
  bar on the notch height, counter ends tangent to O−A and the bar, A in from the bowls — table S 64.7 and F 97 can't
  be tangent to both, refitted to 57.1 and 85.2 (the drawing agrees: measured 56 and 88); 4: diagonal and crossbar U;
  5: bowl top E (centred low on the axis, top D above the overshoot line), right F, bottom C (centred high);
  6/9: oval B × K with K measured from the baseline (then the side arc refits to 194.6 against L 194.1), tail an arc J
  tangent to the bowl's left side and reaching the cap at B−M; 7: inner edge radius C through (B−O, 0) and the bar
  corner (centre 11.7 above the baseline); 8: upper oval S/W with the counter's bottom E (inner, the bowl's E+A),
  lower oval U/R with the counter's top T (inner): notch (543.8, 376.3) vs table (549.8, 377.3); 0: oval with sides J,
  top/bottom refitted 318.6 → 322.1.
- `scanfit.edge_samples` and the 4×4-opening trick (drawn outlines survive, thin dimension lines don't) were used to
  measure arcs where the labels were ambiguous.

### Series E(M) lower case — constructed from the 1966 grid sheets (Claude Code session 2026-10-16)
No dimensioned drawings exist for the lower case; the user supplied hi-res scans of pp. 33-35 (`work/lc1966/p3[345].jpg`)
and overlay drawings showing ellipses (bowls, shoulders, hooks) and straight construction lines (stems, slanted
ascender tops and descender bottoms, terminal cuts, diagonals).
- `lcgrid.py`: every printed grid line fitted individually (common shear, then per-line fit); scan points map to grid
  squares by interpolating between neighbouring lines.  One square = 1 inch at 8-inch letters = 86.25 units; x-height
  6 squares (517.5), ascender 8 (690), descender g/j 3, p/q/y about 2.2-2.4.
- `lcscan.py` / `lcview.py`: sub-pixel letter outlines in grid squares / font units (`lc1966/contours.pkl` cache).
  Printing gain measured from flat baselines and x-heights: 1.5 units per side (`lcmodel.SPREAD`).
- `lcgeom.py`: the curve primitive is the **quad oval** — four quarter-ellipses (axis-aligned) joined at their axis
  points, so tangent-continuous; an ellipse is the special case.  This matches the user's paired ellipses (e.g. e's
  left half from one ellipse, right half from another).  Every quarter used is recorded in `lcgeom.REG`.
- `lcE.py`: one construction per letter (o n a e g l i h m u r b d p q c t f j s), parameters in squares in
  `lc1966/fit.json`, adopted values = fit snapped to 1/32 square, angles to 0.5 degree (`lcE.dims()`).
  k v w x y z are straight-line polygons (`lcpoly.py` -> `lc1966/poly.json`: each edge fitted as a line, vertices
  = intersections, snapped to 1/32 square, baseline/x-height/ascender exact).
- `lcfitall.py <letters>`: fits a construction to the scan (two-sided distance, soft-L1, plus a per-letter x offset
  `ox` for grid registration); `evaluate()` reports median/p95 of the snapped values and writes overlays.
- `lcoutline.py`: exact outlines: each polygon edge is classified as straight or as lying on one of the recorded
  quarter-ellipses; runs become elliptical arcs drawn as cubic Beziers (<= 45 degrees of parameter each).
- `build1961.py E` now replaces a-z with these constructions (side bearings kept from Highway Even 1966 E);
  `lcspecimen.py` -> `outputs/specimen-lc-E.png` (text + every letter over its scan).
- Constructions in brief (all joins tangent unless a corner is drawn in the scan; `lcnotch.py` flags any corner
  that touches a short segment — the only ones left are the bowl/stem notches at the baseline of b and d):
  n/h/m/r/u: stems about 1 9/16 square, shoulder = two quarter-ellipses sharing the top point (right one tangent to the
  right stem's outer edge); counter = quarter-ellipses tangent to both stems' inner edges, sharing a top point
  (`counter_arch`); m's second arch reaches over the middle stem; u = n turned 180 degrees.
  a/d/g/q/b/p: bowl = two quad ovals sharing the left (b/p: right) extreme and top/bottom points, counter ellipse cut
  by the stem edge.  a: arch quad oval minus an underside quad oval tangent to the stem's inner edge; gap = underside
  outside the bowl.  e: outer quad oval cut by the bar's vertical end; counters = two ellipses; terminal 3:4 slope.
  c: outer quad oval, counter ellipse, opening = wedge between two terminal lines.  g: tail = outer/inner ellipses.
  t/f/j: one hook construction (stem, two quarter-ellipses sharing the bottom point, below the right one's vertical
  tangent the edge runs straight on; inner ellipse tangent to the stem; terminal cut beyond the inner ellipse's
  centre), mirrored for j and f.  s: two outer quad ovals (each gives one arc, one side, one spine edge); each counter
  is a quad oval shifted vertically until it touches the spine edge from outside (`rest`), so the counter's round end
  runs tangentially into the spine edge; past the contact the counter is bounded by its own far edge and opens past
  its terminal line; the counter and outer ovals all run out past the terminal lines so every cut ends in a corner.
  Ascender tops slope 0.4 (2:5), p/q descender bottoms 0.354.
- Fit quality (snapped, p95 of scan<->model distance, units): most letters 2-4; f, s about 5, t 5.5 (the tail's
  lower right is straighter than an ellipse), i 4.6 (dot / grid offset).  Not yet harmonised across letters
  (stem widths 1.53-1.57 squares, overshoots 0.06-0.11) — a candidate for a cleanup pass with shared values.
- Note the x-height mismatch with the 1966 tracings (525) — the constructions use 6 squares = 517.5.

### Series E(M) capitals and Series E lower case by stroke change (Claude Code session 2026-10-16)
The 1966 sheets recommend capitals and numerals for the E(M) lower case be "Series E uppercase, but with the stroke
width widened to approximately one-fifth of the letter height".  `strokeop.py` changes stroke weight on the exact
outlines: every segment moves sideways by d (lines along their normal, circular/elliptical arcs to the concentric
arc with radius / semi-axes changed by d), corners are re-intersected, segments that vanish or reverse are dropped,
then a piecewise-linear vertical map restores the metrics (arcs stay exact axis-aligned ellipses).
- E(M) capitals and figures (`build1961.py EM` -> `Highway61Revisited-EM.otf/.ttf`): Series E constructions offset
  by d = (690/5 - A)/2 = 9.70 (A = 3 3/32 in at 18 in = 118.59) and squeezed about mid-height by 690/(690+2d) back to
  baseline and cap line (vertical strokes 138, horizontal 134; letters about 19 units wider); an acute corner pushed
  through the baseline (M's middle point) is clipped back to it.  Lower case: the E(M) constructions; spacing (side
  bearings) from `Highway1966-EM-Constructed.ttf`.
- Checked against the 1983 E(M) tracings (`caps_EM.pkl`): `emverify.py` -> `outputs/verify-EM-caps.png`; median
  distance 1-10 units per glyph, p95 mostly 5-19 (mean 13.9).  Straight letters match closely; the 1983 drawings
  redraw some details (L's bar, J narrower, G and R bars, S, 6, 9), which is where the larger differences are.
  Choosing between offset-and-squeeze and offset-and-clip: squeeze fitted better (mean p95 12.8 against 15.2).
- E(M) Q's tail (2026-11-08): the user asked for it to be shifted and angled as in the 1983 drawings, and then
  allowed its width to change too.  The widened Series E tail sat about 35 units right of the tracing's and leaned too
  little.  `build1961.EM_Q_TAIL` rebuilds the Q for E(M) only with dimE3's tail dimensions refitted to `caps_EM.pkl`
  (8-inch inches, snapped to 1/32): L 3/16 -> -9/32, O 1 5/8 -> 1 3/8, K 2 1/4 -> 2 1/32, P 3/8 -> 9/16, F 1 1/4 ->
  1 13/32 (13 units heavier).  The tail leans 32.6 deg from the vertical instead of 28.7, starts further left inside
  the counter and ends 18 units lower.  Tail region against the tracing: p95 30 -> 4 units, median 3.3 -> 1.2 (with
  F kept, the best was p95 7).  Series E's Q is unchanged.  VERSION 1.018.
- Dollar sign (2026-11-09): the base fonts have none (the FHWA 2000 fonts do: an S with short stubs above and below
  rather than a bar through it, which the maker of a "MINIMUM FINE $250" sign evidently did not use: its $ has a bar
  through it).  Glyph `dollar`, U+0024, spaced with the S's final side bearings (no kerning); in both line specimens.
  - First made from the capital S with a bar through it (half a stroke as on the sign, then a full stroke: the
    alphabet has no thin strokes, the user), B and C's S widened to clear the bar.  The user disliked it with the
    S's asymmetry and asked for a widened lower-case s instead.
  - Then the series' own lower-case s scaled to the capital S's width and the figures' height (nearly uniformly,
    about 1.4), strokes brought back to weight.  (Scaling E(M)'s s to every width instead thinned A and B's diagonal
    spine and tilted their terminal cuts.)  The user then asked for it at the lower case's height, centred on the I.
  - Then the s at its own height, raised by (690 - 517.5)/2 = 86.25 to be centred on the I, widened so that a
    full-stroke bar from the baseline to the cap line left 0.40 of a stroke clear in its counters (as drawn B had
    0.07; widening A 1.25 ... B 1.38).
  - `dollar.py` (now, at the user's request, after FHWA's and a grid drawing of the $ that keep the counters open):
    the series' own s exactly as in the font (lccondense's, squared arcs and all; E(M)'s as constructed), raised by
    86.25, with a stub of a vertical stroke, the s's stroke wide and centred on its ink, above it and below it and
    none through the middle.  The stubs run from the s's outer edge to the cap line and the baseline, so the $ is as
    tall as the I and they stand about 0.16 of the s's height beyond it, as in the drawing (1.25 squares on 7.6).
    They are spliced into the s's outline where their sides cross its outer edge (lines, elliptical arcs and squared
    Beziers each split exactly there), so the outline is the s's own segments plus four straight lines.  A and B's
    $ inherit the s's tiny squared-arc pieces, which strokecheck lists for the s too.
- Series E lower case (`build1961.py E`): the opposite change, offset by -9.70, then a vertical map in three bands
  (below the baseline shifted down by d, baseline to x-height stretched by X/(X-2d), above shifted up by d) so the
  baseline, x-height, ascender and descenders stay on their lines.  No pre-digital Series E lower case exists to
  check against.  Curves crossing the band lines get a tangent change of at most about 1 degree.
- `strokecheck.py E|EM`: every glyph's flattened outline must be a valid shape (all pass).

### Condensed (B, C, D) and expanded (F) lower case (Claude Code session 2026-10-16)
`lccondense.py` makes each series' lower case from the E(M) constructions, by the rule the 1961 capitals follow:
the width less the stroke scales by f = 0.475 / 0.65 / 0.825 / 1.175 (B C D F; measured from the 1961 capitals), and
the stroke steps with the series as the capitals' table strokes do (B 83.0, C 93.8, D 104.6, E 115.4, F 126.1 units;
E(M) 135).  Both vertical and horizontal strokes come out at the series stroke, and terminal cuts and slanted stem
ends keep their angles.
- `strokeop.condense2`: scale x by f; offset the outline horizontally by gx = (T - V f)/2 (vertical strokes to T);
  stretch y so that a vertical offset by -ey = -(V - T)/2 (horizontal strokes to T) lands the baseline and x-height
  back on their lines; dots stay round.  (An earlier "thin core" method — offset in, scale, offset out — collapsed
  every feature thinner than twice the core offset, e.g. the t's tail; it is still in strokeop.condense, unused.)
- Terminals: each letter is also built without its cuts (`lcE.build(c, nocut=True)`, the `NOCUT` switch); the cut
  lines are the cut letter's outline lines inside the uncut letter (`cuts`).  A short stub of the uncut letter is
  added beyond each cut (kept clear of other parts of the letter), the whole is condensed, and each cut is made
  again at its original angle through the mapped edge point at its middle; what is removed beyond it is the condensed
  image of the stub (condensed separately with a band of the letter on the near side), and any small ears left at
  the cut's two ends.  k (a straight-line letter) gets the same treatment for its slanted stem top; v w x y z are
  condensed directly (their diagonals change angle, as the capitals' do).
- Outlines are recovered exactly (lines and elliptical arcs, lcoutline) from the result; `strokecheck.py <S>`
  validates every glyph.  `build1961.py B|C|D|F` now uses these lower cases; specimen `outputs/specimen-lc-series.png`.
- Spacing (side bearings) is still that of the Highway Even 1966 fonts' lower case for each series.

### Dots and punctuation (Claude Code session 2026-10-16)
- i and j dots in B C D F scale with the stroke: radius = E(M) dot radius x series stroke / E(M) stroke (B 44.8,
  C 50.7, D 56.5, F 68.1), the dot's top kept on the ascender line (`strokeop.condense2(dot_scale=...)`).
- `punct.py`, used by `build1961.py` for every series: period = the font's i dot on the baseline; comma = the y's
  tail below the baseline, raised so its top is level with the period's top; quoteright and quotesingle = the comma
  raised so its top is on the cap line; quoteleft = the comma turned 180 degrees with its top on the cap line;
  exclam = the i turned upside down, its dot on the baseline; quotedbl,
  quotedblright, quotedblleft = two of those, half a cap stroke apart; hyphen = the H's crossbar between the stems.
  All are lines and circles (exact).  Side bearings from the base fonts' glyphs.

### Lighter b d p q bowls (Claude Code session 2026-10-16)
- The user found the bowls of b d p q heavier than their neighbours: the fitted counters left them 1.59-1.66 squares
  thick against the o's 1.56 (sides) and 1.50 (top/bottom).  `lcE.dims()` now enlarges each counter ellipse (centre x
  kept, snapped to 1/32) so the bowl is `lcE.BOWL_T` = (1.53125, 1.5) squares thick at its free side, top and bottom
  (`lcE.lighten`); fit.json is unchanged.  Every series inherits it through the E(M) constructions.

### FHWA 2000 comparison (Claude Code session 2026-10-16)
- `work/fhwa2otf.py <Alphabets.pdftops.ps>` writes the Type 1 fonts embedded in the 2000 Standard Highway Signs
  Alphabets PostScript (`%%BeginResource: font ...+SeriesB2000-Normal` etc.) verbatim to `fhwa2000/<name>.pfa` and
  converts them to `.otf` (outlines and advances unchanged, cmap from glyph names, 250-unit space added).  Series B, C,
  D, E, ModE and F 2000 have A-Z a-z 0-9 and ! " # $ & ( ) * + , - . / : = ? @ cent (no apostrophe or curly quotes,
  no space); HighwayD98 and HighwayME98 are fragments.  The fonts carry a URW 1998 copyright notice, so they are
  git-ignored; regenerate them from the PostScript.  Their caps are 285 units of a 1000 em, x-height 208.
- `work/fhwaspecimen.py` -> `outputs/comparison-1966-vs-2000.png`: two-column specimen (B C D | E E(M) F), sign copy,
  complete lower case, capitals, figures and punctuation in each font at equal cap height with natural spacing (the
  FHWA fonts get our space of the same series, in cap heights).
- `work/fhwacompare.py` -> `outputs/compare-fhwa2000.png`: each series (E(M) vs ModE) at equal cap height, two lines
  in each font and a per-glyph overlay (ours red, FHWA blue, both black).

### Lower-case widths matched to FHWA 2000 (Claude Code session 2026-10-16)
- At the user's request the lower case of each series is as wide in total (sum of the a-z advances, in cap heights)
  as the FHWA 2000 font's: `lccondense.F_LC` = B 0.55, C 0.82, D 0.919, E 1.035, F 1.124 (were 0.475, 0.65, 0.825,
  1.0, 1.175, the capitals' 1961 factors, which stay in `lccondense.F`).  Solved by `lcwidth.py <S>` (secant on the
  build's own advances).  Before: B -6.7%, C -11.7%, D -5.7%, E -1.8%, F +2.5% against FHWA; now all within 0.1%.
  E(M) was already within 0.3% and is unchanged.
- The Series E lower case now goes through `lccondense.series('E')` like the others (f = 1 reproduced the old
  offset-and-bands narrowing to within 0.3% in width), so it can be widened with its cuts kept at their angles.
- Ear removal after a re-cut (lccondense) now takes the two ends of the straight run of outline along the cut, not
  the outermost vertices anywhere on the cut line: at B 0.55 the inside of the t's foot crossed the t's terminal
  line and had a 15-unit notch taken out of it.  `series(S, f, only)` builds a subset of letters for tests.

### Lighter w (Claude Code session 2026-10-16)
- `build1961.W_LIGHT` = 0.15: in every series the w is offset inward by 0.075 x the series stroke and its baseline
  and x-height restored (vmap bands), so its strokes are about 0.82 of the v's across (FHWA Series B 2000 w: 0.80;
  their other series leave the w at v weight).  The offset also deepens the crotches.

### Series A — complete, with a lower case (Claude Code session 2026-10-16)
- `dimA1.py`..`dimA6.py` (pages 010 021 028 036 043 050), `seriesA1961.py`, `build1961.py A` ->
  `Highway61Revisited-A.otf/.ttf`.  Rows agree on every page.  Mostly the Series B constructions with this series'
  letters; every glyph fits its drawing with p95 <= 3.3 units.  Differences and decisions:
  - A-4 W: the middle strokes run full height as Series B's do (a box too narrow first made it look different).
  - A-5 2: bowl L touching the top overshoot line and the right side; spine M (centre A below the top overshoot line,
    internally tangent to L) running into N-A (N centred O below the baseline, on the right, reaching the bottom-left
    corner); N's centre moved 1 unit for exact tangency.  3: the notch is at (D-F, W above the bottom overshoot line),
    joined to T and U by arcs S whose concentric inner arcs S-A equal the table's H; P refitted 118.6 -> 122.8 so the
    upper terminal reaches the left side.  4: the crossbar runs H past the D width.
  - A-6 5: heights B and I measured from the bottom overshoot line (p95 3.3, from the baseline 8.2); 6/9: tail arc K
    centred M above the baseline, tangent to the bowl's left side, its tip on the top overshoot line; 7: the stem's
    centre solved from (Q, 0) on its left edge and (B, cap-A) on its right (it lies 488 below the baseline, not on it).
  - O/Q/0 end arcs refitted for tangency 118.6 -> 120.7; S spine C 345.0 -> 343.5.
- Capital width factor 0.450 (median core ratio to Series E, the method that gives B 0.475); lower case: stroke 61.5,
  `lccondense.F_LC['A']` 0.521 (B's ratio F_LC/F); spacing from Series B scaled (`build1961.SB_SCALE` 0.766,
  `SPACE_SCALE` 0.814, from a linear fit of the capitals' side bearings against the stroke over B..F).
- Since the lower case was widened to the FHWA totals, the horizontal offset gx = (T - V f)/2 is negative in A, C, D,
  E and F (the outline is eroded sideways), which left nicks and hooks of a few units at re-cuts and junctions.
  `lccondense._tidy` (an opening by 4 units, mitred) now cleans them when gx < 0; a closing as well was tried and
  rejected (it fills in beside acute terminal tips).  Stray pieces are dropped unless they are the i/j dot.  The stub
  beyond a cut must also keep 3 units clear of the rest of the letter (the e's stub had reached its bar).

### e: rounded into the bar in E(M) (Claude Code session 2026-10-16)
- The user found the E(M) e's right side still flat: the outer oval's right extreme was 30 units above the bar's lower
  edge, so the side ran straight down below it.  `lcfitall.TIES['e']` now ties `Oyr` to `yb` (the extreme on the bar's
  lower edge) and the e was refitted (p95 4.44 against 4.50 before).  Every series' e changes by 5-8 units.

### s as ellipses (Claude Code session 2026-10-16)
- Following the user's reading of the 1966 drawing, `lcE.letter_s_ell` replaces the two-quad-oval s
  (`letter_s_quads`, kept).  Upper family, all through the top point: U1 (big: the top stroke's upper edge to the
  upper terminal line), U2 (upper left side; its bottom arc the spine's lower edge), UM (its bottom arc the bottom
  stroke's upper edge).  Lower family through the bottom point: L1, L2, LM likewise.  The spine's middle is straight
  (the user's suggestion): its edges leave L2's top arc and U2's bottom arc along their tangents at x = s1, s2.  The
  counters are the bands inside LM above the spine and inside UM below it, each ended by a small ellipse (C1, C2:
  centre x and half-width fitted) that touches both band edges exactly (`_touching`).  Terminal lines cut U1/L1 and,
  beyond the terminal corners, U2/L2 outside LM/UM.  Fit p95 4.12 (snapped) against the quad-oval s's 4.77.
- The condensed and expanded s are built by mapping the construction, not by offsetting its outline
  (`lccondense._s_direct`): ink ellipses a*f+gx, b*k-ey; counter ellipses a*f-gx, b*k+ey; centres (x f, y k-ey);
  C1/C2 and s1/s2 scaled; each cut keeps its angle through the mapped middle of the original cut.  Offsetting the
  outline parted its non-axis joins (strokeop moves an arc by changing its semi-axes, exact only at axis points), so
  the construction re-solves its tangencies instead.

### Spacing by the standard tables (2026-10-16)
- `spacingcheck.py` transcribes the 1966/1983 spacing tables (Table I letter codes, Table II figure codes, Table VI
  factors 1.5/1.2/0.8/0.4 of the series stroke, E(M) at Series E's spaces; the 1983 lower-case table in mm at 375 mm
  loop height) and measures the fonts against them, including GPOS kerning.  Before: capitals off by 10-27 units on
  average (max ~96), E(M) lower case by 30 (max 105); side bearings alone could reach only ~7-11 mean.
- `spacing.py` solves per series: right side bearing per preceding character, one left side bearing per following
  class, least squares with a weak (0.05) pull to the old bearings; remainders become class kerning
  (`pos <glyph> @class <value>`, ~2000 pairs, within about +-48 units), added by feaLib in `build1961.setup`.
  Lower case for series other than E(M): the table scaled by `lccondense.stroke(S)/V_EM` (the user's choice).
- Result: all 776 capital/figure and 1352 lower-case table pairs within 1 unit in every series; outlines unchanged.
- Lower case re-tightened (user: the fonts must be drop-in replacements for the FHWA ones): `spacing.LC_TIGHT`
  multiplies the stroke-scaled table so the a-z advance sum equals FHWA 2000's (`lcspace.py`, imports build1961
  without writing): B 0.608, C 0.635, D 0.736, E 0.508, F 0.814; A uses B's; E(M) is the table unscaled (canon;
  its alphabet 23.25 cap heights against FHWA ModE's 23.95).  Totals now within 0.03 cap heights, kerned or not.
- Series E lower-case width factor `F_LC['E']` 1.035 -> 1.0 (user): its core now equals E(M)'s, as the capitals'
  does; the FHWA alphabet width is made up by spacing (LC_TIGHT E 0.447 -> 0.508).
  Uncovered pairs (lc before capital, letter/figure, punctuation, space) rely on side bearings only.

### Series A 8 waist, condensed s spine (2026-10-16)
- Series A 8 (`dimA6.fig8`): with the lower bowl's top arc W the waist between the counters came out 36 units, not
  the dimensioned A (64.7).  That arc is refitted (W 107.8 -> 117.8, still tangent to the side arcs S) so the lower
  counter's top is A below the upper's bottom; the notch moves from 375.1 to 362.9 (table U: 366.6).
- Condensed s spine (`lccondense.S_SPINE`): its tangent points s1/s2 moved towards the lobes' extremes by 9 (A) and
  12 (B) units; the narrowest width (twice the erosion that splits the s) goes from 0.77/0.76 to 0.89/0.87 of the
  stroke (E(M) 0.81, C-F 0.82-0.83).

### w weight (2026-10-16)
- `build1961.W_LIGHT` 0.15 -> 0.08 (user: the w had been lightened too much; give some back, not all).  Lower-case
  alphabets stay within 0.03 cap heights of FHWA (LC_TIGHT unchanged).

### e bar and a bowl top from the Palo Alto signs (2026-10-16)
- Street View of two early-1960s signs on the Oregon Expressway, Palo Alto (Bayshore Fwy 2022, Business District
  2018): lower-case widths match our Series C letter for letter (s narrower, r e a little wider).  Measured from
  stroke centres (bloom-free): e bar centre 0.492/0.496 of the top-bottom stroke-centre span (ours 0.471), a bowl-top
  centre 0.399 (ours 0.419); the e bar and a bowl top as thick as the top/bottom strokes (ours ~0.85).  Spacing on
  the signs is about the stroke-scaled 1983 table (looser than the FHWA-matched spacing); left alone, as is the s.
- `lcE.condensed_ae` (via `lcE.COND`, set by `lccondense.series` to 1 - F_LC): bar/bowl top towards the top stroke's
  weight (w = min(1, c/C_REF), C_REF = 0.18 = Series C), grown into the e's lower opening / the a's gap, plus moves
  E_DROP 0.0256 / A_RISE 0.012 squares x c/C_REF.  New C: e bar 0.493, a bowl top 0.401.  E, E(M), F unchanged.

### Slash (2026-10-17)
- `punct.slash` (added in `build1961.py`; the base fonts have none): from the "1/2" in figures 3 and 5 of the 1958
  Manual for Signing and Pavement Marking of the National System of Interstate and Defense Highways.  Measured: flat
  ends at -0.21/-0.24 and 1.27/1.29 cap heights, straight sides (0.4 px scatter) 29.6/30.5 degrees from vertical,
  1.06/1.14 of the I's stem across (print spread), nearest gaps to the raised 1 / lowered 2 of 1.1-1.8 strokes.
  Built: -0.225..1.275 cap, 30 degrees in E and E(M) with the run scaled by the capitals' width factor elsewhere,
  the capitals' stroke thick (E(M) 138), side bearings giving 1.5 strokes (code 1) to a straight neighbour, nearest
  at the baseline on the left and the cap line on the right.  Not in the spacing tables, so not kerned.

### Layout (2026-10-20)
- The fonts moved from the top level to `otf/` and `ttf/`, the headline specimens to `specimen/`; the scripts write
  there.  (Earlier entries here and the transcripts still say "top level".)

### 1966 lower-case spacing table (2026-10-29)
- The user found a scan of the 1966 lower-case spacing table (p. 36): inches for 10, 12, 15, 18 in loop heights.
  Its 15-inch column is exactly the 1983 table in mm (all 176 cells), which the 1983 edition labels 375 mm (15 in is
  381 mm), so the 1983-based spaces were 1.6% too large.  `spacingcheck.T1966` holds the table; `LCRATIO` is each
  cell's least-squares space/loop-height over the four sizes (rms residual 0.03 in; the r->j 10-inch 0.67 is left out,
  the others give 0.83).  E(M) lower case is now 3.3 units tighter on average (alphabet 23.27 -> 23.15 cap heights).
  LC_TIGHT re-solved (B 0.619, C 0.642, D 0.745, E 0.513, F 0.827) so B-F keep the FHWA alphabet widths.

### Squarer rounds in the narrow lower case (trial, 2026-10-29)
- User: in Series A the lower-case o/c curve all the way down while the capital O/C have long straight sides.
  Capital O best-fit |x/a|^2 + |y/b|^n = 1: A 4.35, B 4.00, C 3.05, D 2.70, E 2.40, F 2.00; lower-case o 2.00 in all.
- `strokeop.squarer` (on with `lccondense.SQUARE`): every elliptic arc of the condensed lower case becomes that
  curve about its own centre, n = 2 n_O(S)/n_O(E) (A 3.62, B 3.33, C 2.54, D 2.25; E, E(M), F unchanged), as cubics
  ('B' segments).  Axis points and their tangents stay, so widths, heights and spacing hold.  Arc ends elsewhere are
  re-ended on the neighbouring line (cut angles and the e's bar kept), across construction slivers (<12 units, which
  are collapsed), or at the crossing of two squared arcs; dots stay round.  Ink grows up to ~10% in A's o c e s.
- Backed off in A and B (user: too severe there; C and D encouraging): `lccondense.N_BACK` A 2.90, B 2.75 (from
  3.62, 3.33), so the steps from D keep shrinking (2.25, 2.54, 2.75, 2.90).

### Exact horizontal weight in the condensed lower case (2026-10-29)
- User: Series A's z bars heavier than the Z's.  Cause: lccondense eroded every edge by ey = (V - T)/2 and then
  stretched the x-height band by (X + 2 ey)/X, which thickens horizontals in that band by 2 ey t / X (A: z bar 83.5
  for a 61.5 stroke, 1.39 of the stem; o top 1.22; n arch 1.51; graded down to F).  Capitals unaffected.
- Tried first: stretch only between per-letter horizontal stroke bands (piecewise vmap).  Exact, but every curve or
  diagonal crossing a band edge got a visible corner (worse with the squarer), so dropped.
- Adopted (`lccondense.EXACT_H`): erosion e' = ey / (1 - V/X) with the uniform stretch (X + 2e')/X: strokes in the
  band of E(M) weight V come out exactly T, no band edges.  Strokes above X / below 0 are only shifted, so they come out
  2(e' - ey) too thin: `lcE.outer_bands` (via `lcE.COMP`) shrinks the f's, j's hook and the g's tail counter ellipses
  (ib, tib) by that much.  Needed: condense2's vertical erosion in steps of <= 20 units (a single 49.6-unit offset
  folded Series A's a with its stub); the masks beyond the cuts use the plain erosion ey0 (a narrow strip collapsed);
  squarer: arcs under 3 units become bridges, slivers between slivers bridge (r, g in A/B).
- s: S_SPINE re-solved to keep the spine's thickness across its middle (spine2-style chord) as before: A -23.1,
  B -24.6, C -14.9, D -12.3, E -8.9, F -4.5.  LC_TIGHT re-solved: B 0.627, C 0.651, D 0.757, E 0.521, F 0.830.
- Result (ratio to the l stem; E(M) 1.04 / 0.98 / 1.11): z bar 1.05-1.07, o top 0.89-0.98, n arch 1.10-1.23 (A-F).
  VERSION 1.002.

### Even lower-case strokes at the capitals' weight (2026-10-29)
- User, on 1.002: Series A's z diagonal thin; e sides heavier than its top; f top possibly collapsing.  "The strokes
  of the lower case are meant to be consistently thick except for the thinning where a curve meets a stem (in a, b,
  d, g, h, m, n, p, q, r, u) and to match the thickness of the capitals."
- `strokeop.condense2` (DIRN): narrow and stretch first, then move each edge along its own normal n.  A full stroke
  there is V s wide, s = sqrt((f nx)^2 + (k ny)^2) (normals transform by the inverse transpose).  Diagonals were
  over-eroded by the old horizontal-then-vertical offsets (A z 0.72).
- PROPORTIONAL (`strokeop._proportional`): each edge's amount comes from the local width w, measured by a ray inward
  from the edge.  The stroke ends T * _even(w / (V s)): 1 for 0.9-1.15 (the source's own variation evened out),
  proportional below 0.8 (junction thinning), a ramp between; above 1.15 (merges) the loss stays that of 1.15.  Alignment edges (tops
  at the x-height/ascender, bottoms at the baseline/descender) move by the full-stroke amount, and the far side takes
  the rest.  Arcs are probed near their ends, at their middle and at the axis points they pass; lines at their middle.
  `_reconcile` fits a line's amount and an arc's two semi-axis amounts by least squares.  Smooth (< 10 deg) joins
  must match: otherwise the joint lands between the two moved carriers, notching stems and arches.  A line's probe
  counts 5x, so a stem keeps its weight beside an arc.  Offsets are applied in steps of <= 20 units, with per-segment
  amounts carried through `offset_contour` as tags.
- `lccondense.LC_CAPS`: the lower-case stroke is now the capitals' A[S] (was A[S] - 3.2, E(M)'s lower case's
  relation to its capitals).  E(M) is unchanged (l 132.0, i 134.5, n 137.5 against I 138).
- Result (skeleton medians over the stroke, A-F): nearly all letters 0.99-1.02; l, i, n, d stems equal the I's;
  z 1.00; e side 0.93-1.03 / top 0.94-0.98 (E(M) 0.96 / 0.87); f hook 0.90-0.98 (was 0.70-0.83).
- S_SPINE A -23.9, B -25.2 (chord ratios kept); LC_TIGHT re-solved: B 0.567, C 0.575, D 0.683, E 0.463, F 0.761.
  spacingcheck max |.| <= 1.0.  VERSION 1.003.

### Joins and terminals after the even-stroke change (2026-10-29)
- User marked bad joins and tails on 1.003 in a b d g j k p q r (A, B) and a bubbly s spine (A, B, C).  Fixes:
- `_reconcile`: at corners up to 60 deg (firmly) and 120 deg (weight 30), both sides depart alike from the
  full-stroke amounts of their own normals.  Their moved carriers had crossed far from the corner (the shift goes as
  1 / sin of the angle): slivers where B's counters meet the stems, steps in the k.  150 tangled the m's crotch.
  Lines on the alignment lines are pinned (the corner terms had pulled F's stems 1 unit off the baseline).  Arc
  probes add points at 3% and 97% of the sweep, counted thrice (A's a bowl top had been cut through at the stem).
- `_offset_once`: a long mitre is bevelled only at acute corners.  A long one at a blunter corner comes from the
  sides moving differently (the a's counter meeting its stem) or from a crotch (F's m, left flat).
- `_jogs` after condense2: runs of lines under 10 units between longer lines meet at the lines' intersection, and
  specks are dropped (the k's crotch and stem junction).
- Cuts (`lccondense._series`): edges within a stroke of a cut's ends move by direction alone, as the remade cut is
  placed (`condense2(plain=...)`; the r's counter fell short of its arm's cut).  The stub mask is the union of the
  proportional and direction-only condensations, buffered 10 beyond the cut (3 left pieces of A's t and e stubs).
  `strokeop.trim_jogs` then takes out short lines left at the remade cuts.  A remnant run between an arc and a long
  line goes, and the line is extended to the arc.  A single jog is joined to the line, or the arc is extended to it.
- Squarer: a line tangent to arcs at both ends (the s's spine edges) becomes the common tangent of the two squared
  arcs (fsolve; accepted by residual).  Other formerly smooth joins that squaring turned into corners (where the s's
  counters end in their small ellipses) get a cubic fillet, FILLET = 5 units each side.
- Not changed: S_SPINE.  The common-tangent spine is heavier: chord over the stroke A 1.02, B 0.95, C-F 0.86-0.87
  (E(M) 0.88).  Ascenders now within about 6 units of E(M)'s (before: 8-17 low), with descenders about the same.
- LC_TIGHT re-solved: B 0.556, C 0.575, D 0.677, E 0.455, F 0.763.  spacingcheck max |.| <= 1.0.  VERSION 1.004.

### f's hook and the bowl notches (2026-10-29)
- User, on 1.004: the f's top very narrow, especially in A; some notches where a bowl meets its stem lost (A d, B b
  d p q), and B's could be a little more visible throughout.
- f: its hook's underside is a flat ellipse, and the arc fit lifted it to match probes on its slopes (A's hook at a
  quarter of the stroke).  An arc's probes at its axis points now count ten times.  With that, the narrow series'
  hooks were still light, as in 1.002 (A 0.60 of the stroke near the end, against E(M)'s 0.79).
  `lccondense.F_HOOK` (A 9.9, B 5.2, C 4.2, D 1.7 units; via `lcE.FHOOK` in `outer_bands`) thickens them to E(M)'s
  proportion.
- Notches lost: `trim_jogs` took the notch (a short upright line between a stem's foot and a bowl) for a cut's jog.
  It now acts only within 1.5 strokes + 15 of a cut's ends.  The squarer's sliver rules now leave alone a short
  upright line ending on the baseline or x-height.
- Notch depth: `lccondense.NOTCH` = (0.10, 0.15) strokes at the baseline / x-height (E(M): b 0.10, d 0.09, p 0.19,
  q 0.17).  `strokeop.deepen_notches` runs the stem's edge on to that depth and leaves along the tangent to the arc.
  If the bowl runs over the stem there, it goes to where a line meets the arc most nearly along it.  Only Series B was
  shallower: b, d 3.5-4.5 -> 8.5; p, q 4-5 -> 11.5 (raster depth 2 units from the stem).
- LC_TIGHT: B 0.566, C 0.576, D 0.678, E 0.457, F 0.761.  VERSION 1.005.

### Comma and quotation marks (2026-10-29)
- User, on 1.005: the quotation marks have grown serifs.  The comma (and from it the apostrophe and quotes, punct.py)
  is the y's tail cut at the baseline.  That cut takes a spur of the left arm's junction with it (in 1.002 too), and
  in 1.005 it also carries a slight bend from the lower case's own offsets.  `punct._strip` now makes the tail the
  band between its two long edges, flat at top and bottom.  VERSION 1.006.

### r's arm and t's tail cuts in A and B (2026-10-29)
- User: cut the r's and t's tails further left, for a less sharp point on the r and less flat top on the t.
- `lccondense.CUT_BACK` moves a letter's rightmost cut back along its own normal: r 20 units in A and B (chosen
  from 0/10/20).
- The t's tail cut is nearly level (as in E(M)), so moving it back only lowered the tail with the same shelf.
  `lccondense.CUT_TURN` turns it clockwise about its middle instead: t 25 degrees in A and B (between the 20 and 30
  tried).  What the turned cut takes off is removed only near the tail's end, within 1.2 cut lengths of its middle
  and right of 0.6 of one (its line, turned, crosses the stem further on).
- LC_TIGHT B 0.570.  VERSION 1.007.

### Steeper s spine in A and B (2026-10-29)
- User: the s's diagonal a little steeper in A and B.  Moving the spine's tangent points (S_SPINE) steepens it but
  also thickens it (both edges must stay tangent to their arcs).  `lccondense.S_THIN` shortens U2 and L2, the arcs
  the spine's edges leave: U2's bottom rises and L2's top drops, with U2's top and L2's bottom kept.  The two
  settings were solved together for 5 degrees steeper at the same thickness: S_SPINE A -31.7, B -34.3; S_THIN A
  4.3, B 3.8.  Spine edges A 39 -> 44, B 34 -> 39 degrees; chord A 65.7, B 81.6 as before.  LC_TIGHT unchanged.
  VERSION 1.008.

### Spacing before j (2026-10-29)
- User: i-j looks right in E(M) but too open in C and E.  The table's spaces run to the j's extreme edge, the end of
  its tail.  The other series scale those spaces, to 0.4 of E(M)'s in Series E, but the tail barely shrinks (E's
  reaches 103 units left of its stem, E(M)'s 102).  So the stem-to-stem gap before a j was too wide: i-j over i-i
  was 1.55 in E, 1.35 in C and 1.31 in A, against E(M)'s 0.96.
- `spacing.targets(geo=...)`: the j column is now E(M)'s stem-to-stem gap (table space + its tail overhang,
  `spacing.jov_em`), scaled, less the series' own overhang.  A character with a descender (g, j, p, q, y, Q; F's 9)
  keeps at least the scaled table space at the descender's level (`spacing.geometry`).  E(M) is unchanged.  The
  build, lcspace.py and spacingcheck.py all use it; i-j / i-i and n-j / n-n are now 0.96-0.97 in every series.
- LC_TIGHT re-solved: B 0.570, C 0.584, D 0.688, E 0.470, F 0.768.  VERSION 1.009.

### e's sides near the bar (2026-10-29)
- User: Series B's e's sides look thicker than its top.  Measured perpendicular next to the bar, they were 1.06-1.14
  of the stroke (A 1.16, C 1.10) against a top of 1.00.  Two causes in `_reconcile`:
  - The soft 60-120 degree corner terms tied the eye's arc to the bar's top line.  The bar is heavier with
    condensation (`lcE.condensed_ae`), and that carried into the eye's sides: probes asked for 3-5 units more
    erosion, and the fit gave -1.6.  Dropped (only corners up to 60 degrees are tied).  The a's counter, which they
    were added for, is held by the mitre rule.
  - An arc's probe at its side point ran along the bar (no stroke found) and, as an axis probe, counted ten times.
    Probes whose ray finds no stroke now count a tenth.
- With those, the m's crotch tangled in the squarer.  `_sq_arcs` took a far crossing of two smoothly-joined arcs'
  squared curves; with no crossing within 6 units of the joint they now meet at their closest approach.  Fillets
  that would run backwards are skipped.
- e sides next to the bar now: A 1.09/1.05, B 1.00/0.97, C 1.06/1.02, D 1.00/0.98 (+20/+40 units), tops 0.99-1.00.
- LC_TIGHT: B 0.574, C 0.587, D 0.691, E 0.473, F 0.765.  VERSION 1.010.

### a's arch and s's top and bottom (2026-10-29)
- User: the top of the a and the tops and bottoms of the s are thin compared to the sides in the narrower widths.
- a (Series B, arch 0.82 of the stroke): its underside lay within the direction-only zone of the a's terminal cut,
  a whole stroke (86) in B, so it took the full-stroke amount.  The arch is drawn lighter in E(M) (0.91), and that
  left it light.  `lccondense.PLAIN_R` caps the zone in B at 65 units: arch 0.98-1.03.  A whole stroke was right for
  C and D, where capping it thickened their bowl tops: the zone keeps those at their condensed_ae weight.
- s (built from its construction): its top and bottom are drawn lighter than its sides in E(M) (0.90 against
  0.88-0.96).  Stretched, they came out light: A 0.80/0.82 against sides 0.97, B 0.83/0.85 against 0.95, C 0.86/0.88
  against 0.94.  `lccondense.S_HBAR` shortens the counter ellipses UM and LM, solved to the sides (skeleton widths
  at the bowls' mid-heights): A 12.9, B 13.4, C 8.0, D 4.1 units.  Now A 0.96/0.98, B 0.95/0.97, C 0.93/0.95, D
  0.89/0.91; E and F were already even (0.87-0.89).  The spine is unchanged.
- LC_TIGHT B 0.572.  VERSION 1.011.

### Deeper notches in A and B (2026-10-29)
- User: the notches were clearer in A and B in main (1.0) than now; make them more visible.  1.0's were deeper and,
  with rounder bowls, opened wider (A b 14, p 33; B p 15.5 units).  Ours had become slits: the deepened edge ran
  along the bowl.
- `lccondense.NOTCH` is per series: A (0.40, 0.60), B (0.25, 0.40) strokes at the baseline / x-height (A 26/39, B
  22/35 units); others (0.10, 0.15) as before.
- (superseded in 1.013, below) `strokeop.deepen_notches`: the stem's edge runs to that depth.  The second edge leaves at NOTCH_ANGLE (45 degrees)
  to the baseline, towards the bowl, and ends where it first meets the arc (whether the point is inside the bowl's
  ellipse or not).  At least 0.15 rad of the arc must be left beyond (the squarer re-finds the end on the squared
  curve, and a shorter remnant ran backwards).  When the meeting point is closer than that to a piece's far end, the
  edge ends at the piece's end and the piece goes.  All the notches of a b d g m n p q r u in A and B now reach their
  depth; h has none at the x-height (its arch meets the ascender stem below it).
- VERSION 1.012.

### Notches with curved sides (2026-10-29)
- User, on 1.012: the curved side of the notches had become a straight diagonal.  `strokeop.deepen_notches` now
  redraws the bowl's curve from its bottom (or top) point to the stem as one elliptic arc.  The arc keeps the bowl's
  height and its level tangent at that point, and is as wide as it must be to meet the stem at the notch's depth.
  The depths are as in 1.012 (`lccondense.NOTCH`); NOTCH_ANGLE is gone.  VERSION 1.013.

### Matched and Natural versions of the lower case (2026-11-04)
- User: a version whose lower-case width and advance multipliers are FHWA's, and a version with natural widths and
  advances relative to the capitals.  `work/variant.py` names the version (`build1961.py <S> matched|natural`);
  the fonts are `Highway 61 Revisited Matched <S>` / `Natural <S>` (`Highway61RevisitedMatched-<S>` etc.).  E(M) is the
  reference for both and has no other version.
- First tried per letter (each letter's ink width and advance E(M)'s times FHWA's ratio for that letter).  The
  FHWA narrow series are not uniform scalings of ModE: core ratios in Series D run from s 0.67, z 0.71, r 0.73,
  t 0.74 to k 1.05, w 1.18.  User: one multiplier per width, no per-letter cases, and especially not FHWA's s and w.
- Matched (`lcmatch.py` -> `work/matched.json`): FHWA Series S 2000 over Series E Modified 2000, summed over a-z
  without s and w: ink widths B 0.5567, C 0.7522, D 0.8874, E 0.9258, F 1.1056; advances B 0.4900, C 0.6406, D
  0.7425, E 0.7600, F 0.9333.  One width factor f per series makes our ink-width sum (same letters) that multiple of
  E(M)'s, B 0.5343 C 0.7785 D 0.9316 E 0.9512 F 1.1584; then one spacing factor (as LC_TIGHT) makes the advance sum
  the second, B 0.5419 C 0.5606 D 0.5464 E 0.4668 F 0.5985 (within 0.1%).  Series A: B's f times 0.450/0.475, B's
  spacing factor, as in the main fonts.
- Then anchored absolutely (user: abcde in Matched was always a little narrower than FHWA's).  The ratio version
  inherits our E(M)'s 3.3% shortfall against ModE (s, w left out), so Matched ran about 3% short of FHWA in every
  series.  Now f and the spacing factor make our ink-width and advance sums equal FHWA's in cap heights (same letters):
  f B 0.5631 C 0.8149 D 0.9709 E 0.9952 F 1.2082; spacing B 0.5578 C 0.5805 D 0.5638 E 0.4820 F 0.6126 (sums within
  0.02%).  abcde's advances over FHWA's: B 1.017, C 1.000, D 1.008, E 0.998, F 0.962; FHWA widens single letters
  differently from its series average (F's b and d 1.20 of ModE, the average 1.11), which one factor cannot follow.
- Natural: `lccondense.F` (the capitals' 1961 factors) for the lower case, and the 1966 table scaled by the stroke
  only (no LC_TIGHT), as the capitals' table spaces are (superseded below: spaces in proportion to the letters).  `lcE.C_REF` follows that version's Series C factor
  (`lccondense.c_ref`), so the e's bar and a's bowl top are still full weight at Series C's narrowing.  The per-series
  tunings (S_SPINE, S_HBAR, F_HOOK, NOTCH...) are the main fonts' as they stand, not re-solved for the narrower
  widths.  Note: the Palo Alto Series C signs match the main fonts' C lower case (0.82), not Natural's 0.65.
- Both versions: no INVALID glyphs (strokecheck, `<S> matched|natural`); spacingcheck (`matched|natural`) has every
  table pair within a unit of the table as scaled.  `versionspecimen.py` -> `specimen/specimen-lc-versions.png`.

### Matched fonts not built for now (2026-11-07)
- User: stop generating the Matched fonts for now, keeping the code, so the glyph fixes can be merged before
  deciding about metric matching.  `otf/ttf/Highway61RevisitedMatched-*` removed from the repository; variant.py,
  lcmatch.py, matched.json and `build1961.py <S> matched` unchanged (A-F, EM).  versionspecimen.py leaves out the
  Matched rows when the fonts are not there.

### Series E B: smooth counter ends (2026-11-07)
- User (verify-EM-caps): the E(M) B's counters met their flats in sharp corners; the 1961 drawing (page 180) shows
  them running in smoothly, as the P's and R's do.  Only Series E (and so E(M)) had it: `dimE1.letter_B` ended
  each counter with one arc, G (86.2) upper and H (107.8) lower, centred at mid-height, but the counters are only
  145.6 and 188.6 tall, so the arcs were cut by the flats at about 30 degrees.  A-D and F use `_counter_end`.
- Now each end is the side arc with corner arcs tangent to the flat and to it (as `_counter_end`); the table has no
  corner radius, so `dimE1.BK` = (70, 85) units is fitted to the drawing with scanfit (upper half-height 72.8, lower
  94.3: the ends come out nearly semicircular, as drawn).  Worst distance to the drawn lines at the counter ends
  8.8 -> 3.3 (upper) / 2.6 (lower) units; all joins tangent (tancheck).  Only B in E, E(M) and their Matched fonts
  changes.  VERSION 1.017.

### g: the bowl's lower right, and the tail's inside (2026-11-07)
- User: the outside of the E(M) g's bowl at its lower right, where it meets the tail, is fuller in ours than in
  the 1966 drawing (the bowl is asymmetrical top to bottom and left to right).  Measured along rays from the bowl's
  middle: ours 2-5 units inside the scan elsewhere (printing spread), but 12 units outside it at about -50 degrees,
  just before the tail: the lower-right quarter (bottom point to BR2 4.94 at Byr2 1.69, inside the stem) was long
  and flat.  (Against the FHWA ModE g, ours is far the closer to 1966: tail median 1.6 / p95 5.4 units against
  5.4 / 12.4; FHWA's tail's inside is nearly straight and joins the stem lower.)
- lcfitall's least squares left BR2, Byr2 and the tail's inner ellipse TI where they started (as the t's iyr), so
  those six were fitted by Nelder-Mead on the same soft-l1 distance, from BR2 4.2, Byr2 2.2: BR2 4.534, Byr2 2.841,
  TI centre (1.442, 0.662), 2.003 x 2.336 (was (1.556, 1.280), 2.019 x 2.947: rounder, as the user's construction
  drawing suggested).  Fit p95 3.59 -> 3.00, max 14.0 -> 9.0, median 1.10 -> 1.02; the lower right now 0-3 units
  inside the scan like the rest, the junction where the drawing has it.  VERSION 1.016.

### t: the 1966 tail, a straight edge to a sharp point (2026-11-07)
- User (page 33 scan): the 1966 t's tail comes to a sharp point, its right edge a straight diagonal; ours had a
  curved right edge and a small flat top.  Ours was cut by a nearly level line (tth 4.9), the outer curve running
  round to it.  The 1966 cut is the right edge itself: on the scan about (3.69, 0.33) to (3.95, 2.03) squares, 81 deg.
- Refit with that cut (lcfitall.py t): 80.6 deg; fit p95 5.46 -> 4.03, max 17.3 -> 9.8.  But one inner ellipse
  turns upright before it meets the cut, which left a 13-unit flat at the tip, and holding its centre higher (to
  make a point) wrecked the fit (p95 9.8).
- `lcE.hook` with `iR`, `iyr` (t only): the counter is two quarter-ellipses sharing its bottom point, the stem side
  as before (ia, ib, icy) and the tail side its own quarter rising to a right extreme (iR, iyr) beyond the cut and
  above the tip; the steep cut crosses it rising, so the tail ends in a point.  The optimizer does not move iyr, and
  an extreme just beyond the cut (iR 4.31, iyr 2.66: p95 3.89, max 6.3) left the condensed narrow series' cut short
  of the curve (a ledge in B), so iR 5.0, iyr 3.8 are set by hand and the rest refitted: p95 3.98, max 10.7.
- `lccondense.CUT_TURN` for the t (A, B 25 deg, for the old level cut) removed.  `CUT_BACK['t']['B']` 8 units: at
  f 0.55 the remade cut still fell about 12 units right of the end of the counter's edge, leaving a short ledge
  (Matched B at f 0.563 met it).  Every series' t now ends in a point.  VERSION 1.015 (E(M) changes too).

### Natural version dropped (2026-11-07)
- User: not particularly useful or good-looking.  The Natural fonts, `lcnatural.py`, `natural.json` and the
  'natural' variant are removed; the entries below describe it as it was (its fonts are in git history).  Matched
  and Main are unchanged.

### Matched E(M) (2026-11-07)
- User: a Matched E(M) against FHWA Series E Modified 2000, as for the other widths.  "hedgerows" had shown that
  the E(M)/ModE difference is in the letters, not the spacing: gaps within a few units pair by pair (E(M)'s
  kerning there totals -6), ink 4079 against 4244 (h e d g 434-450 against 455 each, w 657 / 702, s 427 / 453).
  HighwayD98 and HighwayME98 (in the same publication) equal the 2000 fonts letter for letter, so the digital
  drawings date from 1998 or before; the user reports the 1983 edition's d is still 1966's narrow one.
- `build1961.py EM matched`: the E(M) lower case goes through `lccondense.series('EM')` (stroke V_EM, ey 0, k 1)
  instead of straight from lcE.  `lccondense.PROP['EM'] = False`: edges move by direction alone, so E(M)'s strokes
  stay as drawn (proportional evening at f 1 had changed letters by up to 6 units; by direction alone f 1 gives E(M)
  back, b and d notches 1-2 units deeper from NOTCH).  `strokeop.condense2(V=...)`: the source stroke given for E(M),
  where k = f makes it unrecoverable from gx and ey (passed for E(M) only: the masks beyond the cuts, made with the
  plain erosion, had used the inferred value, and the other fonts rebuild identically).
- lcmatch.py EM: f 1.051, spacing 1.0314 (on the table itself, E(M)'s stroke ratio being 1).  Ink and advance sums
  (no s, w) 1.0001 of ModE's; a-z 0.999, hedgerows 1.004, abcde 1.013.  No Natural E(M).

### Natural spacing in proportion to the letters (2026-11-04)
- User: Natural B very widely spaced.  The stroke-scaled table shrinks spaces by the stroke (B 0.64) while the letters
  shrink by the width factor (0.475 of the core): a-z space over ink width B 0.56, against E(M) 0.44 and Main B 0.29
  (capitals 0.25 in E, 0.36 in B by the same rule).  User: scale the lower-case spaces by the same factor as the
  letters.
- `lcnatural.py` -> `natural.json`: one spacing factor per series (on the stroke-scaled table, as LC_TIGHT) giving
  the a-z E(M)'s space/ink ratio 0.4416: A 0.939, B 0.798, C 0.924, D 1.014, E 1.097, F 1.170 (ratios 0.441-0.443).
  A solved on its own.  a-z lengths: A 10.42, B 11.96, C 15.38, D 18.74, E 22.26, F 25.90 cap heights (B was 12.90,
  E 21.64, F 24.73): B and C tighter, D-F looser, as E(M)'s lower case is spaced more loosely than FHWA's.

### u notch: junction probes (2026-11-04)
- User: Matched D's u had a much bigger notch than its n.  Notch depths (stem edge to where the bowl or arch meets
  it): n 50.8, u 104.2 at Matched D's f 0.971, against n 47.8, u 52.3 at f 0.95.  Not deepen_notches or the
  squarer: `strokeop._proportional` gave the u's outer bowl arc (the quarter from its bottom point up to the stem) a
  semi-axis of 117 instead of about 140, so it met the stem twice as high.
- Cause: the arc's probes near its ends (at 0.9 and 0.97 of its sweep, the latter counted thrice).  Beside the stem
  the ray from the bowl's end runs through the junction.  Up to f 0.955 it passed under the counter and crossed the
  whole letter (2.8 strokes: no stroke, weak, full-stroke amount); from 0.96 it met the counter at 1.1-1.2 strokes
  and was taken as a stroke to even out (25 units against 17 elsewhere on the arc), at full weight.  Series E's u
  had the same at f 1.0 exactly (Main and Natural E): the ray read just over a stroke, notch 60.3 against 52.2 at
  f 0.995.
- `strokeop.END_CAP`: a probe near an arc's end asks at most the thinning beyond a full stroke's that the arc's
  middle asks.  A junction's local thickening is no longer evened out, while a stroke heavy all along keeps its
  evening (a plain cap at the full-stroke amount made B's e sides 2.5 units heavy, undoing the 1.010 fix).
  Continuous in the measured widths; thinner strokes (the thinning at junctions) are untouched.  Sweeps of f over
  each series' range now change n and u notches smoothly; u is 3-5 units deeper than n in C, D, E (as in E(M):
  33.7 / 38.5, the 1966 drawings' own difference), 9 shallower in F, and A and B are set by NOTCH.
- Main fonts: hairline changes at the junctions of a b d e g h j m n p q r t u (largest the m's crotch, under about a
  unit along it), advances within 3 units; E's u notch 60.3 -> 52.9.  E(M) unchanged.  Matched and Main totals
  within 0.06% of before (factors not re-solved).  VERSION 1.014.

### Review feedback: dots, s, spacing, f, weight (2026-11-30)
A typographer's review (relayed by the user, from memory): the i/j dots too high in the narrow series and too low in
the wide; the s's diagonal should be steeper in the narrow series (and the letter narrower?); u v w x y z spaced too
loosely in Series E (and others?), other letters too tightly; the f's hook should be higher; Series B (and others?)
too heavy.  Capitals, figures, the E(M) lower case and E(M)'s spacing are unchanged (E(M)'s fonts differ only in the
timestamp and version).  VERSION 1.019.
- Dots: `lccondense.DOT_GAP` -> `strokeop.DOT_GAP`: the dot's bottom 39.0 units above the x-height (Series E's gap) in
  A-F, instead of its top on the ascender line.  Gaps were A 97 B 74 C 62 D 51 E 39 F 27 (E(M) 22, kept).  Dot tops
  now A 622 B 645 C 661 D 673 E 685 F 696.
- s: `lccondense.S_NARROW` (new; scales the s's width factor) with S_SPINE and S_THIN re-solved (scratch solver,
  least squares on angle, thickness, width; measured as the spine's slope between 0.44 and 0.56 of the height and
  its horizontal width across the middle times sin(angle)).  Width: s/o moves from E's as the capitals' S/O does (A
  0.924 B 0.932 C 0.950 D 0.953 E 0.960).  Angle: half way to the capital S's angle + 2.5 (E's s minus S): A 44.1 ->
  50.4, B 40.8 -> 48.2, C 30.4 -> 37.2, D 30.3 -> 31.6.  The whole way (A 56.7, B 55.6, C 44) was tried: the spine's
  straight part grew long and the s read as a zigzag, and C's broke.  E and F unchanged (F's capital S/O, 0.892,
  would have narrowed it 7%; not asked for).
- Spacing: optical allowances (`spacing.ALLOW_W` 0.5, `ALLOW_D` 130, `allowances`, `allow_em`).  Per letter side:
  0.5 x the mean depth over 48 levels of the x-height band from the extreme edge to the ink, capped at 130 (the j's
  left from its stem).  Target space = r (table + E(M) allowances) - series allowances; E(M) exact.  E(M)'s
  capitals' allowances are Series E's (vgeom), its lower case lcE's.  Effect at r = LC_TIGHT: diagonal and round
  pairs tighter, stem pairs looser, at the same a-z totals.  LC_TIGHT re-solved (lcspace.py): B 0.714 C 0.690 D 0.773
  E 0.584 F 0.826 (were 0.572 0.587 0.691 0.473 0.765).  The FHWA fonts were extracted again for this (fhwa2otf.py
  from the publication, pdftops).  spacingcheck max |.| <= 1.0 in every font.
- f: `lccondense.F_RAISE` / `lcE.FRAISE`: the hook's vertical parameters (hB hyl hyr icy ty) moved up 10.8 units, so
  its top is at 698.1 (ascender 690 + the o's overshoot 8.1) instead of 687.3, which was below the l's flat top (689-
  695).  The first reading, the hook's tip ending higher, was not taken up: the tip already sits higher in the narrow
  series (A 632, E 586), and a later cut (CUT_BACK) does not raise it.  E(M) keeps 687.3.
- Weight: `lccondense.LC_LIGHT` A, B 0.944 (lower-case stroke A 61.07, B 81.42).  Colour = a-z ink / (a-z advances x
  X) over A-Z ink / (A-Z advances x cap height): A 1.400 B 1.391 C 1.330 D 1.326 E 1.444 E(M) 1.154 F 1.314 before;
  `lccolor.py B` solves B to C/D/F's mean 1.323 (B now 1.321, A 1.355).  F_LC kept (re-solving it to FHWA's widths
  would have widened every other letter to make up the s); the spacing takes up what the letters lose.  FHWA's own
  fonts show the same pattern (B 1.347, E 1.399 against C-F 1.29-1.32); our lower-case strokes equal FHWA's lower-case
  to capital ratio.  Series E (1.444, from its tight spacing) is not lightened: the same rule would make its stroke
  about 8% lighter, giving up its E(M)-derived weight.  Offered to the user as an option (taken: below).
- `strokeop.deepen_notches`: a notch already exactly the wanted depth could measure a hair short and be redone
  without end (RecursionError at B's lighter stroke); compared with a 1e-6 tolerance.
- Not re-solved: the Matched version's factors (matched.json), and the per-series tunings made at the old A and B
  strokes (S_HBAR, F_HOOK, NOTCH, PLAIN_R, CUT_BACK).  strokecheck: no INVALID; the same "short" segment notes as
  before.

### Series E lighter, dots at FHWA ModE's gap (2026-11-30)
- User: lighten Series E the same way; the dots still look low, use the larger FHWA E(M) dot gap (judged
  uncontroversial, though it moves E(M)'s dot off the 1966 sheet).
- `lccolor.py E`: LC_LIGHT E 0.900 (stroke 106.73), colour ratio 1.444 -> 1.322.  E's s had gone to 28.8 degrees and
  0.84 of its spine weight: S_SPINE E -8.9 -> -30.5, S_THIN E 0.4 (31.5 degrees, 0.90 of before's thickness).
  LC_TIGHT E 0.584 -> 0.713 (lcspace.py; 18.322 against FHWA's 18.319 cap heights).
- `lcE.DOT_GAP` 62.9: FHWA Series E Modified 2000's i, dot bottom over stem top at equal cap height (its j 58.1; the
  other FHWA series B 111, C 97, D 85, E 75, F 68).  Applied in lcE.dims() to the i's and j's dot centres (so E(M)
  too) and kept by condense2 for the other series (strokeop.DOT_GAP via lccondense.dot_gap).  Dot tops: A 646 B 668
  C 685 D 697 E 696 F 720 E(M) 726 (FHWA ModE 702 at its cap height; our x-height is higher, 517.5 against 503.6).
- `punct.py`: the exclamation point's stem now runs to the cap line, as FHWA's do at every width (its dot gap is the
  i's).  As the i turned over it would have stood 726 high in E(M), above the capitals.
- lcverify.py needed scikit-image (not in the README's requirements; added).  verify-EM-lc.png now shows the E(M)
  dot above the 1966 drawing's.  VERSION 1.020.

### Clearance floor for the lower-case spacing (2026-11-30)
- User: in the 1.020 specimen r and s were very tight, touching in Series A.  Ink-to-ink distances, as fractions of
  n-n: A r-t, r-v, r-y, r-z 0.00 (1.018: 0.33-0.51), E r-t 0.07.  The allowances average each side's openness and
  do not see that the r's opening (under its arm) and the v's (beside its foot) are at different heights; at the
  x-height both reach their edges.
- `spacing.CLEAR_FLOOR`: no lower-case-table pair (any preceding row, lower-case following class) closer, ink to ink
  (shapely distance between the outlines, exact; a first version sampled horizontal profiles every 4 units and
  disagreed with spacingcheck by up to 5 units at the x's tips), than clear_em() times the series' n-n distance.
  clear_em() = 0.327: the 1966 table's least distance in E(M) (r-t), over its n-n.  Each (preceding char, class)
  space is raised to the least at which every member of the class clears it (bisection, `_space_for`).
- Series A had taken Series B's LC_TIGHT; with the allowances that left its a-z 2% shorter than in 1.018 and many of
  its pairs at the floor (c-a 0.32 of n-n, was 0.69).  It now has its own factor, solved (lcspace.py A) to keep the
  a-z length it had with B's factor before the allowances, `lcwidth.A_TOTAL` 6831/690.
- LC_TIGHT A 0.754, B 0.713, C 0.684, D 0.769, E 0.707, F 0.826.  Least distances now 0.32-0.35 of n-n in every
  series (r-s 0.47-0.54, was 0.48-0.60 in 1.018).  spacingcheck max |.| <= 1.0.  VERSION 1.021.

### Next steps
0. Lower case: harmonise shared dimensions (stem, overshoot, bowl family a/b/d/g/p/q), improve t, f, s; the user
   reviewed the first full set; their notches/joins list (a f h n r s t u) is fixed (2026-10-16).
1. (done) Spacing from the 1966/1983 tables.  Possible follow-up: punctuation and figure/letter pairs, which the
   tables do not cover.
2. (done) Series A.
3. Consider refactoring the per-page code into a shared library of constructions parameterised by series.
