# Demo explanation: labels, the cut and expansion line, and growing outward (menu item "labels")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_labels.m` (W034, menu item 9). The label options themselves were designed with Sean in `Documentation_VertexSkeleton_labelOptions.md` (W020, D040-D045); this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-15 about 6:03 AM, Claude (unattended run; Q104 A: panels designed first, section 3, then built and run hidden). Section 2 is written from the demo as it runs; the pictures are snapshots of one hidden run (2026-12-15 06:02). For Sean's review (T012).

## Review now
- **(Claude to user)** T012: run it. Panel 4's numbers were fixed after the release (B032, Q124 B; section 2).

## 2. What to notice, panel by panel

**How to follow along:** six panels, with the buttons of the other menu demos along the bottom (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`). To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_labels`. It plays in about 55 s.

**Colours:** the shape as given is light gray with black walls; the skeleton found so far is orange; the shape at the current cut is pale blue with dark blue edges. Corner labels are orange, wall labels black. Below the drawing, in a fixed-width font, the line `c = ... m,  e = ... m`: the cut, and the expansion e = (the last event) - c. The x axis has no label, so that this line has its place; the y axis is labelled for both.

- **Panel 1, the labels.** The two rooms at cut 0: corners V₁ to V₁₂ outside the shape, walls E₁ to E₁₂. Their numbers follow the shape's list of corners after its clean-up.

![Panel 1: the two rooms in light gray, corner labels V1 to V12 in orange outside the corners, wall labels E1 to E12 in black beside the walls.](../Images/VSkel_demo_labels_panel1_step1.png)

- **Panel 2, labels held on the original shape (12 steps, cut 0 to 3 m).** The labels stay where they were while the shape shrinks inside them; the line below counts c up and e down without changing width. Labels crowd in the neck (V₁₀ with E₁₀, V₉ with E₈), as in the label design's Figure 5.

![Panel 2, step 12: the two rooms' full skeleton in orange, the last point in dark blue at (6, 2); the labels on the original corners and walls; below, c = 3.00 m, e = 0.00 m.](../Images/VSkel_demo_labels_panel2_step12.png)

- **Panel 3, labels riding on the shape (12 steps).** A random convex shape with 7 corners (`'random convex'`, `Seed=3`; last event at 3.12 m) with `LabelTracking='inherit'`: each label moves with its corner or wall; when corners merge, the one left keeps the smaller number, and a wall that vanishes takes its label with it (by step 6, E₅ and V₆ have gone).

![Panel 3, step 6: the random convex shape at a cut of 1.42 m, pale blue inside the gray original; corner labels V1 to V5 and V7 on the moving corners, wall labels E1 to E4, E6, E7 on the moving walls; below, c = 1.42 m, e = 1.70 m.](../Images/VSkel_demo_labels_panel3_step6.png)

- **Panel 4, a split (12 steps).** The two rooms with `'inherit'` and `LabelShrink=true`: at 0.5 m the neck closes and the shape splits; each room then shrinks to its own point, its labels getting smaller with it.
  Each wall keeps its own number after the split, even where two walls share a line: the rooms' tops (both on y = 4) read E₁₁ and E₇, the bottoms E₁ and E₅. Each room's side toward the neck is two edges, from the two walls above and below the neck: E₂ and E₁₀ on the left room, E₄ and E₈ on the right. (Fixed 2026-12-15, B032, Q124 B: before, an edge took the smallest number of any wall on its line, so both tops read E₇.)

![Panel 4, step 6: at a cut of 1.36 m the two rooms are two pale blue squares joined by a dark blue line where the neck was; labels on them, smaller than in panel 1; the left room's walls read E11, E12, E1, E2 and E10, the right room's E7, E6, E5, E4 and E8.](../Images/VSkel_demo_labels_panel4_step6.png)

- **Panel 5, growing outward (10 steps, from -1.00 m to +0.3 m).** The U, with its corner labels held on the original corners. At its first outward event, -1.00 m (`fcn_VSkel_polytopeFirstOutwardCut`), the gap of the U has closed to a slit; the line reads c = -1.00 m, e = 4.00 m. The demo starts there, since beyond it the grown outline would cross itself.

![Panel 5, step 1: the U grown outward by 1 m into a pale blue square from -1 to 7 in x and -1 to 6 in y, with a dark blue slit down from the top where the gap was; corner labels V1 to V8 on the original corners, inside; below, c = -1.00 m, e = 4.00 m.](../Images/VSkel_demo_labels_panel5_step1.png)

![Panel 5, step 10: the U shrunk by 0.3 m, pale blue inside its gray original, short orange skeleton stubs at each corner, labels V1 to V8 on the original corners; below, c = 0.30 m, e = 2.70 m.](../Images/VSkel_demo_labels_panel5_step10.png)

- **Panel 6, summary (assertion-evidence, card #7).** The claim, as the panel's first line: `fcn_VSkel_plotLabels` draws every label in this demo, and its options pick what is labelled and where the labels sit. The evidence: four tiles of the two rooms, each drawn by one call, with the options of that call under its title in a fixed-width font, ready to copy. Tile 1 is at cut 0 (`VertexLabels=true, EdgeLabels=true`: what is labelled). Tiles 2-4 are all at c = 1.0 m, after the split, so the only difference between them is where the labels sit: held on the original shape (`LabelTracking='original'`, with the c and e line), riding on the shrinking shape (`'inherit'`), and riding and shrinking with each piece (`LabelShrink=true`). The step line names the options not shown (`CutLabel` 'cut' or 'expansion' alone, `CutLabelFormat='worded'`, `CutLabelRange`) and points to `help fcn_VSkel_plotLabels`.

![Panel 6: four tiles of the two rooms. Tile 1, at cut 0, corner labels V1 to V12 and wall labels E1 to E12. Tiles 2 to 4, at a cut of 1 m, the two rooms shrunk to small pale blue squares joined by a dark blue line: in tile 2 the labels stay on the original outline and the line c = 1.00 m, e = 2.00 m sits below; in tile 3 the labels sit on the shrunk rooms; in tile 4 they are also smaller. Each tile's title names what it shows, with its options under it.](../Images/VSkel_demo_labels_panel6_step1.png)

**What to take away:** labels say which corner and wall is which; held on the original shape they never move, and riding on the shape they follow it through merges and splits, each wall keeping its own number. The c and e line says how far the shape has been cut, also below zero.

## 2a. The plan of the panels (written before the build, 2026-12-15 about 5:52 AM; kept as the design)

## 1. What it is for

**The question the demo answers:** how do I tell a reader which corner and which wall is which, and how far the shape has been cut, as the shape shrinks, and what does a negative cut (growing outward) look like?

The library can label corners (V₁, V₂, ...) and walls (E₁, E₂, ...), keep the labels on the original shape or let them ride on the shrinking shape, and print a line `c = ... m   e = ... m` (cut, and expansion: how far from the shape's last event) below the drawing. These options are shown today only in the label design file's GIFs (W020). Menu demos 1-8 teach every other option; this one teaches the labels.


Built like demos 6-8: `fcn_VSkel_demoPanels` with its buttons, each panel drawn by one function, steps where the shape moves. Shapes: `'two rooms'` (corners merge at 0.5 m, the neck becomes a line, the rooms finish at 2 and 3 m), `'random convex'` with `Seed=3` (7 corners, merging one or two at a time), and `'U'` (grown outward, its first outward event is at a cut of -0.5 m). Every label call is `fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, thisCut, ..., Axes=demoAxes)` on the demo's axes.

1. **Panel 1, the labels (1 step).** The two rooms with `VertexLabels=true, EdgeLabels=true` at cut 0: corners V₁ to V₁₂ in orange outside the shape, walls E₁ to E₁₂ in black outside. The narration: what the two kinds of label are, and that their numbers follow the shape's corner list after its clean-up.
2. **Panel 2, labels held on the original shape (about 12 steps).** `LabelTracking='original'`, `CutLabel='both'`: the shape shrinks from 0 to 3 m inside labels that stay where they were; the `c` and `e` line below counts c up and e down, never changing width. The narration names the line: c is the cut, e = (last event) - c.
3. **Panel 3, labels riding on the shape (about 12 steps).** The random convex shape with `LabelTracking='inherit'`: labels move with their corners and walls; when two corners merge, the one left takes the smaller number, and a vanished wall's label goes.
4. **Panel 4, a split (about 12 steps).** The two rooms with `'inherit'`: at 0.5 m the neck closes; both new corners keep the number of the corner that split; each room then shrinks to its own point. `LabelShrink=true` from step 1, so each room's labels get smaller with it, down to 7 points.
5. **Panel 5, growing outward (about 10 steps).** The U from a cut of -0.5 m (its first outward event: the gap of the U closes there) to +0.3 m: the c line shows negative cuts, e is larger than the last event. The narration: a negative cut grows the shape; the skeleton's paths run backward; past the first outward event (`fcn_VSkel_polytopeFirstOutwardCut`) the outward shape is no longer given by the skeleton, so the demo stops there.
6. **Panel 6, summary (1 step).** The options in a short list on the figure: `VertexLabels`, `EdgeLabels`, `LabelTracking` ('original' or 'inherit'), `LabelShrink`, `CutLabel` ('none', 'cut', 'expansion', 'both'), `CutLabelFormat` ('plain' or 'worded'), with the one-line call that makes each panel's picture, for copying. *(Replaced 2026-12-18 by four tiles under a claim, card #7, section 2: a text-only panel goes against the assertion-evidence format, Q185, D072.)*

**Before the figure opens:** the demo finds three skeletons (well under a second).

## 3. Design questions and choices
1. **Why these three shapes?** Each shows one behaviour without the others in the way: the convex shape shows merges only; the two rooms a split and the neck's line; the U the outward event. The two rooms are the label design's worst case for crowding (four corners merge at once in each room, Figure 7 of the design file), which is why panel 4 turns on `LabelShrink`.
2. **Why stop the U at -0.5 m?** Below its first outward event the shape grown by moving corners backward along their paths overlaps itself (the U's arms cross); the plotters warn there (D041). The demo shows only what is correct.
3. **Why the steps, not an animation?** As in demos 1-8: the reader can stop, step back and read the labels.

## Plan
1. ~~Design the panels (Q104 A).~~ 2026-12-15 about 5:52 AM.
2. ~~Build `script_demo_VSkel_labels.m`, menu item 9.~~ 2026-12-15 about 5:55 AM (a subagent, run and checked by Claude).
3. ~~Run it hidden, snapshots, section 2.~~ 06:03. The first run's snapshots showed the c and e line over the x-axis label and the summary running off the figure; both fixed and rerun.
4. Sean runs it (T012).

## Tests for the user
- **T012** (2026-12-15, W034) Setup: in MATLAB, from the repo's folder, run `script_demo_VSkel` and choose 9. Judge: can you follow which corner is which in panels 3 and 4 (panel 4: does each wall keeping its own number read well, section 2); is the c and e line clear; is panel 5's outward growth understandable; the orange corner labels sit on the orange skeleton lines in panel 3: readable enough? Anything to add to panel 6?
- **T015 (proposed; its line in the work queue's ID ledger is left for the records branch)** (2026-12-18, card #7) Setup: in MATLAB, from the repo's folder, run `script_demo_VSkel` once, then `demoStartPanel = 6; script_demo_VSkel_labels`. Judge: does the first line read as a claim, and do the four tiles show it without the text; are the options under each title easy to copy; are tiles 3 and 4 different enough to be worth two tiles; is anything missing that the old text list had (the step line now names `CutLabel` 'cut'/'expansion', `CutLabelFormat` and `CutLabelRange` only in words)?

## Open questions
(none open)

## Change log
- 2026-12-15 about 5:52 AM, Claude: first write, the panels planned (W034, Q104 A, D048).
- 2026-12-15 about 6:03 AM, Claude: built; section 2 written from the run with seven snapshots; the plan kept as section 2a. The U's first outward event is at -1.00 m, not the -0.5 the plan guessed.
- 2026-12-15 about 8:37 AM, Claude: B032 fixed (Q124 B, D052); panel 4's note and picture replaced from a new hidden run (54 s, no warnings); the other six pictures had the same pixels and were kept.
- 2026-12-18 18:43, Claude (with Sean's PhD student, card #7): panel 6 rebuilt as assertion-evidence: a claim line and four tiles of the two rooms, each titled with the options that drew it (section 2, T015). Checked in R2026a with the figure hidden: panel 6 alone, all six panels (46 s, no errors), and `<< panel` from panel 6 (the tiles go, panel 5 draws). Panel 6's picture replaced; the other pictures were kept.
- 2026-12-18 20:48, Claude (with the student): panel 6's tiles start right under the narration (its height measured from the text), so the empty band above them is gone; the plot axes' toolbar button, which then sat on tile 2's title, is hidden on panel 6 and shown again on panels 1-5. Rechecked: panel 6, `<< panel` (toolbar back on), all six panels (44 s, no errors); picture replaced.
