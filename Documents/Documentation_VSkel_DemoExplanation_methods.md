# Demo explanation: three ways to shrink a shape (menu item "methods")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_methods.m` (W025, menu item 8; Q054 A, Q059 B). Its design and the first measurements behind it are in `Documentation_VertexSkeleton_timingDemo.md`, sections 2 and 3; this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Claude (W025), for Sean's review (T009). Written from the demo as it runs, with its panels and steps; the figures are snapshots of one hidden run on Sean's computer.

## Review now
- **(Claude to user)** T009, below: run the demo from the menu and judge it. Panel 4 is the honest one: on time alone, `polybuffer` beats the skeleton for the first few hundred cuts.

## 1. What it is for

**The question the demo answers:** how does the vertex skeleton compare with the other usual ways of shrinking a shape, in what it gives and in time?

The three ways, on the library's `'showcase floor plan'` (20 × 14 m, 23 corners, 11 events):
- **(S) the skeleton:** found once, then reused at each cut by moving each corner along its path.
- **(P) `polybuffer`:** MATLAB's own polygon offset, from scratch at each cut, with mitered corners as the skeleton gives.
- **(I) an image:** the shape drawn into pixels, then eroded with a disk of the cut's radius at each cut (`imerode`). This is the "common way" the README names.

Demo 7 (timing) answers a narrower question: reusing skeletons found beforehand, against finding them again. This demo sets the skeleton beside the tools a reader would otherwise use.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 6 panels. Buttons run along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`); the arrow keys, space, minus and plus do the same. To open the demo at a given panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_methods`.

**Before the figure opens:** the demo prints one line and is busy for several seconds while it times the three ways and makes the images. Every time in the narration is measured during that run, on the computer running it.

**Colours:** the original area is light gray with black walls, and the skeleton is orange. The shape at a cut by the skeleton is pale blue with dark blue edges; `polybuffer`'s shape is dashed red, and the image's pixels are green.

- **Panel 1, the three ways and the shape**, with its skeleton.
- **Panel 2, (S) against (P) at a cut of 1.0 m.** The two outlines lie on top of each other: areas 37.265103 m² both, a difference of 2e-9 m². One difference shows that the area alone hides: the corridor and the thin wing have closed into **line segments**. The skeleton keeps these (drawn thick: two walls pressed together), and they are the middle of the walkway (demo 5). `polybuffer` drops them, because a polygon has no zero-width parts.

![Panel 2: the floor plan at a cut of 1.0 m; the skeleton's shape (pale blue, dark blue edges) and polybuffer's (dashed red) lie on top of each other in the room and the two halves of the hall; the corridor and the wing are thick blue lines, which polybuffer does not have.](../Images/VSkel_demo_methods_panel2_step1.png)

- **Panel 3, (I) the image (3 steps: 0.10, 0.05 and 0.02 m pixels).** The eroded image (green) sits under the skeleton's shape (blue edges). Erosion by a disk keeps every point at least the cut from every wall: that is the **rounded** offset, not the mitered one. So the image bulges past the skeleton's sharp corners where walls meet inward, most clearly in the narrow neck between the two notches. The narration gives both exact areas, mitered 37.265 m² and rounded 37.851 m² (`polybuffer` with round corners). It then gives the image's error against each. In Claude's runs, at 0.10, 0.05 and 0.02 m pixels the image was +8.7%, +5.0% and +2.9% from the mitered area, and +7.0%, +3.4% and +1.3% from the rounded one. So part of the image's error is its pixels, and part is that it computes a different shape.

![Panel 3, step 1: the eroded image at 0.10 m pixels (green), with the skeleton's shape in dark blue edges; the green fills a little more than the blue near the inward corners, and bridges the neck between the notches.](../Images/VSkel_demo_methods_panel3_step1.png)

![Panel 3, step 3: the same at 0.02 m pixels: the green follows the blue closely, except for the rounded neck between the notches.](../Images/VSkel_demo_methods_panel3_step3.png)

- **Panel 4, total time against the number of cuts (log-log).** The lines come from the times measured in this run. Way (S) has two lines:
  - solid: moving the corners only (the shape as corners plus the edge list the skeleton already has);
  - dash-dot: also tracing the edges into closed loops (`fcn_VSkel_polytopeLoopsFromFaces`), the form `polybuffer` gives.

  Circles mark where the (S) lines cross (P). **On time alone, `polybuffer` is quicker for the first few hundred cuts.** In three of Claude's runs, (S) passed (P) after about 370 to 870 cuts with corners only, and 450 to 1,600 with loops. (S) beat (I) from the first or second cut.

![Panel 4: total time against number of cuts, both log scales; the two blue (S) lines start flat at the skeleton's one-time cost (about 0.05 to 0.09 s), the red dashed (P) line starts far lower and rises, crossing the blue lines (circles) at several hundred to about a thousand cuts; the green dotted (I) line is far above all.](../Images/VSkel_demo_methods_panel4_step1.png)

- **Panel 5, what only the skeleton gives (11 steps).** One step per event, each at its exact cut, with what happened. For example: the two notch tips meet at 0.3162 m (1/√10), the corridor closes at 0.5000 m, and the last piece shrinks to a point at 4.0000 m. The outlines at earlier events stay as thin light blue lines. `polybuffer` and the image answer "what is the shape at cut c?"; to find when the corridor closes, they would have to search over c.

![Panel 5, step 6: the floor plan with the outlines at the first five events in light blue and the shape at event 6 (cut 1.7434 m) in pale blue with dark blue edges: the room a square, the corridor and wing thick lines, the hall's halves thin wedges.](../Images/VSkel_demo_methods_panel5_step6.png)

- **Panel 6, summary.** The skeleton and `polybuffer` give the same exact mitered shape. The image gives the rounded shape, off by its pixels, and is the slowest per cut. For fewer cuts than the crossing point, `polybuffer` is quicker. What only the skeleton gives is every event's exact cut and every corner's path, found once.

![Panel 6: the floor plan with its skeleton and the shape at 1.0 m, under the summary text.](../Images/VSkel_demo_methods_panel6_step1.png)

**What to take away:** use the skeleton when the events, the paths or very many cuts matter, and `polybuffer` for the shape at a few cuts. An image is slower than both and gives a rounded shape; its error is several per cent at practical pixel sizes.

## 3. Design questions and choices

1. **Why show that `polybuffer` wins at first?** Sean asked what the advantages are "in terms of time" (design file, section 1). The design file found (section 3, item 2) that a pure time race against MATLAB's own offset shows the skeleton losing for ordinary use. The demo says so, and points to what the skeleton gives that the others do not.
2. **Why two (S) lines?** Moving the corners is all that reuse needs, since the skeleton already lists each piece's edges. But `polybuffer` returns closed loops, and tracing the skeleton's edges into loops roughly doubles the per-cut time. Showing both keeps the comparison fair either way. Whether that tracing could be made quicker is a question for the code, not the demo.
3. **Why the rounded offset in panel 3?** Without it, the image's whole error looks like pixel error. Comparing with `polybuffer`'s round-cornered offset splits the error into pixels and the corner shape (D036 explains the mitered offset).
4. **Why are the times so different between runs?** One `polybuffer` call or one reuse takes about 0.1 ms, near what the timer can resolve; each is timed over 50 cuts and averaged. The image's single erosions are timed once each and are the noisiest (the 0.10 m erosion sometimes took longer than the 0.05 m one). The demo measures every run and states no fixed time. In one earlier run (before the corners-only line was added), the reuse with loops took 0.29 ms per cut against `polybuffer`'s 0.22 ms, so that line never passed (P) at all.
5. **Why does the demo need the Image Processing Toolbox?** Only for (I): `imerode` and `strel`. The shape is drawn into pixels with `polyshape`'s `isinterior`, which needs no toolbox. Without the toolbox, panel 3 says so and the rest plays.

**Left out on purpose:**
- **Clearance at every point** (the distance to the nearest wall, read from the skeleton): named in the design, not drawn; demo 5's walkway shows the paths.
- **A distance transform** (`bwdist` once, then a threshold per cut) for the image way: quicker per cut than eroding (design file, section 2), but it still gives the rounded shape with pixel error.

## Plan
1. ~~The demo (W025, demo 8).~~ Done 2026-12-14.
2. ~~This explanation.~~ Draft 2026-12-14.
3. Sean runs it from the menu (T009).

## Tests for the user
- **T009** (2026-12-14, W025) Run `script_demo_VSkel` from the repo root, choose 8 in its menu, and let the demo play (about 50 s, after a few seconds of preparation). Code has already checked that it runs with no errors or warnings, that every time is measured in the run, and that the skeleton's and `polybuffer`'s areas agree. Please judge:
  - Is the story fair to all three ways, especially panel 4, where `polybuffer` wins at first?
  - Are the two (S) lines in panel 4 clear, or is one enough?
  - Does panel 3 make the rounded-against-mitered point clearly?
  - Is the pace right?

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W025), from the demo's logged narration and snapshots of hidden runs.

## Sources
- `DemoScripts/script_demo_VSkel_methods.m` and its logged narration (four hidden runs, 2026-12-14 from about 5:45 PM to 5:53 PM).
- `Documents/Documentation_VertexSkeleton_timingDemo.md`, sections 2 and 3 (the probes, Q054 A, Q059 B).
