# Demo explanation: a field of shapes (menu item "fields")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_fields.m` (card #1, menu item 10). The functions it shows were designed with Sean in `Documentation_VertexSkeleton_fields.md`; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-17, written 01:39, Claude (unattended run, Q171 A, D069). Section 2 is written from the demo as it runs; the pictures are drawn by the demo's own panel functions in one hidden run (2026-12-17). For Sean's review (T014).

## Review now
- **(Claude to user)** T014: run it, and judge the look and the order of the panels.

## 2. What to notice, panel by panel

**How to follow along:** seven panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_fields`. It plays in about 50 s, after about 1.5 s of preparing (one line in the Command Window says so).

**Colours:** each shape's original outline gray, its name above it; the shapes at the present value pale blue with dark blue edges; seeds (what is left of a shape at its last event) red dots; a shape that has become a line segment (B034) a red line.

**The field:** six shapes in two rows, each scaled so its larger side is 3 m, 0.8 m apart: a square, the L with unequal widths, and Claude's drawn tree (top row); the drawn horse, the drawn dog and the traced bush (bottom row). Shapes from the test list and drawn shapes, as Sean chose (Q173).

- **Panel 1, the field.** The six originals and their seeds. The L's seed is two points (its arms end as lines that shrink to their middles, B034).
- **Panel 2, one cut for all (14 steps, c from 0 to 1.5 m).** Every shape's walls move in by the same c; the thin ones vanish first (at the scale of the demo: the tree at 0.28 m, the horse 0.42 m, the dog 0.52 m, the bush 0.75 m), the square last (1.5 m). Each shape's number is its expansion e, negative once it is gone.

![Panel 2, step 7: at c = 0.69 m only the square (pale blue) and a sliver of the bush remain; the L's arms are red lines; e under each shape: 0.81, 0.56, -0.41, -0.27, -0.17, 0.06.](../Images/VSkel_demo_fields_panel2_step7.png)

- **Panel 3, one expansion for all (16 steps, e from 0 to 1.95 m, 1.3 times the largest final cut, Q175 B).** Every shape grows from its seed by the same e; thick shapes reach their original size later. The drawn shapes and the bush stop growing a few centimetres past their originals: their narrow gaps (between legs, between branches) close there, at each shape's first outward event, and past it their outlines would cross themselves (Q174 A). The square and the L grow on, and overlap.

![Panel 3, step 16: the square and the L grown far past their originals and overlapping; the tree, horse, dog and bush a little larger than their gray originals.](../Images/VSkel_demo_fields_panel3_step16.png)

- **Panel 4, Contact='merge'.** The same growth; shapes that touch are drawn as one shape, the union of their outlines. The square and the L become one outline.

![Panel 4, step 16: the square and the L drawn as one pale blue outline; the other four shapes apart.](../Images/VSkel_demo_fields_panel4_step16.png)

- **Panel 5, Contact='stop'.** The whole field stops at the first touch anywhere: from the step where the square and the L meet (e = 1.77 m), every later step shows the field as it was then. The line under the title gives both e asked for and e drawn.

![Panel 5, step 16: asked for e = 1.95 m, drawn at e = 1.77 m: the square and the L just touching, the others at their stopping sizes.](../Images/VSkel_demo_fields_panel5_step16.png)

- **Panel 6, one shape pruned by depth (4 steps, N = 0 to 3).** The tree grown back to full size from its skeleton pruned by N depths (`fcn_VSkel_shapeAtExpansion`, Sean's rule, D067-D068): one corner fewer per depth, sharp corners kept, and a pruned twig growing into a long spike (`Documentation_VertexSkeleton_research_pruneByDepth.md`).

![Panel 6, step 4: the tree pruned by 3 depths, grown back: 23 corners against the original's 26, with a long thin spike up and to the left where a twig was.](../Images/VSkel_demo_fields_panel6_step4.png)

- **Panel 7, summary.** The calls that make each panel, for copying.

**What to take away:** a field is drawn at one value in two ways, one cut for all or one expansion for all; where shapes meet they can overlap, merge, or stop the whole field.

## 3. Design choices
1. **Why scale every shape to 3 m?** So one cut or one expansion means the same to each; the thin shapes still vanish first because they are thin, not because they are small.
2. **Why only the square and the L grow far?** Shapes with narrow gaps stop at their first outward event (Q174 A). Without the stop they would cross themselves (the picture behind Q174 showed it); with it, they barely grow. This is the rule working; T014 asks whether the panels read well with it.
3. **Why is 'mergeSkeleton' not shown?** To keep the demo short: it finds a new skeleton for each joined shape at every step, so it is the slowest option; panel 4's text and the summary name it, and its test cases show it (TEST 20011 of `script_test_fcn_VSkel_fieldAtValue.m`). Whether it should get a panel is part of T014.

## Plan
1. ~~Build the demo (Q171 A), menu item 10.~~ 2026-12-17, between 1:28 and 1:39 AM.
2. ~~Run it hidden, pictures, section 2.~~ by 1:39 AM: 52 s, no warnings.
3. Sean runs it (T014).

## Tests for the user
- **T014** (2026-12-17, card #1) Setup: in MATLAB, from the repo's folder, run `script_demo_VSkel` and choose 10. Judge: does the order of the panels teach the idea (one cut, one expansion, then contact); do panels 3-5 read well when the detailed shapes barely grow (section 3, choice 2); are the e labels under the shapes in panel 2 clear; is panel 6's spike understandable; should 'mergeSkeleton' get a panel of its own?

## Open questions
(none open)

## Change log
- 2026-12-17 01:39, Claude: built and run hidden; section 2 written from the run, with six pictures.
