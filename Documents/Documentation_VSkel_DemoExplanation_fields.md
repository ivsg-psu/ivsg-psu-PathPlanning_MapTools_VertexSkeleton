# Demo explanation: a field of shapes (menu item "fields")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_fields.m` (card #1, menu item 10). The functions it shows were designed with Sean in `Documentation_VertexSkeleton_fields.md`; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-17, written 01:39, Claude (unattended run, Q171 A, D069). Section 2 is written from the demo as it runs; the pictures are drawn by the demo's own panel functions in one hidden run (2026-12-17). Changed 2026-12-26 after Sean's review (T014; Change log).

## Review now
- **(Claude to user)** T014b: panels 3 and 6, changed after the review of 2026-12-26.

## 2. What to notice, panel by panel

**How to follow along:** seven panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_fields`. It plays in about 50 s, after about 1.5 s of preparing (one line in the Command Window says so).

**Colours:** each shape's original outline dark gray, its name above it, its vertex skeleton very light gray; the shapes at the present value pale blue with dark blue edges, or **tan once a shape has stopped growing**, with a red ring where its own outline met itself; seeds (what is left of a shape at its last event) red dots; a shape that has become a line segment (B034) a red line.

**The field:** six shapes in two rows, each scaled so its larger side is 3 m, 0.8 m apart: a square, the L with unequal widths, and Claude's drawn tree (top row); the drawn horse, the drawn dog and the traced bush (bottom row). Shapes from the test list and drawn shapes, as Sean chose (Q173).

- **Panel 1, the field.** The six originals, their skeletons and their seeds. The L's seed is two points (its arms end as lines that shrink to their middles, B034).

![Panel 1: the six shapes with dark gray outlines, each with its skeleton in very light gray and its seed as a red dot.](../Images/VSkel_demo_fields_panel1_step1.png)

- **Panel 2, one cut for all (14 steps, c from 0 to 1.5 m).** Every shape's walls move in by the same c; the thin ones vanish first (at the scale of the demo: the tree at 0.28 m, the horse 0.43 m, the dog 0.52 m, the bush 0.75 m), the square last (1.5 m). Each shape's number is its expansion e, negative once it is gone.

![Panel 2, step 7: at c = 0.69 m only the square (pale blue) and a sliver of the bush remain; the L's arms are red lines; e under each shape: 0.81, 0.56, -0.41, -0.27, -0.17, 0.06.](../Images/VSkel_demo_fields_panel2_step7.png)

- **Panel 3, one expansion for all (16 steps, e from 0 to 1.95 m, 1.3 times the largest final cut, Q175 B).** Every shape grows from its seed by the same e. **Why do some stop and others not?** Two different shapes may overlap, but one shape may not cross itself. The tree, horse, dog and bush each have a narrow gap of their own (between two twigs, the tail and a leg, two legs, two lobes). Soon after they pass their original size that gap closes, and one step further the outline would cross itself, so they stop there (their first outward event, Q174 A): they turn tan, the ring shows the gap, and the label says at which e. The square and the L have no such gap, so nothing stops them, and they grow on and overlap each other.

![Panel 3, step 8: at e = 0.91 m the square and the L are still smaller than their originals and pale blue; the tree, horse, dog and bush are tan, each with a red ring where a gap closed, stopped at e = 0.37, 0.47, 0.57 and 0.86.](../Images/VSkel_demo_fields_panel3_step8.png)

![Panel 3, step 16: the square and the L grown far past their originals and overlapping; the other four tan, as in step 8.](../Images/VSkel_demo_fields_panel3_step16.png)

- **Panel 4, Contact='merge'.** The same growth; shapes that touch are drawn as one shape, the union of their outlines. The square and the L become one outline. The tan shapes have stopped as in panel 3.

![Panel 4, step 16: the square and the L drawn as one pale blue outline; the other four shapes tan.](../Images/VSkel_demo_fields_panel4_step16.png)

- **Panel 5, Contact='stop'.** The whole field stops when any two different shapes first touch: from the step where the square and the L meet (e = 1.77 m), every later step shows the field as it was then. The line under the title gives both e asked for and e drawn.

![Panel 5, step 16: asked for e = 1.95 m, drawn at e = 1.77 m: the square and the L just touching, the others tan at their stopping sizes.](../Images/VSkel_demo_fields_panel5_step16.png)

- **Panel 6, one shape pruned by depth (6 steps, N = 0, 1, 2, 3, 6, 12).** Left, the tree and its full skeleton, the paths that pruning by N depths removes in red. Right, the skeleton that is left, and the tree grown back from it to full size, the regrown paths dotted (`fcn_VSkel_shapeAtExpansion`, Sean's rule, D067-D068). **Why does a small N change so little?** A depth is the stretch of cut between two events, and the tree's events come close together: its first 12 all happen in the first 0.09 m of cut, of 0.28 m. So N = 2 removes only the first 0.05 m, a short stub at every corner. From the end of each stub the corner grows back in the same straight line, to exactly where it was. Only corners that had already merged within the pruned cut are lost: two (or more) grow back as one, which often makes a long spike, and sometimes just a blunter end (`Documentation_VertexSkeleton_research_pruneByDepth.md`).

![Panel 6, step 4 (N = 3): left, the tree with short red stubs at every corner and two twigs mostly red; right, the tree grown back, a long thin spike where one twig was and a blunt end where another was; 23 corners of 26.](../Images/VSkel_demo_fields_panel6_step4.png)

![Panel 6, step 6 (N = 12): left, all the twigs' and branches' skeletons red; right, the trunk as before, with three long spikes in place of the branches; 14 corners of 26.](../Images/VSkel_demo_fields_panel6_step6.png)

- **Panel 7, summary.** The calls that make each panel, for copying.

**What to take away:** a field is drawn at one value in two ways, one cut for all or one expansion for all; where shapes meet they can overlap, merge, or stop the whole field.

## 3. Design choices
1. **Why scale every shape to 3 m?** So one cut or one expansion means the same to each; the thin shapes still vanish first because they are thin, not because they are small.
2. **Why only the square and the L grow far?** Shapes with narrow gaps stop at their first outward event (Q174 A). Without the stop they would cross themselves (the picture behind Q174 showed it); with it, they barely grow. This is the rule working; Sean's review found it confusing until the stopped shapes were marked (panel 3).
3. **Why is 'mergeSkeleton' not shown?** To keep the demo short: it finds a new skeleton for each joined shape at every step, so it is the slowest option; panel 4's text and the summary name it, and its test cases show it (TEST 20011 of `script_test_fcn_VSkel_fieldAtValue.m`). Whether it should get a panel is part of T014.

## Plan
1. ~~Build the demo (Q171 A), menu item 10.~~ 2026-12-17, between 1:28 and 1:39 AM.
2. ~~Run it hidden, pictures, section 2.~~ by 1:39 AM: 52 s, no warnings.
3. Sean runs it (T014).

## Tests for the user
- **T014b** (2026-12-26, card #1) Setup: in MATLAB, from the repo's folder, run `script_demo_VSkel` and choose 10. Judge: is it now clear in panel 3 why some shapes stop and others go on; does panel 6, with the skeleton before and after, make the pruning understandable (pass or fail); are the skeletons light enough behind the outlines?

## Open questions
(none open)

## Change log
- 2026-12-17 01:39, Claude: built and run hidden; section 2 written from the run, with six pictures.
- 2026-12-26 01:34, Sean (chat, T014): show the vertex skeleton in every panel, very light gray, with darker outlines; panel 3: "Why are the other shapes stopped? The difference in behavior between the shapes is very confusing. The same confusion occurs in Panel 4's steps"; panel 6: "very unclear because vertex skeleton's before and after are not shown ... Sean would like to see the actual skeleton before assessing this panel as pass/fail".
- 2026-12-26 01:49, Claude: done. Skeletons in panels 1-6 and darker outlines; stopped shapes tan, with a ring and their e; panel 6 side by side, before and after, up to N = 12. Section 2 rewritten, pictures replaced. T014b.
