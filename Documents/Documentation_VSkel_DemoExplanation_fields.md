# Demo explanation: a field of shapes (menu item "fields")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_fields.m` (card #1, menu item 10). The functions it shows were designed with Sean in `Documentation_VertexSkeleton_fields.md`; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-17, written 01:39, Claude (unattended run, Q171 A, D069). Section 2 is written from the demo as it runs; the pictures are drawn by the demo's own panel functions in one hidden run (2026-12-17). Changed 2026-12-26 after Sean's three reviews (T014, T014b, T014c; Change log).

## Review now
- Nothing: T014c passed 2026-12-26 03:42 (Change log).

## 2. What to notice, panel by panel

**How to follow along:** eight panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_fields`. It plays in about 60 s, after about 4 s of preparing (one line in the Command Window says so).

**Colours:** each shape's original outline dark gray, its name above it, its vertex skeleton very light gray; the shapes at the present value pale blue with dark blue edges; seeds (what is left of a shape at its last event) red dots; a shape that has become a line segment (B034) a red line; open space pale yellow (panel 2); pruned branches red (panel 7).

**The field:** six shapes in two rows, each scaled so its larger side is 3 m, 0.8 m apart: a square, the L with unequal widths, and Claude's drawn tree (top row); the drawn horse, the drawn dog and the traced bush (bottom row). Shapes from the test list and drawn shapes, as Sean chose (Q173).

- **Panel 1, the field.** The six originals, their skeletons and their seeds. The L's seed is two points (its arms end as lines that shrink to their middles, B034).

![Panel 1: the six shapes with dark gray outlines, each with its skeleton in very light gray and its seed as a red dot.](../Images/VSkel_demo_fields_panel1_step1.png)

- **Panel 2, the horse in a box (16 steps, grown by 0 to 0.9 m).** Sean's idea (2026-12-26): a shape grows exactly as the open space around it shrinks. The open space between the horse and the box is yellow; its walls, the horse's and the box's, all move into it at the same speed. The light gray lines are the paths its corners follow: the vertex skeleton of the open space. Corners merge, the gaps between the legs fill, and the horse goes from 49 corners to 23 or so. Nothing has to stop. In the library's functions the box is so far away that it plays no part (`fcn_VSkel_openSpaceSkeleton`); followed far enough, the horse settles into a polygon of 14 corners that only gets larger (`Documentation_VertexSkeleton_research_openSpace.md`).

![Panel 2, step 8: the horse grown by 0.42 m, pale blue, inside a yellow open space that has drawn back from the box; 26 corners, the legs' gaps filled.](../Images/VSkel_demo_fields_panel2_step8.png)

- **Panel 3, one cut for all (14 steps, c from 0 to 1.5 m).** Every shape's walls move in by the same c; the thin ones vanish first (at the scale of the demo: the tree at 0.28 m, the horse 0.43 m, the dog 0.52 m, the bush 0.75 m), the square last (1.5 m). The number under each shape is its expansion e, negative once it is gone.

![Panel 3, step 7: at c = 0.69 m only the square (pale blue) and a sliver of the bush remain; the L's arms are red lines; e under each shape: 0.81, 0.56, -0.41, -0.27, -0.17, 0.06.](../Images/VSkel_demo_fields_panel3_step7.png)

- **Panel 4, one expansion for all (16 steps, e from 0 to 1.95 m, 1.3 times the largest final cut, Q175 B).** Every shape grows from its own seed by the same e. Thin shapes reach their original outline first and grow on through the open space, as in panel 2; thick ones reach theirs later. Shapes that meet overlap. The sharpest tips (the tree's top) grow out of the picture.

![Panel 4, step 13: at e = 1.56 m the square is just past its original size, while the tree, horse, dog and bush have grown into large plain shapes that overlap their neighbours.](../Images/VSkel_demo_fields_panel4_step13.png)

- **Panel 5, Contact='merge'.** The same growth; shapes that touch are drawn as one shape, the union of their outlines. At the end all six are one.

![Panel 5, step 16: all six shapes merged into one pale blue outline.](../Images/VSkel_demo_fields_panel5_step16.png)

- **Panel 6, Contact='stop'.** The whole field stops when any two shapes first touch (at e = 0.83 m); every later step shows the field as it was then. The line under the title gives both the e asked for and the e drawn.

![Panel 6, step 16: asked for e = 1.95 m, drawn at e = 0.83 m.](../Images/VSkel_demo_fields_panel6_step16.png)

- **Panel 7, pruning (3 steps, N = 0, 1, 2).** Left, the tree's skeleton, light gray, with the branches that N levels of pruning remove in red. One level is every branch from a corner of the shape to the first junction. Right, the shape rebuilt from what is left (`fcn_VSkel_shapeFromPrunedSkeleton`), over the original outline. N = 1 gives almost the whole tree back (99.9% of the area; a twig's end is closed by a flat wall, Q190 A); N = 2 has cut off the twigs, the branches and the trunk below them, and gives a small block (39.9%). At N = 3 nothing is left.

![Panel 7, step 2 (N = 1): left, the tree with a red branch at every corner; right, the rebuilt tree, almost the original.](../Images/VSkel_demo_fields_panel7_step2.png)

![Panel 7, step 3 (N = 2): left, all but a short piece of the skeleton red; right, a block in the middle of the tree.](../Images/VSkel_demo_fields_panel7_step3.png)

- **Panel 8, a visual summary.** Four claims, each with its picture and a number that shows it: one cut for all makes the thin shapes vanish first; a shape grows as the open space around it shrinks (the grown horse has the same area as MATLAB's own `polybuffer` gives, to 0.001%); where grown shapes meet, you choose (overlap, merge or stop, on the horse and the dog); and the outer branches carry little of the shape (all 26 of the tree's corner branches pruned, 99.9% of the area comes back). The numbers are worked out as the demo runs.

![Panel 8: four pictures. The field cut by 0.69 m, with the tree, horse and dog gone; the horse grown by 0.42 m in its open space; the grown horse and dog overlapping, merged, and stopped at the first touch; the tree with its corner branches red, beside the tree rebuilt without them.](../Images/VSkel_demo_fields_panel8_step1.png)

- **After the demo,** when its figure is closed, the Command Window shows where the demo script is and the call behind each panel, ready to copy.

**What to take away:** a shape shrinks along its own skeleton and grows along the skeleton of the open space around it. A field is drawn at one value in two ways, one cut for all or one expansion for all; where shapes meet they can overlap, merge, or stop the whole field.

## 3. Design choices
1. **Why scale every shape to 3 m?** So one cut or one expansion means the same to each; the thin shapes still vanish first because they are thin, not because they are small.
2. **Why is the box so near in panel 2?** So that both can be seen moving. Until the two meet, the box makes no difference to the horse.
3. **Why is 'mergeSkeleton' not shown?** To keep the demo short: it finds a new skeleton for each joined shape at every step, so it is the slowest option; panel 5's text names it, and its test cases show it (TEST 20011 of `script_test_fcn_VSkel_fieldAtValue.m`).

## Plan
1. ~~Build the demo (Q171 A), menu item 10.~~ 2026-12-17, between 1:28 and 1:39 AM.
2. ~~Run it hidden, pictures, section 2.~~ by 1:39 AM: 52 s, no warnings.
3. ~~Sean runs it (T014).~~ Passed 2026-12-26 03:42 (T014c).

## Tests for the user
(none open)

## Open questions
(none open)

## Change log
- 2026-12-17 01:39, Claude: built and run hidden; section 2 written from the run, with six pictures.
- 2026-12-26 01:34, Sean (chat, T014): show the vertex skeleton in every panel, very light gray, with darker outlines; panel 3: "Why are the other shapes stopped? The difference in behavior between the shapes is very confusing. The same confusion occurs in Panel 4's steps"; panel 6: "very unclear because vertex skeleton's before and after are not shown ... Sean would like to see the actual skeleton before assessing this panel as pass/fail".
- 2026-12-26 01:49, Claude: done. Skeletons in panels 1-6 and darker outlines; stopped shapes tan, with a ring and their e; panel 6 side by side, before and after, up to N = 12. Section 2 rewritten, pictures replaced. T014b.
- 2026-12-26 02:55, Sean (chat, T014b): panel 6's N = 1 "should prune ALL branches of the vertex skeleton that go from a vertex to a junction"; its skeleton should not have the outline's colour; in panel 3 "no shape may cross itself" is "an odd statement", and he proposed the skeleton of the open space around the horse as the way to grow it.
- 2026-12-26 03:30, Claude: done (Q189 A, Q190 A). New panel 2, the horse in a box; no shape stops; panel 7 prunes whole branches and rebuilds with flat ends; eight panels. Section 2 rewritten, pictures replaced. T014c.
- 2026-12-26 03:38, Sean (chat, T014c): the last panel "should be a visual summary of the main points made in the demo, not a text listing", with subplots that show the "proof" of the key points; the text is printed "to the MATLAB console after the demo is over", pointing to the demo script.
- 2026-12-26 03:42, Claude: done: panel 8 as four pictures, the calls printed after the demo. Sean, from the picture, 03:42: "I think the panel looks good, even the 'meet' one! Approve." T014c closed as passed: the summary was the only point he raised in the third look.
