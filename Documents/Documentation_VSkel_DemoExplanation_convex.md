# Demo explanation: what the vertex skeleton is, on a convex shape (menu item "convex")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_convex.m` (W019, item 1 of Sean's list). How the shrinking works is in the README, section "How the Shrinking Works"; this file points there instead of repeating it. Written for students who want to understand what the demo is trying to show.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019; panels W024). Written from the demo as it runs today, with its panels and steps; the figures are snapshots of it.

## Review now
- **(Claude to user)** Nothing to decide. New in this version, for Sean's eye when he next runs it: panel 9, the shape at a cut as a polytope structure from `fcn_VSkel_polytopeShrinkFromEdges`, which replaces the old menu demo 7 (Q040 A).

## 1. What it is for

**The question the demo answers:** what is the vertex skeleton, and why is it worth computing?

Sean's list for this demo (W019, 2026-12-13): the skeleton is where vertices migrate under erosion; different edges eroded at the same value make corners move at different speeds; the skeleton is exact, not an approximation; it rests on inscribed circles fixed by three constraints; it is a one-time calculation that predicts the shape at any later cut with little recalculation; and the animation tool points out key events, pausing differently at each.

A convex shape is the simplest place to see all of this: it never splits, so every event is the same kind (an edge vanishing as its two corners meet).

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 11 panels, with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). The bold line at the top says where you are: "Panel 10 of 11, step 45 of 54". To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 7; script_demo_VSkel_convex`.

**Colours:** the original shape's area is light gray with black walls; the shape at a cut is blue (light blue inside, dark-blue edges); the skeleton is orange; the event circles are dashed green.

The shape is the library's test shape `'goofy polytope'`: six corners, walls of very different lengths.

1. **Panels 1 and 2:** the goal, then the shape with its six corners as dots.
2. **Erosion (panel 3, 8 steps).** Every wall moves inward by the same distance, the cut: one more outline at each step, 0.5 m, 1 m, 1.5 m ... 4 m. The corners slide inward as the walls move.
3. **The skeleton (panel 4).** Joining each corner to where it went gives the vertex skeleton (orange). The shape changes at four events, at cuts 1.324, 2.477, 4.098 and 4.189 m; at each, two corners meet and the wall between them vanishes, until the last three meet at one point.
4. **Corners move at different speeds (panel 5).** Every wall moves 1 m per m of cut, but a corner moves along its path at 1/sin(half its angle): 1.41 at the right-angled corner, up to 1.90 at the sharpest one, and 1.00 where two walls are almost in line. That is why some walls shrink faster than others and vanish first.
5. **Exact, not an approximation (panel 6).** At a cut of 2 m (the blue shape), every corner of the shrunk shape is measured to be 2 m from the nearest original wall, to rounding (9e-16 m in Claude's hidden run). Between events, everything moves in straight lines, so each event is solved exactly; there is no grid and no sampling, unlike an image erosion or a buffer computed by `polybuffer`.
6. **Each event is a circle touching three walls (panel 7, one circle per step).** Where two corners meet, the meeting point is the same distance (the cut) from three walls: the wall that vanished and its two neighbours. A circle of that radius, centred there, touches all three. A circle in the plane has three unknowns (x, y and radius) and each wall it touches gives one linear equation, so three walls fix it. Steps 1 to 4 add the circles of radius 1.32, 2.48, 4.10 and 4.19 m; the last is the largest that fits inside the shape.
7. **Found once, then any cut is quick (panel 8, 20 steps).** The skeleton is the slow part, done once; then the shape at any cut is each corner moved along its path. The demo times both on the user's computer and shows the numbers; the steps then sweep through every tenth of the 200 cuts. In Claude's hidden run (2026-12-14 10:04, with a second MATLAB busy alongside) the skeleton took 0.05 s, then 200 cuts with `fcn_VSkel_polytopeShrinkFromEdges_fast` took 0.020 s in all, 0.10 ms each.
8. **In your own code (panel 9).** `fcn_VSkel_polytopeShrinkFromEdges` gives the shape at a cut as a polytope structure, the form the rest of IVSG's code uses. The narration shows the two calls as you would type them: first `polytope = fcn_VSkel_fillPolytopeFieldsFromVertices(struct('vertices', shape))` (the function needs every field filled, not only `vertices`), then `shrunk = fcn_VSkel_polytopeShrinkFromEdges(polytope, 2, CutDistance=cut_distance, VertexSkeleton=vertexSkeleton)`, which reuses the skeleton. At a cut of 2 m it has 5 corners and an area of 33.0 m² (was 107.5 m²); the panel draws `shrunk(1).vertices` and writes `shrunk(1).area` below it (picture below).
9. **The animation (panel 10, 54 steps).** The shape shrinks at a steady rate, with the timing `fcn_VSkel_animateVertexSkeleton` gives an animation: a short pause at each event where corners merge (a longer pause, seen in the next demos, where the number of pieces changes). The text at the top names each event as it happens: at steps 17, 32, 52 and 54.
10. **Panel 11:** the summary: the shape, its skeleton, the corner speeds and the event circles in one picture.

![Panel 9: the polytope that fcn_VSkel_polytopeShrinkFromEdges returned at a cut of 2 m, a five-cornered blue shape drawn from shrunk(1).vertices, with shrunk(1).area = 33.0 m^2 written below it, inside the light gray original shape.](../Images/VSkel_demo_convex_panel9_step1.png)

![Panel 10, step 45: the shape at cut 3.52 m, a small blue triangle, with the orange skeleton so far running from every original corner.](../Images/VSkel_demo_convex_panel10_step45.png)

![Panel 11: the six-sided shape, its vertex skeleton (orange), each corner's speed (orange numbers), and a dashed green circle at each event, each touching three walls.](../Images/VSkel_demo_convex.png)

**What to take away:** the vertex skeleton is the exact path of every corner as the walls are eroded. It is found once, from a few linear equations per event, and from then on gives the shape at any cut almost for free.

## 3. Design questions and choices

1. **Why this shape?** A convex shape has only one kind of event, so the demo can show what the skeleton *is* before the next demos add splits, lines and holes. Its six walls have very different lengths, so the corners have visibly different speeds and the events are spread out (not all at one cut, as in a regular polygon).
2. **Why check exactness by distance, not by area?** Comparing the area with MATLAB's `polybuffer` (mitered corners) agrees only to about 1e-8 m², because `polybuffer` rounds its own coordinates; that would make the skeleton look less exact than it is. The distance of each corner to its walls checks the skeleton against the definition of a cut, with nothing in between.
3. **Why show times from the user's own computer?** A fixed number in the text would be wrong on another computer. The demo times the work while it runs. It times a second call of the skeleton: MATLAB's first call of a function in a session also loads it, which in Claude's runs made the time look four times larger (0.31 s against 0.08 s).
4. **Why play the animation in the demo's figure instead of showing a GIF?** `fcn_VSkel_animateVertexSkeleton` called with `FigNum=-1` gives only the frame times, and the demo shows one frame per step of panel 10, so the reader can stop at any frame, step back, and read the event named at the top.
5. **Why a panel for `fcn_VSkel_polytopeShrinkFromEdges`?** It is the function most users call, and the old menu demo 7 was only about it; Sean (Q040 A) chose to drop that demo and show the call here, where the skeleton it reuses has just been explained.

**Left out on purpose:**
- **Splits, lines, holes:** the next demos (nonconvex, holes).
- **How the events are found in the code** (`fcn_VSkel_polytopeFindMaxEdgeCut`, `fcn_VSkel_polytopeFindEnclosedSpheres`): in the functions' headers; the demo shows only the geometry.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Sean runs it from the menu (T004).~~ Done 06:41; rebuilt as panels in the demo 3 pilot's style, with panel 9 for `fcn_VSkel_polytopeShrinkFromEdges` (W021, W024, Q040 A, D026, D027).

## Tests for the user
- T006 (the rebuilt demos; in `Documents/Claude/work_queue.md`). The demo also runs hidden in Claude's checks, `Project_VertexSkeleton\scratch\claudeRun_demosW019.m`, which logs every line of narration it shows.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.
- 2026-12-14, Claude: rewritten for the panels (W024), with panel 9 (Q040 A); pictures of panels 9 and 10.

## Sources
- `DemoScripts/script_demo_VSkel_convex.m` and its logged titles (hidden run, 2026-12-14).
- README, "How the Shrinking Works", section 1.
- VDClass's `Documents/Documentation_VDClass_DemoExplanation_*.md` (the layout of these files).
