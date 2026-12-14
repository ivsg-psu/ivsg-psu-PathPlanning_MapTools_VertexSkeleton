# Demo explanation: what the vertex skeleton is, on a convex shape (menu item "convex")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_convex.m` (W019, item 1 of Sean's list). How the shrinking works is in the README, section "How the Shrinking Works"; this file points there instead of repeating it. Written for students who want to understand what the demo is trying to show.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace and order of the steps are for Sean to judge when he runs the demo from the menu (see "Tests for the user").

## 1. What it is for

**The question the demo answers:** what is the vertex skeleton, and why is it worth computing?

Sean's list for this demo (W019, 2026-12-13): the skeleton is where vertices migrate under erosion; different edges eroded at the same value make corners move at different speeds; the skeleton is exact, not an approximation; it rests on inscribed circles fixed by three constraints; it is a one-time calculation that predicts the shape at any later cut with little recalculation; and the animation tool points out key events, pausing differently at each.

A convex shape is the simplest place to see all of this: it never splits, so every event is the same kind (an edge vanishing as its two corners meet).

## 2. What to notice, step by step

![The convex demo's last frame: the six-sided shape (black), its vertex skeleton (orange), each corner's speed (orange numbers), and a dashed circle at each event, each touching three walls.](../Images/VSkel_demo_convex.png)

The shape is the library's test shape `'goofy polytope'`: six corners, walls of very different lengths.

1. **Erosion (step 1).** Every wall moves inward by the same distance, the cut: outlines at 0.5 m, 1 m, 1.5 m ... appear one after another. The corners slide inward as the walls move.
2. **The skeleton (step 2).** Joining each corner to where it went gives the vertex skeleton (orange). The shape changes at four events, at cuts 1.324, 2.477, 4.098 and 4.189 m; at each, two corners meet and the wall between them vanishes, until the last three meet at one point.
3. **Corners move at different speeds (step 3).** Every wall moves 1 m per m of cut, but a corner moves along its path at 1/sin(half its angle): 1.41 at the right-angled corner, up to 1.90 at the sharpest one, and 1.00 where two walls are almost in line. That is why some walls shrink faster than others and vanish first.
4. **Exact, not an approximation (step 4).** At a cut of 2 m, every corner of the shrunk shape is measured to be 2 m from the nearest original wall, to rounding (about 1e-15 m). Between events, everything moves in straight lines, so each event is solved exactly; there is no grid and no sampling, unlike an image erosion or a buffer computed by `polybuffer`.
5. **Each event is a circle touching three walls (step 5).** Where two corners meet, the meeting point is the same distance (the cut) from three walls: the wall that vanished and its two neighbours. A circle of that radius, centred there, touches all three. A circle in the plane has three unknowns (x, y and radius) and each wall it touches gives one linear equation, so three walls fix it. The last circle is the largest that fits inside the shape.
6. **Found once, then any cut is quick (step 6).** The skeleton is the slow part, done once; then the shape at any cut is each corner moved along its path. The demo times both on the user's computer and shows the numbers. In Claude's hidden run (2026-12-14) the skeleton took 0.08 s, then 200 cuts with `fcn_VSkel_polytopeShrinkFromEdges_fast` took 0.017 s in all, 0.09 ms each.
7. **The animation (step 7).** The shape shrinks at a steady rate, with the timing `fcn_VSkel_animateVertexSkeleton` gives an animation: a short pause at each event where corners merge (a longer pause, seen in the next demos, where the number of pieces changes). The title names each event as it happens.

**What to take away:** the vertex skeleton is the exact path of every corner as the walls are eroded. It is found once, from a few linear equations per event, and from then on gives the shape at any cut almost for free.

## 3. Design questions and choices

1. **Why this shape?** A convex shape has only one kind of event, so the demo can show what the skeleton *is* before the next demos add splits, lines and holes. Its six walls have very different lengths, so the corners have visibly different speeds and the events are spread out (not all at one cut, as in a regular polygon).
2. **Why check exactness by distance, not by area?** Comparing the area with MATLAB's `polybuffer` (mitered corners) agrees only to about 1e-8 m², because `polybuffer` rounds its own coordinates; that would make the skeleton look less exact than it is. The distance of each corner to its walls checks the skeleton against the definition of a cut, with nothing in between.
3. **Why show times from the user's own computer?** A fixed number in the text would be wrong on another computer. The demo times the work while it runs; the first run in a MATLAB session is slower (MATLAB compiles the functions on first use).
4. **Why play the animation in the demo's figure instead of showing a GIF?** The demo rules call for one figure that narrates; `fcn_VSkel_animateVertexSkeleton` called with `FigNum=-1` gives only the frame times, and the demo plays them in its own axes, so the title can name each event.

**Left out on purpose:**
- **Splits, lines, holes:** the next demos (nonconvex, holes).
- **How the events are found in the code** (`fcn_VSkel_polytopeFindMaxEdgeCut`, `fcn_VSkel_polytopeFindEnclosedSpheres`): in the functions' headers; the demo shows only the geometry.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. Sean runs it from the menu and judges the pace (T004).

## Tests for the user
- T004 (all seven menu demos; listed in `Documents/Claude/work_queue.md`). The demo also runs hidden in Claude's checks, `Project_VertexSkeleton\scratch\claudeRun_demosW019.m`, which logs every title it shows.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.

## Sources
- `DemoScripts/script_demo_VSkel_convex.m` and its logged titles (hidden run, 2026-12-14).
- README, "How the Shrinking Works", section 1.
- VDClass's `Documents/Documentation_VDClass_DemoExplanation_*.md` (the layout of these files).
