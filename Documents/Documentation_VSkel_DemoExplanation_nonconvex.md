# Demo explanation: non-convex shapes, splits and lines (menu item "nonconvex")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_nonconvex.m` (W019, item 2 of Sean's list). How the shrinking works is in the README, section "How the Shrinking Works", part 2; this file points there instead of repeating it.*

**Status:** REVIEWED, 2026-12-14 11:13, Sean Brennan (drafted with Claude, W019; panels W024). Written from the demo as it runs in this release, with its panels and steps; the figures are snapshots of it.

## Review now
- Nothing open.

## 1. What it is for

**The question the demo answers:** what changes when a shape has inward-pointing corners?

A non-convex shape has reflex (inward-pointing) corners. Such a corner moves faster than any wall, and it can reach a wall on the far side of the shape (a split) or another inward corner (the two meet). Where two parallel walls meet, the part between them becomes a line segment. The demo shows each of these on a shape made for it, and checks the events against the cuts worked out by hand in `fcn_VSkel_loadTestShape`.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 11 panels, with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). The bold line at the top says where you are. To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 6; script_demo_VSkel_nonconvex`. Colours as in the holes demo: original area light gray, the shape at the present cut blue, skeleton orange; a line is drawn as thick as the two walls that made it.

Each shape has three panels: the shape with its inward corners circled in red and labelled with their speed; the shape shrinking, one frame per step (the animation pauses longer where the number of pieces changes, and the text at the top names each event); then what happened, with the check against the hand-worked cuts.

1. **Panel 1:** the goal.
2. **A tip lands on a wall (panels 2 to 4, `'tip lands on a wall'`).** A 10 × 4 m room with a V-shaped notch from below; the tip moves up at √10 = 3.16 m per m of cut while the top wall comes down at 1. In panel 3 (53 steps) they meet at **step 7**, cut 1/(1 + √10) = 0.2403 m: a **split** into two pieces. Each piece then squeezes to a line where its top and bottom walls meet (**step 46**, cut 2 m), and each line shrinks to a point (2.279 m, step 53).
3. **Two tips meet (panels 5 to 7, `'two tips that meet'`).** A 10 × 10 m room with notches from below and above, tips pointing at each other, each moving at √17 = 4.12. In panel 6 (53 steps) they meet vertex on vertex at **step 6**, cut 1/√17 = 0.2425 m, and split the room into mirror halves; each half loses its top and bottom walls at **step 46** (2.246 m) and ends as a triangle shrinking to a point (2.585 m, step 53).
4. **Parallel walls leave a line (panels 8 to 10, `'L, unequal widths'`).** An L whose arms are 1 m and 2 m wide. In panel 9 (51 steps) the thin arm's walls meet at **step 11** (0.5 m): that arm becomes a **line segment**, drawn as thick as the two walls, and breaks off. A line shrinks from both ends at 1 m per m of cut. The wide arm closes at **step 21** (1 m); the last line ends at 2.5 m (step 51).
5. **Panel 11:** the three shapes side by side with their whole skeletons.

Panels 4, 7 and 10 print the cuts the skeleton found next to the ones worked out by hand; they agree to rounding (6e-17 m, 4e-16 m and 0 m in Claude's hidden run of 2026-12-14).

![Panel 3, step 30: the room with a notch from below at cut 1.28 m, after the split: two blue pieces on the light gray original, the orange skeleton running from each corner.](../Images/VSkel_demo_nonconvex_panel3_step30.png)

![Panel 11: the three shapes side by side with their skeletons: a room with a notch from below (left), a room with notches from below and above (middle), and an L with arms 1 m and 2 m wide (right).](../Images/VSkel_demo_nonconvex.png)

**What to take away:** inward corners bring splits (onto a wall, or onto another inward corner), and parallel walls leave lines; the skeleton is still exact.

## 3. Design questions and choices

1. **Why three small shapes, not one large floor plan?** Each shows one kind of event alone, with its cuts worked out by hand, so a student can follow the arithmetic. The floor plan with all of them at once is the test shape `'showcase floor plan'` (README part 2; the walkway and weighted demos use it).
2. **Why mark only the inward corners' speeds?** They are what is new here: a corner moves at 1/sin(half its angle), with the angle measured inside the material. At the tip of a sharp notch that angle is close to 360°, so the sine of half of it is small and the corner moves fast (at the tip of step 1, about 323°: 1/sin(161.6°) = 3.16).
3. **Why does a line shrink from its ends at speed 1?** That is the library's rule where two parallel walls meet (BUG case 90001 of `script_test_fcn_VSkel_polytopeFindVertexSkeleton`, explained in the header of `fcn_VSkel_loadTestShape`). It is what the hand-worked cuts assume.

**Left out on purpose:**
- **Several splits at one cut** (the comb, the plus): test shapes, not demo material.
- **Holes:** the next demo.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Sean runs it from the menu (T004).~~ Done 06:41; rebuilt as panels in the demo 3 pilot's style (W021, W024, D026, D027).
4. ~~Sean's review of the rebuilt demos (T006).~~ Done 2026-12-14 11:13: "very well done overall".

## Tests for the user
- None open. Sean ran the demos from the menu and reviewed them (2026-12-14: T004 06:41, T005 09:42, T005b and T006 11:13). Claude's hidden check runs all six in menu order in one MATLAB and logs every line of narration: no errors, no warnings.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.
- 2026-12-14, Claude: rewritten for the panels (W024): section 2 cites panels and steps, from the hidden run's log; picture of panel 3 step 30 added.

## Sources
- `DemoScripts/script_demo_VSkel_nonconvex.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_loadTestShape`, the descriptions of the three shapes (hand-worked cuts).
