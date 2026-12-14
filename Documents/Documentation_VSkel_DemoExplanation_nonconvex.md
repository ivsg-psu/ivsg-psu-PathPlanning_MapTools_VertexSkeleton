# Demo explanation: non-convex shapes, splits and lines (menu item "nonconvex")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_nonconvex.m` (W019, item 2 of Sean's list). How the shrinking works is in the README, section "How the Shrinking Works", part 2; this file points there instead of repeating it.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace is for Sean to judge from the menu (T004).

## 1. What it is for

**The question the demo answers:** what changes when a shape has inward-pointing corners?

A non-convex shape has reflex (inward-pointing) corners. Such a corner moves faster than any wall, and it can reach a wall on the far side of the shape (a split) or another inward corner (the two meet). Where two parallel walls meet, the part between them becomes a line segment. The demo shows each of these on a shape made for it, and checks the events against the cuts worked out by hand in `fcn_VSkel_loadTestShape`.

## 2. What to notice, step by step

![The non-convex demo's last frame: the three shapes side by side with their skeletons: a room with a notch from below (left), a room with notches from below and above (middle), and an L with arms 1 m and 2 m wide (right).](../Images/VSkel_demo_nonconvex.png)

Each step shows the shape with its inward corners circled in red and labelled with their speed, plays it shrinking (the animation pauses longer where the number of pieces changes, and the title names each event), then states what happened and the check against the hand-worked cuts.

1. **A tip lands on a wall (step 1, `'tip lands on a wall'`).** A 10 × 4 m room with a V-shaped notch from below; the tip moves up at √10 = 3.16 m per m of cut while the top wall comes down at 1. They meet at cut 1/(1 + √10) = 0.2403 m: a **split** into two pieces. Each piece then squeezes to a line where its top and bottom walls meet (cut 2 m), and each line shrinks to a point (2.279 m).
2. **Two tips meet (step 2, `'two tips that meet'`).** A 10 × 10 m room with notches from below and above, tips pointing at each other, each moving at √17 = 4.12. They meet vertex on vertex at 1/√17 = 0.2425 m and split the room into mirror halves, each ending as a triangle shrinking to a point (2.585 m).
3. **Parallel walls leave a line (step 3, `'L, unequal widths'`).** An L whose arms are 1 m and 2 m wide. The thin arm's walls meet at 0.5 m: that arm becomes a **line segment** and breaks off. A line shrinks from both ends at 1 m per m of cut. The wide arm closes at 1 m; the last line ends at 2.5 m.

For each shape the title prints the cuts the skeleton found next to the ones worked out by hand; they agree to rounding.

**What to take away:** inward corners bring splits (onto a wall, or onto another inward corner), and parallel walls leave lines; the skeleton is still exact.

## 3. Design questions and choices

1. **Why three small shapes, not one large floor plan?** Each shows one kind of event alone, with its cuts worked out by hand, so a student can follow the arithmetic. The floor plan with all of them at once is the existing demo "shrinkFromEdges" (and README part 2).
2. **Why mark only the inward corners' speeds?** They are what is new here: a corner moves at 1/sin(half its angle), with the angle measured inside the material. At the tip of a sharp notch that angle is close to 360°, so the sine of half of it is small and the corner moves fast (at the tip of step 1, about 323°: 1/sin(161.6°) = 3.16).
3. **Why does a line shrink from its ends at speed 1?** That is the library's rule where two parallel walls meet (BUG case 90001 of `script_test_fcn_VSkel_polytopeFindVertexSkeleton`, explained in the header of `fcn_VSkel_loadTestShape`). It is what the hand-worked cuts assume.

**Left out on purpose:**
- **Several splits at one cut** (the comb, the plus): test shapes, not demo material.
- **Holes:** the next demo.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. Sean runs it from the menu and judges the pace (T004).

## Tests for the user
- T004 (all seven menu demos; in `Documents/Claude/work_queue.md`). Hidden check: `Project_VertexSkeleton\scratch\claudeRun_demosW019.m`.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.

## Sources
- `DemoScripts/script_demo_VSkel_nonconvex.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_loadTestShape`, the descriptions of the three shapes (hand-worked cuts).
