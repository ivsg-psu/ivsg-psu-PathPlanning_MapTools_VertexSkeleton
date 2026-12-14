# Demo explanation: the weighted skeleton (menu item "weighted")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_weighted.m` (W019, item 6 of Sean's list). The mathematics is in the README, "How the Shrinking Works", part 5; the function is `fcn_VSkel_polytopeFindWeightedSkeleton` (W015, D023). This file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace is for Sean to judge from the menu (T004).

## 1. What it is for

**The question the demo answers:** how do you keep a path further from a dangerous wall?

In the ordinary skeleton every wall moves inward at the same speed. In the weighted skeleton, wall i moves at its own speed, its weight: after a "time" t it has moved in by weight(i)·t. A wall to keep away from (a drop-off, a hot oven, a busy aisle) gets a larger weight, so the shrunk shape and its middle line keep further from it.

## 2. What to notice, step by step

![The weighted demo's last frame: a rectangle, two rooms and a floor plan side by side, each wall and skeleton path coloured by weight from light blue (weight 1) to dark blue (weight 3), with a colour bar.](../Images/VSkel_demo_weighted.png)

Walls and paths are coloured by weight on one scale for the whole demo, light blue (1) to dark blue (3), with a colour bar. During the animations the title gives the time t, not a cut in metres.

1. **All weights 1 (setup).** A 10 × 5 m rectangle: the ordinary skeleton, its middle line at y = 2.5 m.
2. **The bottom wall at weight 3 (step 1).** The bottom moves up 3t while the top comes down t, so they meet when 3t + t = 5: at t = 1.25, on a line at y = 3.75 m. That is 3.75 m from the weight-3 wall and 1.25 m from the top: three times as far from the dangerous wall. The line then shrinks from its ends and finishes at t = 5.
3. **A corridor with one weighted wall (step 2, `'two rooms'`).** The corridor is 1 m wide, its bottom wall at weight 3: it closes at t = 0.25 (0.5 with all weights 1), on a line at y = 2.25 m instead of 2.00.
4. **Three levels of weight (step 3, `'showcase floor plan'`).** The corridor's bottom wall at weight 3; the room's left wall and the wing's right wall at weight 2. 13 events, the last at t = 3.50. Each edge keeps its wall's colour through every split, and each path takes the colour of the walls that move its corner, so the skeleton visibly bends away from the heavy walls.
5. **Not supported yet (step 4).** Holes stop with the error `VSkel:weightedHoles` (the demo calls the function on the ring and shows the identifier), and two walls of different weights that come to lie on one straight line stop with `VSkel:weightedParallelWalls`, where the weighted skeleton is not uniquely defined (W017).

**What to take away:** a wall's weight is its inward speed; heavier walls push the shrunk shape and its middle line away. The output has the same form as the ordinary skeleton, so plotting, animation and pruning work on it unchanged.

## 3. Design questions and choices

1. **Why "time t" and not "cut"?** With weights, walls move different distances in the same step, so no single distance describes the shape; t is the common clock (with all weights 1, t is the cut).
2. **Why blues, not green to red?** `fcn_VSkel_animateVertexSkeleton` offers both; light-to-dark blue can be read by readers who cannot tell green from red (W018). The demo uses one fixed range, 1 to 3, in every step so that a colour means the same weight throughout.
3. **Why these weights?** The same as the README's pictures (part 5), so the demo and the README tell one story.

**Left out on purpose:**
- **Cycles and crossings** that the literature warns about for non-convex shapes with unequal weights (Biedl et al. 2015): not yet studied (W017).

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
- `DemoScripts/script_demo_VSkel_weighted.m` and its logged titles (hidden run, 2026-12-14).
- README, "How the Shrinking Works", part 5; `fcn_VSkel_polytopeFindWeightedSkeleton` (its header).
