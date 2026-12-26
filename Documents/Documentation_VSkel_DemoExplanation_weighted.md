# Demo explanation: the weighted skeleton (menu item "weighted")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_weighted.m` (W019, item 6 of Sean's list). The mathematics is in the README, "How the Shrinking Works", part 5; the function is `fcn_VSkel_polytopeFindWeightedSkeleton` (W015, D023). This file points there instead of repeating them.*

**Status:** REVIEWED, 2026-12-14 11:13, Sean Brennan (drafted with Claude, W019; panels W024; Sean's T004 notes W023). Written from the demo as it runs in this release, with its panels and steps; the figures are snapshots of it.

## Review now
- Nothing open.

## 1. What it is for

**The question the demo answers:** how do you keep a path further from a dangerous wall?

In the ordinary skeleton every wall moves inward at the same speed. In the weighted skeleton, wall i moves at its own speed, its weight: after a "time" t it has moved in by weight(i)·t. A wall to keep away from (a drop-off, a hot oven, a busy aisle) gets a larger weight, so the shrunk shape and its middle line keep further from it.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 18 panels (13 before 2026-12-26, so the pictures of panels 5 and 7 below say "of 13"), with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). The bold line at the top says where you are. To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 10; script_demo_VSkel_weighted`.

**Colours:** the original shape's area is light gray. Walls, the shrinking shape's edges and the skeleton's paths are coloured by weight on one scale for the whole demo, light blue (1) to dark blue (3), with a colour bar. Walls and edges are thick (4 points) so the colours show; a part squeezed to a line is twice as thick (two walls together), a finished point a dark-blue dot of that width; skeleton paths are thin (Sean, W023; D027). The shape at the present time is pale blue. On every example the skeleton with all weights 1 is dashed light gray, and a note at the bottom of the axes says so. The text at the top gives the time t, not a cut in metres.

- **Panels 1 and 2, all weights 1.** A 10 × 5 m rectangle: the ordinary skeleton (orange), its middle line at y = 2.5 m.
- **Panels 3 to 5, the bottom wall at weight 3.** The bottom moves up 3t while the top comes down t, so they meet when 3t + t = 5: in panel 4 (52 steps) at **step 14**, t = 1.25, on a line at y = 3.75 m. That is 3.75 m from the weight-3 wall and 1.25 m from the top: three times as far from the dangerous wall. In panel 5 the dashed gray line at 2.5 m shows where it would have been with all weights 1. The line then shrinks from its ends and finishes at t = 5.
- **Panels 6 to 8, a corridor with one weighted wall (`'two rooms'`).** The corridor is 1 m wide, its bottom wall at weight 3: in panel 7 (51 steps) it closes at **step 6**, t = 0.25 (0.5 with all weights 1), on a line at y = 2.25 m instead of 2.00; at **step 30** it is a thick bar between the two rooms (picture below).
- **Panels 9 to 11, three levels of weight (`'showcase floor plan'`).** The corridor's bottom wall at weight 3; the room's left wall and the wing's right wall at weight 2. In panel 10 (63 steps): the corridor closes at **step 5** (t = 0.25), the notch tips meet at **step 7** (t = 0.316), and the last of 13 events comes at t = 3.50 (step 63). Each edge keeps its wall's colour through every split, and each path takes the colour of the walls that move its corner, so the skeleton bends away from the heavy walls; panel 11 sets it beside the dashed all-weights-1 skeleton.
- **Panels 12 to 14, a shape with a hole (`'ring'`; since 2026-12-26, W042).** A 10 × 5 m room with a pillar in the middle. A hole's walls move out from it, into the room; the pillar's have weight 3. In panel 13 (52 steps) the gaps below and above the pillar close at t = 0.25, on lines 0.75 m from the pillar and 0.25 m from the room's walls (0.5 m from both with all weights 1, dashed gray); **step 9** is just after. The two rooms left finish at t = 2.5. The skeleton is a loop round the pillar: a walkway that keeps away from it.
- **Panels 15 to 17, two holes with different weights.** A 16 × 9 m room with a square pillar at weight 3 and a diamond at weight 1, like the room. In panel 16 (59 steps) the gap left of the square closes first, at t = 0.75, 2.25 m from the pillar and 0.75 m from the wall; **step 30** shows the square's front stopped by the diamond and split in two, above and below it. In panel 17, on the far side of the diamond the path has not moved: only the paths near the heavy pillar shift.
- **Panel 18, the summary:** the five weighted shapes together, and one rule for a special case. Two walls of different weights that come to lie on one straight line, where the weighted skeleton is not uniquely defined, are merged into one wall whose weight the option `ParallelWeightRule` sets (since 2026-12-15, W017; before, they stopped with an error).
- **A warning in the Command Window.** The rectangle of panels 3 to 5, and the corridor, are squeezed between walls of different weights meeting head-on; the function marks such a run "uncertain" in its third output, `skeletonInfo`, and warns once (`VSkel:weightedUnequalSqueeze`), since no source confirms how the line left there moves for unequal weights (W017, `Documentation_VertexSkeleton_weightedLimits.md` section 4.3).
  The two shapes with holes are squeezed the same way, so they warn too: five shapes, five warnings.

![Panel 5: the rectangle with its bottom wall at weight 3 (thick dark blue) and the other walls at weight 1 (thick light blue); the weighted skeleton meets in a line at y = 3.75 m, ending in a dark dot, above the dashed light gray all-weights-1 skeleton, whose line is at 2.5 m.](../Images/VSkel_demo_weighted_panel5_step1.png)

![Panel 7, step 30: the two rooms at t = 1.45, the corridor closed into a thick bar, each room a pale blue square with thick light blue edges; the dashed gray all-weights-1 skeleton runs lower, at y = 2.](../Images/VSkel_demo_weighted_panel7_step30.png)

![Panel 13, step 9: the 10 x 5 m room with a pillar whose thick dark blue walls have weight 3. The gaps above and below the pillar have closed into thick dark bars near the room's walls; the two rooms left, pale blue, are bounded by dark walls on the pillar's side.](../Images/VSkel_demo_weighted_panel13_step9.png)

![Panel 16, step 30: the 16 x 9 m room with a square pillar at weight 3 on the left and a diamond at weight 1 on the right. Three gaps round the square have closed into thick dark bars; its front has reached the diamond and goes on in two dark pieces above and below it.](../Images/VSkel_demo_weighted_panel16_step30.png)

**What to take away:** a wall's weight is its inward speed; heavier walls push the shrunk shape and its middle line away. The output has the same form as the ordinary skeleton, so plotting, animation and pruning work on it unchanged.

## 3. Design questions and choices

1. **Why "time t" and not "cut"?** With weights, walls move different distances in the same step, so no single distance describes the shape; t is the common clock (with all weights 1, t is the cut).
2. **Why blues, not green to red?** `fcn_VSkel_animateVertexSkeleton` offers both; light-to-dark blue can be read by readers who cannot tell green from red (W018). The demo uses one fixed range, 1 to 3, in every step so that a colour means the same weight throughout.
3. **Why these weights?** The same as the README's pictures (part 5), so the demo and the README tell one story.
4. **Why the gray all-weights-1 skeleton on every example?** Sean (T004, 06:41): without it the reader must remember where the ordinary skeleton was; drawn dashed in light gray, the shift the weights cause can be seen in place.

**Left out on purpose:**
- **Cycles and crossings** that the literature warns about for non-convex shapes with unequal weights (Biedl et al. 2015): not yet studied (W017).

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Sean runs it from the menu (T004).~~ Done 06:41: thick walls and the gray comparison skeleton (W023), rebuilt as panels in the demo 3 pilot's style (W021, W024, D026, D027).
4. ~~Sean's review of the rebuilt demos (T006).~~ Done 2026-12-14 11:13: "very well done overall".

## Tests for the user
- None open. Sean ran the demos from the menu and reviewed them (2026-12-14: T004 06:41, T005 09:42, T005b and T006 11:13). Claude's hidden check runs menu demos 1-6 in order in one MATLAB and logs every line of narration: no errors; since 2026-12-15 this demo gives the expected `VSkel:weightedUnequalSqueeze` warning (section 2).

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.
- 2026-12-14 06:41, Sean (chat, T004): "lines too thin"; perimeter and shrinking-shape lines thicker (3 to 5), skeleton lines not; the equal-weight skeleton in very light gray on each example, with an annotation at the bottom. Done (W023), with the panels (W024).
- 2026-12-26, Claude (W042): panel 12 shows a weighted shape with a hole; it used to show the error holes gave.
- 2026-12-26 5:22 AM, Sean (chat): "Please update the demo 6 to include examples of a weighted skeleton for shapes with holes". Done, Claude: two examples, panels 12 to 17, in place of the one still panel; the summary is panel 18. A closed gap is now always drawn in the colour of its heavier wall. Not yet seen by Sean.

## Sources
- `DemoScripts/script_demo_VSkel_weighted.m` and its logged titles (hidden run, 2026-12-14).
- README, "How the Shrinking Works", part 5; `fcn_VSkel_polytopeFindWeightedSkeleton` (its header).
