# Demo explanation: how a skeleton's time grows (menu item "scaling")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_scaling.m` (menu item 11). What the code does at each event, and how it was made faster, is in `Documentation_VertexSkeleton_research_speed.md`; this file points there instead of repeating it.*

**Status:** BUILT, 2026-12-26, Claude (Sean, 15:37: "how does the Vertex skeleton scale with respect to vertices and convexity?"; D085). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** five panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 3; script_demo_VSkel_scaling`. It first times 16 skeletons on your computer (about 10 s), then plays in about 40 s. Your times will differ from the pictures; how they grow should not.

**Colours:** convex shapes blue, non-convex shapes red, the prediction dark, growth laws that do not fit light gray.

- **Panel 1, the question (4 steps).** Four convex shapes of 10, 32, 56 and 100 corners, each with its time below.

![Panel 1, step 4: four convex shapes in a row, and under them a plot of time against corners that bends slightly upward.](../Images/VSkel_demo_scaling_panel1_step4.png)

- **Panel 2, the prediction from the code.** Each event removes about one corner, so n corners give about n events (left: counted). At each event only the few corners it touched are worked out again, but against all n walls (middle: a fixed cost, plus a share that grows with n). So the whole grows as n x n, corners squared (right), and not as n cubed or 2^n.

![Panel 2: events counted against corners, on the line n; time per event, rising with n; and the laws n, n squared (dark), n cubed and 2 to the n.](../Images/VSkel_demo_scaling_panel2_step1.png)

- **Panel 3, eight random convex shapes against it.** The line is a*n + b*n^2, with a and b fitted to the eight times. The fixed cost per event rules at small sizes, so there the time grows only a little faster than n; the square takes over at hundreds of corners.

![Panel 3: eight measured times close to the predicted line, on logarithmic scales, beside two of the shapes.](../Images/VSkel_demo_scaling_panel3_step1.png)

- **Panel 4, does convexity matter?** The same corners pushed in at random. Below about 30 corners there is no clear difference; at several hundred, the non-convex shapes took about 1.5 to 2 times as long in the runs so far.

![Panel 4: a convex and a non-convex shape of 56 corners; the times of both kinds; and bars of their ratio, rising to about 2.](../Images/VSkel_demo_scaling_panel4_step1.png)

- **Panel 5, the summary:** the two results side by side.

![Panel 5: the predicted and measured times of convex shapes, and the ratio of non-convex to convex times.](../Images/VSkel_demo_scaling_panel5_step1.png)

**What to take away:** the time grows toward corners squared, for both kinds of shape. Convex shapes are faster, but not by a different law.

## 3. Design choices
1. **Why fit a and b?** The code tells how the time grows, not how fast this computer is. So the shape of the curve is the prediction, and two numbers set its height. The panel gives the largest miss of the run.
2. **Why is convex not much faster?** The library has one method for both. It does not leave out the outward corners when it looks for the next event, though they can only meet their neighbours. An older function for convex shapes only, `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex`, was not timed here.
3. **Not shown:** more than 560 corners (`Documentation_VertexSkeleton_research_speed.md`, section 3b, goes to 4000), and shapes with holes.

## Plan
1. ~~The demo, menu item 11, and this file.~~ 2026-12-26.
2. Sean looks at it (below).

## Tests for the user
- **T020, the look of menu demo 11.** Run `script_demo_VSkel`, choose demo 11, and let it play once. Judge: does panel 2 make clear why the time grows as corners squared? Is the order of the panels right? Code has checked that every panel draws and that its numbers come from the run.

## Open questions
(none open)

## Change log
- 2026-12-26, 4:30 PM, Claude: built after Sean's description of 15:37.
