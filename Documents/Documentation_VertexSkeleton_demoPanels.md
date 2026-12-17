# Design: demo panels with back and forward arrows (W024, with the T004 fixes W021-W023)

*How the menu demos become a list of panels a reader can step through, and the order of the T004 fixes. Laid out from `Documentation_VertexSkeleton_template.md`.*

**Status:** DONE, 2026-12-14 11:18 (built in all six demos 10:03; Sean's T005b/T006 11:13: "very well done overall", one change D028, done). Left: offering the navigator to DebugTools/Templates (W026, Q041 A). **Superseded 2026-12-16 (W051, D063):** Templates grew this navigator into its own (release Templates_2026_12_16), and `fcn_VSkel_demoPanels` is now a renamed copy of that one, with a menu figure (`fcn_VSkel_demoMenu`) and drawn icons (`fcn_VSkel_demoIcon`); the controls described below (seven text buttons) are the 2026-12-14 version. The function headers describe the current ones.

## Review now
- **(Claude to user)** Nothing open.

## 1. What it is for

Sean (2026-12-14 06:41): "the ability to go forward and backward between panels of the demonstration with clickable arrows at the bottom of a figure. This would also help the user have the documentation of the demonstration open and be able to jump to a specific panel. As well, in each panel, it might help to have some type of time display or step count display so that annotation details in the README can point out the exact panel and exact time at which the user is expected to notice something ... Sean could say, on panel 3 at step 7, the line in the center was unclear and needs to be thicker."

## 2. How it works

1. **A demo is a list of panels.** Each panel is one narration step of today's demos (goal, setup, step 1, ...). A panel has: its title lines (the narration); the number of steps it has (1 for a still picture, one per frame for an animation); how long each step is shown when playing; and a drawing function that draws the panel **from scratch** at a given step. Drawing from scratch is what lets the reader go back: no panel depends on what an earlier panel left in the axes.
2. **One shared function runs any list of panels:** `fcn_VSkel_demoPanels(panels, ...)` in `Functions/`, with its own test script (Q041 A). It owns the figure, the title and the controls, so the six demos lose their copied helper code for narrating and waiting.
3. **The controls, along the bottom of the figure:**
   `|<< panel|  |< step|  |slower|  |Play / Pause|  |faster|  |step >|  |panel >>|    Panel 3 of 9, step 7 of 52, speed x1`
   - It starts playing, as the demos do now; any click on an arrow pauses it, and Play resumes from where the reader is.
   - **Slower and faster** (T005, D027) move the playing speed along x0.25, 0.33, 0.5, 0.67, 1, 1.5, 2, 3, 4, without pausing; the label shows the speed.
   - The keyboard does the same: left/right arrows step, up/down arrows or page up/down change panel, space plays or pauses, minus and plus play slower and faster.
   - The label "Panel 3 of 9, step 7 of 52" is also written in the bold line across the top of the figure, after the goal, so a screenshot or a picture in an explanation file carries it. (The narration is in a text box under it, wrapped to the figure's width, not in the axes' title: in the first pilot run the long title lines ran into the plot's top tick label. Text boxes are kept when the figure is saved as a picture; the buttons are not.)
   - At the last panel it stops and waits; closing the figure ends the demo.
4. **Opening at a panel:** a reader following an explanation file can type, for example, `demoStartPanel = 4; script_demo_VSkel_holes` (the same way the menu passes `demoMenuChoice`). The explanation files cite "panel 4, step 12" from then on.
5. **Hidden runs** (`matlab -batch`, Claude's checks): it plays every panel through once without waiting and leaves the figure open, so a check can save it, as now. The test script steps the controls by calling their callbacks, so "does Back go back" is a code test, not a T-step.
6. **Style (Q042 A, D026):** the original shape's area very light gray (0.93); the remaining shape light blue with dark-blue edges, as now; white for the outside and the holes; holes outlined black like the other walls; the skeleton orange.
7. **Refinements from the pilot (T005, D027), in every demo:**
   1. Loop-direction arrows are large and red: a 3-point shaft and a filled head, up to 1.4 m long (at most 60% of the edge), centred on each edge.
   2. Collapsed pieces stay visibly part of the shape: the shape's edges are 3 points wide; a line segment (two walls pressed together) is 6 points, as thick as both walls; a finished point is a filled dot 6 points across, the width of the segment that made it. The skeleton stays 1.5 points.
   3. Pauses are about 2/3 of the first version's (demo 3: 2.5 s per still panel, 8 s per animation, event pauses 0.8 s and 1.7 s), since the reader can pause, step back or slow down. The template's "at least 2 s per step" is relaxed for these demos.

## 3. What changes in each demo
1. **Demo 1, convex:** a short added panel showing `fcn_VSkel_polytopeShrinkFromEdges`, which gives the shrunk shape as a structure (Q040 A).
2. **Demo 3, holes:** the pilot of the new style and of the panels.
3. **Demo 5, walkway (W022):** three labelled cases: a warehouse with 6 or 7 pillars mostly near its walls (loop only); the floor plan as now (branch only); the floor plan with a corridor into its unused top-left space, closing a loop between the left room and the top-right wing (loop and branch). The two new shapes join `fcn_VSkel_loadTestShape`'s list, so tests can use them too.
4. **Demo 6, weighted (W023):** walls and the shrinking shape's edges drawn thick (line width 4) so the weight colours show; skeleton lines stay thin; the equal-weight skeleton in very light gray on each example, with a note at the bottom of the figure.
5. **Demo 7, shrinkFromEdges:** left the menu (Q040 A; done 10:03). The script file `DemoScripts/script_demo_VSkel_shrinkFromEdges.m` was then removed for the release (Q046 A, D030, 2026-12-14). Its old check is DEMO case 10001 of `script_test_fcn_VSkel_polytopeShrinkFromEdges`.
6. **Every explanation file:** cites panels and steps, and gets its new last-frame picture.

## Plan
1. ~~`fcn_VSkel_demoPanels` and its test script.~~ Done 2026-12-14 07:02 (25 pass, 0 warnings).
2. ~~Demo 3 rebuilt on it, in the new style.~~ Done 2026-12-14 07:02; approved by Sean (T005, 09:42) with four refinements, built 09:46 (section 2 items 3 and 7).
3. ~~Demos 1, 2, 4, 5 (with W022), 6 (with W023) rebuilt the same way; demo 7 out of the menu.~~ Done 2026-12-14 10:03. Found on the way: the demos run in the base workspace, so a structure left by one demo broke the next (`shapeData`, `thisShape`); each demo now starts its structures fresh, and the check runs all six in menu order in one MATLAB.
4. Explanation files updated with panel numbers and new pictures (done 10:03); full check; commit on the branch (no merge request: D025).
5. Then W020 (label options).

## Tests for the user
- T005b (after the refinements): Sean runs demo 3 again and judges only the four changes: the slower/faster buttons (placement, the steps of the speed ladder), the red arrows at panel 2 step 1, the thick collapsed lines and dots at panel 3 step 42, and the shorter pauses. Setup: `script_demo_VSkel`, then pick item 3; or `demoStartPanel = 3; script_demo_VSkel_holes`.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14 06:50, Claude: first write, from Sean's T004 feedback (06:41, 06:46) and Q040 A, Q041 A, Q042 A.
- 2026-12-14, Sean (clickable): Q043 A, "Go, pilot first": build the navigator and demo 3, then stop for T005.
- 2026-12-14 07:02, Claude: plan steps 1 and 2 built; the narration moved from the axes' title to text boxes at the top (section 2 item 3) after the first hidden run showed it overlapping the plot.
- 2026-12-14 09:42, Sean: T005 result: "the animation buttons and labeling at the bottom are amazingly useful. This is very well done overall." Four refinements (D027): speed buttons, larger arrows, collapsed lines and points as thick as the walls that made them, shorter pauses.
- 2026-12-14 09:46, Claude: the four refinements built (section 2 items 3 and 7); T005b posted.
- 2026-12-14 10:03, Claude: plan step 3 built (demos 1, 2, 4, 5, 6 on the navigator; demo 7 off the menu), explanation files rewritten with panel and step citations; T006 posted.
- 2026-12-14 11:13, Sean: T005b/T006: "the demos look very well done overall"; demo 5 panel 9 to show no walkway in words (D028). Done 11:18.
- 2026-12-16 22:11, Claude: superseded by Templates' navigator, copied back renamed (W051, D063, D064); see the status line.

## Sources
- Sean's chat messages of 2026-12-14 06:41 and 06:46; D025, D026.
