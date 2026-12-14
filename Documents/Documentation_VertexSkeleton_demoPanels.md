# Design: demo panels with back and forward arrows (W024, with the T004 fixes W021-W023)

*How the menu demos become a list of panels a reader can step through, and the order of the T004 fixes. Laid out from `Documentation_VertexSkeleton_template.md`.*

**Status:** PILOT BUILT, 2026-12-14 07:02, Claude (design 06:50 from Sean's T004 feedback, 06:41 and 06:46; Q040 A, Q041 A, Q042 A, Q043 A; D026). `fcn_VSkel_demoPanels` and its test script (25 pass) and demo 3 on it; the other demos wait for T005.

## Review now
- **(Claude to user)** T005: run demo 3 from the menu and judge the controls, the style and the text at the top.

## 1. What it is for

Sean (2026-12-14 06:41): "the ability to go forward and backward between panels of the demonstration with clickable arrows at the bottom of a figure. This would also help the user have the documentation of the demonstration open and be able to jump to a specific panel. As well, in each panel, it might help to have some type of time display or step count display so that annotation details in the README can point out the exact panel and exact time at which the user is expected to notice something ... Sean could say, on panel 3 at step 7, the line in the center was unclear and needs to be thicker."

## 2. How it works

1. **A demo is a list of panels.** Each panel is one narration step of today's demos (goal, setup, step 1, ...). A panel has: its title lines (the narration); the number of steps it has (1 for a still picture, one per frame for an animation); how long each step is shown when playing; and a drawing function that draws the panel **from scratch** at a given step. Drawing from scratch is what lets the reader go back: no panel depends on what an earlier panel left in the axes.
2. **One shared function runs any list of panels:** `fcn_VSkel_demoPanels(panels, ...)` in `Functions/`, with its own test script (Q041 A). It owns the figure, the title and the controls, so the six demos lose their copied helper code for narrating and waiting.
3. **The controls, along the bottom of the figure:**
   `|◀◀ panel|  |◀ step|  |▶ Play / ❚❚ Pause|  |step ▶|  |panel ▶▶|    Panel 3 of 9 · step 7 of 52`
   - It starts playing, as the demos do now; any click on an arrow pauses it, and Play resumes from where the reader is.
   - The keyboard does the same: left/right arrows step, page up/down change panel, space plays or pauses.
   - The label "Panel 3 of 9, step 7 of 52" is also written in the bold line across the top of the figure, after the goal, so a screenshot or a picture in an explanation file carries it. (The narration is in a text box under it, wrapped to the figure's width, not in the axes' title: in the first pilot run the long title lines ran into the plot's top tick label. Text boxes are kept when the figure is saved as a picture; the buttons are not.)
   - At the last panel it stops and waits; closing the figure ends the demo.
4. **Opening at a panel:** a reader following an explanation file can type, for example, `demoStartPanel = 4; script_demo_VSkel_holes` (the same way the menu passes `demoMenuChoice`). The explanation files cite "panel 4, step 12" from then on.
5. **Hidden runs** (`matlab -batch`, Claude's checks): it plays every panel through once without waiting and leaves the figure open, so a check can save it, as now. The test script steps the controls by calling their callbacks, so "does Back go back" is a code test, not a T-step.
6. **Style (Q042 A, D026):** the original shape's area very light gray (0.93); the remaining shape light blue with dark-blue edges, as now; white for the outside and the holes; holes outlined black like the other walls; the skeleton orange.

## 3. What changes in each demo
1. **Demo 1, convex:** a short added panel showing `fcn_VSkel_polytopeShrinkFromEdges`, which gives the shrunk shape as a structure (Q040 A).
2. **Demo 3, holes:** the pilot of the new style and of the panels.
3. **Demo 5, walkway (W022):** three labelled cases: a warehouse with 6 or 7 pillars mostly near its walls (loop only); the floor plan as now (branch only); the floor plan with a corridor into its unused top-left space, closing a loop between the left room and the top-right wing (loop and branch). The two new shapes join `fcn_VSkel_loadTestShape`'s list, so tests can use them too.
4. **Demo 6, weighted (W023):** walls and the shrinking shape's edges drawn thick (line width 4) so the weight colours show; skeleton lines stay thin; the equal-weight skeleton in very light gray on each example, with a note at the bottom of the figure.
5. **Demo 7, shrinkFromEdges:** leaves the menu (Q040 A). The script file is removed in a commit Sean reviews; its old check stays as DEMO case 10001 of `script_test_fcn_VSkel_polytopeShrinkFromEdges`.
6. **Every explanation file:** cites panels and steps, and gets its new last-frame picture.

## Plan
1. ~~`fcn_VSkel_demoPanels` and its test script.~~ Done 2026-12-14 07:02 (25 pass, 0 warnings).
2. ~~Demo 3 rebuilt on it, in the new style.~~ Done 2026-12-14 07:02: **pilot, for Sean to judge (T005)** before the others change.
3. After Sean's OK: demos 1, 2, 4, 5 (with W022), 6 (with W023) rebuilt the same way; demo 7 out of the menu.
4. Explanation files updated with panel numbers and new pictures; full check; commit on the branch (no merge request: D025).
5. Then W020 (label options).

## Tests for the user
- T005 (after plan step 2): Sean runs demo 3 from the menu, steps back and forward with the arrows, and judges the controls (placement, size, wording) and the new style. Setup: `script_demo_VSkel`, then pick item 3.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14 06:50, Claude: first write, from Sean's T004 feedback (06:41, 06:46) and Q040 A, Q041 A, Q042 A.
- 2026-12-14, Sean (clickable): Q043 A, "Go, pilot first": build the navigator and demo 3, then stop for T005.
- 2026-12-14 07:02, Claude: plan steps 1 and 2 built; the narration moved from the axes' title to text boxes at the top (section 2 item 3) after the first hidden run showed it overlapping the plot.

## Sources
- Sean's chat messages of 2026-12-14 06:41 and 06:46; D025, D026.
