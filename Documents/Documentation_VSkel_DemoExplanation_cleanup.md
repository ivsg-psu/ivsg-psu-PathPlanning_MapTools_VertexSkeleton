# Demo explanation: fixing poorly drawn outlines and holes (menu item "cleanup")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_cleanup.m` (W019, item 4 of Sean's list). The clean-up's rules are in the header of `fcn_VSkel_polytopeCleanLoops` and in section 7 of `Documents/Documentation_VertexSkeleton_holes.md`; this file points there instead of repeating them.*

**Status:** REVIEWED, 2026-12-14 11:13, Sean Brennan (drafted with Claude, W019; panels W024). Written from the demo as it runs in this release, with its panels and steps; the figures are snapshots of it.

## Review now
- Nothing open.

## 1. What it is for

**The question the demo answers:** what happens when the outline or the holes are drawn badly?

Users rarely give perfect input. `fcn_VSkel_polytopeCleanLoops` runs at the start of `fcn_VSkel_polytopeFindVertexSkeleton` and turns most bad input into a clean shape, with a warning when it had to change a hole. The demo shows each case it handles, one it refuses, and then a shape with two problems at once, shrinking.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 13 panels, with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). The bold line at the top says where you are. To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 11; script_demo_VSkel_cleanup`.

**Colours:** the input as given is dashed **red**, not filled, with its corners as dots: red marks input as drawn, before any fixing. The cleaned shape is the object: light gray, with solid black walls and its corners as open circles; holes and the outside are white (D026). Where the direction of a loop is the point (panels 3 and 10), large red arrows on its edges show it. The second line of narration gives the result: pieces, holes, corners, and the warning given.

- **Panel 1:** the goal, over the two-problem shape of panel 11.
- **Panel 2, corners on a straight wall (`'three in a line'`).** Three extra corners on the bottom wall are removed: 7 corners given, 4 kept, no warning. A straight wall is then one edge, so no false events appear where the extra corners were.
- **Panel 3, an outline drawn clockwise (`'clockwise input'`).** The arrows run clockwise. As the only loop it must be an outline, so it is turned counter-clockwise, with the warning `VSkel:loopClockwise` (picture below).
- **Panel 4, a hole crossing a wall (`'cutaway'`).** It becomes a notch in the outline (`VSkel:holeNotInside`).
- **Panel 5, a hole cutting right through (`'cut-through'`).** The shape becomes two pieces.
- **Panel 6, a "hole" outside the outline (`'hole outside'`).** It is ignored: 8 corners given, 4 kept.
- **Panel 7, overlapping holes.** They become one hole.
- **Panels 8 and 9, a hole touching the outline along an edge, or at a point.** Each becomes a notch.
- **Panel 10, a loop inside the outline drawn counter-clockwise.** The arrows show both loops running counter-clockwise. The inner one is neither a hole (holes run clockwise) nor a separate shape (it lies inside another), so the clean-up stops with the error `VSkel:holeWrongDirection` rather than guess.
- **Panels 11 and 12, two problems at once, then the skeleton (`'showcase cleanup'`).** An L-shaped outline with hole A crossing the top wall and hole B inside the lower arm. A becomes a notch, B stays a hole (panel 11). Panel 12 plays the cleaned shape shrinking (52 steps), with the input still drawn dashed red: B joins the bottom wall at **step 9** (cut 0.75 m), the lower arm's east end is cut off at **step 12** (1 m), and the last piece ends at 5 m (step 52).
- **Panel 13:** the summary, over the finished skeleton.

![Panel 3, step 1: the clockwise outline as given, dashed red with red arrows running clockwise, over the cleaned shape in light gray with black walls and corner circles.](../Images/VSkel_demo_cleanup_panel3_step1.png)

![Panel 12, step 30: the cleaned L-shaped outline shrinking at cut 2.80 m: one blue piece, thick blue lines and dots (pieces squeezed to lines and points) on the light gray cleaned shape, with the input as given dashed red.](../Images/VSkel_demo_cleanup_panel12_step30.png)

**What to take away:** the clean-up fixes what it can decide without guessing, says so with a warning, and stops with an error where it would have to guess.

## 3. Design questions and choices

1. **Why are the warnings off during the demo?** The demo rules say a demo prints nothing; the narration names each warning instead. The demo switches them off only inside its own helper functions and puts them back as they were, even if the clean-up stops with an error (an `onCleanup` object). It reads the warning given with `lastwarn`, which records a warning even when it is not shown.
2. **Why is a counter-clockwise inner loop an error, not a guess?** The rule is Sean's (Q023 A, cited in the clean-up's header). The reason given here is Claude's reading, not recorded with that answer: turning the loop into a hole is the likely fix, but it could also be a second outline drawn inside by mistake, and the two give different shapes.
3. **How it is done:** the tidy steps (repeated corners, corners on a straight wall, a single clockwise loop) are hand-coded; the hole cases use MATLAB's `polyshape` (union of outlines minus union of holes), which is slow, so it runs only when a hole is not wholly inside. A faster hand-coded version is W012.

**Left out on purpose:**
- **Outlines that overlap each other:** handled by the same `polyshape` step; no test shape shows it alone.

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
- 2026-12-14, Claude: rewritten for the panels (W024) and the new colours (D026: the input dashed red, the cleaned shape light gray, holes white; this replaces the blue-filled holes of Q039 A and the green cleaned shape); pictures of panel 3 and panel 12 step 30.

## Sources
- `DemoScripts/script_demo_VSkel_cleanup.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_polytopeCleanLoops` (its header) and `Documents/Documentation_VertexSkeleton_holes.md`, section 7.
