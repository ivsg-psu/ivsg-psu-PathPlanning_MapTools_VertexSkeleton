# Demo explanation: fixing poorly drawn outlines and holes (menu item "cleanup")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_cleanup.m` (W019, item 4 of Sean's list). The clean-up's rules are in the header of `fcn_VSkel_polytopeCleanLoops` and in section 7 of `Documents/Documentation_VertexSkeleton_holes.md`; this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace is for Sean to judge from the menu (T004).

## 1. What it is for

**The question the demo answers:** what happens when the outline or the holes are drawn badly?

Users rarely give perfect input. `fcn_VSkel_polytopeCleanLoops` runs at the start of `fcn_VSkel_polytopeFindVertexSkeleton` and turns most bad input into a clean shape, with a warning when it had to change a hole. The demo shows each case it handles, one it refuses, and then a shape with two problems at once, shrinking.

## 2. What to notice, step by step

![The clean-up demo's last frame: an L-shaped outline given with one hole crossing its top wall and one hole inside (dashed), and the skeleton of the cleaned shape (orange), in which the crossing hole has become a notch.](../Images/VSkel_demo_cleanup.png)

In each step the input as given is dashed (outline black, holes lightly filled blue, corners as dots) and the cleaned shape is filled light green with solid dark-green outlines (corners as circles). Holes are blue in every demo, a colour far from the orange skeleton (Sean, Q039 A). The second title line gives the result: pieces, holes, corners, and the warning given.

- **Step 1, corners on a straight wall (`'three in a line'`).** Three extra corners on the bottom wall are removed: 7 corners given, 4 kept, no warning. A straight wall is then one edge, so no false events appear where the extra corners were.
- **Step 2, an outline drawn clockwise (`'clockwise input'`).** As the only loop it must be an outline, so it is turned counter-clockwise, with the warning `VSkel:loopClockwise`.
- **Step 3, a hole crossing a wall (`'cutaway'`).** It becomes a notch in the outline (`VSkel:holeNotInside`).
- **Step 4, a hole cutting right through (`'cut-through'`).** The shape becomes two pieces.
- **Step 5, a "hole" outside the outline (`'hole outside'`).** It is ignored: 8 corners given, 4 kept.
- **Step 6, overlapping holes.** They become one hole.
- **Steps 7 and 8, a hole touching the outline along an edge, or at a point.** Each becomes a notch.
- **Step 9, a loop inside the outline drawn counter-clockwise.** It is neither a hole (holes run clockwise) nor a separate shape (it lies inside another), so the clean-up stops with the error `VSkel:holeWrongDirection` rather than guess.
- **Step 10, two problems at once, then the skeleton (`'showcase cleanup'`).** An L-shaped outline with hole A crossing the top wall and hole B inside the lower arm. A becomes a notch, B stays a hole, and the skeleton of the cleaned shape is played shrinking, with the input still drawn dashed.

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
3. Sean runs it from the menu and judges the pace (T004).

## Tests for the user
- T004 (all seven menu demos; in `Documents/Claude/work_queue.md`). Hidden check: `Project_VertexSkeleton\scratch\claudeRun_demosW019.m`.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.

## Sources
- `DemoScripts/script_demo_VSkel_cleanup.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_polytopeCleanLoops` (its header) and `Documents/Documentation_VertexSkeleton_holes.md`, section 7.
