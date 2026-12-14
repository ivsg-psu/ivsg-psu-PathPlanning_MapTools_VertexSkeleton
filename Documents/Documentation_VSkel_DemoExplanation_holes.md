# Demo explanation: shapes with holes (menu item "holes")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_holes.m` (W019, item 3 of Sean's list). The design of holes in the library is `Documents/Documentation_VertexSkeleton_holes.md`; the README's "How the Shrinking Works", part 3, is the short version. This file points there instead of repeating them.*

**Status:** REVIEWED, 2026-12-14 11:13, Sean Brennan (drafted with Claude, W019; panels W024). Written from the demo as it runs in this release, with its panels and steps; the figures are snapshots of it.

## Review now
- Nothing open.

## 1. What it is for

**The question the demo answers:** what does a hole do to the skeleton?

A hole is a loop inside the outline, given clockwise, so that the material is on the left of every edge, as it is for the outline. Its walls move into the material, so a hole **grows**. Where it reaches another wall, the two loops **join** into one; where it reaches walls on both sides, the shape **splits**. Sean asked for holes in convex and non-convex shapes; the demo shows three combinations.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 11 panels, with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). The bold line at the top says where you are: "Panel 3 of 11, step 42 of 51". To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 6; script_demo_VSkel_holes`.

**Colours:** the original shape's area is light gray; the shape at the present cut is blue (light blue inside, dark-blue edges); white is everything that is not the shape, outside it and in its holes; every wall, holes included, is black; the skeleton is orange. A part squeezed to a line is drawn as thick as the two walls that made it, and a finished point as a dot of that width, so they still read as shape, not skeleton (D027).

![Panel 2, step 1: the ring, a 10 x 5 m rectangle with a 2 x 3 m hole; large red arrows on every edge show the outline running counter-clockwise and the hole clockwise.](../Images/VSkel_demo_holes_panel2_step1.png)

1. **Panel 1:** the goal.
2. **Convex outline, convex hole (panels 2 to 4, the test shape `'ring'`).** Panel 2 shows the loops with a red arrow on each edge: the outline runs counter-clockwise, the hole clockwise, so the shape is always on the left of the arrows (above). Panel 3 plays it shrinking, one frame per step (51 steps). At **step 11** (cut 0.5 m) the hole meets the top and bottom walls at once: it **joins** the outline and the ring **splits** into two rooms ("2 piece(s) with area (was 1), 2 line(s) (was 0), 0 hole(s) (was 1)"). The thin strips above and below the hole are left as lines. At **step 41** (cut 2 m) the rooms become lines; at **step 42** (below) they are thick blue bars and the strips are blue dots, clearly heavier than the orange skeleton. Everything ends at 2.5 m (step 51). Panel 4 says what happened.
3. **Convex outline, non-convex hole (panels 5 to 7).** A 12 × 8 m rectangle with an L-shaped hole, written out in the demo. In panel 6 (57 steps) the hole meets the bottom and top walls at **step 13** (cut 1 m), splitting the shape; the pieces then shrink on their own (events at 1.5, 2, 3, 3.5 and 4 m), the last line ending at 4.5 m (step 57).
4. **Non-convex outline, hole (panels 8 to 10, the test shape `'hole in an L'`).** An L with arms 4 m wide and a small hole near its inside corner. In panel 9 (56 steps) the hole joins the bottom wall first (**step 8**, cut 0.5 m: one hole fewer, still one piece), then at **step 12** (cut 0.75 m) its corner meets the L's inward corner and the shape splits. Joins and splits come in any order.
5. **Panel 11:** the three shapes side by side with their whole skeletons.

![Panel 3, step 42: the ring at cut 2.05 m. The two rooms have become thick blue bars (as thick as the two walls that met) and the strips beside the hole blue dots, above the orange skeleton.](../Images/VSkel_demo_holes_panel3_step42.png)

![Panel 11: the three shapes with holes side by side, light gray with white holes, black walls and their orange skeletons.](../Images/VSkel_demo_holes.png)

**What to take away:** a hole is just more walls; it grows, joins and splits, and each piece goes on shrinking as a shape of its own.

## 3. Design questions and choices

1. **Why must a hole run clockwise?** So that the inside of the material is on the left of every edge, outline and holes alike (D015). Then every wall moves to its left, and the code needs no special case for holes. A loop inside the outline given counter-clockwise is an error (the clean-up demo shows it).
2. **Why an L-shaped hole written in the demo?** None of the test shapes has a non-convex hole, and Sean asked for one. It is written out in the demo so a student can see how a hole is given.
3. **Why panels with buttons?** Sean's review (T004): a reader with this file open can jump to the panel and step it names, and feedback can say "panel 3, step 42". The reader can also pause, step back or slow down, so the pauses are short (D027).
4. **The event texts at the top count, they do not explain:** "2 piece(s) with area (was 1)" is worked out from the skeleton before and after the event. Where two things happen at one cut (a room becoming a line while another line finishes), the counts show the net change.

**Left out on purpose:**
- **Holes that cross the outline, overlap, or lie outside:** the clean-up demo.
- **Several holes joining each other:** the test shape `'showcase warehouse'` has two pillars that do.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Sean runs it from the menu (T004).~~ Done 06:41: rebuilt as panels in the new style (the pilot, T005, approved 09:42 with four refinements, D027).
4. ~~Sean's review of the refinements (T005b).~~ Done 2026-12-14 11:13: "very well done overall".

## Tests for the user
- None open. Sean ran the demos from the menu and reviewed them (2026-12-14: T004 06:41, T005 09:42, T005b and T006 11:13). Claude's hidden check runs all six in menu order in one MATLAB and logs every line of narration: no errors, no warnings.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.
- 2026-12-14, Claude: rewritten for the panels (W024): section 2 cites panels and steps, from the hidden run's log; new style (D026, D027); pictures of panel 2 step 1 and panel 3 step 42 added.

## Sources
- `DemoScripts/script_demo_VSkel_holes.m` and its logged titles (hidden run, 2026-12-14).
- `Documents/Documentation_VertexSkeleton_holes.md` (the holes design).
