# Demo explanation: shapes with holes (menu item "holes")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_holes.m` (W019, item 3 of Sean's list). The design of holes in the library is `Documents/Documentation_VertexSkeleton_holes.md`; the README's "How the Shrinking Works", part 3, is the short version. This file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace is for Sean to judge from the menu (T004).

## 1. What it is for

**The question the demo answers:** what does a hole do to the skeleton?

A hole is a loop inside the outline, given clockwise, so that the material is on the left of every edge, as it is for the outline. Its walls move into the material, so a hole **grows**. Where it reaches another wall, the two loops **join** into one; where it reaches walls on both sides, the shape **splits**. Sean asked for holes in convex and non-convex shapes; the demo shows three combinations.

## 2. What to notice, step by step

![The holes demo's last frame: three shapes with holes (filled blue) and their skeletons (orange): a rectangle with a rectangular hole, a rectangle with an L-shaped hole, and an L-shaped outline with a small square hole.](../Images/VSkel_demo_holes.png)

Each step first shows the loops with arrows on their edges (the outline counter-clockwise, the hole clockwise), then plays the shape shrinking, naming each event in the title.

1. **Convex outline, convex hole (step 1, the test shape `'ring'`).** A 10 × 5 m rectangle with a 2 × 3 m hole, 1 m from the top and bottom walls. At cut 0.5 m the hole meets both walls at once: it **joins** the outline and the ring **splits** into two rooms (title: "2 piece(s) with area (was 1), 2 line(s) (was 0), 0 hole(s) (was 1)"). The thin strips above and below the hole are left as lines. The rooms become lines at 2 m, and everything ends at 2.5 m.
2. **Convex outline, non-convex hole (step 2).** A 12 × 8 m rectangle with an L-shaped hole, written out in the demo. The hole meets the bottom and top walls at 1 m, splitting the shape; the pieces then shrink on their own, the last line ending at 4.5 m.
3. **Non-convex outline, hole (step 3, the test shape `'hole in an L'`).** An L with arms 4 m wide and a small hole near its inside corner. The hole joins the bottom wall first (0.5 m, one hole fewer, still one piece), then at 0.75 m its corner meets the L's inward corner and the shape splits. Joins and splits come in any order.

**What to take away:** a hole is just more walls; it grows, joins and splits, and each piece goes on shrinking as a shape of its own.

## 3. Design questions and choices

1. **Why must a hole run clockwise?** So that the inside of the material is on the left of every edge, outline and holes alike (D015). Then every wall moves to its left, and the code needs no special case for holes. A loop inside the outline given counter-clockwise is an error (the clean-up demo shows it).
2. **Why an L-shaped hole written in the demo?** None of the test shapes has a non-convex hole, and Sean asked for one. It is written out in the demo so a student can see how a hole is given.
3. **The event texts in the title count, they do not explain:** "2 piece(s) with area (was 1)" is worked out from the skeleton before and after the event. Where two things happen at one cut (a room becoming a line while another line finishes), the counts show the net change.

**Left out on purpose:**
- **Holes that cross the outline, overlap, or lie outside:** the clean-up demo.
- **Several holes joining each other:** the walkway demo's warehouse has two pillars that do.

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
- `DemoScripts/script_demo_VSkel_holes.m` and its logged titles (hidden run, 2026-12-14).
- `Documents/Documentation_VertexSkeleton_holes.md` (the holes design).
