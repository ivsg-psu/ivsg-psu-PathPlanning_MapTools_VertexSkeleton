# Demo explanation: finding the walkway by pruning the skeleton (menu item "walkway")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_walkway.m` (W019, item 5 of Sean's list). The pruning is `fcn_VSkel_pruneVertexSkeleton` (W016, D023); its header gives the details, and this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Sean Brennan (drafted with Claude, W019). Written from the demo as it runs today; the figure below is its last frame.

## Review now
- **(Claude to user)** Nothing to decide. The pace is for Sean to judge from the menu (T004).

## 1. What it is for

**The question the demo answers:** where is the centermost path through a building, the one a robot should follow to stay as far as it can from walls and pillars?

Sean (D023): in a building with pillars, the walkway is the centermost path around the pillars. The skeleton already holds it: every point of the skeleton is as far from the nearest wall as the cut at which a corner passed it. What hides it is the many dead-end branches that run from the skeleton into the corners. Pruning them, level by level, uncovers the walkway (at `Levels=Inf`) or the hallways (at a small `Levels`).

## 2. What to notice, step by step

![The walkway demo's last frame: left, the warehouse with two pillars (filled blue), its full skeleton (light gray) and the walkway (orange) looping around the pillars, with the narrowest place circled in green; right, the floor plan without holes and its hallways at Levels=1 (orange).](../Images/VSkel_demo_walkway.png)

The warehouse is the test shape `'showcase warehouse'`: 20 × 10 m, a loading dock cut into its top wall, and two pillars (holes, filled blue) near the bottom wall.

1. **The full skeleton as a graph (step 1).** `Levels=0` prunes nothing: 236 straight paths between 235 points. Many are dead-end branches, starting at a corner of a wall or a pillar, where only one path ends.
2. **Prune once (step 2, `Levels=1`).** Every branch that is a dead end in the full skeleton is cut back to the first point where three or more paths meet: 112 of 236 paths kept.
3. **Prune until no dead end is left (step 3, `Levels=Inf`, the default).** 97 paths are kept, all in loops: the walkway around the pillars, half way between the pillars and the walls around them. (Here `Levels=2` already gives the same 97.)
4. **How wide a robot fits (step 4).** Along a path the clearance changes linearly, so the narrowest place on the walkway is at one of its points. Here it is 0.50 m from the walls, at the lower left of the small pillar, which stands 1 m from the bottom wall: a round robot of radius under 0.50 m can follow the whole walkway.
5. **A building without holes (step 5, `'showcase floor plan'`).** With no hole there is no loop: the skeleton is a tree. `Levels=1` keeps 73 of 178 paths, the hallways down the middle of the rooms, the corridor and the wing; `Levels=2` keeps 15; `Levels=Inf` keeps none, because pruning until no dead end is left removes a whole tree. For a shape without holes, choose a small `Levels`.

**What to take away:** pruning the skeleton's dead ends leaves its centermost paths, and the cut along them is the clearance: how much room there is on each side.

## 3. Design questions and choices

1. **Why pillars filled blue?** The first picture had red pillars beside the orange walkway, and at a glance they read as more paths (Sean, 2026-12-14 5:45 AM). Holes are now filled blue in every demo (Q039 A).
2. **Why show `Levels=Inf` failing on the floor plan?** It is the one surprise of the function (its header says so in a NOTE): a user who tries the default on a building without holes gets nothing back. The demo shows why, and what to use instead.
3. **Why a round robot?** The clearance is a distance to the nearest wall in any direction, so it bounds a disk, not a rectangle. A rectangular robot that turns needs the radius of the circle around it.

**Left out on purpose:**
- **The longest path through a tree** (a "KeepLongest" option for shapes without holes): an idea in the function's TO-DO, not built.
- **Path planning along the walkway** (choosing a route between two points): beyond this library.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Pillars in a colour far from the walkway (Sean, 2026-12-14 5:45 AM; Q039 A).~~ Done 2026-12-14.
4. Sean runs it from the menu and judges the pace (T004).

## Tests for the user
- T004 (all seven menu demos; in `Documents/Claude/work_queue.md`). Hidden check: `Project_VertexSkeleton\scratch\claudeRun_demosW019.m`.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Sean (5:45 AM, chat): "the pillars have a color too close to the walkway. Please plot the pillars either with same color as walls or in a distinctly different color (blue)". Done: pillars filled blue.
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.

## Sources
- `DemoScripts/script_demo_VSkel_walkway.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_pruneVertexSkeleton` (its header); D023.
