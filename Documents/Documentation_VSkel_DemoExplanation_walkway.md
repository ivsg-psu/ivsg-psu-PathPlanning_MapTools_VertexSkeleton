# Demo explanation: finding the walkway by pruning the skeleton (menu item "walkway")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_walkway.m` (W019, item 5 of Sean's list). The pruning is `fcn_VSkel_pruneVertexSkeleton` (W016, D023); its header gives the details, and this file points there instead of repeating them.*

**Status:** REVIEWED, 2026-12-14 11:13, Sean Brennan (drafted with Claude, W019; panels W024; three cases W022; panel 9 D028). Written from the demo as it runs in this release, with its panels; the figures are snapshots of it.

## Review now
- Nothing open.

## 1. What it is for

**The question the demo answers:** where is the centermost path through a building, the one a robot should follow to stay as far as it can from walls and pillars?

Sean (D023): in a building with pillars, the walkway is the centermost path around the pillars. The skeleton already holds it: every point of the skeleton is half way between the walls nearest to it. What hides it is the many dead-end branches that run from the skeleton into the corners. Pruning them, level by level, uncovers the walkway (at `Levels=Inf`) or the hallways (at a small `Levels`).

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 13 panels, each one still picture, with buttons along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`; or the arrow keys, space, minus and plus). To open it at a panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 10; script_demo_VSkel_walkway`.

**Colours:** the building's floor is light gray, every wall black; pillars, and any space a ring of corridors encloses, are holes in the floor, so they are white like the outside (D026). The full skeleton is thin gray, the paths `Levels=1` keeps light orange, the walkway (`Levels=Inf`) thick dark orange. Each case is labelled above its top-left corner (Sean, W022).

Three buildings show the three things pruning can leave (Sean, 2026-12-14 06:41):

- **Panel 1:** the goal.
- **Case A, loops only (panels 2 to 6, test shape `'warehouse with perimeter pillars'`).** A 24 × 14 m warehouse with seven 1 × 1 m pillars near its walls.
  - Panel 3: the full skeleton as a graph (`Levels=0` prunes nothing): 616 straight paths between 610 points. Many are dead-end branches, starting at a corner of a wall or a pillar, where only one path ends.
  - Panel 4: `Levels=1` cuts every branch that is a dead end in the full skeleton back to the first point where three or more paths meet: 416 of 616 kept.
  - Panel 5: `Levels=Inf` (the default) prunes until no dead end is left. Here it removes nothing more: `Levels=1` had already left only loops. The walkway is **a loop round each pillar, all joined into one network**, half way between each pillar and the walls round it. (Claude expected one loop round the warehouse; with pillars this close to the walls, the skeleton gives a loop per pillar instead.)
  - Panel 6: how wide a robot fits. The clearance of a point is its distance to the nearest wall (the fourth output of the pruning). The narrowest place on this walkway is at one of its points (a path that passes a corner can be closer to it in between, but none here is): 1.05 m from the walls, under the pillar 2.1 m from the bottom wall (the test shape's first event). A round robot of radius under 1.05 m can follow the whole walkway.
- **Case B, branches only (panels 7 to 9, test shape `'showcase floor plan'`).** A floor plan with no holes: rooms, a corridor, a hall, a wing. With no hole there is no loop: the skeleton is a tree, 178 paths. `Levels=1` keeps 73, the hallways down the middle of the rooms, the corridor and the wing (panel 8). `Levels=Inf` keeps none, because pruning until no dead end is left removes a whole tree: panel 9 draws only the full skeleton, with a large red message across it, "No Levels=Inf walkway: no loop, so pruning removes every path" (picture below). For a building without holes, choose a small `Levels` (`Levels=2` keeps 15, named in the narration, not drawn).
- **Case C, a loop and branches (panels 10 to 12, test shape `'showcase floor plan with loop'`).** The same floor plan with a corridor through its unused top-left space, from the top of the left room up and across to the wing. The corridors now close a loop round the space they enclose. Full skeleton: 265 paths. `Levels=1` keeps 135: the **loop** through the corridors and the hall, and the **branches** into the rooms and the wing (panel 11). `Levels=Inf` keeps 124: only the loop (panel 12). Choose `Levels` by the question: a small `Levels` keeps the hallways into each room, `Levels=Inf` keeps only the ways round.
- **Panel 13:** the three cases side by side.

![Panel 6: case A, the warehouse with seven pillars (white squares with black walls) on a light gray floor, the full skeleton thin gray, the walkway thick dark orange as a loop round each pillar, and the narrowest place circled in green under a pillar near the bottom wall.](../Images/VSkel_demo_walkway_panel6_step1.png)

![Panel 9: case B, the floor plan without holes, its full skeleton thin gray, and across it a large red message in a red box: No Levels=Inf walkway: no loop, so pruning removes every path.](../Images/VSkel_demo_walkway_panel9_step1.png)

![Panel 12: case C, the floor plan with a corridor loop: the walkway at Levels=Inf (thick dark orange) runs round the loop of corridors; the light orange branches into the rooms and the wing are the extra paths Levels=1 keeps.](../Images/VSkel_demo_walkway_panel12_step1.png)

**What to take away:** pruning the skeleton's dead ends leaves its centermost paths, and the pruning gives their clearance: how much room there is on each side. (The clearance is not the cut: after two parallel walls meet, the cut keeps growing along the line they leave, B034.)

## 3. Design questions and choices

1. **Why are pillars white?** The first picture had red pillars beside the orange walkway, and at a glance they read as more paths (Sean, 2026-12-14 5:45 AM); they were then filled blue (Q039 A). Sean's review of all the demos (T004, 06:41 and 06:46; D026) set one style: the floor light gray, everything that is not floor (outside and holes) white, every wall black. A white square with a black wall on a gray floor does not read as a path.
2. **Why three cases?** Sean (06:41): the walkway is most interesting when each outcome is seen: loops only, branches only, and both. The two new buildings are test shapes in `fcn_VSkel_loadTestShape`, so tests can use them too.
3. **Why a red message on panel 9, not the `Levels=2` paths?** Sean (T006, 11:13; D028): drawn next to the empty walkway, the `Levels=2` paths were so close in colour to the walkway that they "looked like a bug", and every other case ends on a walkway. A panel whose answer is "nothing" now says so in words.
4. **Why show `Levels=Inf` failing on the floor plan?** It is the one surprise of the function (its header says so in a NOTE): a user who tries the default on a building without holes gets nothing back. The demo shows why, and what to use instead.
5. **Why a round robot?** The clearance is a distance to the nearest wall in any direction, so it bounds a disk, not a rectangle. A rectangular robot that turns needs the radius of the circle around it.

**Left out on purpose:**
- **The longest path through a tree** (a "KeepLongest" option for shapes without holes): an idea in the function's TO-DO, not built.
- **Path planning along the walkway** (choosing a route between two points): since 2026-12-26, `fcn_VSkel_findHallwayRoute` and menu demo 15.

## Plan
1. ~~The demo (W019).~~ Done 2026-12-14.
2. ~~This explanation (W019).~~ Draft 2026-12-14.
3. ~~Pillars in a colour far from the walkway (Sean, 2026-12-14 5:45 AM; Q039 A).~~ Done 2026-12-14.
4. ~~Sean runs it from the menu (T004).~~ Done 06:41: three labelled cases (W022), rebuilt as panels in the demo 3 pilot's style (W021, W024, D026, D027).
5. ~~Sean's review of the rebuilt demos (T006).~~ Done 2026-12-14 11:13: "very well done overall"; panel 9 changed to say "no walkway" in red (D028).

## Tests for the user
- None open. Sean ran the demos from the menu and reviewed them (2026-12-14: T004 06:41, T005 09:42, T005b and T006 11:13). Claude's hidden check runs all six in menu order in one MATLAB and logs every line of narration: no errors, no warnings.

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Sean (5:45 AM, chat): "the pillars have a color too close to the walkway. Please plot the pillars either with same color as walls or in a distinctly different color (blue)". Done: pillars filled blue.
- 2026-12-14, Claude: first write (W019), from the demo's logged titles and its last frame.
- 2026-12-14 06:41, Sean (chat, T004): three labelled cases (loop only, branch only, loop and branch). Done: the warehouse with seven pillars, the floor plan, and the floor plan with a corridor loop; rewritten for the panels (W024) and the new colours (D026).
- 2026-12-14 11:13, Sean (chat, T006): panel 9's `Levels=2` paths next to the empty walkway were confusing; "put a big red text message on top of the entire figure that simply says there are no levels equal infinity walkways" (D028). Done: full skeleton only, red message; picture of panel 9 added.

- 2026-12-26, Claude (card #5, Q145 A): the cut was called the clearance here and in panels 6 and 13; corrected, and the demo reads the new `clearances` output (the narrowest place is the same, 1.05 m). Picture of panel 6 replaced.
- 2026-12-26 05:17, Claude (B041): the sentence that said a path is always narrowest at an end is corrected; the number stays 1.05 m.

## Sources
- `DemoScripts/script_demo_VSkel_walkway.m` and its logged titles (hidden run, 2026-12-14).
- `fcn_VSkel_pruneVertexSkeleton` (its header); D023.
