# Demo explanation: potential fields and hallways (menu item "potentialFields")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_potentialFields.m` (card #5, menu item 11). The study it shows, with its checks and limits, is in `Documentation_VertexSkeleton_research_potentialFields.md`, sections 5 and 6; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-26, Claude (Sean, 05:25: "add a demo item to the menu that shows main results of this potential field planner"). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** nine panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 5; script_demo_VSkel_potentialFields`. It plays in about 50 s.

**Colours:** the floor light gray, walls black, racks and pillars white; the potential field's path and its stalls orange, the random walk violet, the hallway escape blue, the route along the hallways green, hallways gray. The robot is the yellow disk, drawn at its true size (radius 0.2 m).

- **Panel 1, the task.** A round robot must go from the start to the goal. A U-shaped rack, open to the left, stands between them.
- **Panel 2, a potential field (16 steps).** The goal pulls, the walls push, and the robot always steps downhill. It drives into the rack and stops in its corner: a local minimum, a place where every step leads uphill.

![Panel 2, step 16: the orange path runs from the start into the U-shaped rack and stops at a cross marked stall.](../Images/VSkel_demo_potentialFields_panel2_step16.png)

- **Panel 3, a random way out (16 steps).** At each stall the robot walks 6 m at random, then follows the field again, which leads back to the same corner. It gives up after 219 m.

![Panel 3, step 16: the violet path fills the inside of the rack and never leaves it.](../Images/VSkel_demo_potentialFields_panel3_step16.png)

- **Panel 4, the hallways.** The skeleton of the floor without its corner branches. The line inside the rack is a dead end, but it is joined to the ring around the rack: that is why it leads out.
- **Panel 5, the hallway escape (16 steps).** From the stall, straight to the nearest hallway, then along it. The goal is reached after 39.1 m, of which much is the way into the trap and out again.

![Panel 5, step 10: the blue path has left the stall along the hallway inside the rack.](../Images/VSkel_demo_potentialFields_panel5_step10.png)

- **Panel 6, hallways from the start (16 steps).** The new function `fcn_VSkel_findHallwayRoute`, run as the demo opens. The route never enters the rack: 22.5 m. It leaves the hallway as soon as the goal is in sight.

![Panel 6, step 16: the green route follows the hallway round the rack and leaves it for the goal, 22.5 m.](../Images/VSkel_demo_potentialFields_panel6_step16.png)

- **Panel 7, the study.** Four maps, 200 random starts and goals on each. The orange dots are where the plain field stalled: 144 of 800, most of them in the floor plan and round the U rack.

![Panel 7: the four maps with gray hallways and orange dots at the stalls: 10, 4, 72 and 58 of 200.](../Images/VSkel_demo_potentialFields_panel7_step1.png)

- **Panel 8, goals reached.** 82% for the plain field, 89% with random walks, 100% for every method that follows the hallways.

![Panel 8: six bars: 82, 83, 89, 100, 100 and 100% of 800 goals reached.](../Images/VSkel_demo_potentialFields_panel8_step1.png)

- **Panel 9, a visual summary.** Four claims, each with its picture and a number that shows it. The last one is a limit: a Voronoi graph of the same walls does as well, so the result is about following hallways, not about the skeleton in particular.

![Panel 9: four pictures. The stalls round the rack; the hallway escape; the green route beside the longer blue one; the skeleton in dark lines over an orange Voronoi graph.](../Images/VSkel_demo_potentialFields_panel9_step1.png)

- **After the demo,** when its figure is closed, the Command Window shows where the demo script is and the calls behind it, ready to copy.

**What to take away:** a robot that only steps downhill gets stuck; the hallways of the skeleton know the way round. If the map is known, ask them first.

## 3. Design choices
1. **Why replay the study's runs?** The counts and the field's paths come from the study's own results (`Data/demoData_VSkel_potentialFields.mat`, written by `Studies/script_study_VSkel_potentialFieldsW057.m`), so the demo cannot disagree with the study, and it opens in under a second. The 800 pairs take minutes. The route of panel 6 is found live, since that is the function a reader will use.
2. **Why this pair?** It is the first of the study's 200 pairs on the U rack map whose field stalls inside the rack. Its escape is longer than most: 1.7 times the route from the start, against 1.3 times for the median stalled pair.
3. **What the demo leaves out:** the shapes of the fields, the tuning, and the weighted hallways. They are in the study's document.

## Plan
1. ~~The route function, with tests (Q203 A).~~ 2026-12-26.
2. ~~The demo, menu item 11, and this file.~~ 2026-12-26.
3. Sean looks at it (below).

## Tests for the user
- **The look of menu demo 11** (a T-number from the main session's list). Run `script_demo_VSkel`, choose demo 11, and let it play once. Judge: is the story clear without explanation, are the colours easy to tell apart, and is the pace right? Code has checked that every panel draws, that it runs from the menu without warnings, and that its numbers are the study's.

## Open questions
(none open)

## Change log
- 2026-12-26 05:35, Claude: built after Sean's request of 05:25; section 2 written from the run, with seven pictures.
