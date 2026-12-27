# Demo explanation: the shape at one cut, with no skeleton (menu item "directCut")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_directCut.m` (menu item 14; it follows menu demo 13, convex pieces, whose idea it uses). The study behind it, with its checks and limits, is section 6 of `Documentation_VertexSkeleton_research_convexPieces.md`; this file points there instead of repeating it.*

**Status:** BUILT, 2026-12-26, Claude (Sean, 12:47: demos for the sub-sessions that have none, "so that their work is exposed clearly for users in the future"). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** eight panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_directCut`. It plays in about 45 s.

**Colours:** the starting shape light gray with a dark outline; each wall's strip in a colour of its own; the shape at the cut blue; the paths of the inward corners orange; what a wrong rule misses red; the skeleton's answer black.

- **Panel 1, the question.** How much floor is left 1.2 m away from every wall? Only this one cut is wanted. Menu demo 13 showed that inward corners and their paths divide a shape; the same paths answer this question without cutting anything up.

![Panel 1: a floor plan with three blue outlines, one in each room, 1.2 m inside the walls.](../Images/VSkel_demo_directCut_panel1_step1.png)

- **Panel 2, strips (16 steps).** Each wall of an L sweeps a strip as it moves in. What no strip has reached is the shape at the cut. At an outward corner a strip ends square to its wall, and strips may overlap. At the inward corner the two strips meet along the orange path.

![Panel 2, step 13: an L with a coloured strip along each wall, an orange line from the inward corner, and the blue L that is left.](../Images/VSkel_demo_directCut_panel2_step13.png)

- **Panel 3, a wrong way, on purpose.** It shows why the path matters; the library does not work this way. If the strips ended square at the inward corner too, neither would sweep the red piece, and the answer would be too large by it.

![Panel 3: the same L with a red square at the inward corner that no strip covers.](../Images/VSkel_demo_directCut_panel3_step1.png)

- **Panel 4, two inward corners (16 steps).** In the T the two orange paths meet, at a cut of 1 m, and stop. After that the strips' ends run square to their walls. In general a path stops at a wall, or where another corner's path got there first. With this rule the method is not limited to simple shapes: it was right on all 343 shapes of the study.

![Panel 4, step 15: a T with two orange paths that have met, and a thin blue rectangle left in its bar.](../Images/VSkel_demo_directCut_panel4_step15.png)

- **Panel 5, a real shape (16 steps).** The same rule on a drawn horse with 49 walls. Each picture is worked out by itself from the starting walls.

![Panel 5, step 6: the horse with the blue outline of its shape at this cut.](../Images/VSkel_demo_directCut_panel5_step6.png)

- **Panel 6, is it right?** The direct outline lies under the skeleton's own at three cuts. The difference in area, worked out as the demo runs, is rounding.

![Panel 6: the horse with wide light blue outlines and thin black ones on top of them.](../Images/VSkel_demo_directCut_panel6_step1.png)

- **Panel 7, which is faster?** Both ways are timed on your computer as the demo opens. The direct way costs the same for every cut; the skeleton costs its time once. Where the lines cross depends on the computer and on what else it is doing: about 4 to 9 cuts in the runs so far.

![Panel 7: time against the number of cuts: a rising blue line crosses a flat black one.](../Images/VSkel_demo_directCut_panel7_step1.png)

- **Panel 8, a visual summary.** Four claims, each with its picture.

![Panel 8: four pictures: strips on the L, paths on the T, the horse's outlines, and the two time lines.](../Images/VSkel_demo_directCut_panel8_step1.png)

- **After the demo,** when its figure is closed, the Command Window shows where the demo script is and the calls behind it, ready to copy.

**What to take away:** for one cut or a few, go straight from the walls; for many cuts of one shape, find the skeleton once and store it.

## 3. Design choices
1. **Why an L and a T of its own?** The strips are drawn by the demo itself, from the corner's path worked out by hand, since the function does not give its strips back. On these two shapes that takes a few lines, and the blue outline, which does come from the function, shows at once if a strip were wrong.
2. **Why time it live?** A stored time would be another computer's.
3. **What the demo leaves out:** the convex pieces the study began with. The study found that they are not needed for the answer (its section 6.2). Walls with different weights, and growing outward, are not handled by the function.

## Plan
1. ~~The demo, menu item 14 (first 12), and this file.~~ 2026-12-26.
2. Sean looks at it (below).

## Tests for the user
- **T018b, the look of menu demo 14.** Run `script_demo_VSkel`, choose demo 14 after demo 13, and let it play once. Judge: is it clear how the strips make the shape, why the orange paths matter, and when to use which way? Is it clear now that panel 3 is a wrong way, shown on purpose? Are the colours and the pace right? Code has checked that every panel draws and that the numbers are worked out live.

## Open questions
(none open)

## Change log
- 2026-12-26, 4:30 PM, Claude: after Sean's review of 15:37 (T018 not passed): now menu demo 14, after a demo of the convex pieces (13); panels 1 to 4 reworded, so that the idea is tied to that demo and the wrong way of panel 3 is called one.
- 2026-12-26, about 1:00 PM, Claude: built after Sean's request of 12:47; section 2 written from the run, with eight pictures.
