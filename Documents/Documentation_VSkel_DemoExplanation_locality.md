# Demo explanation: a local change stays local (menu item "locality")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_locality.m` (menu item 12). The studies behind it, with their checks and limits, are sections 6 to 8 of `Documentation_VertexSkeleton_research_locality.md`; this file points there instead of repeating them.*

**Status:** REBUILT, 2026-12-26, Claude, after Sean's review of 15:37 (D085). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** seven panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 3; script_demo_VSkel_locality`. It first finds the skeletons of about 60 edited shapes (about 10 s), then plays in about 45 s.

**Colours:** the outline dark, and gray where it was before the edit; the edited walls red; the skeleton before the edit light gray, all of it; the parts that are new after the edit blue; where a change was predicted to be possible, pale red.

- **Panel 1, the question.** A map of nine rooms with hallways, 120 corners. One corner in the middle will move. The strip on top is the whole map; the box in it is the part shown below.

![Panel 1: a long map in a strip, and one room enlarged with a red dot at its top right corner; the skeleton is blue.](../Images/VSkel_demo_locality_panel1_step1.png)

- **Panel 2, what changes (12 steps).** The corner is pulled out. The new branches are blue; under them, in light gray, is the whole old skeleton, so the difference shows. About 4% of the skeleton is new, and nothing at all changes in the other rooms.

![Panel 2, step 12: the corner pulled out between two red walls; blue branches in that room only.](../Images/VSkel_demo_locality_panel2_step12.png)

- **Panel 3, the prediction (2 steps).** A point can change only if an edited wall, before or after the edit, could sweep it before any other wall. That follows from the walls alone (`fcn_VSkel_predictChange`): no skeleton is found. Step 2 adds what did change: all of it is inside. The prediction is "at most": it includes places that turn out to stay the same, such as the first part of the hallway, whose lower wall sweeps a different strip after the edit though it does not move.

![Panel 3, step 2: a pale red region round the two red walls, with every blue branch inside it.](../Images/VSkel_demo_locality_panel3_step2.png)

- **Panel 4, the kind of edit and its place.** A corner moved, a hallway made wider, a side room added, a pillar moved. The change reaches along the whole length of the edited walls, and away from them only as far as the space is wide there. So in a hallway it stays narrow; round a pillar in an open hall it goes far.

![Panel 4: four edits, each with its pale red region, and the blue branches inside.](../Images/VSkel_demo_locality_panel4_step1.png)

- **Panel 5, many edits.** Forty random corners of the map moved. Every dot is on or under the red line: no change was larger than its prediction. Each edit was also checked branch by branch: none had a change outside.

![Panel 5: dots of the changed share against the predicted share, all under a red line.](../Images/VSkel_demo_locality_panel5_step1.png)

- **Panel 6, what it is good for.** The local-update study found again only the part that changed, on 648 edits, each time exactly. The work saved grows with the size of the outline; in time, it paid only above about 100 to 200 corners.

![Panel 6: the work of the update and of finding everything again, and bars of the update's time.](../Images/VSkel_demo_locality_panel6_step1.png)

- **Panel 7, a visual summary.** Four claims, each with its picture.

![Panel 7: the map with a local change, the side room with its prediction, the forty edits, and the work saved.](../Images/VSkel_demo_locality_panel7_step1.png)

**What to take away:** a change in one place changes the skeleton only near that place, and how far it can reach is known beforehand, from the kind of edit and the walls around it.

## 3. Design choices
1. **Is the prediction exact?** It never leaves out a change (so far: these edits, and 90 more on six kinds of shape in the function's test script), but it can include places that stay the same: here about twice the part that did change.
2. **Why is panel 6 stored?** The update is a study's prototype in `Studies/`, never on the path. The panel reads `Data/demoData_VSkel_localUpdate.mat`. Its times compare the prototype with itself, before the library's skeleton was made faster; whether an update would still pay inside the library has not been measured.

## Plan
1. ~~The demo, first about the study (then menu item 13), now about locality (menu item 12), and this file.~~ 2026-12-26.
2. Sean looks at it (below).

## Tests for the user
- **T019b, the look of menu demo 12.** Run `script_demo_VSkel`, choose demo 12, and let it play once. Judge: is it clear that the change stays in one room? Is it clear what the pale red region says, and that it is known before the skeleton? Are red, blue and light gray easy to follow? Code has checked that every panel draws and that no change lies outside its prediction.

## Open questions
(none open)

## Change log
- 2026-12-26, 4:30 PM, Claude: rebuilt after Sean's review of 15:37 (T019 not passed): a long map, the change predicted beforehand, the edit red, the new branches blue, the whole old skeleton light gray, no dotted lines. Renamed from `localUpdate`.
- 2026-12-26, about 1:05 PM, Claude: first version, the main results of the local-update study, six panels.
