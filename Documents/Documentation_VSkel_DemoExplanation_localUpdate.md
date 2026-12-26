# Demo explanation: a local change to a shape (menu item "localUpdate")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_localUpdate.m` (menu item 13). The study it shows, with its checks and limits, is in `Documentation_VertexSkeleton_research_locality.md`, sections 6 and 7; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-26, Claude (Sean, 12:47: demos for the sub-sessions that have none, "so that their work is exposed clearly for users in the future"). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** six panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 3; script_demo_VSkel_localUpdate`. It plays in about 40 s.

**Colours:** the outline after the edit dark, before it dotted blue (seen only where the two differ); paths of the skeleton that were kept gray, those found again orange.

- **Panel 1, the question.** One corner of the horse's front leg has moved. Did the whole skeleton have to be found again?

![Panel 1: a horse with its skeleton in gray; one corner of the front leg has moved from a dotted blue line.](../Images/VSkel_demo_localUpdate_panel1_step1.png)

- **Panel 2, the update (16 steps).** As the corner is pulled out, only the paths beside it change. The number of changed paths does not grow with the size of this edit: about 9% of the skeleton at every step.

![Panel 2, step 12: the same horse; five short paths beside the moved corner are orange.](../Images/VSkel_demo_localUpdate_panel2_step12.png)

- **Panel 3, four kinds of change.** A corner, a notch, a pillar and a wall. The update starts at the walls that were edited, and spreads until the paths it finds are the old ones again.

![Panel 3: four shapes with the changed paths in orange: 9, 13, 12 and 4% of the skeleton.](../Images/VSkel_demo_localUpdate_panel3_step1.png)

- **Panel 4, the study.** 648 edits, one dot each. The more of the skeleton changes, the more work the update does; it never does more than finding everything again.

![Panel 4: a cloud of dots rising from the lower left to the line at 100% of the work.](../Images/VSkel_demo_localUpdate_panel4_step1.png)

- **Panel 5, the size of the outline.** The same edit on outlines of 24 to 384 corners. The work saved grows with the size, but keeping track of the old skeleton takes time too: up to 96 corners the update was the slower way.

![Panel 5: two lines on logarithmic scales; the update's rises much more slowly.](../Images/VSkel_demo_localUpdate_panel5_step1.png)

- **Panel 6, a visual summary.** Four claims, each with its picture.

![Panel 6: four pictures: the bush with few orange paths, two bars of matching results, the two lines of panel 5, and bars of the time.](../Images/VSkel_demo_localUpdate_panel6_step1.png)

- **After the demo,** when its figure is closed, the Command Window says where the study is, and how to find a skeleton again today.

**What to take away:** a local change stays local, and only that part needs finding again. It pays on large outlines, and it is not yet a function of the library.

## 3. Design choices
1. **Why replay the study's results?** The update is a study's prototype in `Studies/`, which is never on the path. The demo reads `Data/demoData_VSkel_localUpdate.mat`, written by `Studies/fcn_VSkel_studyLocalUpdateDemoData.m`, which stops if any update shown differs from a full run.
2. **The percentages of panels 1 to 3** count a path as changed when any of it changed. The study's own counts (panel 4) take only the changed part of each path, so for the same edit they can be lower.
3. **The times of panels 5 and 6** compare the prototype with itself, before the library's skeleton was made faster. Whether an update would still pay inside the library has not been measured.

## Plan
1. ~~The demo, menu item 13, its data file, and this file.~~ 2026-12-26.
2. Sean looks at it (below).

## Tests for the user
- **T019, the look of menu demo 13.** Run `script_demo_VSkel`, choose demo 13, and let it play once. Judge: is it clear that only the orange part was found again, and that this is a study and not yet a function? Are the colours and the pace right? Code has checked that every panel draws and that its numbers are the study's.

## Open questions
(none open)

## Change log
- 2026-12-26, about 1:05 PM, Claude: built after Sean's request of 12:47; section 2 written from the run, with six pictures.
