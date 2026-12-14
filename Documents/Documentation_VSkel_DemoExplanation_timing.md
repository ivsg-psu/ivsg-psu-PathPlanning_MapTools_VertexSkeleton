# Demo explanation: timing, a robot probing a field of bushes (menu item "timing")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_timing.m` (W025, menu item 7). Its design, with Sean's words and the measurements behind it, is in `Documentation_VertexSkeleton_timingDemo.md`; this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14, Claude (W025), for Sean's review (T008). Written from the demo as it runs, with its panels and steps; the figures are snapshots of one hidden run on Sean's computer.

## Review now
- **(Claude to user)** T008, below: run the demo from the menu and judge its look and story.

## 1. What it is for

**The question the demo answers:** when the push depth changes, how much faster is it to reuse skeletons found beforehand than to find them again?

Sean's scenario (design file, section 1): a robot drives among bushes whose outlines come from a map made beforehand, for example from aerial pictures. Those outlines are soft. The robot can push into a bush, but it does not know how far until it tries. Each time it learns a new push depth, every bush near it has to be shrunk by that depth to find where it can drive. The demo times this update two ways, live, on the computer that runs it:
- **(A)** find each bush's skeleton again, then shrink the bush;
- **(B)** reuse the skeletons found once, when the map was made, and move each corner along its path to the new depth.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 7 panels. Buttons run along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`); the arrow keys, space, minus and plus do the same. The bold line at the top says where you are. To open the demo at a given panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 5; script_demo_VSkel_timing`.

**Before the figure opens:** the demo prints two lines to the Command Window and is busy for several seconds. First it finds every bush's skeleton for the map. Then it finds them all again, to time way (A).

**Colours:** each bush as mapped is light gray with a black outline, and a bush after the push is pale blue with dark blue edges. Skeletons are orange. White is the free space the robot may drive in. The robot is a dark red disc with a white heading arrow; it is an icon only, and its size plays no part (Q058 A).

- **Panel 1, the field.** Nine bushes on a 3 × 3 grid, 3.4 m apart. The middle one is a real bush; the other eight are random lobed bushes (test shape `'random bush'`, seeds 1 to 8, each moved by up to 0.2 m from its grid point). The robot waits below the middle bush.

![Panel 1: nine bushes in light gray with black outlines on a 3 x 3 grid; the middle one, the real bush, is wider and irregular; the robot's red icon is just below it.](../Images/VSkel_demo_timing_panel1_step1.png)

- **Panel 2, the real bush.** The photo `Images/SingleBush/SingleBush.jpg` (Sonny Baccam, Unsplash) with the bush's outline drawn on it. The outline was traced by colour, scaled to 2.5 m wide, smoothed by 10 cm (which fills the small bays between leaves) and simplified to 56 corners: test shape `'single bush'` (D036, D037). Without the smoothing, the sharp notches of a traced outline cut deep wedges into the shrunk shape, because the skeleton's offset is mitered.

![Panel 2: the photo of a yellow-leaved bush against dark shrubs, with its smoothed outline drawn white under black round the yellow leaves.](../Images/VSkel_demo_timing_panel2_step1.png)

- **Panel 3, the map, prepared once.** Every bush's skeleton (orange), found beforehand: 9 bushes, 440 corners in all. The narration gives the time this took on the computer running the demo (4.0 s and 6.5 s in two of Claude's runs).
- **Panel 4, the probe (11 steps).** A close-up of the middle bush. The robot pushes in from below, 2 cm per step, up to 0.2 m. At each step the bush is drawn shrunk by the depth reached so far, read straight from its skeleton.

![Panel 4, step 11: the middle bush close up, its skeleton in orange, the bush shrunk by 0.2 m in pale blue inside the light gray mapped bush; the robot's icon touches the shrunk outline from below, at the end of a dotted path.](../Images/VSkel_demo_timing_panel4_step11.png)

- **Panel 5, every bush updated, timed two ways (2 steps).** Every bush is shown at the 0.2 m push. Step 1 gives the time of way (A) for one update of the field; step 2 adds way (B) and the ratio between them, in a box above the field and in the narration. In three of Claude's runs, (A) took 3.4 to 5.3 s and (B) 0.24 to 0.47 ms, so (B) was 7,700 to 16,000 times faster.

![Panel 5, step 2: every bush shrunk by 0.2 m (pale blue inside light gray); above the field a box gives way (A), 5.3 s, way (B), 0.33 ms, and "(B) is about 16,000 times faster".](../Images/VSkel_demo_timing_panel5_step2.png)

- **Panel 6, repeated probing (20 steps).** The robot learns its push depth in 20 steps of 2 cm, up to 0.4 m, and after each step every bush is updated. The plot shows the total time so far, on a log scale. Way (B) is measured at every update. Way (A) is not run 20 times: its line is the one update measured for panel 5, times the number of updates, and the legend says so. The narration gives how many updates a second each way allows: in Claude's runs, (A) about 0.2 to 0.3, and (B) about 2,000 to 2,600.

![Panel 6, step 20: total time against number of updates, log scale; the dashed red line of way (A) rises to about 100 s, the solid blue line of way (B) stays near 0.01 s.](../Images/VSkel_demo_timing_panel6_step20.png)

- **Panel 7, summary.** The field at the 0.2 m push, with the skeletons that make the update quick, and the run's ratio in the narration.

**What to take away:** a bush's skeleton is found once, when the map is made. After that, any push depth is a reuse that costs a fraction of a millisecond for the whole field, while finding the skeletons again costs seconds. Times change from computer to computer and from run to run; the ratio is what matters.

## 3. Design questions and choices

1. **Why time live, and not quote numbers?** Timings depend on the computer and change between runs (the design file, section 4, and the three runs above). The demo measures on the reader's computer, and its text holds no fixed time.
2. **Why is way (A) measured once and multiplied in panel 6?** One update of the field by way (A) takes several seconds; running it 20 times would hold the reader for over a minute. Repeated updates of the same field take about the same time each, and the legend says the line is "one measured update, times n".
3. **Why does way (B) take the median of 21 runs?** One update by reuse takes a fraction of a millisecond, close to the timer's resolution, so a single run is noisy; the median of 21 is steadier. An untimed pass first keeps a cold start out of the numbers.
4. **Why 7,700 to 16,000 times here, when the design's probe found about 100,000?** The probe (design file, section 2) timed only the moving of the corners. The demo's way (B) also builds each shrunk piece's loops from its faces (`fcn_VSkel_polytopeLoopsFromFaces`), which a planner needs and which costs more than the move itself. Checked by reading the probe's script, `claudeRun_probeW025c.m`, which has no loop-building call.
5. **Why the mitered offset?** The skeleton gives the mitered offset (sharp corners stay sharp); the real bush's outline was smoothed so that its few remaining notches are no sharper than 117 degrees, so the mitered and the rounded offsets differ little (D036, D037).
6. **Why no robot radius?** Q058 A: the panels show the bushes shrunk by the push depth, with the free space in white. Growing the free space by the robot's radius would be an outward offset, which is W020's "expansion".

**Left out on purpose:**
- **A comparison with other ways of shrinking** (image erosion, `polybuffer`): planned as its own demo 8 (Q059 B).
- **The slow skeleton on detailed outlines:** finding the skeleton takes much longer as corners are added (about 95 s for the unsmoothed tracing's 344 corners). That cost is paid once, for the map, but it is worth speeding up later.

## Plan
1. ~~The demo (W025).~~ Done 2026-12-14.
2. ~~This explanation (W025).~~ Draft 2026-12-14.
3. Sean runs it from the menu (T008).

## Tests for the user
- **T008** (2026-12-14, W025) Run `script_demo_VSkel` from the repo root, choose 7 in its menu, and let the demo play (about 60 s, after a few seconds of preparation). Code has already checked that it runs with no errors or warnings and that every number in the narration is computed. Please judge:
  - Does the story read clearly, from the field to the probe to the two times?
  - Do the bushes look like bushes? The eight random ones are lobed, close to the A3 sample of Q057.
  - Is the box of times in panel 5, and the log-scale plot in panel 6, easy to read?
  - Is the pace right?

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W025), from the demo's logged narration and snapshots of a hidden run.

## Sources
- `DemoScripts/script_demo_VSkel_timing.m` and its logged narration (three hidden runs, 2026-12-14 from 4:08 PM to about 4:13 PM).
- `Documents/Documentation_VertexSkeleton_timingDemo.md` (Sean's scenario, the probes, Q054-Q064).
