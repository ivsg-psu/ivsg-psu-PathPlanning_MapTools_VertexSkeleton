# Demo explanation: four questions for the skeleton, polybuffer and an eroded image (menu item "methods")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_methods.m` (W025, menu item 8; Q054 A, Q059 B; rebuilt after T009, D038). Its design is in `Documentation_VertexSkeleton_timingDemo.md`, section 5 (with Sean's four questions in his words and the measurements behind it); this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14 23:37, Claude (W025), for Sean's review (T009c). Rebuilt around Sean's four questions after the first version's review (T009, 7:23 PM), then changed after T009b (9:37 PM): one stored form of the skeleton, the skeleton handed over with the map in question 3, and a summary in pictures (D039). Written from the demo's logged narration; the figures are snapshots of one hidden run on Sean's computer (11:35 PM).

## Review now
- **(Claude to user)** T009c, below: run the demo from the menu and judge panel 4 (the shape named first; the curve for the skeleton handed over with the map) and the tiled summary in panel 6.

## 1. What it is for

**The questions the demo answers** (Sean, T009; design file, section 5):
1. Do (S), (P) and (E) give the same shape? The measure is area.
2. With no pre-computing, which is faster, (S) or (P)?
3. With the skeleton found beforehand (a mapped site, the usual case), which is faster?
4. Which finds the cut where the shape first splits in two?

The three ways:
- **(S) the vertex skeleton:** found once and stored, then read at each cut (below).
- **(P) `polybuffer`:** MATLAB's own polygon offset, from scratch at each cut, with mitered corners as the skeleton gives.
- **(E) an eroded image:** the shape drawn into 0.02 m pixels, then eroded with a disk of the cut's radius (`imerode`).

Each question is asked on two shapes: the library's `'showcase floor plan'` (20 × 14 m, 23 corners, straight walls) and its `'single bush'` (2.5 × 1.75 m, 56 corners, traced from a photo; demo 7).

**How the skeleton is stored** (Q069 A, D039). Between two events, which corners join which does not change. So, for each stretch of cut between two events, the corners are chained into closed loops once and stored as one list of points (with a gap between loops), with each point's direction of travel beside it. The shape at any cut in that stretch is then one multiply-add: the points plus the directions times the cut. The answer is closed outlines, the same form `polybuffer` returns. This is the form a robot would be handed with a map of its obstacles. It takes 11 kB for the floor plan and 68 kB for the bush, less than the skeleton's own structure (81 and 244 kB).

The first rebuilt version (Q068 B) chained the loops again at every cut. That chaining was most of the skeleton's time per cut and made it slower than `polybuffer` on the floor plan. Sean's T009b review asked for the skeleton handed over beforehand, which made it plain that the chaining belongs in the stored form.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 6 panels. Buttons run along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`); the arrow keys, space, minus and plus do the same. To open the demo at a given panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_methods`.

**Before the figure opens:** the demo prints one line and is busy for about 15 s while it measures everything. Every time in the narration is measured during that run, on the computer running it. Short times are medians, each call timed alone after an untimed first call.

**Colours:** the original area is light gray with black walls, and the skeleton is orange. The shape at a cut by the skeleton is pale blue with dark blue edges. `polybuffer`'s shape is dashed red. The pixels where the image differs from the skeleton's shape are magenta.

- **Panel 1, the goal (2 steps):** the four questions, then each shape with its skeleton and the time it took to find (in Claude's run, 52 ms for the floor plan and 0.53 s for the bush; the floor plan's time has ranged from 29 to 56 ms between runs).

- **Panel 2, question 1: same shape? (4 steps: each shape, whole and zoomed).** (S) and (P) agree: 37.265103 m² both on the floor plan at a cut of 1.0 m (2e-9 m² apart), and 1.314774 m² both on the bush at 0.2 m (5e-9 m² apart). The image does not agree: +2.9% on the floor plan and +3.0% on the bush. The zoomed step shows where, and the narration splits the error into its two causes:
  - **Rounded corners:** a disk keeps every point at least the cut from every wall, which is the *rounded* offset, while (S) and (P) keep the corners sharp (mitered). On the floor plan this is +1.6% (the rounded offset is 37.8514 m²), most of it in the neck between the two notches. On the bush it is +1.2%.
  - **The pixels' steps:** +1.4% on the floor plan and +1.9% on the bush, as magenta blocks along the edges.

  One erosion took 69 ms on the floor plan and 3.5 ms on the bush, about 3,100 and 64 times polybuffer's time per cut.

![Panel 2, step 1: the floor plan at a cut of 1.0 m: the skeleton's shape (pale blue, thin dark blue edges) and polybuffer's (dashed red) lie on top of each other; magenta shows at the neck between the notches.](../Images/VSkel_demo_methods_panel2_step1.png)

![Panel 2, step 2: zoomed in on the neck: magenta fills the rounded bulges where the image keeps area that the sharp (mitered) skeleton and polybuffer shapes cut away, and a thin magenta strip runs along the edges.](../Images/VSkel_demo_methods_panel2_step2.png)

![Panel 2, step 4: the bush at 0.2 m, zoomed: the skeleton's and polybuffer's outlines lie together, with magenta pixel blocks along the edges and at the inward corners.](../Images/VSkel_demo_methods_panel2_step4.png)

- **Panel 3, question 2: no pre-computing.** The time for the shape at one cut, as bars on a log scale. (S) must find the skeleton and store it first, so (P) is far faster: about 2,300 times on the floor plan and 9,800 times on the bush, in Claude's run. With no map made beforehand, use `polybuffer`.

![Panel 3: bars, log scale: (S) find the skeleton, store it, then read the shape at the cut, 53 ms (floor plan) and 0.53 s (bush); (P) polybuffer, 0.023 ms and 0.054 ms.](../Images/VSkel_demo_methods_panel3_step1.png)

- **Panel 4, question 3: skeleton found beforehand (3 steps).** Each step's narration starts with the shape it shows (T009b).
  - **Step 1, time per cut, both shapes, as bars.** Read from the stored skeleton, (S) was 7.8 times faster than (P) on the floor plan and 20 times faster on the bush, in Claude's run. The narration also gives the stored sizes (11 and 68 kB).
  - **Steps 2 and 3, one shape each, total time over 1 to a million cuts** (for example, collision checks against a mapped obstacle), log-log. Three lines: (S) handed over with the map (solid, no one-time cost), (S) found here first and then read (dash-dot, flat until the per-cut time takes over), and (P) (dashed). The handed-over line lies below (P) at every number of cuts. A circle marks where the found-here-first line passes (P): after about 2,700 cuts on the floor plan and 10,000 on the bush.

![Panel 4, step 1: bars per cut, log scale: (S) read from the stored skeleton, about 0.003 ms on both shapes; (P) polybuffer 0.023 ms (floor plan) and 0.054 ms (bush).](../Images/VSkel_demo_methods_panel4_step1.png)

![Panel 4, step 2: the floor plan, total time against number of cuts, log-log: the solid (S) handed-over line runs below the dashed (P) line all the way; the dash-dot (S) found-here-first line starts flat at 53 ms and is passed by (P) at the circle, about 2,700 cuts.](../Images/VSkel_demo_methods_panel4_step2.png)

![Panel 4, step 3: the same for the bush: the handed-over line about 20 times below (P); the found-here-first line flat at 0.53 s, crossing (P) at about 10,000 cuts.](../Images/VSkel_demo_methods_panel4_step3.png)

- **Panel 5, question 4: the first split (4 steps: each shape's map, then the search).** (S) reads the split from its list of events. (P) can only ask "what is the shape at cut c?", so it tries 200 evenly spaced cuts until the shape has two regions, then halves the gap until the cut is known to 1e-6 m. Both found the same cut: 0.316228 m for the floor plan (the two notch tips meet) and 0.490820 m for the bush. In Claude's run, (S) read it in 0.011 and 0.025 ms. (P) needed 31 and 169 calls, 2.6 and 8.6 ms, about 240 and 350 times longer. A split that lasts less than one try's step could be missed by (P) entirely.

![Panel 5, step 1: the floor plan at its first split, 0.316 m: the hall's two halves touch at one point between the notch tips; polybuffer's outline (dashed red) on top.](../Images/VSkel_demo_methods_panel5_step1.png)

![Panel 5, step 4: the bush: number of separate pieces against the cut; the skeleton's count (blue steps) rises from 1 to 2 at 0.4908 m (dotted line); polybuffer's 169 tries (red dots) run along 1 until the scan reaches the split.](../Images/VSkel_demo_methods_panel5_step4.png)

- **Panel 6, summary, in pictures (Q070 A).** Five tiles, every title written from the run's numbers:
  - **Top left, "Same shape, (S) and (P)? Yes":** the bush at 0.2 m, (S) in blue with (P) dotted red on top; areas within 5e-9 m².
  - **Top middle, "Same shape, (S) and (E)? No: (E) dropped":** the same, zoomed where the image differs most, with the magenta pixels; area off by +2.9% to +3.0%.
  - **Top right, "First split":** log bars, (S) read (blue) against (P) searched (red), for each shape, with each shape at its split inset above its bars; (S) 240 to 350 times faster.
  - **Bottom row, one tile per shape:** the three total-time lines of panel 4. Each title gives both answers: handed over with the map, (S) is faster at every cut; found here first, (S) passes (P) only after the number of cuts given.

![Panel 6: five tiles: the bush with (S) and dotted (P) on one outline; the zoomed bush with magenta pixel blocks; log bars of the first split with the floor plan and the bush inset at their splits; and the floor plan's and the bush's total time over many cuts, the handed-over (S) line below (P) throughout.](../Images/VSkel_demo_methods_panel6_step1.png)

**What to take away:**
- Without a map made beforehand, use `polybuffer`.
- With the skeleton handed over with the map, the shape at any cut is many times quicker than `polybuffer` (8 to 20 times in Claude's runs), from a small stored form.
- Found on the spot, the skeleton pays for itself only after thousands of cuts (about 2,700 on the floor plan, 10,000 on the bush).
- Only the skeleton knows when events happen, such as the first split, exactly and at no extra cost.
- An eroded image is the slowest way and gives a different (rounded) shape, a few per cent off.

## 3. Design questions and choices

1. **Why was demo 8 rebuilt?** Sean's review of the first version (T009, 7:23 PM) found that it wandered from the use case. Its panel 3 gave areas without saying which belonged to the skeleton, and its picture did not show the error it claimed. Its "corners" and "loops" lines were never explained. It claimed the split-finding advantage without measuring polybuffer's search. The rebuilt demo asks his four questions in order, on the floor plan and the bush (D038).
2. **Why one stored form of (S)?** Q069 A (D039), replacing Q068 B's two forms. With the loops chained once per stretch, the closed outline at a cut was faster than both earlier forms (corners only, and loops chained at each cut), and it is the same form `polybuffer` gives. Measured at 9:38 PM on five shapes (`scratch\claudeRun_aprioriW025.m`): its area equals the chained form's exactly, and `polybuffer`'s within 1e-7 m².
3. **Why are the timings medians, and why do they change?** One call takes 0.003 to 0.06 ms, close to what the timer can resolve. A loop mean over 50 cuts (the first version's method) gave polybuffer 0.22 ms on the floor plan, while per-call medians give 0.025 ms. That method difference alone is 8 times. So every short time is a median of single calls after an untimed warm-up, and the narration reads ratios. The stored skeleton's read is near the timer's own overhead. It measured 1.3 to 1.4 µs in a separate test file (21 to 44 times faster than `polybuffer`) and 2.6 to 3.0 µs inside the demo (8 to 20 times). Why the demo's read is slower is not known; the demo prints what it measures. Times inside Claude's picture runs were also slowed by its title-sampling timer (the floor plan's skeleton 56 ms against 31 ms without it). The timer now samples once a second.
4. **Why the zoomed steps in panel 2?** At the whole-shape view, a 0.02 m pixel is smaller than a screen pixel, so the image's pixel error cannot be seen. Each zoom is the window, a third of the shape's size, that holds the most differing pixels. It is chosen by the code in each run.
5. **How fair is polybuffer's split search?** It is a plain scan then bisection, and its upper limit is the skeleton's last event, which `polybuffer` alone would not know (a generous limit would add tries). A finer scan finds short-lived splits but costs more calls. A coarser one is cheaper but misses more. (S) has no such trade-off.
6. **Why does the demo need the Image Processing Toolbox?** Only for (E): `imerode` and `strel`. Without it, panel 2 shows (S) and (P) only and says so.

**Found while measuring, not part of the demo:** on the random bush with seed 4 (one of demo 7's field bushes), the skeleton's shape differs from polybuffer's by up to 2e-3 m². On seed 3, the first split is 2.9 mm apart. Both are recorded as B027.

## Plan
1. ~~The demo (W025, demo 8).~~ Done 2026-12-14 5:54 PM.
2. ~~Rebuilt around four questions (T009, D038).~~ Done 2026-12-14 8:03 PM.
3. ~~Sean runs it from the menu (T009b).~~ Changes needed, 9:37 PM.
4. ~~One stored form; the handed-over curve; the summary in tiles (D039).~~ Done 2026-12-14 11:37 PM.
5. ~~Sean runs it from the menu (T009c).~~ Passed, Sean 2026-12-14 11:57 PM.

## Tests for the user
- **T009c** (2026-12-14, W025, retest after T009b) Run `script_demo_VSkel` from the repo root, choose 8 in its menu, and let the demo play (about 80 s, after about 15 s of preparation). Code has already checked that it runs with no errors or warnings and that the stored skeleton's areas match `polybuffer`'s. Please judge:
  - Panel 4: does each step's first sentence name its shape, and does the handed-over line make the stored skeleton's advantage clear?
  - Panel 6: do the five tiles tell the four answers at a glance? Are the titles readable, and does the inset above the split bars help?
  - Is the pace right (panel 6 shows for about 9.5 s)?

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W025), from the demo's logged narration and snapshots of hidden runs.
- 2026-12-14 7:23 PM, Sean (T009): changes needed: focus on four questions, on the floor plan and the bush (design file, section 5). Q067 A (rebuild as outlined), Q068 B (both forms of (S), named plainly), D038.
- 2026-12-14 8:03 PM, Claude: rewritten for the rebuilt demo; T009b.
- 2026-12-14 9:37 PM, Sean (T009b): changes needed. Panel 4's first sentence should name the shape. The pay-back plot charges the skeleton's one-time cost to every curve, "That doesn't seem right because the skeleton calculation can always be done offline if a map is given to a robot of upcoming obstacles ... So where's the plot of the skeleton result assuming a vertex skeleton is given a-priori?" And "The last summary slide would be best told visually, not with text." Q069 A (one stored form, loops chained once), Q070 A (tiles now), D039.
- 2026-12-14 11:37 PM, Claude: updated for the stored form, the handed-over curve and the tiled summary; T009c.

## Sources
- `DemoScripts/script_demo_VSkel_methods.m` and its logged narration (hidden runs, 2026-12-14 from about 7:53 PM to 8:00 PM, and 11:28 PM to 11:37 PM; the figures and numbers above from the 11:35 PM run).
- `Documents/Documentation_VertexSkeleton_timingDemo.md`, section 5 (Sean's four questions, the measurements, D038).
