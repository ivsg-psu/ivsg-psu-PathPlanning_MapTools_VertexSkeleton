# Demo explanation: four questions for the skeleton, polybuffer and an eroded image (menu item "methods")

*A demo explanation: what a person running the demo should notice, step by step, and the questions and choices behind its design. The demo is `DemoScripts/script_demo_VSkel_methods.m` (W025, menu item 8; Q054 A, Q059 B; rebuilt after T009, D038). Its design is in `Documentation_VertexSkeleton_timingDemo.md`, section 5 (with Sean's four questions in his words and the measurements behind it); this file points there instead of repeating them.*

**Status:** DRAFT, 2026-12-14 20:03, Claude (W025), for Sean's review (T009b). Rebuilt around Sean's four questions after the first version's review (T009, 7:23 PM). Written from the demo's logged narration; the figures are snapshots of one hidden run on Sean's computer.

## Review now
- **(Claude to user)** T009b, below: run the demo from the menu and judge whether each panel answers its question, and whether the pictures support what the text says.

## 1. What it is for

**The questions the demo answers** (Sean, T009; design file, section 5):
1. Do (S), (P) and (E) give the same shape? The measure is area.
2. With no pre-computing, which is faster, (S) or (P)?
3. With the skeleton found beforehand (a mapped site, the usual case), which is faster?
4. Which finds the cut where the shape first splits in two?

The three ways:
- **(S) the vertex skeleton:** found once, then reused at each cut by moving each corner along its path.
- **(P) `polybuffer`:** MATLAB's own polygon offset, from scratch at each cut, with mitered corners as the skeleton gives.
- **(E) an eroded image:** the shape drawn into 0.02 m pixels, then eroded with a disk of the cut's radius (`imerode`).

Each question is asked on two shapes: the library's `'showcase floor plan'` (20 × 14 m, 23 corners, straight walls) and its `'single bush'` (2.5 × 1.75 m, 56 corners, traced from a photo; demo 7).

**Two forms of the skeleton's answer** (Q068 B). Both are named in the demo, because they cost very different amounts:
- **(S) closed outlines:** the corners moved to the cut and chained into closed loops. This is the same form `polybuffer` returns, so it is the fair comparison.
- **(S) corners plus edge list:** the corners moved to the cut, joined by the skeleton's list of edges. That list does not change between events, so nothing more is done. It is enough for drawing or for collision checks, but it is not a polygon that `polyshape` functions take as it is.

## 2. What to notice, panel by panel

**How to follow along:** the demo is a list of 6 panels. Buttons run along the bottom of its figure (`<< panel`, `< step`, `slower`, `Play`, `faster`, `step >`, `panel >>`); the arrow keys, space, minus and plus do the same. To open the demo at a given panel, run `script_demo_VSkel` once, then for example `demoStartPanel = 4; script_demo_VSkel_methods`.

**Before the figure opens:** the demo prints one line and is busy for about 15 s while it measures everything. Every time in the narration is measured during that run, on the computer running it. Short times are medians, each call timed alone after an untimed first call.

**Colours:** the original area is light gray with black walls, and the skeleton is orange. The shape at a cut by the skeleton is pale blue with dark blue edges. `polybuffer`'s shape is dashed red. The pixels where the image differs from the skeleton's shape are magenta.

- **Panel 1, the goal (2 steps):** the four questions, then each shape with its skeleton and the time it took to find (in Claude's run, 31 ms for the floor plan and 0.52 s for the bush).

- **Panel 2, question 1: same shape? (4 steps: each shape, whole and zoomed).** (S) and (P) agree: 37.265103 m² both on the floor plan at a cut of 1.0 m (2e-9 m² apart), and 1.314774 m² both on the bush at 0.2 m (5e-9 m² apart). The image does not agree: +2.9% on the floor plan and +3.0% on the bush. The zoomed step shows where, and the narration splits the error into its two causes:
  - **Rounded corners:** a disk keeps every point at least the cut from every wall, which is the *rounded* offset, while (S) and (P) keep the corners sharp (mitered). On the floor plan this is +1.6% (the rounded offset is 37.8514 m²), most of it in the neck between the two notches. On the bush it is +1.2%.
  - **The pixels' steps:** +1.4% on the floor plan and +1.9% on the bush, as magenta blocks along the edges.

  One erosion took 64 ms on the floor plan and 3.6 ms on the bush, about 2,600 and 66 times polybuffer's time per cut.

![Panel 2, step 1: the floor plan at a cut of 1.0 m: the skeleton's shape (pale blue, thin dark blue edges) and polybuffer's (dashed red) lie on top of each other; magenta shows at the neck between the notches.](../Images/VSkel_demo_methods_panel2_step1.png)

![Panel 2, step 2: zoomed in on the neck: magenta fills the rounded bulges where the image keeps area that the sharp (mitered) skeleton and polybuffer shapes cut away, and a thin magenta strip runs along the edges.](../Images/VSkel_demo_methods_panel2_step2.png)

![Panel 2, step 4: the bush at 0.2 m, zoomed: the skeleton's and polybuffer's outlines lie together, with magenta pixel blocks along the edges and at the inward corners.](../Images/VSkel_demo_methods_panel2_step4.png)

- **Panel 3, question 2: no pre-computing.** The time for the shape at one cut, as bars on a log scale. (S) must find the skeleton first, so (P) is far faster: about 1,200 times on the floor plan and 9,500 times on the bush, in Claude's run. With no map made beforehand, use `polybuffer`.

![Panel 3: bars, log scale: (S) find the skeleton then the outline, 30 ms (floor plan) and 0.53 s (bush); (P) polybuffer, 0.025 ms and 0.055 ms.](../Images/VSkel_demo_methods_panel3_step1.png)

- **Panel 4, question 3: skeleton found beforehand (3 steps).**
  - **Step 1, time per cut, as bars.** The close race is between (S) closed outlines and (P). In Claude's run, (P) was 1.8 times faster on the straight-walled floor plan, and (S) was 2.0 times faster on the bush. With corners plus edge list, (S) was 4.3 times faster on the floor plan and 14 times faster on the bush.
  - **Steps 2 and 3, total time over many cuts,** including the skeleton's one-time cost, with a circle where an (S) line passes (P). On the floor plan, closed outlines never pass on this run, and corners plus edge list pass after about 1,600 cuts. On the bush, the two pass after about 19,000 and 10,000 cuts.

  These ratios are near 1 and can change from run to run (section 3, item 3).

![Panel 4, step 1: bars per cut, log scale: (S) closed outlines 0.046 and 0.028 ms, (S) corners plus edge list 0.0057 and 0.0038 ms, (P) 0.025 and 0.055 ms, for the floor plan and the bush.](../Images/VSkel_demo_methods_panel4_step1.png)

![Panel 4, step 2: the floor plan, total time against number of cuts, log-log: the (S) lines start flat at the skeleton's 31 ms; the (P) line starts far lower and rises; it crosses the corners-plus-edge-list line at about 1,600 cuts and stays below the closed-outlines line.](../Images/VSkel_demo_methods_panel4_step2.png)

![Panel 4, step 3: the same for the bush: the (S) lines start at 0.52 s; (P) crosses them at about 10,000 and 19,000 cuts.](../Images/VSkel_demo_methods_panel4_step3.png)

- **Panel 5, question 4: the first split (4 steps: each shape's map, then the search).** (S) reads the split from its list of events. (P) can only ask "what is the shape at cut c?", so it tries 200 evenly spaced cuts until the shape has two regions, then halves the gap until the cut is known to 1e-6 m. Both found the same cut: 0.316228 m for the floor plan (the two notch tips meet) and 0.490820 m for the bush. In Claude's run, (S) read it in 0.011 and 0.034 ms. (P) needed 31 and 169 calls, 2 and 9.3 ms, about 190 and 270 times longer. A split that lasts less than one try's step could be missed by (P) entirely.

![Panel 5, step 1: the floor plan at its first split, 0.316 m: the hall's two halves touch at one point between the notch tips; polybuffer's outline (dashed red) on top.](../Images/VSkel_demo_methods_panel5_step1.png)

![Panel 5, step 4: the bush: number of separate pieces against the cut; the skeleton's count (blue steps) rises from 1 to 2 at 0.4908 m (dotted line); polybuffer's 169 tries (red dots) run along 1 until the scan reaches the split.](../Images/VSkel_demo_methods_panel5_step4.png)

- **Panel 6, summary:** a table, with the four questions as rows and the two shapes as columns, from this run.

![Panel 6: the summary table: same shape (areas apart by 2e-9 and 5e-9 m^2; image +2.9% and +3.0%); no pre-computing, (P) 1,200 and 9,500 times faster; pre-computed closed outlines, (P) 1.8 times faster and (S) 2.0 times faster; corners plus edge list, (S) 4.3 and 14 times faster; first split, (S) exact in 0.011 and 0.034 ms, (P) 31 and 169 calls.](../Images/VSkel_demo_methods_panel6_step1.png)

**What to take away:**
- Without a map made beforehand, use `polybuffer`.
- With the skeletons found beforehand (a mapped site), the shape at any cut is about as quick as `polybuffer` as closed outlines, and many times quicker as corners plus edge list.
- Only the skeleton knows when events happen, such as the first split, exactly and at no extra cost.
- An eroded image is the slowest way and gives a different (rounded) shape, a few per cent off.

## 3. Design questions and choices

1. **Why was demo 8 rebuilt?** Sean's review of the first version (T009, 7:23 PM) found that it wandered from the use case. Its panel 3 gave areas without saying which belonged to the skeleton, and its picture did not show the error it claimed. Its "corners" and "loops" lines were never explained. It claimed the split-finding advantage without measuring polybuffer's search. The rebuilt demo asks his four questions in order, on the floor plan and the bush (D038).
2. **Why both forms of (S)?** Q068 B. Closed outlines are the fair comparison, since they are the form `polybuffer` gives. Corners plus edge list is what a mapped-site planner may actually use. Tracing the loops costs most of (S)'s time per cut, so showing only one form would mislead either way.
3. **Why are the timings medians, and why do they change?** One call takes 0.003 to 0.06 ms, close to what the timer can resolve. A loop mean over 50 cuts (the first version's method) gave polybuffer 0.22 ms on the floor plan, while per-call medians give 0.025 ms. That method difference alone is 8 times. So every short time is a median of single calls after an untimed warm-up, and the narration reads ratios. Two ratios in question 3 are near 1 (1.8 and 2.0) and could flip on another computer.
4. **Why the zoomed steps in panel 2?** At the whole-shape view, a 0.02 m pixel is smaller than a screen pixel, so the image's pixel error cannot be seen. Each zoom is the window, a third of the shape's size, that holds the most differing pixels. It is chosen by the code in each run.
5. **How fair is polybuffer's split search?** It is a plain scan then bisection, and its upper limit is the skeleton's last event, which `polybuffer` alone would not know (a generous limit would add tries). A finer scan finds short-lived splits but costs more calls. A coarser one is cheaper but misses more. (S) has no such trade-off.
6. **Why does the demo need the Image Processing Toolbox?** Only for (E): `imerode` and `strel`. Without it, panel 2 shows (S) and (P) only and says so.

**Found while measuring, not part of the demo:** on the random bush with seed 4 (one of demo 7's field bushes), the skeleton's shape differs from polybuffer's by up to 2e-3 m². On seed 3, the first split is 2.9 mm apart. Both are recorded as B027.

## Plan
1. ~~The demo (W025, demo 8).~~ Done 2026-12-14 5:54 PM.
2. ~~Rebuilt around four questions (T009, D038).~~ Done 2026-12-14 8:03 PM.
3. Sean runs it from the menu (T009b).

## Tests for the user
- **T009b** (2026-12-14, W025) Run `script_demo_VSkel` from the repo root, choose 8 in its menu, and let the demo play (about 75 s, after about 15 s of preparation). Code has already checked that it runs with no errors or warnings, that every time is measured in the run, that (S) and (P) agree in area and in the split cut, and that the pictures match the narration. Please judge:
  - Does each panel answer its question (1 to 4), in that order?
  - Do the zoomed steps of panel 2 make the image's error visible, and its two causes clear?
  - Are the two forms of (S) in panel 4 clear?
  - Is the pace right?

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-14, Claude: first write (W025), from the demo's logged narration and snapshots of hidden runs.
- 2026-12-14 7:23 PM, Sean (T009): changes needed: focus on four questions, on the floor plan and the bush (design file, section 5). Q067 A (rebuild as outlined), Q068 B (both forms of (S), named plainly), D038.
- 2026-12-14 8:03 PM, Claude: rewritten for the rebuilt demo; T009b.

## Sources
- `DemoScripts/script_demo_VSkel_methods.m` and its logged narration (hidden runs, 2026-12-14 from about 7:53 PM to 8:00 PM).
- `Documents/Documentation_VertexSkeleton_timingDemo.md`, section 5 (Sean's four questions, the measurements, D038).
