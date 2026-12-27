# Design: a timing demo, what finding the skeleton once buys (W025)

*How the timing demo will show the cost of finding the vertex skeleton once against the cost of the other ways to get the shape at many cuts, with the numbers measured before any design choice. Laid out from `Documentation_VertexSkeleton_template.md`.*

**Status:** DONE. Menu demos 7 and 8 are built, passed by Sean (T008, T009c; 2026-12-14) and released in VSkel_2026_12_15.

## Review now
- Nothing.

## 1. What it is for

**(User to Claude)** Sean, 2026-12-14 06:49 (chat, ASIDE): "Once we get these items done, another item that's notably missing in our demos is some type of timing diagram that compares the wall time calculation requirements for a complex vertex skeleton versus reusing that skeleton after the initial calculation to show object shrinking... It might not be clear to the user what the advantages are to the vertex skeleton being completely pre-calculated in terms of time. Let's finish these demo items first before adding more."

**(User to Claude)** Sean, 2026-12-14 about 13:40 (answer to Q054-Q056), verbatim:

> (A) is a good test. (C) might be another test. Original intent of this demo was to compare: given a fairly complex non-convex example (something that has at least 4+ branching points), what is the time it takes to [BOTH calculate the vertex skeleton and then use that skeleton to erode] versus [given a pre-calculated vertex skeleton for that object, perform the erosion]. The context: much of sean's work involves robots that must navigate in outdoor environments, and outdoor vegetation (bushes for example) look a LOT like vertex skeletons. A robot navigating this environment may quickly discover that it can easily push through bush boundaries, for example at 20 cm inward push. It then needs to rapidly modify the ALREADY CREATED vertex skeletons of other bushes around it to be able to determine the navigable spaces, which greatly affects path planning. And that reprocessing speed, which can use the original vertex skeleton, is MUCH faster than is recalculating the original vertex skeleton each time and then eroding. Does this make sense?
>
> To illustrate, this test might even reuse this EXACT example, e.g. to trace out a bush-like profile, and stage the experiment as a robot probing the environment that might be able to "push into" objects to test what the true boundary should be. Of note: small robots cannot push mush, but robots can push a LOT, and maps of the environment - that produce the VSkel diagrams of the bushes - are usually generated beforehand (aerial imagery, for example) but nearly always include outer boundaries that are easily pushed through by any robot. Make sense?
>
> Please document this response in the MD file for this demo item!

Q055: "New menu demo 7". Q056: "See previous response on the "bush" example."

**(Claude to user)** Yes, it makes sense. Claude's reading, for Sean to correct: the map (for example from aerial imagery) gives each bush's outline, and each bush's skeleton is found once, beforehand. A robot then learns by probing how far it can push into a bush (20 cm, say); the navigable space changes, so every bush near it must be shrunk by that depth at once. With the skeletons in hand, that is a reuse at a cut of 0.2 m: a few microseconds per bush. Without them, each update means finding each bush's skeleton again, then eroding. The demo is the robot's probing, staged on a field of bush-like shapes, timed both ways.

**(User to Claude)** Sean, 2026-12-14 13:42: "Of note, as Sean reads Claude's thinking, the previous comparative example of the vertex skeleton method versus other methods is also a very good demonstration. It's just not the one that Sean originally planned!" So the three-way comparison of section 2 (image erosion, `polybuffer`, skeleton) is kept as a demonstration of its own (section 4, Q059), beside the bush scenario, which leads.

The question the demo answers: **when the push depth changes, how much faster is it to reuse the bushes' skeletons, found beforehand from the map, than to find them again and erode?** The other comparisons (image erosion and `polybuffer`, Q054 A; a fast planner loop, Q054 C) come after it, as further panels.

## 2. What was measured (2026-12-14 13:26-13:27, R2025b, this computer, hidden runs)

Three ways to get the shape at many cuts:
- **(S) Skeleton:** find it once, then each cut moves each piece's corners along their paths (no new geometry).
- **(P) `polybuffer`:** MATLAB's own polygon offset, from scratch at each cut (mitered corners, as the skeleton gives).
- **(I) Image:** rasterize the shape; either erode the image with a disk at each cut (`imerode`, the "common way" the README names), or take one distance transform (`bwdist`) and threshold it per cut.

Times: the skeleton timed on a warm second call (the first call in a session also loads the functions), median of 3; 200 cuts from 0 to 99% of the last event.

| Shape (test shape) | Corners | Events | (S) skeleton once | (S) per cut | (P) per cut | (I) `bwdist` once, then per cut |
|---|---|---|---|---|---|---|
| goofy polytope | 6 | 4 | 0.007 s | 0.014 ms | 0.11 ms | 0.10 s, 0.03 ms |
| showcase floor plan | 23 | 11 | 0.047 s | 0.010 ms | 0.03 ms | 0.09 s, 0.02 ms |
| showcase warehouse | 16 | 17 | 0.079 s | 0.009 ms | 0.02 ms | 0.06 s, 0.02 ms |
| warehouse with perimeter pillars | 32 | 26 | 0.125 s | 0.007 ms | 0.02 ms | 0.13 s, 0.02 ms |

Scaling (regular stars, one event each, so the skeleton's own events are few): 20 corners 0.044 s; 40, 0.045 s; 80, 0.108 s; 160, 0.348 s for the skeleton once; per cut (S) about 0.004-0.014 ms, (P) about 0.07-0.11 ms; so (S) catches up with (P) after about 560-3,200 cuts.

Image erosion per cut (`imerode`, showcase floor plan): 12 ms per cut at 0.05 m pixels, 50 ms at 0.10 m (the first includes MATLAB's warm-up; not yet repeated). So (S) catches up with (I, per-cut erosion) after about 4 cuts.

Accuracy at a cut of 1.0 m (showcase floor plan, area): (S) 37.265103 m², (P) the same to 1.7e-9 m²; (I) off by 8.7% (0.10 m pixels), 5.0% (0.05 m), 2.9% (0.02 m). Part of the image's error is not pixels but a different shape: eroding with a disk rounds the outer corners, while the skeleton and `polybuffer` keep them sharp (mitered).

Sources: `Project_VertexSkeleton\scratch\claudeRun_probeW025.m` (log `probeW025.txt`) and `claudeRun_probeW025b.m` (log `probeW025b.txt`).

**The bush scenario (Sean's intent, section 1), measured 2026-12-14 13:41:** a field of 10 bush-like outlines (each 48 corners, 6-9 lobes of random size, 1-2 m across, from a seed; 46 events and 46 branch points each), one push-depth update at a cut of 0.2 m:

| Way | Per bush | Field of 10 bushes |
|---|---|---|
| (A) find the skeleton again, then erode | 330-358 ms | 3.4 s |
| (B) reuse the skeleton found beforehand, erode | 0.002-0.014 ms | 0.035 ms |
| `polybuffer`, for reference | 0.03-0.13 ms | 0.42 ms |

(A) is about 100,000 times slower than (B): a robot can repeat (B) many times a second as it learns how far it can push, while (A) takes seconds per update. Source: `claudeRun_probeW025c.m` (log `probeW025c.txt`). Not yet checked: why every bush gave the same counts (46 events, 46 branch points); a picture of the bushes and their skeletons comes with the demo.

## 3. What the numbers mean for the story

0. **Sean's comparison, (A) find-then-erode against (B) reuse, is the headline:** about 100,000 times, and seconds against microseconds for a field of bushes (section 2). This is the advantage the demo leads with.
1. **Against image erosion per cut, the skeleton wins after a handful of cuts**, and is exact where the image is off by percents. This is the claim the README already makes ("without the numerical errors and the cost of eroding an image").
2. **Against `polybuffer`, finding the skeleton costs about 1,000-10,000 cuts' worth of time** on these shapes; per cut, reuse is only 2-20 times faster, and both are under 0.2 ms. On wall time alone, `polybuffer` is the better choice for a few hundred cuts or fewer. This is the weak point of the demo as first framed ("what the advantages are ... in terms of time"): a pure time race against MATLAB's own tool would show the skeleton losing for ordinary use.
3. **What the skeleton gives that neither other way gives:** the exact cut of every event (when a corridor closes, when the shape splits, when a piece vanishes), the paths themselves (the walkway, demo 5), and the clearance at every point. `polybuffer` answers "what is the shape at cut c"; the skeleton answers "what happens, and when, at every cut", once. A planner that asks "at what robot radius does this room become unreachable?" needs the skeleton's event list, not a thousand buffered shapes.
4. Not yet measured, and could change the picture: very large or very detailed shapes (hundreds of corners with many events, not regular stars); `polybuffer` on shapes with many holes; the drawing time, which in an animation is far larger than either computation.

## 4. Proposed demo (Q054-Q056 answered; details to confirm)

A new menu demo, `script_demo_VSkel_timing` (menu item 7, Q055 A), on `fcn_VSkel_demoPanels`, with its explanation file `Documentation_VSkel_DemoExplanation_timing.md`. The story is a robot probing a field of bushes (Q056: "the bush example"):
1. **Goal panel:** a field of bushes, mapped beforehand (as from aerial imagery); the robot does not yet know how far it can push into them.
2. **The map, prepared once:** each bush's skeleton found beforehand, drawn over the bushes; the time it took for the whole field.
3. **The robot probes a bush:** it pushes in, and finds it can go 0.2 m (an animation: the probed bush shrinking to its true boundary, the push depth growing step by step).
4. **Every bush updated at once, two ways, timed live:** (A) find each skeleton again, then erode; (B) reuse the skeletons from the map. The field redrawn with the new boundaries, and the two times side by side (a bar or a running clock); the ratio in the narration.
5. **Repeated probing** (Q054 C): the robot learns its push depth in many small steps; cumulative time of (A) and (B) over the steps, and how many updates per second each allows.
6. **Summary:** find the skeleton once, from the map; every later update is nearly free. Next: demo 8 compares the skeleton with the other ways.

The robot's own radius is not drawn (Q058 A): the panels show the bushes shrunk by the push depth and the free space between them in white.

**Demo 8, `script_demo_VSkel_methods`** (Q059 B, Q054 A), with `Documentation_VSkel_DemoExplanation_methods.md`: the three ways of section 2 on one shape (image erosion, `polybuffer`, skeleton): the shapes at one cut drawn together (the image's rounded corners), cumulative time against the number of cuts with the break-even points, the image's accuracy, and what only the skeleton gives (the exact cut of every event, the paths, the clearance).

Timing is noisy and machine-dependent: the demo times each way on a warm call, repeats short timings, says so in the narration, and never prints a fixed number in its text (the explanation file quotes Claude's run as an example only).

## 5. Demo 8 rebuilt around four questions (T009, D038)

**(User to Claude)** Sean, 2026-12-14 7:23 PM (T009 review of the first demo 8), in part: "It seems the demo needs for focus on the key comparisons, and not get sidetracked in comparisons that do not relate to usage cases (most usage cases of interest are pre-mapped and thus pre-calculatable settings)." The four questions, in his words:
> 1. Comparing S, P, and E (skeleton, polybuffer, and erosion), which ones agree and give numerically exact answers? ... Area is the metric of equivalence
> 2. Comparing S and P, which one is faster if no precalculation is allowed? ... (but, how does it compare on the bush example, which is far more realistic?)
> 3. Comparing S and P, which one is faster if precalculation is allowed?
> 4. Comparing S and P, which method can find the cutting depth that breaks 1 objects into 2+ objets?

His points on the first version: panel 3's title gave areas but never said which was the skeleton's, and the picture did not show the error it claimed; panel 4's "corners" and "loops" were never explained; panel 5 claimed the split-finding advantage without measuring polybuffer's search.

**Measured first** (2026-12-14 7:24 PM, `Project_VertexSkeleton\scratch\claudeRun_compareW025.m`, log `compareW025.txt`; per-call medians after an untimed warm-up, 50 cuts from 1% to 99% of the last event; the skeleton median of 3):

| | Floor plan (23 corners) | Single bush (56) | Random bushes 1-3 (48) |
|---|---|---|---|
| Q1 largest area difference (S) against (P) | 9e-8 m² | 2e-8 m² | 4e-8 m² |
| Q2 one cut, no pre-computing: (S) skeleton + reuse / (P) | 31 ms / 0.026 ms | 536 ms / 0.056 ms | 335 ms / 0.05 ms |
| Q3 per cut, pre-computed: (S) closed outlines / (P) | 0.049 / 0.026 ms | 0.030 / 0.056 ms | 0.021-0.026 / 0.05 ms |
| Q3 per cut: (S) corners plus edge list | 0.005 ms | 0.003 ms | 0.003 ms |
| Q4 first split: (S) from its events / (P) scan of 200 cuts + bisection to 1e-6 m | 1.5 ms / 4.1 ms, 31 calls | 0.5 / 8.3 ms, 169 calls | 0.4-0.7 / 8.4-9.2 ms, 188-200 calls |

Random bush seed 4 (area 2e-3 m² off) and seed 3's split (2.9 mm apart) are B027, not part of this design. Weak point: times this small depend on the method (a loop mean gave polybuffer 0.22 ms on the floor plan, the per-call median 0.026 ms), and two Q3 ratios are near 1; so the demo uses per-call medians throughout and the narration reads ratios, not times, and says a rerun may differ.

**The two forms of the skeleton's answer (Q068 B, named plainly in the demo):**
- **(S) closed outlines:** the corners moved to the cut and chained into closed loops: the same form `polybuffer` returns, so the fair comparison.
- **(S) corners plus edge list:** the corners moved to the cut, with the list of which corners are joined (it does not change between events). Enough for a collision check or for drawing; not a polygon a `polyshape` function takes as it is.

**Panels (Q067 A), each question on the 'showcase floor plan' and the 'single bush':**
1. **Goal:** the four questions; step 1 the floor plan, step 2 the bush, each with its skeleton.
2. **Q1, same answer?** Step 1 the floor plan at a cut of 1.0 m, step 2 the bush at 0.2 m (Sean's push depth). (S) filled pale blue, (P) dashed red on top, and the pixels where the eroded image (E, 0.02 m pixels) differs from (S) filled magenta (orange is the skeleton's colour), so the picture shows the error. The narration names every area: (S), (P), (E), and the rounded offset (`polybuffer` with round corners), which is the shape a disk erosion tends to; and (E)'s time per cut as a multiple of (P)'s.
3. **Q2, no pre-computing:** one cut, (S) = find the skeleton + one closed-outline reuse, against (P); bars per shape, log scale, each bar labeled with its time.
4. **Q3, pre-computed:** step 1 bars per cut for (S) closed outlines, (S) corners plus edge list, and (P), per shape; steps 2-3 (floor plan, bush) the total time over N cuts including the skeleton's one-time cost, with a circle where each (S) line passes (P), or "never" when (P) is cheaper per cut.
5. **Q4, the split:** per shape, step 1 the map at the first split's cut (the pieces after it); step 2 the number of separate pieces against the cut, with (S)'s split cut as a vertical line and every cut (P) had to try as a red dot (the 200-cut scan, then the bisection), the number of calls and the time in the narration. A split that lasts less than one scan step could be missed by (P); said in the narration.
6. **Summary:** a table: the four questions as rows, the two shapes as columns, this run's answers.

**Changed after T009b (Sean, 9:37 PM; D039).** Items 4 and 6 are replaced. (S) is now one stored form: for each stretch between events, the loops are chained once, so the outline at a cut is one multiply-add, faster than `polybuffer` on every shape measured (Q069 A). Item 4's plots add the skeleton handed over with the map (no one-time cost), and each step names its shape first. Item 6 is five tiles instead of a table (Q070 A). The demo's explanation file has the details and numbers.

The image (E) needs the Image Processing Toolbox; without it, panel 2 shows (S) and (P) only and says so.

## Plan
1. ~~Probe the numbers (section 2).~~ Done 2026-12-14 13:27; the bush scenario 13:41.
2. ~~Sean answers Q054-Q056.~~ Done about 13:40 (section 1). Then Q057-Q059.
3. Fix B025 (slits and spikes in the shrunk outline of finely detailed outlines) and B026 (the traced SingleBush outline stops the skeleton) first (Q061 A), each with a BUG test case.
4. ~~Build demo 7 (the bush scenario: seeded bushes, A3's look, and the traced real bush) and its explanation.~~ Done 2026-12-14 4:15 PM: `script_demo_VSkel_timing.m` and `Documentation_VSkel_DemoExplanation_timing.md`, with test shape `'random bush'`; B026 fixed and B025's sliver set aside (W029) first. ~~Then demo 8 (the three-way comparison, Q059 B).~~ Done 2026-12-14 5:54 PM: `script_demo_VSkel_methods.m` and `Documentation_VSkel_DemoExplanation_methods.md` (T009).
4. Run hidden, pictures, full check; commit on `claude/2026-12-14-VertexSkeleton-W025-timing`.
5. ~~Rebuild demo 8 as section 5 (T009 changes needed, D038), its explanation file and pictures; full check; then T009b.~~ Done 8:15 PM (9aa25f3); T009b changes needed 9:37 PM.
6. ~~The T009b changes (section 5, D039); full check; then T009c.~~ Done; T009c passed 2026-12-14.

## Tests for the user
- T008 (demo 7): passed, Sean 2026-12-14 5:41 PM ("The demo of the timing test looked really good").
- T009 (demo 8): in the demo's explanation file, `Documentation_VSkel_DemoExplanation_methods.md`, "Tests for the user".

## Open questions

### Question list

- (none open)

## Change log
- 2026-12-14 13:27, Claude: first write, from Sean's 06:49 request and two timing probes (section 2); Q054-Q056 posted.
- 2026-12-14 about 13:40, Sean (clickable, with his words in section 1): Q054: "(A) is a good test. (C) might be another test", and the original intent, the bush scenario (find-then-erode against reuse). Q055 A: a new menu demo 7. Q056: the bush example. Context: Claude's first design (13:27) framed the demo as a time race against `polybuffer`; Sean's intent is the reuse of skeletons made beforehand.
- 2026-12-14 13:41, Claude: the bush scenario probed (section 2): about 100,000 times faster by reuse. Section 4 rewritten as a robot probing a field of bushes.
- 2026-12-14 13:42, Sean: the three-way comparison is "also a very good demonstration" (section 1). Q057-Q059 posted.
- 2026-12-14 about 13:45, Sean (clickable): Q058 A, the bushes shrunk by the push depth with the free space in white, no robot radius (growing by a robot radius is an outward offset, W020's "expansion"). Q059 B: the three-way comparison is its own menu demo 8, `script_demo_VSkel_methods`, with its own explanation file (section 4 panel 6 moves there). Q057: Sean asked for examples of both bush kinds first.
- 2026-12-14 1:47 PM, Claude: comparison sheet sent (`Project_VertexSkeleton\scratch\bushSheetW025.png`): (A) seeded lobed bushes, correct; (B) stand-ins for hand-traced bushes (no picture), 2.3-3.0 s each, which showed library bug B025 (slits and spikes in the shrunk outline of finely detailed outlines).
- 2026-12-14 about 1:50 PM, Sean (Q057): "(A) looks good, esp A3. For a real-world image, Sean just downloaded a SingleBush image to Images folder, with text file for the attribution and licensing info." So the demo's bushes are seeded lobed bushes (A3's look preferred); `Images/SingleBush/SingleBush.jpg` (a side-view photo of one yellow bush, Unsplash License, kept by exception, D034; `LICENSE.txt` beside it) is the real-world example, its outline traced by colour.
- 2026-12-14 about 2:10 PM, Sean (clickable): Q060 A (keep the photo in its own folder, D034); Q061 A, bugs first: B025 and B026 are fixed before the demo is built, so traced outlines work (Plan).
- 2026-12-14 3:43 PM, Claude: B026 fixed (a loop that crosses itself is repaired with a warning, Q062 A, D035); the traced bush now runs (5.5 s at 111 corners, 28 s at 210, 95 s at 344). B025's cracks turned out correct: the skeleton's offset is mitered, and sharp notches of a traced outline cut deep wedges (polybuffer agrees). Sean, Q063 A (D036): smooth traced outlines before the skeleton (close small notches, simplify), documented as a step for users; the demo's real bush is prepared that way.
- 2026-12-14 3:59-4:01 PM: the bush profile (D037). Sean (3:57 PM): the B025 sliver only if fast, else its own W-item (now W029); the goal is a bush profile to test against. Claude: the photo's outline smoothed by closing (grow by r with round corners, shrink back by r) and simplified at 2 cm, shown on the photo for r = 5, 10, 15 cm (`scratch\smoothBushW025.png`). Sean, Q064 A: r = 10 cm (56 corners, skeleton 0.6 s, sharpest notch 117 degrees, matches polybuffer to 1e-8 m^2). Added as the test shape `'single bush'`; the test-shape script passes 25 of 25.
- 2026-12-14 4:15 PM, Claude: demo 7 built (Sean, 4:03 PM: "go ahead with building the timing demo"): the field of eight seeded lobed bushes (new test shape `'random bush'`, scaled to 1.2-2.8 m across) round the real bush; the probe; ways (A) and (B) timed live. Way (B) in the demo also builds each piece's loops, so the ratio is 7,700-16,000 in three runs, not the probe's 100,000 (the probe moved corners only).
- 2026-12-14 5:54 PM, Claude: demo 8 built (Sean, 5:41 PM: "go ahead with demo 8"; T008 passed). Found while building it: on this floor plan, tracing the reused corners into closed loops costs as much as or more than moving them, so reuse with loops is only 1.5-3 times quicker per cut than polybuffer (once, in an early run, slower), and (S) passes (P) only after hundreds to about 1,600 cuts. The eroded image is the rounded offset: part of its error is the corner shape, not the pixels. Both are shown in the demo, as section 3 item 2 foresaw.
- 2026-12-26 22:00, Claude (card #1, W067): the status and "Review now" still said that nothing was built; corrected. Q057, answered on 2026-12-14 about 1:50 PM (above), moved here. As asked:
  - **Q057.** How are the bushes made? (A) *Recommended:* lobed outlines from a seed, as in the probe (6-9 lobes, 1-2 m across, deep notches), added to `fcn_VSkel_loadTestShape` as `'bush'` with a Seed option, so tests use them too. (B) Traced by hand from an aerial picture of real bushes (Sean supplies the picture or the outlines). (C) Both: seeded bushes in the demo, a traced field later.

## Sources
- Sean's chat message of 2026-12-14 06:49 (W025); Q044 A and D029 (next release).
- `Project_VertexSkeleton\scratch\probeW025.txt` and `probeW025b.txt` (measurements of 2026-12-14 13:26-13:27).
- README, "About the Project" (the claim about image erosion).
