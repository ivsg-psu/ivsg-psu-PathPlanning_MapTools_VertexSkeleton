# Research: reflex-corner lines as cuts into convex pieces, and gluing the pieces back

Card W047 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** New on 2026-12-26: section 6.2, the verdict on clipping pieces by their neighbours' walls (**holds, with limits**), and section 6.8, what was built from it. Sections 1 to 5 are the first study, of 2026-12-16.

**Sean's insight (2026-12-16 05:19):** the inward (reflex) corners of a non-convex shape draw a cut-like line in the skeleton, and that line seems to be where one would break the shape into convex pieces. Sean asked:
- Does this hold on complex shapes?
- Can the convex pieces' skeletons, faster and simpler, be glued back so that they cohere with the whole skeleton? The cost of the skeleton grows fast with branching, so this could save much computing.

**Short answer:**
1. **The insight holds.** Cutting from each reflex corner along the first stretch of its skeleton path, which is the corner's angle bisector, then straight on to the outline, gave **only convex pieces on all 18 shapes tried**.
   - The cut usually follows the skeleton for a good share of its length: 25–100%, median about 55%.
   - The number of pieces is one more than the number of reflex corners, or fewer when one cut resolves two corners. A minimum convex split could use as few as about half as many (section 2).
2. **Gluing works, with one rule:** in each piece only its **real walls** (edges on the original outline) move inward; its **cut edges stay where they are**.
   - **Exact on the test shapes** (L, T, U, plus, comb, the room shapes, the star, hard non-convex): the glued shape equals the whole skeleton's shape to 1e-10 of the area at every cut tried.
   - **Close but not exact on the complex drawn shapes:** 0.01–1% off at a quarter of the final cut, up to 5–11% late in the shrinking.
3. **Gluing the pieces' own skeletons does not work.** Their cut edges then move like walls, and the result is 2–50% off.
4. **Speed (one snapshot, L002):**
   - For **one** cut, the cut-and-glue answer takes 7–95 ms with no skeleton at all, while finding the skeleton takes 25–280 ms (single bush: 16 ms against 280 ms).
   - Once a skeleton is stored, every further cut costs about 0.01 ms, so for many cuts the stored skeleton wins.

## 1. Method
- **Shapes (18):**
  - the 5 drawn outlines (pedestrian, horse, tree, cyclist, dog; Q140 A);
  - 12 test shapes with inward corners from `fcn_VSkel_loadTestShape` (L, T, U, plus, comb, two rooms, two rooms with the neck off centre, three rooms, star with four tips inward, hard non-convex, showcase floor plan, random star);
  - the traced single bush.
- **Cuts:** for each reflex corner in turn, inside the piece that holds it (if it is still reflex there), a cut along its angle bisector to the first outline point it meets. The reflex corner's skeleton path starts along exactly this bisector; the cut carries the line straight on.
- **Share on the skeleton:** points along each cut are tested against the whole shape's skeleton graph (`fcn_VSkel_pruneVertexSkeleton`).
- **Gluing, two ways,** each compared with the whole shape at cut t (from its stored skeleton, `fcn_VSkel_shapeAtCut`), at t = 10%, 25%, 50% and 75% of the final cut. The error is the area of the difference as a share of the shape's area.
  - (a) **each piece's own skeleton**, cut edges moving like walls;
  - (b) **real walls only:** each convex piece clipped by the half-planes of its real walls, each moved inward by t. Cut edges do not move.

## 2. Results: the cuts

![Cuts and pieces](../Images/VSkel_research_convex_cuts.png)

| Shape | Reflex corners | Pieces | Lower bound for any convex split | All convex | Share of the cuts on the skeleton |
|---|---|---|---|---|---|
| pedestrian | 16 | 17 | 9 | yes | 59% |
| horse | 29 | 30 | 16 | yes | 44% |
| tree | 12 | 13 | 7 | yes | 47% |
| cyclist | 12 | 13 | 7 | yes | 54% |
| dog | 14 | 15 | 8 | yes | 42% |
| L, unequal widths | 1 | 2 | 2 | yes | 50% |
| plus | 4 | 4 | 3 | yes | 100% |
| U | 2 | 3 | 2 | yes | 100% |
| showcase floor plan | 8 | 8 | 5 | yes | 36% |
| single bush | 28 | 29 | 15 | yes | 55% |

The lower bound is ⌈r/2⌉ + 1, for r reflex corners: each cut can resolve at most two reflex corners. The bisector cuts give r + 1, at most about twice the best possible. All 18 shapes are in `convexW047.txt`.

## 3. Results: gluing

![Glue error](../Images/VSkel_research_convex_glue.png)

The error at t = 25% of the final cut; bars at the bottom of the axis are exact (1e-10 or less).

| Shape | Own skeletons (a): 10% / 25% / 50% / 75% | Real walls only (b): 10% / 25% / 50% / 75% |
|---|---|---|
| L, T, U, plus, comb, rooms, star, hard non-convex | 1.3–18% | **0** (to 1e-10) |
| cyclist | 13 / 18 / 13 / 4.0% | 0.02 / 0.15 / 0.08 / 0.27% |
| pedestrian | 16 / 22 / 7.7 / 0% | 0.03 / 1.1 / 5.1 / 1.7% |
| dog | 17 / 24 / 13 / 0% | 0.02 / 0.8 / 2.4 / 2.2% |
| tree | 10 / 14 / 9.2 / 4.0% | 0.0001 / 1.2 / 4.4 / 5.6% |
| horse | 23 / 31 / 17 / 5.2% | 0.007 / 0.7 / 8.8 / 11% |
| showcase floor plan | 9.6 / 12 / 2.7 / 0% | 0.15 / 0.6 / 0.9 / 0% |
| single bush | 40 / 51 / 28 / 7.4% | 0.34 / 1.9 / 4.9 / 7.8% |
| random star | 8.1 / 13 / 10 / 2.5% | 0 / 0.05 / 0.34 / 1.6% |

**The gluing rule, and when it is exact.**
- **The rule:** a convex piece shrinks by moving only its real walls. Its cut edges are not walls; they only mark where the piece meets its neighbour. Then the shape at cut t is the union over the pieces of each piece clipped by its moved real walls. No skeleton is needed; each piece is a few half-plane clips.
- **When it is exact:** whenever every point of a piece is reached first by the moving front of one of that piece's own walls. In skeleton terms: no wall's face (the region it sweeps) crosses a cut into another piece.
  - On the test shapes the cuts happen to respect the faces: the parts are clean arms and rooms.
  - On the drawn shapes some cuts run across a face. The horse's long diagonal cut through its body is one; the narrow parts beside the pedestrian's neck are another. There a wall in one piece should have swept into the next.
  - The error grows with t, because faces reach further from their walls as the shrinking goes on.
- **Making it exact everywhere:**
  - **Cuts along the whole skeleton's paths:** the pieces are then unions of faces. But that needs the skeleton first, and a cut that follows the skeleton around a bend leaves a reflex corner in one piece, so the pieces are no longer convex.
  - **This study's attempt** to cut along skeleton paths (from each reflex corner through the skeleton graph to the nearest outline corner) **did not work as written**: the thin cutting strip failed to split the shape (1 piece in most cases). Its numbers are left out. Rule (b) is in any case defined only for convex pieces.
  - **More promising, untested:** keep the bisector cuts, but let a piece also be clipped by the moved real walls of the neighbouring pieces that can reach it, which is what a wall face crossing a cut means.

## 4. What this suggests (not built)
1. **A fast single-cut offset:** the shape at one cut, from bisector cuts and half-plane clips, with no skeleton. It is exact on shapes made of rooms and arms (floor plans, corridors), and approximate on organic shapes. Its errors stay under about 1% for the first quarter of the shrinking.
2. **A decomposition with meaning:** each piece is a convex "room" or "limb", found from the reflex corners alone. This links to card #6 (locality): an edit inside one piece changes that piece, and its neighbours only where faces cross.
3. **The literature this touches (from memory, not checked tonight):** straight skeletons and convex decomposition both appear in roof design and polygon offsetting. Card #9's literature review should look for "straight skeleton divide and conquer" and "convex decomposition".

## 5. How this was checked
- **All pieces checked convex,** by the sign of every corner's turn.
- **The real-walls rule is exact** (to 1e-10 of the area) on 10 shapes and on every cut tried, which checks the half-plane code and the comparison together. The L shape, cut along its single bisector, gives two rectangles, worked by hand.
- **Scripts** (not committed; in `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\`): `claudeRun_convexW047.m` (cuts, gluing, figures), `claudeRun_convexTimeW047.m` with `fcn_convexW047_glue.m` (timing). Logs: `convexW047.txt`, `convexTimeW047.txt`.

## 6. Follow-up study: pieces clipped by their neighbours' walls (card #3, W055, Q150 A)

### 6.1 Question, method, and what would show the idea is wrong
*Written 2026-12-26, 4:30 AM, before the study script was run.*

**Question.** Section 3 left errors of up to 11% on the drawn shapes, because a wall in one convex piece should sweep into the next. If each piece is also clipped by its neighbours' moved walls that can reach it, do the errors vanish: same event times and same corner positions as the library's skeleton?

**What "can reach" has to mean.** A moved wall is a segment, not an endless line. A wall's **reach** is taken as the strip it sweeps straight inward. At an outward corner the strip's side is square to the wall. At an inward corner the side follows that corner's cut to the cut's end, then runs square to the wall. This is the "slab" of Cheng and Vigneron (2007) and of Huber and Held (from memory, not re-read here); they state it for cuts that stop **in order of time** (the motorcycle graph), not for the cuts of section 1, which were made in order of corner number.

**Rules compared.** Each gives a height at every point: the cut at which the point is swept.

| Rule | Cuts stop | Walls that clip a piece |
|---|---|---|
| R1 | in corner order (section 1) | its own (rule (b) of section 3) |
| R2 | in corner order | its own, and the whole lines of the walls of pieces across a cut |
| R3 | in corner order | its own, and the walls of pieces across a cut, within reach |
| R4 | in corner order | its own, and every wall of the shape, within reach |
| R5 | in order of time | its own, and the walls of pieces across a cut, within reach |
| R6 | in order of time | every wall of the shape, within reach |

**Shapes.** Every shape of `fcn_VSkel_loadTestShape` except the single point and the single line, the five random kinds with seeds 1 to 40, and one shape built for a known weak point: two inward tips that meet at the same moment and leave a new inward corner.

**Comparison with the library's skeleton,** in lengths divided by the shape's size:
1. **Corners at events:** the rule's height at every corner position of the library's skeleton, at the start and end of each of its depths, against the library's cut there. Agreement: 1e-9.
2. **Events found without the library** (R6 only): every point at equal distance from three walls that the rule says is on the front, matched one to one with the library's event points, in place and in time. Agreement: 1e-7 in place (a sharp tip's place is less certain than its time), 1e-9 in time.
3. **Heights between events:** 1000 random points per shape. Agreement: 1e-9.

Parts with no area are left out: the library lets the line left by two parallel walls shrink to its middle (a convention, BUG case 90001), which no wall's motion decides.

**What would show the idea is wrong.**
- *Neighbours are enough* is wrong if R5 misses on any shape: a wall can then sweep right through a neighbour into a third piece.
- *The simple bisector cuts will do* is wrong if R4 misses on any shape.
- *The idea as a whole* is wrong if R6 misses on shapes that are not special cases (random shapes, drawn shapes). If it misses only where several corners meet at one moment, it holds with limits.

**Controls that must fail.** (a) R2 on the L shape. (b) R6 with the cuts stopped in order of length instead of time, on some shape. (c) R6 with one wall moved by 1e-6 of the size: comparison 3 must show an error of that size, or it is not sensitive enough.

**Weakest point of the plan.** On convex shapes every rule is exact by construction, so they test the comparison, not the idea.

### 6.2 Verdict (2026-12-26, 4:38 AM): holds, with limits
**The errors vanish, but only with two changes to the idea as it was proposed:**
1. **Neighbours are not enough.** A piece must be clipped by *every* wall that can reach it. A wall can sweep right through a neighbour into a third piece.
2. **The cuts must stop in order of time.** Each cut moves at its corner's own speed and stops where another cut got there first. The cuts of section 1, made in corner order, stop in the wrong places.

With both (rule R6), the pieces give the library's skeleton: same events, same places, same times, on all 266 shapes of the plan (210 of them with inward corners, 56 without) and on the 66 named shapes turned by 20°.

**What follows from change 1:** once every wall in reach counts, the pieces are no longer needed to get the answer. R6 is "the starting shape, less the strip each wall sweeps within its reach". What the cuts supply is each wall's reach. So this is not a way to solve small pieces separately and glue them.

### 6.3 Evidence

![Error of each rule](../Images/VSkel_research_convex_neighbourErrors.png)

Each dot is a shape; dots on the bottom row are 1e-17 or less.

| Rule | Exact, of 271 shapes with inward corners | Largest error, share of the size |
|---|---|---|
| R1 own walls only (section 3) | 94 | 0.44 |
| R2 + neighbours' whole lines (must fail) | 0 | 0.99 |
| R3 + neighbours within reach, corner order | 146 | 0.35 |
| R4 + every wall within reach, corner order | 146 | 0.35 |
| R5 + neighbours within reach, time order | 196 | 0.11 |
| **R6 every wall within reach, time order** | **269** | **4.5e-9** |

The 271 are the 210 above, 50 of the turned shapes, and 11 near misses (section 6.4).

- **Size of the comparison:** 343 shapes; 155,458 corner positions; 4,712 events, found from R6 without the library and matched one to one on 341 shapes; 343,000 random points.
- **On those 341 shapes** the worst differences are 6.4e-10 (corner heights), 8.5e-10 (event places) and 6.6e-10 (event times). Outside the near misses, corner heights agree to 1.7e-10 or better, most of them to 1e-15.
- **Where R5 fails:** on ordinary shapes, not special cases: 26 of 40 random stars, 38 of 40 random bushes, and the horse, pedestrian, dog and single bush. By area it is up to 1.1% wrong at half the final cut, against 14.5% for R1.
- **The shape at one cut, built with no skeleton,** matches the library's at 1/4, 1/2 and 3/4 of the final cut on all 343 shapes, to 2.4e-13 of the size squared. (This was a first version, which used `polyshape`; section 6.8 has the one that replaced it, and why.)
- **All pieces are convex** on all 343 shapes, and their areas add up to the whole.

![Convex pieces, cuts stopped in order of time](../Images/VSkel_research_convex_neighbourPieces.png)

**The controls.**
- (a) R2 fails on every shape with an inward corner, the L included.
- (b) Cuts stopped by length instead of time fail on 46 shapes.
- (c) A wall moved by 1e-6 is seen on 341 of 343 shapes. The other two are the thin spike and its turned copy, where the wall moved is the spike's own side, which sweeps almost nothing.

### 6.4 Limits
1. **Cuts that meet at one moment and leave a new inward corner need one more cut from there.** Without it, the "leaning tips" shape is wrong by up to 0.2 of its size. Only this built shape and its variants needed it; no shape in the library's list did.
2. **Near misses at 1e-5 to 1e-7.** Eleven copies of the leaning tips have one tip moved by 1e-3 down to 1e-13 (shape size 12). Three differ from the library by slightly more than the 1e-9 limit.

   | Tip moved by | Rule against library: height, event time | Library's corners off their own walls |
   |---|---|---|
   | 1e-5 | 1.5e-9, 6.6e-10 | 7.8e-10 |
   | 1e-6 | 4.5e-9, 2.6e-9 | 3.1e-9 |
   | 1e-7 | 6.4e-10, 1.1e-9 | 8.7e-11 |

   In the first two, much of the difference is the library's own drift: a wall only about 1e-9 to 1e-8 of the size long is left for a moment, and its direction is lost to rounding. The third is more likely this study's own tolerance for "the same moment" (a guess). This is rounding, not a wrong skeleton, so it is noted here and not reported as a bug.
3. **Lines without area are left out.** What the library does after two parallel walls meet is its own convention, and R6 does not reproduce it.
4. **R6 gives events, not a stored skeleton.** Joining them into the library's depths and pieces is not built.

### 6.5 Rough times
One run, medians of 5, with other MATLAB runs on the computer: compare orders of size only. **These are against the skeleton before its speed-up;** section 6.8 has the newer times.

| Shape | Walls | Library skeleton | Cuts and reach | Then: shape at one cut | Then: all events |
|---|---|---|---|---|---|
| showcase floor plan | 23 | 40 ms | 1.8 ms | 7.2 ms | 1.9 ms |
| horse | 49 | 333 ms | 24 ms | 12 ms | 16 ms |
| single bush | 56 | 469 ms | 24 ms | 14 ms | 36 ms |

The events come from trying every triple of walls, so that part grows with at least the cube of the number of walls. The gain at these sizes says nothing about hundreds of walls.

### 6.6 How this was checked, and what is not verified
**Checked.** The plan of 6.1 was committed before the first run (commit 3af1c22). `Studies/script_study_VSkel_neighbourClipW055.m` gives every number above, in `neighbourClipW055.txt`; it was run twice in its final form of the rules, with the same results apart from times.

**Changed after the first run** (4:33 AM), in the study's own code. R6 was exact on 265 of 266 shapes and wrong on the thin spike:
- **The extra cut of limit 1** was also started where the spike closed on itself. It now starts only where the meeting cuts leave more than half a turn between them, since no inward corner fits in less.
- **Some pieces were not convex** where cuts met (the T, the comb, the two rooms), so R5 could not be judged there. A dividing line was added; it changes no reach and no R6 result.
- **Added:** the turned shapes, the near misses, the check of the shape at one cut, and the library's drift.

**Not verified.**
- No proof was worked out, and the papers named in 6.1 were not re-read; the match with their result is from memory.
- Not tried: walls with different weights, shapes with more than 56 walls, growing outward, or two or more extra cuts in a chain.
- Where the library and R6 could both be wrong in the same way, this comparison would not show it. They share only the clean-up of the input loops.

### 6.7 What this suggests
1. **An independent check for the speed-up (card #2).** R6 finds events by a different route from the library's, so it can test a rewritten core without trusting the old one.
2. **A shape at one cut with no skeleton,** now exact on the shapes tried, unlike the offset proposed in section 4. How useful it is depends on how fast the skeleton is after card #2.
3. **Not the glued pieces themselves.** They add work and no accuracy.

### 6.8 Built after the study (Q197, A and B, 2026-12-26)

**A. The event finder as a check of the speed-up: it passes.** The sped-up skeleton (branch `claude/2026-12-26-VertexSkeleton-afterRelease`, commit cd6ff36) was compared with rule R6 on the same 343 shapes. It gives the same counts and the same worst differences as the old skeleton: events match one to one on 341 shapes, and the same three near misses are left. The speed-up neither added an error nor removed the drift of section 6.4.
- To repeat it on any version of the skeleton: set the environment variable `VSKEL_STUDY_FUNCTIONS` to that version's `Functions` folder, then run the study. The log is `neighbourClipW055_check.txt`; no figure is redrawn.

**B. `fcn_VSkel_shapeAtCutDirect(loops, thisCut)`: the shape at one cut, with no skeleton.** Its outline has the form `fcn_VSkel_shapeAtCut` gives, without the lines that have no area.
- **Checked** on all 343 shapes at 5,149 cuts, the cut of every event included: the area agrees with the skeleton's to 7.3e-10 of the size squared. Its test script also compares corner by corner, at 312 cuts. All 23 test sections pass, with the old skeleton and with the sped-up one.
- **A fault found on the way.** The study's version subtracted the strips with `polyshape`. At the one cut where a hole's corner exactly touches a wall (test shape `hole with a sharp corner`, cut 0.309), `polyshape` lost the whole hole, 12.5 square units, with only a warning about a "tiny boundary". The study had missed it, since it only tried 1/4, 1/2 and 3/4. The function now finds the outline wall by wall, without `polyshape`, and stops with an error if the outline does not close.
- **Speed: the advantage is now smaller.** The skeleton itself became 10 to 20 times faster on the large shapes.

   | Shape | Walls | Sped-up skeleton | One cut, direct |
   |---|---|---|---|
   | showcase floor plan | 23 | 7.4 ms | 1.8 ms |
   | horse | 49 | 27 ms | 4.0 ms |
   | single bush | 56 | 24 ms | 4.0 ms |

   (Medians of 5 in one run, rough.) So it pays for a few cuts of a shape, about 4 to 6 by these times; beyond that, storing the skeleton once is faster. Its other use is as a second method to test the skeleton against.
- **Not tried:** more than 56 walls. Weighted walls are not handled.

## 7. Built into the library: pieces, cut styles, and the skeleton from them (2026-12-26, W062, Q207 A)

`fcn_VSkel_decomposeToConvex` cuts a shape into convex pieces, in four styles; `fcn_VSkel_skeletonOfPieces` finds the skeleton inside each piece by itself and puts the results side by side. Each piece counts every wall whose strip can reach into it (rule R6), so any way of cutting gives the same skeleton.

**This corrects two earlier conclusions.** Section 6.7, item 3, said that the glued pieces "add work and no accuracy", and Q207 warned that they might save no time. That held for a single cut. For the whole skeleton of a long shape they do save time, since the walls that can reach a piece can be picked out beforehand, and are few:

| Rooms | Corners | Pieces | Walls counted per piece | All at once | Cutting + pieces |
|---|---|---|---|---|---|
| 5 | 72 | 24 | 9.8 | 41 ms | 19 ms |
| 20 | 252 | 89 | 9.8 | 526 ms | 65 ms |
| 80 | 1105 | 373 | 10.1 | 6.1 s | 0.42 s |

(Maps of `fcn_VSkel_loadTestShape('rooms and hallways')`, medians of 3 on one computer. A later small change to the generator changed the corner counts slightly.)

**Checked** against the library's skeleton, both ways round:
- every test shape in every style, places and cuts (test script, 1e-7 of the size);
- 2,907 random shapes in two sets (stars, bushes, convex, right-angled, with holes, maps; half of them turned), places only: none wrong, worst difference 4e-13. A first run of 2,876 had stopped with an error on 8, from one mistake in the code, now fixed (BUG case 90001).

**Limits.** The result is a list of paths, not the library's depth-by-depth structure; joining them is not built, and would take back some of the time. Compact shapes with many corners, where more walls reach each piece, were not timed. `'pairs'` takes the shortest cuts first and does not search for the fewest pieces possible. No proof was worked out.

## 8. How much of the original the pieces' own skeletons hold (2026-12-26, T021)

Sean, 2026-12-26 18:53: "it would be good if we could calculate vertex skeletons of non-convex objects by somehow combining the skeletons of the convex constituents. That work remains, but this demo might guide us to a solution."

**Method.** Each piece's own skeleton (`GlueStyle='separate'`: its cuts move in like walls) is laid on the skeleton of the whole shape. *Found:* the share of the original's length that lies on a piece's path. *Extra:* the length of the pieces' paths that are not on the original, as a share of the original's length.

**Which cut matches the most** (mean over 231 or 232 random shapes of each kind; found / extra, in %):

| Shapes | `'paths'` | `'bisectors'` | `'walls'` | `'pairs'` |
|---|---|---|---|---|
| star | 59 / 49 | 59 / 50 | **63 / 35** | 61 / 40 |
| bush | **37** / 78 | 34 / 76 | 28 / 65 | 35 / **61** |
| with holes | 37 / 96 | 36 / 96 | **52 / 62** | 37 / 92 |
| right-angled | 48 / 76 | 48 / 74 | **67 / 30** | 58 / 43 |
| rooms and hallways | 45 / 81 | 49 / 76 | **79 / 15** | 76 / 20 |

So `'walls'` matches the most on every kind but bushes.

**Which parts can be trusted without knowing the original.** The candidate rule: keep a piece's path if it lies between two real walls of the piece.
- **`'paths'`: the rule held on every shape tried,** 9,983 (the 71 named test shapes and random ones of the five kinds). TEST 20006 of `script_test_fcn_VSkel_skeletonOfPieces.m` keeps a part of this check.
- **The other styles break it.** In the 1,156 shapes of the table, `'walls'` gave wrong paths between real walls in 1,035, `'pairs'` in 171 (169 of them right-angled), `'bisectors'` in 2. The likely reason, not proven: only a cut along the inward corner's own path is a line that the corner's two walls reach together, so that neither sweeps across it there.

**Where the skeleton must be found again:** where a cut edge, moving in, arrives before any wall of the piece. On 9,981 of the 9,983 shapes, everything the pieces lack lay there. On 2 bushes (`'random bush'`, seeds 22616 and 44681) a bit of a path, 2 millionths of the size long, seemed to lie outside it. *Corrected 2026-12-26 21:09: that bit is rounding* (section 9.3), so no exception to this half is known either.

**What this suggests, not built:** cut with `'paths'`, find each piece's skeleton by itself, keep the paths between real walls, and solve again only in the zones round the cuts. How much is left to solve decides whether it pays: with `'paths'`, 25% of the horse is kept, and 37% to 59% on average for the kinds of random shape above. `GlueStyle='reach'` already gives the whole skeleton from the pieces, but from their walls, not from their skeletons.

**Limits.** Lengths only: a match says nothing about how many events are right. No proof. Every shape was compared with `GlueStyle='reach'`, which section 7 checked against the library.

## 9. Combining the pieces' own skeletons into the whole one (2026-12-26, W065)

### 9.1 Verdict: it works, and it saves no time
The skeletons of the convex pieces can be combined into the skeleton of the whole shape, on every shape tried. But it is never the fastest way: on long maps `GlueStyle='reach'` is faster, and on compact shapes the library's ordinary skeleton is. So nothing was built into the library.

### 9.2 The method
1. Cut the shape with `CutStyle='paths'`, and find each piece's own skeleton.
2. Keep every path between two real walls.
3. A cut's *zone* is the part of the piece that the cut edge reaches first. Zones that touch, across a cut or inside a piece, form a group.
4. Solve each zone again, with only the walls whose own regions **border the group**. The pieces' skeletons already name those walls.
5. Check the result from itself: where a zone meets the region of a real wall, that wall must still be the lowest there.

**Why step 4 can be enough** (an argument, not a proof): the region a wall sweeps is connected and starts at the wall, so a wall that counts inside a group must come in through its border. The argument needs the paths outside the zones to be right, which sections 8 and 9.3 only tested.

### 9.3 Evidence
- **6,729 shapes** (the 71 named test shapes, and random ones of the five kinds, two thirds of them turned), compared with `GlueStyle='reach'` both ways round: no extra path, and nothing missing but the bits below.
- **The bits:** on four bushes (seeds 22616, 44681, 32946, 62336) paths end up to 6 millionths of the size early. In each place three walls are level to within about a billionth, so where the path ends is decided by rounding.
- **Controls that must fail,** the same method on 406 shapes with another cut: `'walls'` wrong on 399, `'pairs'` on 147, `'bisectors'` on 9. So the comparison does see errors, and the method needs `'paths'`.
- **Step 5 is not a full check.** It caught 298 of the 399, 23 of the 147, and all 9.

### 9.4 Time
Milliseconds, a snapshot, with other MATLAB runs on the computer. *Whole* is `fcn_VSkel_polytopeFindVertexSkeleton`. The other two exclude the cutting, which took 3 to 42 ms. The combining is a study script, not tuned.

| Shape | Corners | Whole | `'reach'` | Combined | Walls per piece, `'reach'` | Walls per zone, combined |
|---|---|---|---|---|---|---|
| map | 240 | 348 | **56** | 95 | 9.4 | 5.2 |
| map | 422 | 834 to 1053 | **73** | 143 | 10.1 | 5.6 |
| star | 200 | **430** | 1291 | 540 | 36 | 19 |
| star | 400 | **2023 to 2794** | 10392 | 3274 | 60 | 29 |
| smooth outline | 200 | **126** | 192 | 184 | 16 | 10 |
| smooth outline | 400 | **362 to 393** | 5187 | 2810 | 28 | 16 |

- **The combining does what it should:** about half the walls per zone, and 2 to 3 times faster than `'reach'` on compact shapes of 400 corners.
- **It is not enough,** because on a compact shape the cuts all meet near the middle. Their zones then form one group (80% to 100% of all zones, against 4% on the longest map), so little stays separate.
- **`'reach'` is slower than the ordinary skeleton on compact shapes,** up to 13 times at 400 corners. Section 7 had not timed these. The README and the function's help now say so.

### 9.5 Limits, and what could change the verdict
- No proof. Not tried: shapes over 422 corners, or weighted walls.
- The time could change if zones were solved without trying every pair of walls. On maps the combining would still have to beat 10 walls per piece, which leaves little to gain.
- Scripts, not committed, in `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\`: `fcn_combineSkeletons.m` (the method), `fcn_combineCheck.m`, `claudeRun_combineLook.m`, `claudeRun_combineSliver.m`, `claudeRun_combineTime.m`, `claudeRun_combineTime400.m`.

## 10. Long maps in the form the other functions need: how much of the gain is left? (2026-12-27, W068)

### 10.1 Question and answer
On long maps, cutting into pieces and solving each (section 7) is much faster than `fcn_VSkel_polytopeFindVertexSkeleton`, but it gives a list of paths. The library's other functions need the depth-by-depth form: every piece at every event. How much of the gain is left once the paths are converted?

**Nearly all of it: about 8 times faster at 600 corners, 4 times at 200, 2 times at 100. On compact shapes the chain is slower than the ordinary skeleton, converted or not.**

### 10.2 Times
Milliseconds, medians of 5 calls (7 for the smallest map) after a warm-up, with no other MATLAB batch running. *Chain* is cut + pieces + convert. *Writing only* writes the depth-by-depth form of a skeleton already known.

| Shape | Corners | Ordinary skeleton | Cut | Pieces | Convert | Chain | **Gain** | Gain without converting | Writing only |
|---|---|---|---|---|---|---|---|---|---|
| map, 7 rooms | 92 | 47 | 5 | 15 | 3 | 23 | **2.1** | 2.4 | 2 |
| map, 14 rooms | 178 | 186 | 10 | 31 | 6 | 47 | **4.0** | 4.5 | 6 |
| map, 29 rooms | 418 | 896 | 40 | 65 | 17 | 120 | **7.4** | 8.6 | 38 |
| map, 43 rooms | 622 | 1777 | 85 | 108 | 30 | 221 | **8.1** | 9.2 | 70 |
| star | 200 | 341 | 14 | 1363 | 14 | 1393 | **0.2** | 0.2 | 6 |
| smooth outline | 200 | 121 | 9 | 190 | 11 | 210 | **0.6** | 0.6 | 1 |

- **The form itself is not the obstacle.** It does grow about as corners squared (25,233 pieces over all events on the longest map), but writing it takes 4% of the ordinary skeleton's time there. *Writing only* is a guide, not a strict lower limit: it copies every array, which the conversion does not, and it has the ordinary skeleton's extra events (10.3).
- **How much the repeats vary** (largest less smallest, over the median): the chain 5% to 19%, and 38% on the smallest map; the ordinary skeleton 8% to 15%, and 37% on the star. An earlier run on a busy computer gave gains of 4, 5, 9 and 11 on the maps, so the order of size holds.

### 10.3 Is it the same skeleton?
**In everything that has area, yes,** on all 195 shapes tried: the 6 above, 69 named test shapes, and 30 each of random maps, stars, bushes and shapes with holes. For the 6 above the worst differences, over the size, are 1.6e-14 in the cuts of events and 2.1e-12 in the places of corners between events, and 3.5e-16 of the size squared in the area just before and after every event. The other 189 pass a limit of 1e-8 on each, with the same number of corners at every depth.

*(Corrected 2026-12-27, 10.6: the paths of item 1 are needed. They join each hallway's middle line to the middle of its room; without them the network has a gap at every doorway, and no route between rooms is found. The functions built from this study have them, and then both differences are gone.)*

**Two conventions differ, both on maps,** so the conversion as written is not an exact stand-in:
1. **Corners on a straight wall.** Where a hallway closes to a line, the ordinary skeleton keeps a corner on the room's wall, though that wall is now straight. It gives events at which the shape does not change (290 cuts against 227 on the longest map), and paths that no real corner follows: 7% of the length of all its paths on the two shorter maps. The converted skeleton has neither. The extra length is, to ten digits, what those corners travel.
2. **Lines without area.** The ordinary skeleton also splits a line at such a corner, so its parts shrink separately. The last cuts can then differ (the test shape `comb` ends at 2.75, and at 4.5 converted).

`fcn_VSkel_storeSkeleton`, `fcn_VSkel_shapeAtCut` and `fcn_VSkel_pruneVertexSkeleton` accept the converted skeleton. The area at 40 cuts agrees to 4e-16 of the size squared; the network of paths is shorter on maps, by item 1.

### 10.4 Recommendation
**Build it, as a separate function that the user chooses for long maps;** do not put it inside `fcn_VSkel_polytopeFindVertexSkeleton`. The conversion exists and is about 140 lines, before the library's header, checks and tests.

**Weakest point: the need.** It saves about 1.6 s, once, on a map of 600 corners; a stored skeleton is found only once. If no one finds skeletons of maps over about 200 corners often, it is not worth a second way to the same result, with its own tests. What would show this recommendation wrong: no such use is named.

**To settle first:** whether item 1 of 10.3 is wanted. If the ordinary skeleton dropped those corners, it would have about a fifth fewer events on maps, so some of the gain might come without any conversion (a guess, not measured).

### 10.5 How this was checked, and what was not
**The method.** Each path is one corner of the moving outline, from its first cut to its last. An event is a cut where paths begin or end. Only pieces that lose a corner there are joined up again: along each wall, the corners in order are start, end, start, end. The others just move.

**Not checked:**
- One map per size, one computer, and nothing over 622 corners.
- The time on shapes with holes (the result was checked on 30 or more), and weighted walls (not handled).
- Almost symmetric shapes that rounding spoils. The ordinary skeleton checks itself and tries again; the conversion only stops with an error if corners do not pair up.
- The debugging fields are not written. Of these the library's other functions read only `min_cut`, which is. (Found by searching the code; only the three functions named above were run.)
- A rule for choosing the faster way by itself. On compact shapes the chain took up to 4 times longer.

**Scripts,** not committed, in `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\`: `fcn_w068_convert.m` (the conversion), `claudeRun_w068_time.m` (the table), `claudeRun_w068_checkA.m` and `claudeRun_w068_checkB.m` with `fcn_w068_compare.m` (the comparison), `claudeRun_w068_use.m`, `claudeRun_w068_extra.m`.

### 10.6 What was built (2026-12-27, Q224 A)
**Why:** Sean's maps of warehouses and buildings have hundreds to a few thousand corners, and change in small places (a door closed, a pallet in the way). His trees and bushes have 100,000 and more. So it was built in two layers, and only the second has the form that grows with the square of the corners:
1. **`fcn_VSkel_movingCornersFromLoops`** gives a compact list, one row per moving corner. **`fcn_VSkel_movingCornersAtCut`** gives the outline at any one cut straight from it.
2. **`fcn_VSkel_movingCornersToSkeleton`** gives the depth-by-depth form from the list. It checks the area at every event, and stops before it starts if the form would not fit in memory.

**A mistake of the study, found by a route test.** Item 1 of 10.3 took the ordinary skeleton's corners on straight walls for a convention that could go. With them left out, routes between rooms were not found. The list now has them (`OnStraightWall`): where a gap between two walls on one line closes, the place moves on with the wall until another corner passes it.

**Is it the same skeleton? Now yes, event for event:** the same number of cuts at the same places, and the same length of all paths, on 123 shapes (every test shape, and ten each of the random kinds). 20 routes between places on a map have the same length to 2e-13.

| Corners (maps) | Ordinary skeleton | List | To the full form | Gain | Outline at one cut | Full form in memory | List in memory |
|---|---|---|---|---|---|---|---|
| 92 | 0.07 s | 0.04 s | 0.01 s | 1.3 | 0.9 ms | 0.4 MB | 0.02 MB |
| 178 | 0.24 s | 0.06 s | 0.01 s | 3.5 | 0.1 ms | 1.5 MB | 0.03 MB |
| 560 | 1.7 s | 0.18 s | 0.04 s | 7.4 | 0.4 ms | 14 MB | 0.08 MB |
| 1,104 | 5.8 s | 0.44 s | 0.15 s | 10 | 0.5 ms | 49 MB | 0.15 MB |
| 4,444 | not run | 3.9 s | 1.9 s | | 3 ms | 810 MB | 0.6 MB |
| 9,698 | not run | 18 s | not run | | 1 ms | not run | 1.3 MB |

(Medians of 3, one call from 4,444 up; no other MATLAB running. `claudeRun_w068_final.m`.)

**Limits:**
- **Large maps:** the list's own time still grows about as corners squared past a few thousand, since the cutting into pieces does. At 100,000 corners that would be about half an hour (E), though the result would be only about 13 MB.
- **Leafy outlines:** still slower than the ordinary skeleton (14 s against 0.7 s at 500 corners), since ever more walls reach each piece. A local method could give the same list (W072).
- **Not handled:** weighted walls, and almost symmetric shapes that rounding spoils (an error, not a repair).

## Open questions
- (none)

## Change log
- 2026-12-27 1:15 AM: section 10.6 added, what was built, and 10.3 corrected (Claude, W068, Q224).
- 2026-12-27 12:05 AM: section 10 added (Claude, W068).
- 2026-12-26 21:09: section 9 added (Claude, W065), and section 8's two exceptions corrected.
- 2026-12-26 19:06: section 8 added (Claude, T021).
- 2026-12-26 16:30: section 7 added (Claude, W062).
- 2026-12-26 05:33: section 6.8 added: the check of the speed-up, and the new function.
- 2026-12-26 05:20: Q197 answered by Sean: "A and B". It asked: "What should be built from the clipping study of section 6, in which each wall's strip, clipped by its reach, gives the library's skeleton exactly? (A) *Recommended:* nothing in the library now. Use the study's event finder as an independent check of the skeleton's speed-up (card #2), then decide on B once the new speed is known. (B) Build 'the shape at one cut, with no skeleton' as a library function now. It would be useful at once for single offsets, but the speed-up may make it unnecessary. (C) Leave it here, as a finished study."
- 2026-12-26 04:38: section 6 added (Claude, card #3, W055): plan at 4:30 AM, results at 4:38 AM. Q197 asked.
- 2026-12-17 01:06: Q150 answered A by Sean (D070). It asked: "Follow up the real-walls gluing? (A) *Recommended:* try the neighbour-clip idea of section 3 (a piece also clipped by neighbours' moved walls that can reach it) on the drawn shapes, as a scratch study, to see if the errors vanish; (B) build the single-cut offset as a library function now, documented as exact only for rooms and arms; (C) leave it here."
- 2026-12-16 05:52: first version (Claude, card W047, unattended run).
