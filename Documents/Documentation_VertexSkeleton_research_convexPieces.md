# Research: reflex-corner lines as cuts into convex pieces, and gluing the pieces back

Card W047 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** The short answer, the two figures, and the gluing rule of section 3. Q150 is at the end.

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

## Open questions
**(Claude to user)**

**Q150.** Follow up the real-walls gluing? (A) *Recommended:* try the neighbour-clip idea of section 3 (a piece also clipped by neighbours' moved walls that can reach it) on the drawn shapes, as a scratch study, to see if the errors vanish; (B) build the single-cut offset as a library function now, documented as exact only for rooms and arms; (C) leave it here.

## Change log
- 2026-12-16 05:52: first version (Claude, card W047, unattended run).
