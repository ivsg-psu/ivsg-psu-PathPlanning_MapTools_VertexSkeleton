# Design: where the weighted skeleton is known to work, known to fail, and uncertain (W017)

*It sets the boundaries `fcn_VSkel_polytopeFindWeightedSkeleton` gates its runs by. Words: a **wall** is an edge of the input; its **weight** is the speed at which it moves inward; a **wavefront** is the shrinking outline at a time t.*

**Status:** BUILT, 2026-12-15 about 5:37 AM, Claude (unattended run): the gating of section 5, on Sean's answers Q092, Q094, Q120 A (D050), before his review of the design (Q095 A). Holes (section 6) BUILT 2026-12-26, Claude (unattended run), on Sean's "Update section 6 and build it." Sean reviews design and code together at the merge (T011).

## Review now
- **(Claude to user)** Section 4, the three zones (4.2 changed: parallel walls of different weights are now merged by a rule, not refused); section 5, what was built; T011.
- **(Claude to user, 2026-12-26)** Section 6, holes with positive weights, as built. Least certain: item 8 of 6.2 (how a segment's ends move) and item 10 (shapes far from the origin, one loop included).

## 1. What it is for

**(User to Claude)** Sean, card W017 (2026-12-13, kept in the work queue): holes, and parallel walls of different weights that come to lie on one line (these stop with errors today); study cycles and crossings (Biedl et al. 2015); decide the line-segment end speed.

**(User to Claude)** Sean, 2026-12-15 (Q091 A, D047): design only, keeping today's line-segment end speed, "with additional caveat that we wish to clearly delineate specific fail cases identified in the literature, and as well general rulesets wherein fail cases would never apply. The goal is to define clear boundaries between situations that are known to always work, known to always fail, and the uncertain middle area. The highest priority of these is the definition of known-to-always-work areas, so that gating can be set in the function usage that avoids violation situations that may not yet be clear or are known failures."

**(User to Claude)** Sean, 2026-12-15 05:05, guidance for building the gating: "Sean's idea to manage this was to continue to use the idea of inheritance such that merged features simply average out the source features weights. Thus, two edges with weights 0.2 and 0.8, even if parallel, become weight of 0.5 when they merge. We've already tested against the parallel wall case even in our demos, with no obvious issues. Seans secondary understanding of the paper is mostly one of warnings: that some cases become mathematically undefined UNLESS some strategy exists to recover weightings in these undefined cases. And Sean's hope is that even a simple strategy might fix nearly all issues."

**(Claude to user)** 05:05, notes for the build (not yet decided):
1. Averaging is a third resolution rule beside the paper's two ("the faster edge survives" or "the slower"): it turns the undefined case (section 3, the ambiguity) into a defined one, as Sean says, and it fits the label inheritance already in the library.
2. Weakest point, for the robot use: a heavier wall stands for "keep further from this". After an averaged merge, the heavy wall's part moves in slower than its weight (0.5 instead of 0.8), so the shrunk shape comes closer to it than asked. "The faster survives" (the maximum, 0.8) never does that. So the rule may best be an option, with the default chosen for the use (Q120).
3. To check before building: the demos' parallel walls are either of equal weight, or facing each other (a head-on squeeze, section 4.3). The case the paper calls ambiguous, two walls of different weights on the same side becoming adjacent, is refused today (`VSkel:weightedParallelWalls`), so it has not been run yet; the first test of the averaging rule should be exactly that case.

## 2. What the function accepted before the gating (read from its code, 2026-12-15 03:33; section 5 says what changed)

`fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=...)`:
- **Accepted:** one closed loop (no holes), every weight a finite number above 0. Repeated points are dropped; a point in a straight wall is dropped if both parts have the same weight; a clockwise loop is turned, with a warning.
- **Refused, with a named error:**
  - `VSkel:weightedHoles`: more than one loop.
  - a weight of 0 or less, or not finite (input check).
  - `VSkel:weightedParallelWalls`: two walls of different weights on one straight line, in the input (line 463) or coming to lie on one line during the run (line 533).
  - `VSkel:weightedUnsupported`: a zero-width spike in the input (476); a loop squeezed to zero width in one part while it still has area elsewhere (853); a squeezed part with no capping wall (866).
  - `VSkel:weightedNoEvent`, `VSkel:weightedTooManySteps`: internal failures ("please report the shape").
- **Line-segment ends:** where a loop is squeezed to two walls on top of each other, each end of the segment moves at the weight of the wall that capped it. With all weights 1 this equals the library's unweighted skeleton. (Kept as is, Q091 A.)
- **Tests:** 35 cases pass (2026-12-15): weights 1 equal the library on all 41 single-loop test shapes; random weights pass the exact checks (edges on their moved lines; the rate of area change).

## 3. What the literature says

Source: Biedl, Held, Huber, Kaaser, Palfrader, "Weighted straight skeletons in the plane", *Computational Geometry* 48(2), 2015, pp. 120-133 (open access, PMC4235777). Read in full by a research subagent on 2026-12-15; the lemma numbers and quoted statements below are from its report. Claude did not check the paper's figures (its counterexamples are given only as figures). Weights there are speeds, as here; the paper forbids zero weights ("We forbid zero-weight edges here to avoid such degeneracies").

| Result | Shape | Weights | Holds for | Reference |
|---|---|---|---|---|
| The skeleton is a **tree** | simple polygon (no holes) | all > 0 | always | Corollary 19 |
| **No crossings** | with or without holes | all > 0 | always | Lemma 6 |
| The roof is a terrain (each point swept once) | with or without holes | all > 0 | always | Lemma 4 |
| **Connected** | with holes | all > 0 | always | Lemma 15 |
| Several split events at one point: the usual pairing is valid and the only one | any | all > 0 | always | Lemma 1 |
| Tree; faces convex; O(n) time | strictly convex polygon | any nonzero | always | Lemma 28, Cor. 25, Thm. 27 |
| **Crossings and cycles** | simple polygon | some < 0 (+1 and -1) | can happen | Lemma 3 (Fig. 8) |
| Crossings | strictly convex polygon | some < 0 | can happen | Lemma 20 |
| A face's boundary not simple | with holes | > 0 (1 and 3) | can happen | Lemma 8 (Fig. 9) |
| A face not monotone along its wall | simple polygon | > 0 (1 and 3) | can happen | Lemma 11 |
| Not connected | with holes | some < 0 | can happen | Lemma 12 |
| **Ambiguous definition** | any | different weights | whenever two parallel walls of different weights become adjacent (an edge event between them removes the wall that separated them) | Section 4.1 |

On the ambiguity (Section 4.1): the speed of the corner between two parallel walls of different weights is undefined (its formula divides by sin of the angle between them, which is 0), and its two limits differ. "In all other cases [weights not equal, not opposite], there is no unique definition of a straight skeleton." The paper suggests "the only reasonable way of handling the ambiguity is to terminate propagation of one of the edges in favor of the other", but "It is unclear which of the two limits one should choose as both choices appear equally justified." On walls meeting head-on (Section 2): "the region common to e and e' is added to the straight skeleton"; the paper does not analyse how the rest moves when the two weights differ.

Open problems it lists (Section 6) include a lower-envelope characterization for non-convex polygons or polygons with holes, and whether the fast algorithms extend to weighted skeletons.

## 4. The three zones (proposal)

### 4.1 Known always to work (the gate lets these through)
**With holes** (since 2026-12-26, section 6): the same conditions, for every loop. The skeleton is then connected and without crossings (Lemmas 6, 15), but not a tree, and a face's boundary may not be simple (Lemma 8).

A single loop (no holes) whose weights are all above 0, and in which **no two walls of different weights are ever parallel and adjacent**: at the start, and at every edge event during the run. Within this zone the paper proves the skeleton is a planar tree with no crossings (Corollary 19, Lemma 6), and that coinciding split events have one valid pairing (Lemma 1). The function's own tests agree (35 cases). Every strictly convex loop with positive weights is inside this zone.

Two facts that look odd but are not failures:
- A face need not be monotone along its wall (Lemma 11): the skeleton is still a tree.
- With different weights, a corner whose two walls are nearly parallel moves very fast (its speed grows like 1/sin of their angle). The result is still defined, but the numbers lose accuracy as the angle goes to 0 (see 4.3).

### 4.2 Known to fail (the gate refuses these, with a named error)
- **A weight of 0 or less.** Negative weights give crossings and cycles even for simple polygons (Lemmas 3, 20); zero is excluded by the paper. (Refused.)
- **Two parallel walls of different weights that become adjacent** (in the input, or after an edge event removes the wall between them). The definition is ambiguous (Section 4.1): no unique answer exists. **Since 2026-12-15 (Q120 A) no longer refused:** the two are merged into one wall on the line they share at that moment, whose weight the option `ParallelWeightRule` sets ('average', the default, Sean's inheritance idea; 'max'; 'min'). The result is then defined by the rule, not by the literature, so such a run is marked uncertain (4.3) and warned about (`VSkel:weightedParallelMerged`).

### 4.3 The uncertain middle (marked `Zone` 'uncertain' when met; each could move to 4.1 with work)
- **Parallel walls of different weights merged by the rule** (4.2, second bullet): defined by `ParallelWeightRule`, confirmed by no source.
- ~~Holes, weights above 0.~~ Moved to 4.1 when they were built (2026-12-26, section 6; Q153 A).
- **Walls of different weights meeting head-on** (two parallel walls facing each other, squeezing a part to zero width). The paper adds their common part to the skeleton but says nothing about how the leftover ends move; this function moves each end at its capping wall's weight. It matches the unweighted library with weights 1, but no source confirms it for unequal weights. (Allowed for a whole loop squeezed to a segment, and since 2026-12-26 also when only part of a loop is, section 6.2 items 7 and 8.)
- **Nearly parallel adjacent walls of different weights** (the angle between them small but not 0). Mathematically in 4.1, numerically close to the ambiguity of 4.2: the corner's speed, and its rounding error, grow like 1/sin of the angle. (Allowed today with no warning.)
- **Several events at one time with different weights** where one of them makes two parallel walls adjacent: covered by 4.2 when the walls are exactly parallel; otherwise as the bullet above.

## 5. The gating (built 2026-12-15, how the function enforces the zones)
1. **Kept:** the refusals of weights of 0 or less and of holes (holes are accepted since 2026-12-26, section 6).
2. **Merged, not refused** (Q120 A): parallel walls of different weights on one line, in the input (`fcn_INTERNAL_cleanInput`) or made adjacent by an event (`fcn_INTERNAL_mergeWallsAt`, called where `fcn_INTERNAL_makeVertex` finds such a pair): a new wall on the line the two share then, moving at the weight `ParallelWeightRule` gives. The vertex between them goes, and the corners at the new wall's ends get new velocities. Its `wallIndex` is the first of the two input edges. Its merged weight is in the field `wallWeight` (one per face, since 2026-12-26, W071), by which the animation colours the walls.
3. **A near-parallel check** (Q092 A): two adjacent walls of different weights facing nearly the same way at under 1 degree (an EDIT HERE value) are listed and warned about (`VSkel:weightedNearlyParallel`, naming the edges, the angle and the corner's speed), at the start and after every step.
4. **Which zone a run was in** (Q094 A): a third output, `skeletonInfo`, with `Zone` ('works' or 'uncertain'), `Reasons`, and one table per kind (`Merges`, `NearlyParallel`, `UnequalSqueezes`). Each kind warns the first time a run meets it. A third output, not a field of `vertexSkeleton`, so that no existing caller changes (Claude's reading of "a field `Zone` in the output"; the tests compare `vertexSkeleton` with the library's).
5. **Tests** (`script_test_fcn_VSkel_polytopeFindWeightedSkeleton`, 40 pass at 05:37): 20016 inside 4.1 (`Zone` 'works', no warning; a rectangle and a triangle, times by hand); 20015 a weight of 0 and of -1, and a wrong rule (refused); 20010 parallel walls in the input and 20013 made adjacent by an edge event (merged, by each rule; times, the merged wall's place and speed by hand); 20011 a hole (refused); 20017 a near-parallel pair (warned); 20018 a head-on squeeze with unequal weights (marked uncertain). The random-weight checks (20006, 20014) count runs with merges instead of checking them, since a merged wall lies on no input wall's moved line.
6. **Seen when building:** the library's own DEMO rectangle (bottom weight 3, top 1) is a head-on squeeze of unequal weights, so it, and the weighted menu demo, now print the `VSkel:weightedUnequalSqueeze` warning. Kept, as Q094 A asks (Q117 A: default taken; for Sean at the merge).

## 6. Holes with positive weights (built 2026-12-26; card W042)
**(User to Claude)** Sean, 2026-12-26: at 4:01 AM, the idea of treating a hole growing into the shape as the growth of the hole's own outline; at 4:26 AM, "Update section 6 and build it."

**(Claude to user)** This section says what was built. Sean has not reviewed the code or this text yet.

### 6.1 What the literature allows
- **Holes with all weights above 0 are well defined:**
  - each point is swept once (Lemma 4);
  - no crossings (Lemma 6);
  - the skeleton is connected (Lemma 15).
- **What changes from one loop:**
  - the skeleton is no longer a tree: it has a loop around each hole, the walkway of `fcn_VSkel_pruneVertexSkeleton`;
  - a face's boundary may not be simple (Lemma 8): a wall's front can split around a hole and its two parts merge again behind it, with weights 1 and 3 in the paper's example.
- **No new ambiguity:** the ambiguity of 4.2 (parallel walls of different weights made adjacent) can happen with holes as without, and the merge rule of section 5 covers it the same way.

### 6.2 How it works
1. **Each hole is a loop of its own, moved by the same code.** A hole runs clockwise, so the inside of the shape is on the left of its walls, as for the outline. Its walls then move into the shape by the rule every wall follows. No box is put around a hole, and nothing is subtracted at the end.
2. **The join event.** A reflex corner of one loop reaches a wall of another loop: a hole's corner reaching the outline or another hole, or a notch's tip reaching a hole. The two loops become one there. It is the reverse of a split. With the walls a, b at the corner and the wall e it reaches, the new loop runs along b, round the first loop to a, then along e, round the other loop, and back along e.
3. **Why the join cannot be skipped.** Moving each loop alone and overlaying the results is exact only until a growing loop first touches another. After that a sharp corner goes on through the wall it reached. In the prototype, skipping the join gave a wrong shape in 22 of 128 runs, also with weights of 1. In the picture, the thin hole's tip moves at about 14.7 times the cut, crosses the gap between the arms, and wrongly cuts 0.36 m² from the right arm:

   ![Left: a U-shaped room with a thin pointed hole in its left arm, at a cut of 0.3; the hole has joined the inner wall and the right arm is whole. Right: the same with each loop moved alone and then overlaid; the hole's tip has gone through the gap between the arms and a red wedge is wrongly cut from the right arm.](../Images/VSkel_weightedHoles_joinNotOverlay.png)

4. **Every join and split of one moment is done together** (`fcn_INTERNAL_joinAndSplit`, B044). Each wall is cut at the corners that lie on it. Two stretches of wall on top of each other, facing opposite ways, become a line segment. The other stretches are followed from point to point; where several leave a point, the next one is the other side of the same patch of the shape. So any number of pillars may meet at one point. (First built two loops at a time, with an angle test; that took one pillar apart again where three met, and 21 of 600 random pillar rooms stopped with an error.) It is used only for input with several loops.
5. **One wall in several pieces** (Lemma 8). After a join or split one input edge can lie on several faces, all with its `wallIndex`. Where two pieces of one wall meet again behind a hole, they stay two faces with a vertex between them, as the library keeps such vertices. Where a piece is merged with a wall of another weight (4.2), each piece counts on its own: for a bottom wall (3) on both sides of a hole's top (1), 'average' gives (3+1)/2 = 2, then (2+3)/2 = 2.5.
6. **Which holes belong to which piece.** Each loop carries the number of its region (an outer loop with its holes), found again after every join or split: a hole belongs to the smallest outer loop it lies in. Only loops of one region can join, and one region is one piece of the output.
7. **Head-on along only part of a loop.** The draft missed this step; the function used to stop there with `VSkel:weightedUnsupported` ("in one part while it still has area elsewhere"). The part where the two walls lie on each other becomes a line segment, and the rest of the loop goes on (`fcn_INTERNAL_closeSqueezedPart`).
   - **It is rare.** A corner that ends the overlap lands on the facing wall at the same moment, and joining and splitting (item 4) takes the part out already. In about 2,700 runs of the prototype and 2,300 of the built function near the origin, this step never ran. It is needed from about 10,000 shape sizes from the origin (item 10), where rounding sets the two events apart: of 1,327 runs there, the old function stopped on 4, and the new one finished them all, with areas right to 4e-8 of the shape.
8. **How the ends of a segment move: a chosen rule, not proven.** Each end moves along the segment at the weight of the wall that capped it: the wall beside the corner that landed there (an inward corner), or the wall that shrank to nothing there. Where that does not decide, the slower of the two walls beyond them is used. With weights of 1 this is the library's rule. No source says what it should be for unequal weights, so a segment between walls of different weights still marks the run 'uncertain' (4.3).
9. **Input and output.**
   - **Loops:** a cell array, cleaned by `fcn_VSkel_polytopeCleanLoops` with its errors and warnings. Each edge left after the clean-up takes the weight and number of the input edge it lies on; if it lies on several of different weights, `ParallelWeightRule` decides, and the merge is listed.
   - **Weights:** a cell array with one list per loop (Q152 A). One list for several loops is refused (`VSkel:weightedBadWeights`), and so is a wrong count.
   - **`wallIndex`** counts the edges on from loop to loop, in the order given: loop 1's N1 edges are 1 to N1, loop 2's follow. `[Weights{1}(:); Weights{2}(:); ...]` is then the list the animator's `Weights` option takes.
   - **Pieces** have the unweighted skeleton's form, outer loop first. The plotter, the animator and the pruning ran on a weighted warehouse with two holes unchanged.
   - **One loop:** outputs are the same to the last bit as before (156 runs: 52 shapes, three sets of weights).
10. **Far from the origin the result can be wrong.** The corners of a shape with map coordinates are rounded when they are stored, so walls meant to be parallel no longer are. Moving the shape inside the function was tried and does not help: the digits are already gone. Measured with turned and shifted shapes, 204 runs at each distance:

    | Distance from the origin, in shape sizes | Runs that failed or came out wrong |
    |---|---|
    | 0 to 10,000 | 0 of 816 |
    | 100,000 | 6 of 204 |
    | 1,000,000 | 120 of 204 |

    - **This is not new, and not only for holes:** one loop fails in the same way, as it did before this build.
    - **The function warns** past 20,000 sizes (`VSkel:weightedFarFromOrigin`), since 2026-12-26 also for one loop (B042).
    - **A check that no event changes the area** stops many of the spoiled runs (`VSkel:weightedAreaChanged`), not all: it cannot see a lost line segment. It runs with several loops, for one loop far from the origin, and once a part has been closed up.
11. **The zone:** holes alone leave a run in 4.1, 'works' (Q153 A).

### 6.3 Tests (code tests, in its test script)
All in `Functions/script_test_fcn_VSkel_polytopeFindWeightedSkeleton.m`:

| Case | What it checks |
|---|---|
| 20011 | Weights 1 against the library on 26 shapes with several loops: same events, and at every depth the same pieces, corners and velocities. A control 1e-6 larger must fail, since an area comparison misses such shifts |
| 20019, 20020 | The 10 × 10 ring with a 4 × 4 hole (0.75, then 13/6; with weights reversed 0.75, then 3.5), and an off-centre ring, by hand |
| 20021 | Mixed weights on 26 shapes, three sets each: no overlap, no area jump, only shrinks, faces on their moved lines, area rate. Two controls must fail |
| 20022 | Lemma 8: the bottom wall is in two parts from t = 2/(3+√2) to 4/(3−√2), then whole again |
| 20023 | The U with a pointed hole (picture above) |
| 20024 | A hole that closes on itself and shuts in a part with a hole of its own |
| 20025 | The merge gate: a hole's wall comes to lie on the bottom wall's line (each rule) |
| 20026, 20027 | Weights stay with their edges through the clean-up; wrong lists are refused |
| 20028, 20029 | Two separate rings in one call; shapes far from the origin |
| 90001, 90002 | B044: three pillars that meet at one point, and 40 random pillar rooms (weights 1 against the library, and mixed weights); B042: the warning far from the origin, for one loop |

- **Beyond the test script:** 414 random runs of the finished event code (tips meeting at one point, whole-number shapes and weights) had no failure.
- **A bug the area check found while building:** after Lemma 8's wall came together again, the function took the loop for a finished point and dropped it. The prototype had never tried such a shape.
- **Not tested:** whether the chosen end speeds (item 8) are the right ones, and the cycles that unequal weights can give (section 3).

### 6.4 What it is for
The walkway around weighted pillars: heavier pillar walls ("keep further from these") push the walkway away from them. Run `fcn_VSkel_pruneVertexSkeleton` on the weighted skeleton of the showcase warehouse, with B034 in mind: its clearances are wrong along line-segment stretches.

## 7. Plan
1. ~~Read the literature; write this design (Q091 A).~~ 2026-12-15 03:33.
2. ~~Sean answers Q092-Q094 and Q120.~~ 2026-12-15 5:09-5:14 AM, all A (D050).
3. ~~Build the gating of section 5 with its tests.~~ 2026-12-15 about 5:37 AM (Q095 A: before the design review).
4. Sean reviews design and code together at the merge (T011).
5. ~~Holes with positive weights: their own design next (Q093 A).~~ Drafted 2026-12-16 05:57 as section 6 (card W042).
6. ~~The build of section 6.2 with the tests of 6.3.~~ 2026-12-26 (card W042).
7. Sean reviews section 6 with T011.

## Tests for the user
- **T011** (closed 2026-12-26: Sean has read it and asked for no changes, D089) (2026-12-15, W017) Read sections 3 to 5 (no MATLAB needed). Judge: are the three zones drawn where you want them, now that parallel walls are merged by a rule (4.2, 4.3)? Is anything you know to work (or fail) missing from 4.1 or 4.2? Is the weighted demo's new warning (section 5 item 6) what you want users to see?

## Open questions
- (none open; Q152 and Q153 are in the Change log, taken as defaults)

## Change log
- 2026-12-15 03:33, Claude: first write (W017, Q091 A, D047), from the function's code and the Biedl et al. 2015 paper.
- 2026-12-15 5:09-5:14 AM, answered by Sean, clickable (D050), all A:
  - **Q092.** Nearly parallel adjacent walls of different weights (section 4.3): what should the function do? (A) *Recommended:* warn when their angle is under 1 degree (the corner then moves over 57 times faster than its walls), naming the walls; (B) refuse under 1 degree, like the exactly parallel case; (C) no check. **Answer: A.**
  - **Q093.** Holes with positive weights (section 4.3, well defined but not written): (A) *Recommended:* their own design next, after the gating; (B) leave refused for now; (C) build directly. **Answer: A.**
  - **Q094.** Telling the caller which zone a run was in (section 5 item 3): (A) *Recommended:* a field `Zone` in the output ('works' or 'uncertain'), plus a warning the first time a run enters an uncertain case; (B) only the warning; (C) neither. **Answer: A.**
  - **Q120.** When two parallel walls of different weights become adjacent (the ambiguous case), which weight does the merged wall take? (A) *Recommended:* an option, default the average (Sean's inheritance idea, 05:05), with 'max' (the faster survives: never closer to a heavy wall than asked) and 'min' available, and a warning naming the walls; (B) always the average; (C) always the maximum. **Answer: A.**
- 2026-12-15 about 5:37 AM, Claude: built the gating (section 5 rewritten as built; 4.2 and 4.3 changed for the merge rule; Plan and T011 updated).
- 2026-12-16 05:57, Claude (card W042, unattended run, Q139 D): new section 6, the design draft for holes with positive weights; Plan is now section 7; Q152-Q153.
- 2026-12-26, Q152 and Q153 taken as **defaults, not answered by a click**: Claude told Sean it would use A for both; he did not object, and said at 4:26 AM "Update section 6 and build it." Either can still be changed.
  - **Q152.** How are the weights given for a shape with holes? (A) *Recommended:* a cell array matching the loops, `Weights={outlineWeights, hole1Weights, ...}`, each one per edge of its loop; a plain vector stays allowed for one loop, so no caller changes; (B) one vector, the loops' edges in order; (C) a weight per loop only (every wall of a loop the same). **Default used: A.**
  - **Q153.** Which zone is a run with holes and nothing else uncertain? (A) *Recommended:* 'works', since the paper proves it well defined and section 6.3's tests check the code; (B) 'uncertain', with a reason "holes", until the code has been used for a while. **Default used: A.**
- 2026-12-26 about 5:00 AM, Claude (card W042, unattended): built holes; section 6 rewritten as built (each hole its own loop, the join event, head-on along part of a loop, the limit far from the origin); 4.1, 4.3, 5 item 1, Plan and Review now changed to match.
- 2026-12-26 about 6:20 AM, Claude: joins and splits of one moment done together (6.2 items 4, 6 and 8, B044); the warning far from the origin also for one loop (item 10, B042).

## Sources
- T. Biedl, M. Held, S. Huber, D. Kaaser, P. Palfrader, "Weighted straight skeletons in the plane", Computational Geometry 48(2):120-133, 2015, doi 10.1016/j.comgeo.2014.08.006; open access at https://pmc.ncbi.nlm.nih.gov/articles/PMC4235777/
- T. Biedl, S. Huber, P. Palfrader, planar matchings for weighted straight skeletons (ISAAC 2014; slides https://www.sthu.org/research/publications/files/isaac2014-slides.pdf): coinciding events with mixed weights. Not read in full.
- `Functions/fcn_VSkel_polytopeFindWeightedSkeleton.m` and its test script.
