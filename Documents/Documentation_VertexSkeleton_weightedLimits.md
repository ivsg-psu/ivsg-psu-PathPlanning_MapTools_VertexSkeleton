# Design: where the weighted skeleton is known to work, known to fail, and uncertain (W017)

*It sets the boundaries `fcn_VSkel_polytopeFindWeightedSkeleton` gates its runs by. Words: a **wall** is an edge of the input; its **weight** is the speed at which it moves inward; a **wavefront** is the shrinking outline at a time t.*

**Status:** BUILT, 2026-12-15 about 5:37 AM, Claude (unattended run): the gating of section 5, on Sean's answers Q092, Q094, Q120 A (D050), before his review of the design (Q095 A). Sean reviews design and code together at the merge (T011).

## Review now
- **(Claude to user)** Section 4, the three zones (4.2 changed: parallel walls of different weights are now merged by a rule, not refused); section 5, what was built; T011.
- **(Claude to user, 2026-12-16)** Section 6, the new design draft for holes with positive weights, and Q152-Q153.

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
A single loop (no holes) whose weights are all above 0, and in which **no two walls of different weights are ever parallel and adjacent**: at the start, and at every edge event during the run. Within this zone the paper proves the skeleton is a planar tree with no crossings (Corollary 19, Lemma 6), and that coinciding split events have one valid pairing (Lemma 1). The function's own tests agree (35 cases). Every strictly convex loop with positive weights is inside this zone.

Two facts that look odd but are not failures:
- A face need not be monotone along its wall (Lemma 11): the skeleton is still a tree.
- With different weights, a corner whose two walls are nearly parallel moves very fast (its speed grows like 1/sin of their angle). The result is still defined, but the numbers lose accuracy as the angle goes to 0 (see 4.3).

### 4.2 Known to fail (the gate refuses these, with a named error)
- **A weight of 0 or less.** Negative weights give crossings and cycles even for simple polygons (Lemmas 3, 20); zero is excluded by the paper. (Refused.)
- **Two parallel walls of different weights that become adjacent** (in the input, or after an edge event removes the wall between them). The definition is ambiguous (Section 4.1): no unique answer exists. **Since 2026-12-15 (Q120 A) no longer refused:** the two are merged into one wall on the line they share at that moment, whose weight the option `ParallelWeightRule` sets ('average', the default, Sean's inheritance idea; 'max'; 'min'). The result is then defined by the rule, not by the literature, so such a run is marked uncertain (4.3) and warned about (`VSkel:weightedParallelMerged`).

### 4.3 The uncertain middle (marked `Zone` 'uncertain' when met; each could move to 4.1 with work)
- **Parallel walls of different weights merged by the rule** (4.2, second bullet): defined by `ParallelWeightRule`, confirmed by no source.
- **Holes, weights above 0.** Well defined, connected and without crossings (Lemmas 6, 15), but a face's boundary may not be simple (Lemma 8: a wall splits around a hole and its parts merge again), and the skeleton is no longer a tree. The method is known; the implementation is not written. (Refused today, `VSkel:weightedHoles`.)
- **Walls of different weights meeting head-on** (two parallel walls facing each other, squeezing a part to zero width). The paper adds their common part to the skeleton but says nothing about how the leftover ends move; this function moves each end at its capping wall's weight. It matches the unweighted library with weights 1, but no source confirms it for unequal weights. (Allowed today for a whole loop squeezed to a segment; refused when only part of a loop is squeezed.)
- **Nearly parallel adjacent walls of different weights** (the angle between them small but not 0). Mathematically in 4.1, numerically close to the ambiguity of 4.2: the corner's speed, and its rounding error, grow like 1/sin of the angle. (Allowed today with no warning.)
- **Several events at one time with different weights** where one of them makes two parallel walls adjacent: covered by 4.2 when the walls are exactly parallel; otherwise as the bullet above.

## 5. The gating (built 2026-12-15, how the function enforces the zones)
1. **Kept:** the refusals of weights of 0 or less and of holes.
2. **Merged, not refused** (Q120 A): parallel walls of different weights on one line, in the input (`fcn_INTERNAL_cleanInput`) or made adjacent by an event (`fcn_INTERNAL_mergeWallsAt`, called where `fcn_INTERNAL_makeVertex` finds such a pair): a new wall on the line the two share then, moving at the weight `ParallelWeightRule` gives. The vertex between them goes, and the corners at the new wall's ends get new velocities. Its `wallIndex` is the first of the two input edges (a TO-DO: a plot colouring walls by `Weights(wallIndex)` shows that edge's weight).
3. **A near-parallel check** (Q092 A): two adjacent walls of different weights facing nearly the same way at under 1 degree (an EDIT HERE value) are listed and warned about (`VSkel:weightedNearlyParallel`, naming the edges, the angle and the corner's speed), at the start and after every step.
4. **Which zone a run was in** (Q094 A): a third output, `skeletonInfo`, with `Zone` ('works' or 'uncertain'), `Reasons`, and one table per kind (`Merges`, `NearlyParallel`, `UnequalSqueezes`). Each kind warns the first time a run meets it. A third output, not a field of `vertexSkeleton`, so that no existing caller changes (Claude's reading of "a field `Zone` in the output"; the tests compare `vertexSkeleton` with the library's).
5. **Tests** (`script_test_fcn_VSkel_polytopeFindWeightedSkeleton`, 40 pass at 05:37): 20016 inside 4.1 (`Zone` 'works', no warning; a rectangle and a triangle, times by hand); 20015 a weight of 0 and of -1, and a wrong rule (refused); 20010 parallel walls in the input and 20013 made adjacent by an edge event (merged, by each rule; times, the merged wall's place and speed by hand); 20011 a hole (refused); 20017 a near-parallel pair (warned); 20018 a head-on squeeze with unequal weights (marked uncertain). The random-weight checks (20006, 20014) count runs with merges instead of checking them, since a merged wall lies on no input wall's moved line.
6. **Seen when building:** the library's own DEMO rectangle (bottom weight 3, top 1) is a head-on squeeze of unequal weights, so it, and the weighted menu demo, now print the `VSkel:weightedUnequalSqueeze` warning. Kept, as Q094 A asks (Q117 A: default taken; for Sean at the merge).

## 6. Holes with positive weights (designed 2026-12-16, built 2026-12-17; card #3, W042)
**(Claude to user)** Drafted during the unattended run of 2026-12-16 (Q139 D, D062), from this file, the unweighted holes design (`Documents/Documentation_VertexSkeleton_holes.md`) and the literature of section 3. **Built 2026-12-17** in the unattended run (D072: Q152 B, weights as one vector over all loops' edges; T011 may wait, Q186; the zone for holes alone is 'works' by default until Q190). As built:
- the join event of 6.2 item 2 is taken only when one of the two loops is a hole (clearly negative area): two outer regions never join, and loops just made by a split touch at the split point (found by the single-loop tests, the plus and the T);
- all 11 holed test shapes that are not clean-up cases give the library's skeleton with weights 1 (the same events, the same area at seven cuts), the ring included;
- 6.3's tests are TEST cases 20011, 20019 (the ring by hand), 20020 (random weights, checked face by face), 20021 (a split face), 20022 (wrong holes).

### 6.1 What the literature allows
- **Holes with all weights above 0 are well defined:**
  - each point is swept once (Lemma 4);
  - no crossings (Lemma 6);
  - the skeleton is connected (Lemma 15).
- **What changes from one loop:**
  - the skeleton is no longer a tree: it has a loop around each hole, the walkway of `fcn_VSkel_pruneVertexSkeleton`;
  - a face's boundary may not be simple (Lemma 8): a wall's front can split around a hole and its two parts merge again behind it, with weights 1 and 3 in the paper's example.
- **No new ambiguity:** the ambiguity of 4.2 (parallel walls of different weights made adjacent) can happen with holes as without, and the merge rule of section 5 covers it the same way.

### 6.2 What has to change in the function
1. **Input:** loops as the unweighted skeleton takes them: the outline counter-clockwise, holes clockwise, cleaned by the same rules (`fcn_VSkel_polytopeCleanLoops`: holes not inside are cut away with a warning). Weights: one per edge of every loop. The format is Q152.
2. **A new kind of event: a corner of one loop reaching a wall of another loop.** For example, a reflex corner of the outline reaching a hole's wall, or a corner of a hole reaching the outline. The two loops then **join** into one loop. This is the reverse of the split event the function already handles, where one loop's corner reaching its own wall divides it in two. The unweighted library already joins loops this way (`fcn_VSkel_polytopeMergeIntersectingVertices`, holes design section 3 item 4). The weighted event search must test every corner against the walls of **every** loop, not only its own.
3. **Walls may then have several pieces:** after a join, one input wall can appear as two edges of the loop (the split face of Lemma 8). `wallIndex` already allows that: several faces can carry the same input edge's index. The merge of section 5, which finds two adjacent walls on one line, must not merge two pieces of the **same** wall that happen to become adjacent again; they are the same wall, with the same weight, so a merge there is harmless but should keep the index.
4. **Output:** each piece as `Vertices` + `Faces`, holes as faces that run the other way, the same form as the unweighted skeleton (holes design section 6.3). Every reader (plotter, animator, prune) then works unchanged.
5. **The zone:** a run with holes and no other uncertain case is in 4.1 ("works"). The paper proves it is well defined, and section 6.3's tests check the implementation. If Sean prefers caution until the tests have run for a while, holes could instead be marked 'uncertain' with a reason "holes" (Q153).

### 6.3 Tests planned (code tests, in its test script)
- **Weights 1 equal the library** on every test shape with holes (ring, warehouse, showcase warehouse and the others in `fcn_VSkel_loadTestShape`), compared as TEST case 20001 compares single loops.
- **A ring worked by hand:** a 10 × 10 square with a centred 4 × 4 square hole.
  - With the hole's walls at weight 3 and the outline at 1, the hole's walls move toward the outline three times as fast. The 3 m gap closes at t = 3/(1+3) = 0.75, where each strip of the ring becomes a line. Corners and line ends follow from section 2's rules, worked by hand in the test.
  - With weights reversed (outline 3, hole 1), the gap closes at the same time, but nearer the hole.
- **Random weights on every holed test shape:** the exact checks of TEST case 20006: each face on its wall's moved line, and the rate of area change equal to the weighted wall lengths.
- **A face split around a hole** (Lemma 8's kind): a long wall facing a small hole, with the hole's walls heavier, so the wall's front parts around the hole and meets itself behind it. Checked by `wallIndex`: one input edge on two faces at once.
- **Gating:** a hole whose walls become parallel and adjacent to the outline's walls with a different weight is merged and marked uncertain, as in 4.2. Holes alone give `Zone` 'works' (or 'uncertain', per Q153).

### 6.4 Use this is for
The walkway around weighted pillars: heavier pillar walls ("keep further from these") push the walkway away from them. Run `fcn_VSkel_pruneVertexSkeleton` on the weighted skeleton of the showcase warehouse, with B034 in mind: its clearances are wrong along line-segment stretches.

## 7. Plan
1. ~~Read the literature; write this design (Q091 A).~~ 2026-12-15 03:33.
2. ~~Sean answers Q092-Q094 and Q120.~~ 2026-12-15 5:09-5:14 AM, all A (D050).
3. ~~Build the gating of section 5 with its tests.~~ 2026-12-15 about 5:37 AM (Q095 A: before the design review).
4. Sean reviews design and code together at the merge (T011).
5. ~~Holes with positive weights: their own design next (Q093 A).~~ Drafted 2026-12-16 05:57 as section 6 (card W042).
6. Sean reviews section 6 and answers Q152-Q153; then the build of section 6.2, step by step with the tests of 6.3 (about 2-3 h).

## Tests for the user
- **T011** (2026-12-15, W017) Read sections 3 to 5 (no MATLAB needed). Judge: are the three zones drawn where you want them, now that parallel walls are merged by a rule (4.2, 4.3)? Is anything you know to work (or fail) missing from 4.1 or 4.2? Is the weighted demo's new warning (section 5 item 6) what you want users to see?

## Open questions
**(Claude to user)**

*(2026-12-17: Q152 answered B, D072, in Sean's words "based on clarity, option B is probably the best. These are edge weights after all"; Q153 was unclear to Sean and is asked again, explained, as Q190 in the work queue.)*

**Q152.** How are the weights given for a shape with holes (section 6.2 item 1)? (A) *Recommended:* a cell array matching the loops, `Weights={outlineWeights, hole1Weights, ...}`, each one per edge of its loop; a plain vector stays allowed for one loop, so no caller changes; (B) one vector, the loops' edges in order; (C) a weight per loop only (every wall of a loop the same).

**Q153.** Which zone is a run with holes and nothing else uncertain (section 6.2 item 5)? (A) *Recommended:* 'works', since the paper proves it well defined and section 6.3's tests check the code; (B) 'uncertain', with a reason "holes", until the code has been used for a while.

## Change log
- 2026-12-15 03:33, Claude: first write (W017, Q091 A, D047), from the function's code and the Biedl et al. 2015 paper.
- 2026-12-15 5:09-5:14 AM, answered by Sean, clickable (D050), all A:
  - **Q092.** Nearly parallel adjacent walls of different weights (section 4.3): what should the function do? (A) *Recommended:* warn when their angle is under 1 degree (the corner then moves over 57 times faster than its walls), naming the walls; (B) refuse under 1 degree, like the exactly parallel case; (C) no check. **Answer: A.**
  - **Q093.** Holes with positive weights (section 4.3, well defined but not written): (A) *Recommended:* their own design next, after the gating; (B) leave refused for now; (C) build directly. **Answer: A.**
  - **Q094.** Telling the caller which zone a run was in (section 5 item 3): (A) *Recommended:* a field `Zone` in the output ('works' or 'uncertain'), plus a warning the first time a run enters an uncertain case; (B) only the warning; (C) neither. **Answer: A.**
  - **Q120.** When two parallel walls of different weights become adjacent (the ambiguous case), which weight does the merged wall take? (A) *Recommended:* an option, default the average (Sean's inheritance idea, 05:05), with 'max' (the faster survives: never closer to a heavy wall than asked) and 'min' available, and a warning naming the walls; (B) always the average; (C) always the maximum. **Answer: A.**
- 2026-12-15 about 5:37 AM, Claude: built the gating (section 5 rewritten as built; 4.2 and 4.3 changed for the merge rule; Plan and T011 updated).
- 2026-12-16 05:57, Claude (card W042, unattended run, Q139 D): new section 6, the design draft for holes with positive weights; Plan is now section 7; Q152-Q153.

## Sources
- T. Biedl, M. Held, S. Huber, D. Kaaser, P. Palfrader, "Weighted straight skeletons in the plane", Computational Geometry 48(2):120-133, 2015, doi 10.1016/j.comgeo.2014.08.006; open access at https://pmc.ncbi.nlm.nih.gov/articles/PMC4235777/
- T. Biedl, S. Huber, P. Palfrader, planar matchings for weighted straight skeletons (ISAAC 2014; slides https://www.sthu.org/research/publications/files/isaac2014-slides.pdf): coinciding events with mixed weights. Not read in full.
- `Functions/fcn_VSkel_polytopeFindWeightedSkeleton.m` and its test script (35 cases).
