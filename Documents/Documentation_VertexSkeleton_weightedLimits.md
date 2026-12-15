# Design: where the weighted skeleton is known to work, known to fail, and uncertain (W017)

*Design only (Q091 A, D047): no code until Sean reviews this file. It sets the boundaries `fcn_VSkel_polytopeFindWeightedSkeleton` should gate its inputs by. Words: a **wall** is an edge of the input; its **weight** is the speed at which it moves inward; a **wavefront** is the shrinking outline at a time t.*

**Status:** DESIGN, 2026-12-15 03:33, Claude (written unattended), for Sean's review (T011).

## Review now
- **(Claude to user)** Section 4, the three zones, with known-to-work first; section 5, the proposed gating; and Q092-Q094 in "Open questions".

## 1. What it is for

**(User to Claude)** Sean, card W017 (2026-12-13, kept in the work queue): holes, and parallel walls of different weights that come to lie on one line (these stop with errors today); study cycles and crossings (Biedl et al. 2015); decide the line-segment end speed.

**(User to Claude)** Sean, 2026-12-15 (Q091 A, D047): design only, keeping today's line-segment end speed, "with additional caveat that we wish to clearly delineate specific fail cases identified in the literature, and as well general rulesets wherein fail cases would never apply. The goal is to define clear boundaries between situations that are known to always work, known to always fail, and the uncertain middle area. The highest priority of these is the definition of known-to-always-work areas, so that gating can be set in the function usage that avoids violation situations that may not yet be clear or are known failures."

**(User to Claude)** Sean, 2026-12-15 05:05, guidance for building the gating: "Sean's idea to manage this was to continue to use the idea of inheritance such that merged features simply average out the source features weights. Thus, two edges with weights 0.2 and 0.8, even if parallel, become weight of 0.5 when they merge. We've already tested against the parallel wall case even in our demos, with no obvious issues. Seans secondary understanding of the paper is mostly one of warnings: that some cases become mathematically undefined UNLESS some strategy exists to recover weightings in these undefined cases. And Sean's hope is that even a simple strategy might fix nearly all issues."

**(Claude to user)** 05:05, notes for the build (not yet decided):
1. Averaging is a third resolution rule beside the paper's two ("the faster edge survives" or "the slower"): it turns the undefined case (section 3, the ambiguity) into a defined one, as Sean says, and it fits the label inheritance already in the library.
2. Weakest point, for the robot use: a heavier wall stands for "keep further from this". After an averaged merge, the heavy wall's part moves in slower than its weight (0.5 instead of 0.8), so the shrunk shape comes closer to it than asked. "The faster survives" (the maximum, 0.8) never does that. So the rule may best be an option, with the default chosen for the use (Q120).
3. To check before building: the demos' parallel walls are either of equal weight, or facing each other (a head-on squeeze, section 4.3). The case the paper calls ambiguous, two walls of different weights on the same side becoming adjacent, is refused today (`VSkel:weightedParallelWalls`), so it has not been run yet; the first test of the averaging rule should be exactly that case.

## 2. What the function accepts today (read from its code, 2026-12-15)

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
- **A weight of 0 or less.** Negative weights give crossings and cycles even for simple polygons (Lemmas 3, 20); zero is excluded by the paper. (Refused today.)
- **Two parallel walls of different weights that become adjacent** (in the input, or after an edge event removes the wall between them). The definition is ambiguous (Section 4.1): no unique answer exists. (Refused today, `VSkel:weightedParallelWalls`.)

### 4.3 The uncertain middle (refused today; each could move to 4.1 with work)
- **Holes, weights above 0.** Well defined, connected and without crossings (Lemmas 6, 15), but a face's boundary may not be simple (Lemma 8: a wall splits around a hole and its parts merge again), and the skeleton is no longer a tree. The method is known; the implementation is not written. (Refused today, `VSkel:weightedHoles`.)
- **Walls of different weights meeting head-on** (two parallel walls facing each other, squeezing a part to zero width). The paper adds their common part to the skeleton but says nothing about how the leftover ends move; this function moves each end at its capping wall's weight. It matches the unweighted library with weights 1, but no source confirms it for unequal weights. (Allowed today for a whole loop squeezed to a segment; refused when only part of a loop is squeezed.)
- **Nearly parallel adjacent walls of different weights** (the angle between them small but not 0). Mathematically in 4.1, numerically close to the ambiguity of 4.2: the corner's speed, and its rounding error, grow like 1/sin of the angle. (Allowed today with no warning.)
- **Several events at one time with different weights** where one of them makes two parallel walls adjacent: covered by 4.2 when the walls are exactly parallel; otherwise as the bullet above.

## 5. Proposed gating (how the function would enforce the zones)
1. **Keep** today's refusals of 4.2 (weights above 0; parallel walls of different weights becoming adjacent) and of holes.
2. **New: a near-parallel check** for 4.3's third bullet: when two adjacent walls of different weights meet at an angle under a threshold, warn ('VSkel:weightedNearlyParallel') naming the walls, the angle and the corner's speed (Q092).
3. **New: say which zone a run was in.** A second output, or a field of the result, `Zone` = 'works' (4.1 throughout) or 'uncertain' (it passed through a 4.3 case, such as a head-on squeeze with unequal weights), so a caller can gate on it (Q094).
4. **Tests:** one TEST case per boundary: a loop just inside 4.1 (passes); a weight of 0 and of -1 (refused); parallel walls of different weights at the start and made adjacent by an edge event (refused); a hole (refused); a near-parallel pair (warned); a head-on squeeze with unequal weights (marked uncertain).

## 6. Plan
1. ~~Read the literature; write this design (Q091 A).~~ 2026-12-15 03:33.
2. Sean reviews section 4 and answers Q092-Q094 (T011).
3. Build the gating of section 5 with its tests; then, if Sean wants it (Q093), holes with positive weights as their own design.

## Tests for the user
- **T011** (2026-12-15, W017) Read sections 3 and 4 (no MATLAB needed). Judge: are the three zones drawn where you want them? Is anything you know to work (or fail) missing from 4.1 or 4.2? Then answer Q092-Q094 below.

## Open questions

### Question list
- **Q092.** Nearly parallel adjacent walls of different weights (section 4.3): what should the function do? (A) *Recommended:* warn when their angle is under 1 degree (the corner then moves over 57 times faster than its walls), naming the walls; (B) refuse under 1 degree, like the exactly parallel case; (C) no check.

- **Q093.** Holes with positive weights (section 4.3, well defined but not written): (A) *Recommended:* their own design next, after the gating; (B) leave refused for now; (C) build directly.

- **Q094.** Telling the caller which zone a run was in (section 5 item 3): (A) *Recommended:* a field `Zone` in the output ('works' or 'uncertain'), plus a warning the first time a run enters an uncertain case; (B) only the warning; (C) neither.

- **Q120.** When two parallel walls of different weights become adjacent (the ambiguous case), which weight does the merged wall take? (A) *Recommended:* an option, default the average (Sean's inheritance idea, 05:05), with 'max' (the faster survives: never closer to a heavy wall than asked) and 'min' available, and a warning naming the walls; (B) always the average; (C) always the maximum.

## Change log
- 2026-12-15 03:33, Claude: first write (W017, Q091 A, D047), from the function's code and the Biedl et al. 2015 paper.

## Sources
- T. Biedl, M. Held, S. Huber, D. Kaaser, P. Palfrader, "Weighted straight skeletons in the plane", Computational Geometry 48(2):120-133, 2015, doi 10.1016/j.comgeo.2014.08.006; open access at https://pmc.ncbi.nlm.nih.gov/articles/PMC4235777/
- T. Biedl, S. Huber, P. Palfrader, planar matchings for weighted straight skeletons (ISAAC 2014; slides https://www.sthu.org/research/publications/files/isaac2014-slides.pdf): coinciding events with mixed weights. Not read in full.
- `Functions/fcn_VSkel_polytopeFindWeightedSkeleton.m` and its test script (35 cases).
