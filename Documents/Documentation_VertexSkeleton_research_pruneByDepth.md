# Research: shapes grown back from a skeleton pruned by depth

Card #1 (fields of shapes), plan step 4, 2026-12-17. Written by Claude for Sean Brennan during the unattended run of 2026-12-17 (Q165 A, D069). The pruning rule is Sean's (D067, D068).

## Review now
**This is not what Sean means by pruning N levels** (T014b, 2026-12-26): he means whole branches, from a corner to the first junction. See `Documentation_VertexSkeleton_research_openSpace.md`, sections 2 and 3. This study stands as a record of the other rule.

**(Claude to user)** The short answer and the gallery (section 2) carry the result. Section 3 reports a fault found on the way and fixed in the new function: B036, two parts of one outline growing into each other were not caught.
**Sean's rule (2026-12-17 00:07, D067):** prune a skeleton by N levels, where a level is a depth (all the vertex paths traced between two events, Q164 A). Grown from its seed, the pruned skeleton matches the original exactly until the pruned depths start. Further out it has no branches left, so its vertices keep moving outward along their own unit vectors, and it stays a sharp-cornered shape with fewer vertices. The purpose: a lossy compression of the shape's features ("test Vgraph as a lossy feature-compression system", Q103).

**Short answer:**
1. **The rule works as Sean described.**
   - Inside the kept depths the pruned shape is the original, exactly (a code test checks it on three drawn shapes, for up to 3 levels).
   - Grown back to full size, it has fewer corners, and stays sharp-cornered.
2. **The loss is small for the first levels and then jumps.**
   - Area off (missing plus extra), at full size, on 8 shapes: N = 1 gives 0% to 3.1%; N = 2 gives 0% to 7.0%; N = 3 gives 0.1% to 13.4%.
   - Each level removes only about one corner: the drawn shapes lose 1 corner per level (horse: 49, 48, 47 corners), because a depth usually ends with one event (one short wall gone).
3. **Most of the extra area comes from spikes.** When the last short wall at a tip is pruned (a twig, the tail, a hoof), the two walls beside it keep their directions and grow until they meet, far out, as a thin spike (section 2). At larger N this can add a great deal: the dog at N = 4 has 86% extra area, nearly all in one spike.
4. **Missing area comes from parts that are already gone at the start of depth N+1:** the showcase floor plan's 1 m corridors have shrunk to lines by depth 3, so pruned from there, they are not grown back (13% missing).
5. **Unlike the inner shapes of the earlier pruning study** (`Documents/Documentation_VertexSkeleton_research_pruning.md`, circles around the kept skeleton, always inside the object), depth pruning can err outward, sometimes far.

## 1. Method
- **Function:** `fcn_VSkel_shapeAtExpansion(storedSkeleton, e, PruneDepths=N)`, new in card #1. With N levels pruned, the shape at a cut at or above the start of depth N+1 is read from the stored skeleton (`fcn_VSkel_shapeAtCut`); below it, depth N+1's outline is moved outward by its own unit-cut vectors. It stops growing where its outline would start to cross itself (section 3).
- **Shapes:** the square with one corner cut (worked by hand), the showcase floor plan, the traced bush, and Claude's five drawn shapes (horse, tree, pedestrian, dog, cyclist), now in `fcn_VSkel_loadTestShape`.
- **Measure:** each shape is grown from its seed by its final cut (the size of the original), for N = 0 up to 6 (or the most the skeleton allows). The pruned shape is the union of its pieces (pieces may overlap after a split event; the union counts the overlap once). Against the original: area missing, area extra (each as a share of the original's area), and the number of corners.
- **Rerun:** `Studies/script_study_VSkel_pruneByDepth.m` (writes `pruneByDepth.txt` in the temporary folder `VSkel_Studies`, and the two figures below).

## 2. Results

![Original (black) and the shape grown back from a skeleton pruned by 0 to 3 depths (blue), for the horse, tree, cyclist and floor plan](../Images/VSkel_research_pruneByDepth_gallery.png)

- **Horse:** at N = 1 the tail's tip is pruned, and its two walls grow into a long spike down to the left (1.8% extra). At N = 3 a thin vertical spike runs through the neck, from above the head to below the hooves, and the axes widen to show it.
- **Tree:** at N = 2 and 3 a twig's two walls grow into a long spike up and to the left (7% and 6% extra).
- **Cyclist:** almost unchanged up to N = 3 (0.3% off at most): its short walls are on round wheels, whose walls meet at wide angles.
- **Floor plan:** exact up to N = 1; from N = 2 the corridors are lost (5.6%, then 13.4% missing), as they have shrunk to lines before depth N+1 starts.

![Area off (missing plus extra, in percent of the original) against the number of depths pruned, for each of the 8 shapes](../Images/VSkel_research_pruneByDepth_error.png)

**Table (at full size, e = the final cut):**

| Shape | Corners | N = 1 | N = 2 | N = 3 | N = 4 |
|---|---|---|---|---|---|
| square, one corner cut | 5 | 1.5% extra (4 corners: the full square, worked by hand) | – | – | – |
| showcase floor plan | 23 | 0% | 5.6% missing | 13.4% missing | 13.4% missing |
| single bush (traced) | 56 | 0% | 0.02% | 0.09% | 0.14% |
| drawn horse | 49 | 1.8% | 1.2% | 6.1% | 5.9% |
| drawn tree | 26 | 0.9% | 7.0% | 8.1% | 5.5% |
| drawn pedestrian | 39 | 0.5% | 1.9% | 1.7% | 2.3% |
| drawn dog | 28 | 3.1% | 2.3% | 8.4% | 94% (one spike) |
| drawn cyclist | 33 | 0.1% | 0% | 0.3% | 2.9% |

Source: `pruneByDepth.txt`, 2026-12-17 01:28 (the full list, N up to 6, is in that file).

**What this says about compression:** one level removes about one corner, at a cost of up to a few percent of area, and the cost does not grow smoothly: it depends on whether the corner removed sits at a sharp tip (a spike) or on a wide bend (almost nothing). As a feature-compression ladder, depth pruning is fine-grained (one feature per level) but its error is erratic, because a removed tip is replaced by a spike rather than by a blunt end.

## 3. A fault found on the way (B036, fixed in the new function)
- **What:** grown outward, the pruned horse (N = 2 and 3) crossed itself before the stop: the feet of two legs met head-on at cut -0.050, and the stop rule, which only watches for a wall shrinking to zero length, let it grow on to -0.064.
- **Why:** two parts of one outline growing into each other is a different event from a wall shrinking away. The library's `fcn_VSkel_polytopeFirstOutwardCut` has the same gap.
- **Fix (in `fcn_VSkel_shapeAtExpansion`):** the stop also looks for a corner reaching a wall of its own loop, the wall's ends included (two corners meeting head-on). Both events are exact, since every corner and wall moves in a straight line as the cut changes.
- **Check:** on 9 shapes, N = 0 to 3 (32 cases), the stop now comes at or before the first crossing inside a loop (`claudeRun_crossProbeB036.m` in Claude's work folder; the BUG case 90001 guards it). On those shapes, no unpruned original crossed before the old stop, so the library function had not yet been seen to fail; it has the same rule since 2026-12-26 (Change log).

## Plan
1. Done: `fcn_VSkel_shapeAtExpansion` with `PruneDepths`, its tests, this study.
2. Possible next steps, if Sean wants them: blunt the spikes (stop a pruned tip's two walls where they would pass the original's extent); compare with the circle rebuild of the earlier study at the same corner counts.

## Tests for the user
*None: the results are numbers and pictures above; nothing here needs a person to judge a feel or look.*

## Open questions
(none open)

## Change log
- 2026-12-26 03:30, Claude: note at the top; the option is now called `PruneDepths`.
- 2026-12-26 01:49, Claude: Q176 answered A (Sean, 1:34 AM, with the other quick items, D073) and done. It asked whether `fcn_VSkel_polytopeFirstOutwardCut`, which only watched for a wall shrinking away, should get the same fix as `fcn_VSkel_shapeAtExpansion` (A), or stay as it was (B, C). The rule now lives in the library function, and `fcn_VSkel_shapeAtExpansion` calls it. One stored test shape did show the gap: 'overlapping holes' gave -1 and now gives -0.5.
- 2026-12-17, about 1:30 AM (just after the study's 01:28 run): first version (Claude, card #1 step 4, unattended run, Q165 A).

## Sources
- D067, D068 (Sean's pruning rule), D069 (the run), Q103 / D048 (the purpose), B036 (work queue).
- `Documents/Documentation_VertexSkeleton_research_pruning.md` (the earlier circle-rebuild study, for contrast).
