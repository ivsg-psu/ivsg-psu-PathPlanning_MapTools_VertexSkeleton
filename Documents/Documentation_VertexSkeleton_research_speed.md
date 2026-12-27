# Research: speed-up methods the literature has that this code does not use

Card W050 (G1), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062). The sources:
- the README's "Background and Literature" (17 references, checked 2026-12-13);
- web search snippets (Q141 A: no paper read in full tonight);
- a reading of this library's code.

## Review now
**(Claude to user)** Nothing is waiting. The short answer and section 2 are the literature study as first written; section 3b is what was built from it.

**Sean's request (2026-12-16 05:19):** "Before we spend a lot of time quite possibly reinventing all of that past work, Sean's suggestion is to review it and try to infer methodologies and ideas that we may be missing. This is medium to low priority because the repo currently works very well. Speed so far has not been a significant issue."

**Short answer.**
- **Why it grows as corners cubed:** at every step from one event to the next, the library recomputes every corner against every wall from scratch.
  - Each step costs about n² for n corners, and there are about n steps, so about n³ in all.
  - This matches the measured growth on traced outlines: 5.5 s at 111 corners, 28 s at 210, 95 s at 344.
- **Two well-known ideas would bring it to about n² log n, and both fit the present code:**
  1. **Only reflex corners can split the shape.** Only inward corners need testing against far walls; outward corners only meet their neighbours. The code already computes which corners are reflex and passes the flags to `fcn_VSkel_polytopeFindEnclosedSpheres`, which then does not use them (`flag_vertexIsNonConvex ... % not yet used below`, line 306).
  2. **Keep the candidate events between steps (an event queue).** After an event, only the corners next to it get new candidates; all other candidates stay valid. Card #6 found the same locality for edits of the outline.
- **The fastest known practical codes** (kinetic triangulations, about n log n on average) would mean a new core. They are listed in section 2, not recommended now.

## 1. How the library finds events today (read from the code, 2026-12-16)
In `fcn_VSkel_polytopeFindVertexSkeleton`, a loop (line 365 onward) does, for every step:
- `fcn_VSkel_polytopeFindMaxEdgeCut` (line 456): the cut at which each edge shrinks to nothing (edge events), all edges at once, vectorized in W033.
- `fcn_VSkel_polytopeFindEnclosedSpheres` (line 457): for **every** corner, against **every** other edge, the circle touching the corner's two walls and that edge, from `fcn_VSkel_findEdgePermutations`. That is V·(NE−2) systems, all solved at once by Cramer's rule (W038). The reflex-corner flags are passed in but not used.
- The smallest cut among these gives the next event. The pieces are moved to it, and `fcn_VSkel_polytopeMergeIntersectingVertices` joins corners and splits pieces.
- Everything is computed again at the next step, from the new pieces.

This is Felkel and Obdržálek's event-driven scheme (README item 6), but without its event queue: the "simple discrete simulation", which costs O(n² log n) with a queue and O(n³) without one.

## 2. Methods the literature has
| # | Method | What it saves here | Expected gain | Effort | Source |
|---|---|---|---|---|---|
| 1 | **Split events only from reflex corners.** Edge events only between neighbours (already `MaxEdgeCut`). | The V·(NE−2) systems become R·(NE−2), for R reflex corners. A convex shape needs none. | About n/R per step: twice as fast for the bush (28 of 56 corners reflex), far more for nearly convex shapes. | Small: use the flags already passed in. The B-cases and the 165-skeleton snapshot check that nothing changes. | Standard: a split event is "a reflex vertex hitting an edge" ([Wikipedia](https://www.wikipedia.org/wiki/Straight_skeleton); README item 6) |
| 2 | **An event queue with local updates.** Keep every candidate's time; after an event, recompute only for the corners and edges it touched; drop candidates made invalid. | n² work per step becomes about n (the touched corners against all edges), plus the queue. | n³ becomes about n² log n: at 344 corners, roughly 100 times fewer systems (an estimate, E). | Medium: bookkeeping of which candidates an event invalidates; the same tests check it. | Felkel and Obdržálek 1998 (README item 6); Aichholzer et al.'s simulation in O(n² log n) ([arXiv 1405.4691](https://arxiv.org/pdf/1405.4691)) |
| 3 | **Pruning split candidates by space.** A reflex corner can only reach edges in front of it, within the cut where it would vanish anyway. A grid or bounding boxes skip the rest. | Fewer systems per reflex corner. | A constant factor, large for big sparse maps. | Small to medium. | The motorcycle-graph view: reflex corners as motorcycles that stop at others' tracks (README items 8, 9; [Cheng and Vigneron 2007](https://www.sthu.org/misc/SKRW14/papers/Cheng_2007_MotorcycleGraphsStraightSkeleton.pdf)) |
| 4 | **Kinetic triangulation of the shape**: the shrinking tracked by a triangulation whose triangles collapse or flip. | Replaces the event search entirely. | About n log n on average in practice; the flip events grow about linearly on real data. | Large: a new core. | Palfrader, Held, Huber, ESA 2012, code "Surfer"; "Surfer2" for weights ([Springer](https://link.springer.com/chapter/10.1007/978-3-642-33090-2_66), [PHH12.pdf](https://www.sthu.org/research/publications/files/PHH12.pdf), [Held's projects](https://www.cosy.sbg.ac.at/~held/projects/wsk/wsk.html)) |
| 5 | **Motorcycle graph first, then the skeleton.** | The hard part (reflex corners) solved separately and fast. | Near n log n in practice ("Bone"). | Large. | Huber and Held 2012 (README item 9); Cheng, Mencel, Vigneron 2014, O(n log n log r + r^(4/3+ε)) ([arXiv 1405.4691](https://arxiv.org/pdf/1405.4691)) |
| 6 | **Special shapes:** convex in O(n) (also weighted, Biedl et al. Lemma 28), monotone in O(n log n) (README item 14, code "Monos"). | A fast path when the input qualifies. | Large for those shapes only. | Medium. | README items 13-14 |
| 7 | **An outside code as reference or accelerator:** CGAL, Surfer2. | Everything. | Large. | Breaks the "nothing but MATLAB" rule (D053) unless used only to check results. | README item 12; Surfer2 on GitHub (snippet) |
| 8 | **This repo's own finding (card #5):** for one cut only, convex pieces from the reflex corners and the real-walls rule, no skeleton. | The skeleton itself, when only one cut is needed. | 7-95 ms against 25-280 ms (one snapshot). | Exact only for room-and-arm shapes. | `Documentation_VertexSkeleton_research_convexPieces.md` |

## 3. What Claude would do, in order (not done tonight)
1. **Method 1 first:** small, safe, and checkable. The 165-skeleton snapshot (`scratch\claudeRun_snapshotW043.m`) must come out identical, then time the traced bush outlines again (one snapshot, L002).
2. **Then method 2,** which removes the cube. It changes the main loop. The snapshot and all test scripts check it, and B-cases guard the known hard shapes (two rooms, comb, tips that meet).
3. **Methods 3-7 only if a use needs much larger shapes** than traced bushes (thousands of corners).

The weakest point of this plan: method 2's invalidation rules are where published codes have had bugs (the README notes Felkel and Obdržálek's flaws). The snapshot test is the guard, and it has 165 skeletons, including every test shape and the random families.

## 3a. The plan, after measuring (2026-12-26 04:30, card W054; for Sean, Q206)
**(Claude to user)** Measured before planning, on outlines of 25 to 200 corners. About 90% of the time is not in the event search's logic:
- **About 73%:** `fcn_INTERNAL_checkVertexProjectionsOntoEdges` (with `fcn_INTERNAL_isPointOnEdge`) checks one corner against one wall at a time.
- **About 19%:** `fcn_VSkel_polytopeFindEnclosedSpheres` works out the same circles a second way (Cramer's rule, W038), and only a debug printout uses the result.

So section "Short answer" above is incomplete: the steps do grow as section 1 says, but most of the time came from how they were coded.

A scratch copy that checks all walls of a corner at once and skips the second calculation gave the same skeletons, bit for bit in every output field, on 230 shapes (the named test shapes, 100 random, 60 almost symmetric) and on one outline of 200 corners:

| Corners | Before | After step 1 |
|---|---|---|
| 200 | 16.1 s | 0.98 s |
| 400 | not measured | 3.96 s |

(One run each, with other MATLAB runs on the computer, so the times are rough. Time now grows about as corners squared at these sizes.)

*(Sections 3a's steps were all built, Q206 B; section 3b has the result.)*

**The steps:**
1. **Step 1, no change of logic:** put that change into `fcn_VSkel_polytopeFindEnclosedSpheres`. Must pass: identical skeletons before and after, every test script, every demo.
2. **Step 2, no change of logic:** check all corners against all walls at once, instead of one call per corner. What is left after step 1 is mostly those calls (about 80,000 at 400 corners). Same checks. Gain not measured.
3. **Step 3, the reflex-corner split and the event queue (Q155 B):** only if steps 1 and 2 are too slow for a use Sean has. It changes the logic: a queue has to know which stored events each event makes invalid, and that is where published codes have had errors. The gain left is also much smaller than when Q155 was asked.

**Weakest point:** if maps with thousands of corners are coming, steps 1 and 2 will not be enough. Scaled from 400 corners by the square, step 1 alone gives about 25 s at 1000 corners and 10 min at 5000 (E).

## 3b. What was built (2026-12-26 05:04, Q206 B)
1. **Steps 1 and 2:** the new `fcn_VSkel_findCornerWallHits` finds the cut at which every corner lands on every wall, all at once. `fcn_VSkel_polytopeFindEnclosedSpheres` uses it. The second method runs in debug mode only.
2. **Step 3, the stored events:** `fcn_VSkel_polytopeFindVertexSkeleton` keeps, for each corner, its next landing (the cut and the wall). After an event it finds which corners and walls are the same as before: at exactly the same place, moving the same way. A corner is worked out against all walls only if it changed, or if the wall it was to land on did; the others are tested against the changed walls only. In doubt, it works things out again.
3. **Not a sorted queue, and not only reflex corners.** Finding the smallest of n stored cuts is one fast MATLAB call, so sorting them would gain nothing. Leaving out convex corners was not tried: with stored landings few corners are worked out again, so little is left to gain, and convex corners do matter where several things meet at once.
4. **The merge:** once the search was fast, `fcn_VSkel_polytopeMergeIntersectingVertices` took about 64% of the time at 800 corners. It now measures only the corners near each wall, and walks the outline without searching a list at every point.
5. **Size limit:** pieces under 100 corners are worked out in full, which is as fast or faster there (option `ReuseHitsFrom`).

| Corners | Before | Now |
|---|---|---|
| 200 | 16 s | 0.21 s |
| 400 | not measured | 0.47 s |
| 1000 | not measured | 1.7 s |
| 2000 | not measured | 6.2 s |
| 4000 | not measured | 23 s |

(One computer, other MATLAB runs at the same time: rough times. Time grows about as corners squared.)

**Checked:**
- **Against the code before, 483 shapes** (test shapes, random, almost symmetric, holed, outlines of 60 to 200 corners): steps 1 and 2 are the same bit for bit. With step 3 (size limit then 60), 481 are the same bit for bit and 2 agree to 5e-12 of the size.
- **With stored events forced on for every shape:** 478 agree to 1e-9 of the size. The other 5 differ only in the direction of pieces smaller than 1e-8 of the shape, where rounding decides it.
- **Large outlines** of 600, 700 (with two holes) and 1000 corners: with and without stored events they agree to 1e-11 of the size.
- **Kept tests:** 20028 and 20029 of `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m`, and `script_test_fcn_VSkel_findCornerWallHits.m`.

**Not checked:** more than 4000 corners, and memory. The output keeps every depth, so its size grows as corners squared.

**Found on the way:** B040 (fixed), a corner far from a wall that had just shrunk to nothing counted as landing on it; no skeleton tested changed. B039 (fixed later the same day): some almost symmetric stars stopped with `VSkel:noNextEvent`, before and after this work.

## 4. How this was checked
- The code facts (the loop, the unused flags, the V·(NE−2) systems) come from reading `fcn_VSkel_polytopeFindVertexSkeleton.m` (lines 365, 456-457) and `fcn_VSkel_polytopeFindEnclosedSpheres.m` (lines 172, 306, 371) on 2026-12-16.
- The cubic growth was measured earlier (B026's notes, 2026-12-14: 5.5 s, 28 s, 95 s for 111, 210, 344 corners).
- The gains in the table are estimates (E) from counting systems, not measurements.

## Open questions
- (none open)

## Change log
- 2026-12-16 06:01: first version (Claude, card W050, unattended run).
- 2026-12-26 04:30, Claude (card W054): section 3a, the plan after measuring; Q206.
- 2026-12-26 05:04, Claude (card W054): all three steps built (Q206 B); section 3b.
- 2026-12-26 22:00, Claude (card #1, W067): Q155 and Q206 moved here, both answered. As asked:
  - **Q155** (answered B, 2026-12-17, D070; Q206 asked again with measurements). Build a speed-up? (A) *Recommended:* method 1 (split candidates only from reflex corners) as one small card, checked by the 165-skeleton snapshot and timed on the traced bushes; then decide on method 2; (B) methods 1 and 2 together as one card; (C) not now, since speed is not an issue (Sean, 05:19).
  - **Q206** (answered B, all three steps, 2026-12-26 04:35, D077). How far should the speed-up go now (section 3a)? (A) *Recommended:* steps 1 and 2, then stop and measure; the event queue waits until a use needs it; (B) all three steps, as Q155 B said; (C) step 1 only.

## Sources
- README "Background and Literature", items 6, 8, 9, 12-14 (checked 2026-12-13).
- [Straight skeleton, Wikipedia](https://www.wikipedia.org/wiki/Straight_skeleton)
- [Cheng, Mencel, Vigneron, A faster algorithm for computing straight skeletons (arXiv 1405.4691)](https://arxiv.org/pdf/1405.4691)
- [Palfrader, Held, Huber, On computing straight skeletons by means of kinetic triangulations, ESA 2012](https://link.springer.com/chapter/10.1007/978-3-642-33090-2_66), [PDF](https://www.sthu.org/research/publications/files/PHH12.pdf)
- [Held, weighted straight skeleton projects (Surfer2)](https://www.cosy.sbg.ac.at/~held/projects/wsk/wsk.html)
- [Cheng and Vigneron 2007, Motorcycle graphs and straight skeletons](https://www.sthu.org/misc/SKRW14/papers/Cheng_2007_MotorcycleGraphsStraightSkeleton.pdf)
- [On implementing straight skeletons: challenges and experiences](https://core.ac.uk/download/326319667.pdf)
