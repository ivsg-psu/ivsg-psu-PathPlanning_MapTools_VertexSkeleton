# Research: can the part of a skeleton that a local edit changes be predicted beforehand?

Card W048 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** Section 7.1, the verdict on the prototype of 2026-12-26 (card #4): the update **holds with limits**. It was exact on all 648 edits, but it pays only on outlines of roughly 200 corners or more, and the prototype does not handle exact right angles. Sean decided on 2026-12-26 to build it after card #2 (Q200, in the change log). Sections 1 to 5 are the earlier study, whose edits were small.

**Sean's observation (2026-12-16 05:19):** small changes to a big outline change only the nearby part of the skeleton, plus some extent that seems to depend on neighbours. The question: can the neighbours be predicted a priori? Then a skeleton whose outline changed in one small place could be updated quickly. For example, a tree with one branch pruned should not need its whole skeleton found again.

**Short answer: yes, from the skeleton before the edit.** Every wall of the outline sweeps a **face** as it moves inward. Two faces that share a boundary are neighbours.
- **The prediction:** take the faces of the edited walls (ring 0), add their neighbours (ring 1), then the neighbours' neighbours (ring 2). In 24 edits on 6 complex shapes, every changed part of the skeleton lay within ring 2, and 99.6% of it within ring 1. The rest of the skeleton was unchanged to 1e-6 of the shape's size.
- **The only changed points outside every ring** were the moved corner's own new ground, outside the old outline: points of the new skeleton near a corner pushed outward. They lie next to the edit and are trivially predicted.
- **Changed share:** the changed part was 3–24% of the skeleton's length (median about 9%).
- **Ring 1 is usually small in area** (6–36% of the shape), **but not always**: long walls have long faces, so on the tree a nudge near the trunk gives a ring 1 of 57% of the area. Locality here is by faces (topology), not by distance.

## 1. Method
- **Faces:** each wall's face comes from the weighted skeleton with all weights 1, whose faces carry `wallIndex`. With weights 1 it gives the same skeleton as the library (`fcn_VSkel_polytopeFindWeightedSkeleton`, TEST case 20001). Each face is the union of the strips its wall sweeps between events.
- **Neighbours:** faces that share a boundary longer than 1e-6 of the shape's size.
- **Edits:**
  - **nudges:** a random corner moved by 1% of the shape's size in a random direction, 4 per shape;
  - **removals:** the tree's twig, the pedestrian's front arm, the horse's tail, the dog's tail (the corners deleted).
- **Shapes:** the 5 drawn outlines (Q140 A) and the traced single bush; 24 edits in all (the tree had no removal planned beyond its twig, the cyclist and bush none).
- **Changed skeleton:** points sampled every 1/400 of the size along the skeleton graph before and after the edit (`fcn_VSkel_pruneVertexSkeleton`). A point is changed if it is further than 1e-6 of the size from the other skeleton.
- **For each changed point:** the smallest ring that holds it.

## 2. Results

![Rings and changes](../Images/VSkel_research_locality.png)

| Edit | Changed (share of skeleton) | In ring 0 | In ring 1 | In ring 2 | Ring 1 area (share of shape) |
|---|---|---|---|---|---|
| tree, twig removed | 10% | 53% | **100%** | 100% | 20% |
| pedestrian, front arm removed | 12% | 59% | 99.7% | **100%** | 23% |
| horse, tail removed | 7% | 55% | 98.1% | **100%** | 11% |
| dog, tail removed | 5.5% | 65% | **100%** | 100% | 9% |
| tree, corner 3 nudged | 23% | 80% | **100%** | 100% | 57% |
| cyclist, corner 12 nudged | 7.7% | 64% | 97.8% | **100%** | 6% |
| bush, corner 10 nudged | 6.5% | 72% | **100%** | 100% | 16% |
| all 24, by points | | 75.4% | 99.6% | 99.8% (100% inside the old outline) | |

All 24 edits are in `localityW048.txt`.
- **Ring 1 is enough** in 11 edits outright. In 9 more, the only points outside ring 1 are on the moved corner's new ground (outside the old outline).
- **Ring 2 was needed** in 4 edits (the arm, the horse's tail, two cyclist corners), for 0.3–2.2% of the changed points.

## 3. Why the rings work
- **Inside ring 0:** the faces of the edited walls change because their walls changed.
- **Ring 1:** a neighbour's face changes only where it borders an edited face: the arc between them moves.
- **Ring 2 and beyond:** a face further out changes only if a neighbour's face changes enough to alter an event the far face takes part in. For small edits that is rare, which is what the 4 ring-2 cases show.
- **Larger edits** (removing a whole limb) can push changes further out. No change beyond ring 2 was seen in these 24, but a bigger edit could cascade further. Section 7 tests that: 19 of 648 edits went further, up to ring 6.

## 4. A fast update this suggests (not built)
1. **Before the edit:** keep the skeleton with its faces (wallIndex) and the faces' neighbour list.
2. **After the edit:** mark the edited walls, and take the region R of their ring-2 faces.
3. **Outside R:** keep the old skeleton as it is.
4. **Inside R:** find the skeleton again, treating R's boundary, which lies along skeleton arcs, as "not a wall": the fronts cross it without stopping.

Step 4 is the same condition under which card #5 found gluing exact (a region whose boundary no face crosses). A region bounded by skeleton arcs is that kind of region. Neither the library nor this study has code for step 4 yet.

The gain grows with the shape's size: R held 10–60% of the area here, but for a large map with a small edit it would be a small share.

## 5. How this was checked
- **Faces:** the faces of each shape, from the weighted skeleton with weights 1, tile the shape. Their areas are not summed in the script, but the figure shows the tiling.
- **Points outside every ring:** each was tested against the old outline. All such points (1–6 per edit) are outside it.
- **Scripts** (not committed; in `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\`): `claudeRun_localityW048.m`, outlines in `fcn_claudeDrawnShapes.m`, log `localityW048.txt`.
- **Not tested:**
  - edits larger than 1% nudges and single-part removals;
  - shapes with holes (the weighted skeleton refuses holes, `VSkel:weightedHoles`);
  - the update scheme of section 4 itself.

## 6. The prototype: question and method (card #4, W056; written 2026-12-26 before any run)

**Question.** After an edit to a shape, can the new skeleton be made from the old one plus a small recomputation, and be exactly the skeleton a full recompute gives? How does that change as the edit grows?

**Weakest point of section 4's plan.** The region is fixed before the edit's effects are known. If a change needs to spread further than the region, the update is wrong, and nothing in the plan notices.

### 6.1 The prototype
The library recomputes every piece at every event and does not say which wall a front came from, so it cannot be told to work on a region. The study has its own small event simulator (`Studies/fcn_VSkel_studyLocalUpdate.m`). Every wall is a line with an ID, every moving corner is a pair of walls, and an event is either a wall vanishing or an inward corner hitting a wall. It runs three ways:

1. **Full:** no old skeleton; everything is computed. It is itself checked against the library.
2. **Fixed region (section 4's plan), rings 0 to 3:** only the walls within k rings of the edit may be recomputed; everything else is kept from the old skeleton.
3. **Growing region:** starts with only the edited corners. The old events are followed in order. An old event whose corners are all unchanged is kept, with no geometry. One that no longer applies marks the corners it leaves behind as changed, and new events are computed for those. A changed corner that comes back onto an old corner's path (same two walls, both alive) is unchanged again.

### 6.2 Edits and shapes
- **Edits:** a corner moved, a wall moved parallel to itself, a notch added (inward or outward), a notch removed (the same pair the other way round), and a hole moved. Sizes: 1, 3, 10 and 30% of the shape's size. An edit that makes the outline cross itself, or a hole touch anything, is drawn again or skipped.
- **Shapes:** the five drawn outlines and the traced bush; random stars, bushes, convex, right-angled and holed shapes; the warehouse with perimeter pillars.
- **All corners are first moved by a small random amount** (0.1% of the size). The prototype has no rule for two parallel walls meeting along their whole length, or for several events at one point. So exactly right-angled shapes are not covered.

### 6.3 Comparison
- **Against the library's full recompute of the edited shape:** the event times, and the positions of all corners at one third and two thirds of every stage, both ways round and with equal counts. Tolerance 1e-6 of the shape's size.
- **Against the prototype's own full run:** the list of paths (two walls, start, end), tolerance 1e-9 of the size.
- **Work:** counted as events computed and as corner-against-wall tests, beside the time, since other MATLAB runs share the computer.

### 6.4 Controls that must fail
1. **Edit ignored:** the old skeleton compared with the new shape's. Must be "different" every time.
2. **One corner of a right answer moved by 1e-5 of the size.** Must be "different" every time.
3. **Ring 0 only:** must be wrong often, since section 2 found a quarter of the changes outside ring 0.

### 6.5 What would show the idea is wrong
- **The growing region fails** if any update differs from the full recompute where the prototype's own full run agrees with the library.
- **The fixed region fails** if ring 2 gives a wrong answer that no check notices. It holds with limits if it is wrong but always noticed.
- **Not worth building** if the update needs more than half the work of a full recompute for edits of 3% of the size or less.

## 7. The prototype: results (2026-12-26)

### 7.1 Verdict: holds with limits
- **A growing region holds.** All 648 updates gave exactly the prototype's own full skeleton. All 537 that were also checked against the library matched it, with corners at most 2.2e-12 of the shape's size apart.
- **A fixed ring-2 region (section 4's plan) holds only with an alarm.** It was enough for 629 of 648 edits (97.1%). In the other 19 the change went further, and 11 of those answers were wrong. The alarm of section 7.4 noticed all 19.
- **Limit 1, shapes with exact right angles:** the prototype stops on 39 of the 49 exact named test shapes, because it has no rule for parallel walls that meet. The library handles these. Every result here is for shapes whose corners were first moved a little at random.
- **Limit 2, small shapes gain nothing.** The update was slower than a full recompute up to 96 corners, and faster at 192 and 384.

![Four edits and the paths they changed](../Images/VSkel_research_localUpdate_examples.png)

*Grey paths were kept, orange ones changed. The dotted blue outline is the shape before the edit.*

### 7.2 How much changed, and how much work the update did
"Work" is the corner-against-wall tests and wall-vanishing times computed, as a share of what a full recompute computes. The table gives medians.

| Edits | Number | Skeleton changed | Work | Events computed |
|---|---|---|---|---|
| All | 648 | 13% | 33% | 23% |
| Corner moved | 164 | 22% | 45% | 32% |
| Wall moved | 152 | 15% | 34% | 25% |
| Notch added | 148 | 6% | 36% | 23% |
| Notch removed | 150 | 6% | 12% | 2% |
| Hole moved | 34 | 48% | 75% | 68% |
| Size 1% | 173 | 10% | 31% | 20% |
| Size 3% | 173 | 10% | 31% | 20% |
| Size 10% | 163 | 13% | 33% | 21% |
| Size 30% | 139 | 21% | 40% | 30% |
| Bushes (48 walls) | 69 | 4% | 15% | 7% |
| Drawn outlines and traced bush (26-56 walls) | 83 | 6% | 16% | 8% |
| Convex shapes (4-7 walls) | 96 | 38% | 73% | 67% |

- **The number of walls matters more than the size of the edit.** Going from 1% to 30% edits raised the median work from 31% to 40%. Going from bushes to convex shapes raised it from 15% to 73%.
- **Large outlines gain most.** With one corner moved a fixed distance, the update did 49% of the work at 24 corners, 11% at 96 and 2.3% at 384 (medians of 10).
- **The change reached 6 rings at most** (median 1, and 2 or fewer in 90% of edits). Section 2's "never beyond ring 2" does not hold for larger edits: 19 of the 648 went further.
- **Errors do not build up.** On six shapes, 20 edits in a row were each updated from the last update. All 120 matched a full run, and the six final skeletons matched the library.

![Work of the update](../Images/VSkel_research_localUpdate_work.png)

### 7.3 Where recomputing everything is the better choice
- **Few walls.** The update took a median 1.7 times as long as the prototype's own full run over the 648 edits. In the growing-outline test it took 1.5 times as long at 96 corners, 0.61 at 192 and 0.19 at 384. These times are rough, since other MATLAB runs shared the computer.
- **A large part changed.** When more than 40% of the skeleton changed, the median work was 78% or more. The update never did more work than a full recompute.
- **A hole moved in a shape with few walls**, for the same reason.

### 7.4 How a wrong update can be detected
- **The alarm at the region's edge:** a corner that has a wall outside the region changes. It went off in every edit where the change really went further (552, 100, 19 and 10 edits for rings 0 to 3) and in no others. No wrong answer passed without it.
- **"No two paths cross"** needs no knowledge of the region. It caught all 11 wrong ring-2 answers, but missed 32 of the 222 wrong ring-0 ones. It gave no false alarm on 648 right answers.
- **"The cut is never more than the distance to the outline"** is a weak check: it caught none of the wrong ring-2 answers.
- **Growing the region makes detection unnecessary**, and costs little more: 33% median work, against 29% for ring 2.

| Fixed region | Enough | Alarm | Wrong | Wrong with no alarm |
|---|---|---|---|---|
| Ring 0 | 96 (14.8%) | 552 | 222 | 0 |
| Ring 1 | 548 (84.6%) | 100 | 32 | 0 |
| Ring 2 | 629 (97.1%) | 19 | 11 | 0 |
| Ring 3 | 638 (98.5%) | 10 | 2 | 0 |

An alarm does not always mean a wrong answer: the prototype lets a change out past the edge through neighbouring walls, and misses only new hits on walls outside.

### 7.5 Controls, and the tests of section 6.5
- **Edit ignored:** called different in 648 of 648. **Corner moved by 1e-5:** called different in 537 of 537. **Ring 0 only:** wrong in 222 of 648. All three failed as they should.
- **Growing region:** no update differed from the full recompute, so the idea survives.
- **Fixed region:** ring 2 was wrong 11 times and noticed every time, so it holds with limits.
- **Work for edits of 3% or less:** the median was 31%, under the 50% limit. But 89 of those 346 edits needed more than half, so the saving depends on the shape.

### 7.6 What differed from the plan
- **Library checks were thinned.** On shapes with more than 30 walls, only every fourth edit was compared with the library, because the library is slow there. That gives 537 of 648. The other 111 were compared with the prototype's own full run only.
- **The first full run was thrown out.** The simulator wrongly marked the ends of a hit wall as gone. Its updates were still right, but the work and the alarms were counted too high. All numbers here are from the run after the fix, 4:52 to 4:54 AM.
- **44 planned edits were skipped**, because no valid edit of that size and kind was found.

### 7.7 Not verified
- Exactly right-angled shapes, and several unrelated events at one point (section 7.1, limit 1).
- Outlines over 56 corners against the library. The 96 to 384 corner runs were compared only with the prototype's own full run.
- Adding or removing a whole hole, joining or splitting pieces, and weighted skeletons.
- The cost of keeping the old events in order. The prototype walks through all of them, and this is in its time but not in its work count.
- Whether the saving would be the same inside the library, whose core may change with card #2.

### 7.8 What this suggests
- **Do not build it into the library yet.** The update needs each corner's two walls and a list of events. The library keeps neither, and card #2's event queue would bring both. The update is a small addition after that, and a separate large job before it.
- **Then build the growing region, not fixed rings.** It is exact without an alarm, for about the same work.
- **For card #2:** on these shapes the prototype's full run took about 1/14 of the library's time (median). It lacks the rules for parallel walls, so this is a hint of what an event queue could gain, not a measurement of it.

**To rerun** (about 2 minutes): `run('<repo>/Studies/script_study_VSkel_localUpdate.m')`. It writes `localUpdate.txt` and `.mat` to `VSkel_Studies` in the temporary folder. The simulator is `Studies/fcn_VSkel_studyLocalUpdate.m`.

## 8. Predicting the extent, without any skeleton (2026-12-26, W061, D085)

**Sean's question (15:37):** can the extent of a change be predicted, "given the type and location of a geometric change in the polytope"?

**Yes, with an outer limit that no change crossed.** A point is swept by the wall that gets there first. An edit changes the strips of the walls it touches, and of the few whose strips end on the path of an inward corner it touches. If a wall with an unchanged strip gets to a point before every changed strip, old or new, nothing changes there. The strips need only the first step of the skeleton (`fcn_VSkel_findInwardPaths`), so the region is known without finding either skeleton: `fcn_VSkel_predictChange`.

This replaces the ring rule of sections 1 to 4, which needed the old skeleton's faces and was not always enough (2.9% of 648 edits went past ring 2).

**What it says about kind and place:** a change reaches along the whole length of the edited walls, and away from them only as far as the space is wide. So it stays in one room or hallway of a long map, and goes far round a pillar in an open hall.

**Checked:** 90 random corner moves on six kinds of shape (test script): every point of either skeleton where no change was predicted lies on the other skeleton too, to 1e-7 of the size. And 40 more on a map in menu demo 12: none outside; in the middle case 4% of the skeleton changed and 7% was predicted. **Not checked:** other kinds of edit, beyond the four pictures of the demo, and walls with weights. The argument rests on rule R6 (convex-pieces file, section 6), which is checked, not proved.

## Open questions
None.

## Change log
- 2026-12-26 16:30: section 8 added (Claude, W061, D085).
- Q200, closed 2026-12-26 05:26, Sean: A ("After card #2"). The question was: "Should the local update be built into the library? (A) yes, but only after card #2's event queue is in, as a growing region; (B) not in the library: keep it as a study; (C) build it now as a separate function with its own simulator, starting with the rule for parallel walls."
- 2026-12-26 04:54: sections 6 and 7 added (card #4, W056): the update of section 4 prototyped and tested on 648 edits. Section 2's "nothing beyond ring 2" corrected for larger edits. New question Q200.
- Q151, closed 2026-12-17 (D070), Sean: A. The question was: "Next step for locality? (A) prototype the update of section 4 in a scratch study: recompute only inside the ring-2 region, glue, and compare with the full skeleton, including larger edits; (B) first add `wallIndex` (faces) to the library's own skeleton output, so faces need not come from the weighted skeleton; (C) leave it here."
- 2026-12-16 05:56: first version (Claude, card W048, unattended run).
