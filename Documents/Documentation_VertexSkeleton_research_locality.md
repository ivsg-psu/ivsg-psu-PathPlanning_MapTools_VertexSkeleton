# Research: can the part of a skeleton that a local edit changes be predicted beforehand?

Card W048 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** The short answer and the figure. Section 4 is a proposed fast-update scheme, which links to card #5's gluing rule. Q151 is at the end.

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
- **Larger edits** (removing a whole limb) can push changes further out. No change beyond ring 2 was seen in these 24, but a bigger edit could cascade further. That is not tested here.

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

## Open questions
**(Claude to user)**

**Q151.** Next step for locality? (A) *Recommended:* prototype the update of section 4 in a scratch study: recompute only inside the ring-2 region, glue, and compare with the full skeleton, including larger edits; (B) first add `wallIndex` (faces) to the library's own skeleton output, so faces need not come from the weighted skeleton; (C) leave it here.

## Change log
- 2026-12-16 05:56: first version (Claude, card W048, unattended run).
