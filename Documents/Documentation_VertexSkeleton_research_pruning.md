# Research: pruned skeletons, expanded back, as simpler shapes for distant objects

Card W046 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** The short answer and the tradeoff figure (section 4) carry the result. Section 3 reports a fault found on the way: B034, the cut is not the clearance after parallel walls meet (fixed since). One question is at the end, Q146.

**Sean's idea (2026-12-16 05:19):** compare a complex shape with the same shape rebuilt from a pruned skeleton, expanded to the same distances as the original. Sean's expectations:
- the more the skeleton is pruned, the more abstract and simple the shape;
- strange artifacts appear where edges collide in non-convex shapes.

The use: in another project, distant objects carry all their facets, though a viewer cannot see them; pruned skeletons could give lower-order shapes automatically. Test with complex cutouts, not symmetric signs, by pixel differences as the cutout moves away from a camera.

**Short answer:**
1. **The rebuild works.**
   - Expanding the full skeleton back gives the original shape to within 0.03% of its area, with nothing outside it.
   - Each pruning step gives a simpler shape that always lies inside the original, never outside it.
2. **Pruning by levels is too coarse a ladder.** Level 1 only rounds every corner; level 2 already removes arms, legs and branches, losing 14–77% of the area; level 3 leaves nothing. Pruning by **significance** (section 4) gives a smooth ladder instead.
3. **As a way to draw fewer corners at a given pixel accuracy, it does not beat plain outline simplification** (Douglas–Peucker, MATLAB's `reducepoly`). At the same corner count, the simplified outline stays within 1 pixel from as near or nearer on 5 of the 6 shapes. The skeleton's shapes always lose area inward, while the simplified outline errs both ways and so stays closer.
4. **Where the skeleton ladder is different, possibly better:**
   - its simpler shapes drop whole parts (an arm, a branch) rather than flattening every bump;
   - they always stay inside the object, a safe inner bound for collision checks.
5. **Sean's "strange artifacts" do appear,** as round bulges outside the object, when the skeleton's own cut is used as the expansion distance. They come from a library rule, not from collisions (section 3, B034). With the true distance they vanish.

## 1. Method
1. **Skeleton as a graph:** `fcn_VSkel_pruneVertexSkeleton` turns each shape's skeleton into nodes and straight pieces, each piece with the cut at both ends. The straight pieces are joined into **arcs**: chains between the points where the graph branches or ends. The pedestrian's 844 straight pieces make 75 arcs; its outline has 39 corners.
2. **Expanding back:** along each kept piece, a circle is swept whose radius is the clearance at each point: the convex hull of the two end circles (64-sided). The union of all of them is the rebuilt shape. The radius is the cut, but never more than the point's true distance to the outline (section 3).
3. **Two ways to prune:**
   - **by level** (the library's `Levels`): all dead-end branches removed at once, again and again;
   - **by significance**: a dead-end arc is removed when its length minus the rise of its radius is below a threshold τ, repeated until none is left. This is the "extended distance" idea from medial-axis pruning. A corner's short branch has little significance; a leg's long branch has much.
4. **The competitor:** the outline itself simplified by Douglas–Peucker (`reducepoly`) with tolerance τ/2. The skeleton shapes are drawn with the same tolerance, so both are compared at the corners a renderer would need.
5. **Pixels:**
   - **Camera:** a pinhole camera with a focal length of 800 pixels (about 44° across 640 pixels) looks at the flat cutout, with its centre on the camera axis. Distances run from 5 to 300 m; the cutout faces the camera, or in part 1 is also turned 50°.
   - **Rendering:** each shape is rendered with 4 × 4 subpixels per pixel, so partly covered pixels count partly.
   - **The count:** the summed difference in coverage is the number of pixels that differ.
   - **The 1-pixel distance:** the nearest distance from which the difference stays at 1 pixel or less is the distance to switch to the simpler shape.
6. **Shapes:** the 5 drawn outlines (pedestrian 1.75 m tall, horse, tree, cyclist, dog; Q140 A) and the traced single bush (`fcn_VSkel_loadTestShape('single bush')`).

## 2. Part 1: pruning by level

![Levels 0 to 3](../Images/VSkel_research_prune_gallery.png)

| Shape | Level 0: area / 1 px from | Level 1: area missing / 1 px from | Level 2: area missing / 1 px from | Level 3 |
|---|---|---|---|---|
| pedestrian | 1.000 / 55 m | 0.7% / 84 m | 21% / 260 m | nothing left |
| horse | 1.000 / 42 m | 0.8% / 148 m | 38% / never (300 m) | nothing left |
| tree | 1.000 / 84 m | 1.5% / 300 m | 63% / never | nothing left |
| cyclist | 1.000 / 21 m | 1.5% / 97 m | 77% / never | nothing left |
| dog | 1.000 / 24 m | 1.0% / 64 m | 37% / 300 m | nothing left |
| single bush | 1.000 / 55 m | 1.6% / 226 m | 14% / never | 32% missing |

- **Level 0 at 20–80 m:** level 0 is not "1 pixel from 5 m", because the 64-sided circles leave 0.03% of the area out, at the corners.
- **Turned shapes:** turning the cutout 50° changed the 1-pixel distances by up to a third in either direction (`pruneW046.txt`), with no clear trend.

![Pixels that differ against distance, pedestrian](../Images/VSkel_research_prune_pixels.png)

How fast the pixel difference falls with distance depends on the kind of difference:
- a missing area (level 2: the arms and head) falls about as 1/distance²;
- thin differences along the outline (level 1: the rounded corners) fall more slowly, nearer 1/distance.

Each level's curve crosses 1 pixel at the distance given in the table. The legend counts straight pieces of the skeleton graph, not arcs.

![Pedestrian as the camera sees it](../Images/VSkel_research_prune_views.png)

The pedestrian at level 2 (bottom) against the full outline (top), at 10, 40 and 120 m. At 120 m the person is 12 pixels tall, and the missing arms and head still change the picture.

## 3. Found on the way: the cut is not the clearance after parallel walls meet (B034)
- **What was seen:** expanding the full skeleton by its own cuts gave round bulges outside the object, 2–15% extra area (dog 15%, horse 7%, pedestrian 2%), at the legs and the neck.
- **The cause** (`scratch\claudeRun_clearanceW046.m`, log `clearanceW046.txt`): where two walls are exactly parallel, the library leaves a line segment that keeps shrinking from its ends, and the cut keeps growing meanwhile.
  - A 4 × 1 rectangle ends at cut 2.0, but its centre is only 0.5 from the walls.
  - In the dog, a node at cut 0.19 m lies 0.04 m from the outline (43 nodes are off by more than 1 mm).
  - The tree, with no parallel walls, has no such node.
- **Why it matters beyond this study:**
  - The header of `fcn_VSkel_pruneVertexSkeleton` says the cuts at an edge's ends "are also the clearances: how far each end is from the nearest wall". For line-segment stretches this is not true.
  - The walkway use (the clearance around pillars) reads these numbers as clearances.
- **What this study did:** used min(cut, true distance) as the radius. With it, the full skeleton rebuilds every shape exactly (area ratio 1.000, 0.00% outside).
- **Fixed in the library since** (2026-12-26, Q145 A): `fcn_VSkel_pruneVertexSkeleton` gives the true clearance as its fourth output, `clearances`. It is the distance to the walls alone: min(cut, distance), as used in this study, was too small near inward corners (B041).

## 4. Part 2: pruning by significance, against simplifying the outline

![The significance ladder](../Images/VSkel_research_prune_ladder.png)

τ is a share of the shape's size (its largest extent). As τ grows, small corners round first, then fingers and twigs, then limbs: the gradual ladder that levels did not give. At τ = 16% only the body's core is left.

![Corners against distance](../Images/VSkel_research_prune_tradeoff.png)

Each point is one rung of a ladder. Lower and further left is better: fewer corners, indistinguishable from nearer. On the pedestrian, horse, cyclist and dog, the dashed curve (simplified outline) lies left of or on the solid one (skeleton) for the same corner count. On the tree they tie. On the bush, the skeleton needs fewer corners only once 3% or more of its area is lost.

Pedestrian, for example (`pruneLadderW046.txt`):

| τ | Skeleton shape: corners / area missing / 1 px from | Simplified outline: corners / area missing / 1 px from |
|---|---|---|
| 0.5% | 42 / 0.6% / 55 m | 37 / 0.0% / 16 m |
| 2% | 34 / 5.1% / 129 m | 31 / 1.0% / 112 m |
| 4% | 23 / 13% / 196 m | 25 / 5.9% / 171 m |
| 8% | 14 / 20% / 300 m | 16 / 12% / 226 m |

**Why the skeleton does not win here:** rounding a corner by a circle needs more corners to draw than the sharp corner it replaces. So the first rungs add corners: 39 becomes 42 for the pedestrian, 56 becomes 59 for the bush. Later rungs remove whole parts, which loses more area than the outline simplification's small cuts and fills. For a pixel-faithful drawing at a given distance, simplifying the outline is the better tool.

## 5. What the skeleton ladder offers instead
1. **Parts, not pixels.** A rung names which arcs (parts of the object) are kept, so simplification by meaning is possible: keep the legs, drop the fingers. It also gives a part hierarchy for free: the order in which arcs are pruned.
2. **A safe inner shape.** Every rung lies inside the object: area outside is 0.00% before the drawing tolerance is applied. For collision checks, an inner bound from the skeleton plus an outer bound from the skeleton of the outside (not tried) could bracket the object with few corners.
3. **A compact description.** A rung is a set of arcs, each a few straight pieces with radii. The pedestrian at τ = 4% is 28 arcs.

## 6. How this was checked
- Expanding the full skeleton back gives the original: area ratio 1.000, 0.02–0.04% missing (the 64-sided circles), 0.00% outside, on all 6 shapes.
- Douglas–Peucker at τ = 0 gives back the outline exactly (0.00% both ways), so the pixel counter reads 0 where it should.
- Scripts (not committed; in Claude's work folder `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\`):
  - `claudeRun_pruneW046.m` (levels, views), `claudeRun_pruneLadderW046.m` (significance and Douglas–Peucker), `claudeRun_clearanceW046.m` (B034);
  - outlines in `fcn_claudeDrawnShapes.m`; logs `pruneW046.txt`, `pruneLadderW046.txt`, `clearanceW046.txt`.

## 7. Open questions
**(Claude to user)**
- **Q146:** should a significance-pruning option (τ) go into `fcn_VSkel_pruneVertexSkeleton`, given that it is not better than `reducepoly` for drawing but gives parts and a safe inner shape? (A) yes, as an option with the "extended distance" rule; (B) not now, keep it in the study; (C) only after card #4 (fields design) decides what fields need.

## Change log
- 2026-12-16 05:45: first version (Claude, card W046, unattended run).
- 2026-12-26 22:00, Claude (card #1, W067): Q145 moved here, answered and built. As asked:
  - **Q145 (B034):** how should the clearance of line-segment stretches be fixed? (A) `fcn_VSkel_pruneVertexSkeleton` reports the true clearance, min(cut, distance to the outline), as a new output, and its header is corrected; the cut stays as it is. (B) Only the header is corrected. (C) The skeleton itself stops the cut growing once two parallel walls meet: a larger change, which affects every caller. **Answer: A** (2026-12-17, D070); built 2026-12-26 (W052), then corrected to the distance alone (B041).
