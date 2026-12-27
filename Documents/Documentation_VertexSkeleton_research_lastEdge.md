# Research: does the last skeleton edge give an object's major axis?

Card W045 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062).

## Review now
**(Claude to user)** Read the short answer below and the two figures, then the failure modes in section 4. Nothing here needs a decision before other work goes on. The two open questions are at the end.

**Sean's observation (2026-12-16 05:19):** "when complex objects are decomposed into their vertex skeletons, in general, the last surviving edge of the vertex skeleton has an orientation that gives a very good direction vector for the major axis of an axis-aligned bounding box that would fit around the original object ... one that aligns with the object's major and minor axes, not with the global world major and minor axes."

**Short answer:** it holds for elongated objects and fails for nearly round ones.
- When the object's bounding rectangle is at least 1.5 times longer than it is wide, the last edge is within about 9° of the long side (median); from 3 times, within 3.4° (median), and 88% of shapes are within 10°.
- For nearly square or round objects (aspect below 1.2) it fails (median error 58°). But there the major axis itself is ill-defined: the two reference axes used here disagree with each other by 32° (median).
- Two failure modes found are worth knowing (section 4): thin parallel-sided parts (legs) whose line segments outlive the body, and objects made of a few similar lobes.

## 1. What was measured

**The last skeleton edge** had to be defined first. The obvious reading, "the last line segment the skeleton leaves", fails: a skeleton leaves a line segment only where two walls are exactly parallel. Most shapes end at a point (a triangle shrinking to nothing). With that reading, 230 of 281 shapes had no answer. So the study uses:

- **Definition B (used):** take the piece of the shape that survives longest, the one that collapses at the final cut. If that piece is a line segment, use the segment. Otherwise use the longest of its corners' paths into the final point. For a long thin shape, that path is the spine.

**The object's own axes,** two references:
- **Min-area rectangle:** the long side of the smallest rectangle around the object, at any angle (one side always lies on a convex-hull edge, so each hull edge's direction is tried).
- **Principal axis:** the direction of largest spread of the object's area (second moments of the polygon).

The angle between the last edge and each reference axis is reported in degrees, from 0 to 90.

**Shapes (281):**
- 5 outlines drawn for this study (Q140 A): pedestrian, horse, tree, cyclist, dog;
- the same 5 turned through 6 angles each (30);
- the 46 single-loop shapes of `fcn_VSkel_loadTestShape`;
- 100 random convex shapes, stretched;
- 100 random stars, stretched 1–4 times and turned.

## 2. Results

![Angle error against elongation](../Images/VSkel_research_lastEdge_error.png)

| Aspect ratio (long / short) | Shapes | Median error vs rectangle | Median error vs principal axis | Within 10° of rectangle | The two references disagree by (median) |
|---|---|---|---|---|---|
| 1.0–1.2 | 44 | 58.1° | 45.1° | 14% | 32.0° |
| 1.2–1.5 | 42 | 25.5° | 19.0° | 24% | 20.7° |
| 1.5–2.0 | 48 | 8.7° | 13.4° | 54% | 7.1° |
| 2.0–3.0 | 64 | 6.5° | 11.1° | 64% | 4.2° |
| 3.0 and up | 81 | 3.4° | 4.5° | 88% | 2.3° |

By family:
- **Random convex:** median 5.4°, 90th percentile 36°.
- **Random stars:** median 9.1°, 90th percentile 47°.
- **Turning the drawn shapes changed no result:** the answer depends on the shape, not on how it is turned.

![Drawn shapes with the last edge](../Images/VSkel_research_lastEdge_gallery.png)

The drawn shapes (error against the rectangle / against the principal axis):

| Shape | Aspect | Error vs rectangle | Error vs principal axis | Note |
|---|---|---|---|---|
| pedestrian | 2.36 | 16° | 17° | the last piece is the chest; its spine leans with the walking pose |
| horse | 1.51 | 15° | 20° | the last piece is the barrel of the body |
| tree | 1.48 | 26° | 1° | the trunk's axis agrees with the principal axis; the min-area rectangle is turned by the branches |
| cyclist | 1.03 | 63° | 49° | no major axis (aspect 1.03) |
| dog | 1.37 | 89° | 78° | **fails:** the last piece is a leg (section 4) |
| showcase floor plan (test shape) | 1.43 | 0° | 10° | |

## 3. How this was checked
- Each skeleton came from `fcn_VSkel_polytopeFindVertexSkeleton` in fast mode; no shape failed.
- The reference axes were checked against each other. They agree for elongated shapes (2.3° median from aspect 3 up), so a large error there is the skeleton's, not the references'.
- The turned copies of the drawn shapes give identical errors, which checks that nothing depends on the world axes.
- Script (not committed; in Claude's work folder): `C:\Users\snb10\Desktop\Claude\Project_VertexSkeleton\scratch\claudeRun_obbW045.m`, with the outlines in `fcn_claudeDrawnShapes.m` beside it. Output: `obbW045.txt` there.

## 4. Where it fails, and why
1. **Round or square objects.** With no clear major axis, the last edge points anywhere, and so do the references (they disagree by 32° below aspect 1.2). This is not really a failure: any orientation is about as good. A user should test elongation first, for example the principal-axis elongation, and skip the axis when it is near 1.
2. **Thin parts with exactly parallel walls outlive the body.** Where two walls are exactly parallel, the library leaves a line segment that shrinks from its ends at speed 1 (CLAUDE.md, Gotchas). A leg 0.08 m wide and 0.30 m long thus survives until a cut of about 0.15 m, longer than the dog's 0.29 m-tall body (about 0.145 m). The "last piece" is then a leg. The drawn dog's legs are perfect rectangles, which a traced outline would seldom have. Two possible guards, untested:
   - pick the last piece by its area at the time it splits off, not by when it vanishes;
   - ignore line-segment pieces when choosing.
3. **Objects of a few similar lobes** (the cyclist's two wheels and body): the last piece is one lobe, and its spine says nothing about the whole object.

## 5. What this suggests (not built)
- **A cheap orientation estimate:** the skeleton is already computed in many IVSG uses, so the last edge costs nothing extra. It is reliable when the object is elongated, which is when an orientation matters.
- **A better variant to try next:** use the skeleton's longest path through the longest-living piece, from the point where that piece split off to the final point, instead of only its last stretch. It should be steadier on shapes like the pedestrian, whose final spine leans with the pose.
- **Compared with the principal axis,** the last edge is better than or equal to it on many test shapes (the tree, the floor plan, right-angled shapes) and worse on random stars. Neither reference is "the truth" for non-elongated shapes.

## Open questions
**(Claude to user)** Not blocking, and not yet numbered; Claude will give it a Q number if Sean wants to answer it.
- Is the min-area rectangle the bounding box Sean meant, or the box aligned with the principal axes? The two agree for elongated shapes and differ for round ones.

## Change log
- 2026-12-26 22:00, Claude (card #1, W067): the second question, whether the drawn outlines (pedestrian, horse, tree, cyclist, dog) should go into `fcn_VSkel_loadTestShape`, is settled. They did, on 2026-12-17 (Q173, D069), as `'drawn pedestrian'`, `'drawn horse'` and so on.
- 2026-12-16 05:37: first version (Claude, card W045, unattended run).
