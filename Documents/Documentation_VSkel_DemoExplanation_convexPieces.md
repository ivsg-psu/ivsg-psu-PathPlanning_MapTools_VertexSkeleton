# Demo explanation: non-convex shapes as convex pieces (menu item "convexPieces")

*A demo explanation: what a person running the demo should notice, step by step, and the choices behind it. The demo is `DemoScripts/script_demo_VSkel_convexPieces.m` (menu item 13). The studies behind it, with their checks and limits, are sections 6 to 8 of `Documentation_VertexSkeleton_research_convexPieces.md`; this file points there instead of repeating them.*

**Status:** BUILT, 2026-12-26, Claude (Sean, 15:37, D085, and Q207 A). Section 2 is written from the demo as it runs.

## Review now
**(Claude to user)**
- The look of the demo: under "Tests for the user".

## 2. What to notice, panel by panel

**How to follow along:** eleven panels, with the buttons of the other menu demos along the bottom. To open at a panel: run `script_demo_VSkel` once, then for example `demoStartPanel = 5; script_demo_VSkel_convexPieces`. It first times five maps, both ways (about 10 s), then plays in about 100 s.

**Colours:** the outline dark; inward corners, their first moves and the cuts red; each convex piece in a pale colour of its own; skeletons blue; the library's own skeleton, to compare with, wide and light gray. Where the pieces' own skeletons are shown (panels 2 to 5), they are blue where they are the original's and orange where they are not.

- **Panel 1, one inward corner (3 steps).** An L is not convex because of one corner. As the walls move in, that corner moves along the red arrow. Carried straight on, the arrow cuts the L into two convex pieces.

![Panel 1, step 3: an L cut into two pale pieces by a red line from its inward corner.](../Images/VSkel_demo_convexPieces_panel1_step3.png)

- **Panel 2, the skeleton predicts the cut.** The skeleton starts along the same line at the inward corner. But only its first step is needed, the direction in which the corner moves: `fcn_VSkel_findFirstStep`, about a millisecond, with no search for events.

![Panel 2: the L with its skeleton in blue; from the inward corner it runs along the red cut, then turns off.](../Images/VSkel_demo_convexPieces_panel2_step1.png)

  Step 2 shows the skeleton each piece has as a shape by itself. Near the corners of the L it is the original's (blue). Near the cut it is not (orange): by itself a piece cannot know that the cut is no wall, so the cut moves in like one.

![Panel 2, step 2: the L's two pieces, each with its own skeleton; blue at the far ends, orange round the cut, the original in gray.](../Images/VSkel_demo_convexPieces_panel2_step2.png)

- **Panel 3, four inward corners (4 steps).** Each cut runs to a wall, or to where another corner's cut got there first. Where two cuts meet and leave a straight or wider angle, one more line keeps the pieces convex (here, the long ones across both rooms).

![Panel 3, step 3: two rooms and a hallway as five pale pieces.](../Images/VSkel_demo_convexPieces_panel3_step3.png)

  Step 4: the pieces' own skeletons. The two rooms are each cut in half, so the paths near their middles are lost.

![Panel 3, step 4: the five pieces with their own skeletons, blue at the outer corners and in the hallway, orange elsewhere.](../Images/VSkel_demo_convexPieces_panel3_step4.png)

- **Panel 4, many right answers (2 steps).** The same shape in the four styles of `fcn_VSkel_decomposeToConvex`. All give convex pieces that fill the shape; they differ in where they cut, and in how many pieces.

![Panel 4: one shape cut in four ways, into 4, 4, 4 and 3 pieces.](../Images/VSkel_demo_convexPieces_panel4_step1.png)

  Step 2 asks which of them matches the original the most. Here `'walls'` does (66% of the original's length), then `'pairs'` (57%), `'bisectors'` (51%) and `'paths'` (50%). But the most is not the most useful: with `'walls'`, some paths that lie between two real walls, and so look right, are wrong. Panel 7 needs a cut where that does not happen.

![Panel 4, step 2: the four ways of cutting, each piece with its own skeleton, and under each title how much of the original is found.](../Images/VSkel_demo_convexPieces_panel4_step2.png)

- **Panel 5, a horse (3 steps).** The default style, then `'pairs'`, which cuts from inward corner to inward corner where one cut can serve both. Step 3: with their own skeletons, 19 pieces hold only about a quarter of the original.

![Panel 5, step 2: the horse as 19 pieces that look like legs, body, neck and head.](../Images/VSkel_demo_convexPieces_panel5_step2.png)

- **Panel 6, a long map.** The pieces are its rooms and hallways.

![Panel 6: a long map in a strip, and part of it enlarged, each room and hallway a piece.](../Images/VSkel_demo_convexPieces_panel6_step1.png)

- **Panel 7, which paths may be kept.** Cut along the corners' paths (`'paths'`), each path of a piece that lies between two of its real walls is a path of the original. This can be told from the piece alone, without knowing the original. Shaded: where a cut, moving in, arrived before any wall; there the skeleton must be found again. The next two panels show two ways.

![Panel 7: one shape and the horse, with the paths to keep in blue and the parts round the cuts shaded.](../Images/VSkel_demo_convexPieces_panel7_step1.png)

- **Panel 8, putting the skeletons together: simple shapes.** Each piece is solved alone. Its cut edges are no walls, so they do not move. On these two shapes the result is the library's skeleton.

![Panel 8: the L and the two rooms, with the pieces' skeleton in blue on the library's in wide gray.](../Images/VSkel_demo_convexPieces_panel8_step1.png)

- **Panel 9, putting them together: the horse.** With only its own walls a piece can be wrong (left: blue leaves the gray), because a wall outside it sweeps across the cut before its own walls get there. Counting every wall that can reach in (right) gives the library's skeleton everywhere.

![Panel 9: the horse twice; on the left the blue paths stray from the gray ones in the body and neck, on the right they lie on them.](../Images/VSkel_demo_convexPieces_panel9_step1.png)

- **Panel 10, does it save time?** Yes, on long maps, and the more the longer: about 9 to 10 times at 638 corners in the runs so far, cutting included. The reason is on the right: only about 10 walls can reach into a piece, however long the map.

![Panel 10: the time of both ways against the corners of the map, and bars of the walls counted per piece, all about 10.](../Images/VSkel_demo_convexPieces_panel10_step1.png)

- **Panel 11, a visual summary.** Four claims, each with its picture.

![Panel 11: the L cut in two, one shape's pieces with their own skeletons, the horse's skeleton from its pieces, and the times.](../Images/VSkel_demo_convexPieces_panel11_step1.png)

- **After the demo,** when its figure is closed, the Command Window shows where the demo script is and the calls behind it, ready to copy.

**What to take away:** the inward corners say where to cut, and need only the skeleton's first step. The pieces give the skeleton of the whole shape if each one also counts the walls that can reach into it, and on long shapes that is much faster.

## 3. Design choices
1. **Why show a way of gluing that fails?** Sean, Q207 A: simple shapes first, then where it fails and why, then the fix. The obvious way, each piece's own skeleton with its cuts moving like walls (`GlueStyle='separate'`), is wrong near every cut, even on the L. It was left out at first; Sean asked for it (T021), since what it does get right may show how to combine the pieces' skeletons: panels 2 to 5 and 7.
2. **What is compared in panel 10.** `fcn_VSkel_polytopeFindVertexSkeleton` gives the skeleton depth by depth, ready for the shape at any cut; `fcn_VSkel_skeletonOfPieces` gives a list of paths. The paths are the same, but the two outputs are not, and turning the list into the depths would take some of the time saved. That is not built.
3. **What the time saving depends on.** On a long map few walls reach each piece. On a compact shape with many corners, such as a star, many more do, and finding the skeleton all at once is then faster; the demo does not show this (section 9 of `Documentation_VertexSkeleton_research_convexPieces.md`).

## Plan
1. ~~The demo, menu item 13, and this file.~~ 2026-12-26.
2. ~~Sean looks at it: T021.~~ 2026-12-26, 6:53 PM: not passed; the pieces' own skeletons asked for.
3. Sean looks at it again: T021b (below).

## Tests for the user
- **T021b, the look of menu demo 13.** Run `script_demo_VSkel`, choose demo 13, and let it play once. Judge: do blue and orange show how much of the original each piece's own skeleton holds (panels 2 to 5)? Does panel 4, step 2, let you compare the four cuts? Is it clear in panel 7 which paths can be kept, and why the shaded parts cannot? Is panel 9 clear about why a piece needs walls from outside it? Code has checked that every panel draws, and that the pieces' skeletons are the library's wherever the panels say so.

## Open questions
(none open)

## Change log
- 2026-12-26, 7:06 PM, Claude: after T021 (not passed): each piece's own skeleton, and how much of the original it holds, in panels 2 to 5; new panel 7, which paths may be kept; the old panels 7 to 10 are now 8 to 11.
- 2026-12-26, 4:30 PM, Claude: built after Sean's description of 15:37 and Q207 A.
