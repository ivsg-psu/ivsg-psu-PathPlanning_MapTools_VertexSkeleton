# Design: vertex skeletons of 2D shapes with holes (W010)

*How `fcn_VSkel_polytopeFindVertexSkeleton` and the functions it calls handle a shape with one or more holes. Built 2026-12-13 (W010 parts 1 and 2); see the Change log.*

*Words: a **loop** is one closed boundary (a matrix of vertices, first row repeated at the end). A **piece** is one connected region: one outer loop and the holes inside it. A **wall** is an edge of a loop.*

**Status:** BUILT 2026-12-13 13:39 (W010 parts 1 and 2, by helper agents, checked by Claude): full suite 511 sections pass, 0 fail, 0 warnings. Designed by Claude 10:56; questions answered by Sean 11:00, 11:10, 13:05 (D015, D016, D021). Still to come: GIFs of the hole shapes for Sean (section 8 step 5).

## Review now
- Nothing waiting. Decisions: sections 6 and 7. Plan: section 8.

## 1. What it is for
Today a cell array of loops is shrunk loop by loop: a hole and the wall around it never meet, so the skeleton of a ring is wrong (Gotchas in `CLAUDE.md`). Sean's goal is complete 2D first (D004), and shapes with holes (a room with a pillar, a field with an obstacle) are common in path planning.

Separate outer shapes need nothing new: walls only move inward, so two shapes side by side never touch. Only a hole and the walls around it (or two holes) can meet.

## 2. The events, old and new
Each event is a cut distance where the shape changes. Shown with the 10 x 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y, which `script_test_fcn_VSkel_polytopeFindEnclosedSpheres.m` case 2001 already uses.

1. **Edge collapse** (as now): an edge shrinks to nothing; its two vertices merge. The number of branches changes.
2. **Split** (as now, B009): a vertex lands on a wall of its own loop; the loop is cut in two, and so is the piece.
3. **Join** (new): a vertex of one loop lands on a wall of another loop of the same piece (a hole's corner on the outer wall, or on another hole). The two loops become one loop. The number of pieces stays the same, but there is one hole fewer.
4. A join and a split can happen at the same cut. In the example, at a cut of 0.5 the hole's four corners land on the top and bottom walls at once: the ring becomes two rectangles, left and right, each 3 x 4. Each then shrinks as now: to a line of length 1 at a cut of 2, and to a point at 2.5. (Worked by hand; the radii agree with the hand-worked values in case 2001.) Also at 0.5, the 1-wide strips below and above the hole close; by the library's rule for parallel walls each leaves a line segment of length 3, which finishes at 2: so depth 2 has four pieces, not the two this paragraph first said (corrected 13:39, from the build).

## 3. How each function changes
1. `fcn_VSkel_polytopeFindUnitDirectionVectors`, `fcn_VSkel_polytopeFindMaxEdgeCut`: no change. Each works loop by loop, and each already takes a cell array of loops (B014).
2. `fcn_VSkel_polytopeFindEnclosedSpheres`: no change. Since B014 it tests each vertex against the walls of every loop, so it already finds the joins.
3. `fcn_VSkel_polytopeFindMinimumEnclosedSphere`: takes a cell array of loops and returns, for each vertex that touches, its loop and its vertex number, and the loop and wall it lands on. (E: today it takes one loop only; to be checked when built.)
4. `fcn_VSkel_polytopeMergeIntersectingVertices`, the main change. Its walk around the boundary (B009) already cuts a loop apart wherever a point is visited twice. A join is done first, by splicing: the walk follows loop A up to the touching vertex, goes once around loop B starting and ending at the point touched, then goes on along A. The point touched is visited twice in that walk, so the two visits get **two different point IDs** (two vertices at one place, which move apart at once as the walls move on); with one ID, the B009 cut would undo the join. (Corrected 11:07: the 10:56 draft said the B009 steps run unchanged.) Afterwards each loop that comes out is sorted: counter-clockwise loops are outer loops, clockwise ones are holes, and each hole goes with the outer loop it lies inside.
5. `fcn_VSkel_polytopeFindVertexSkeleton`: groups the loops it is given into pieces (by direction and by which outer loop each hole lies in), and works piece by piece instead of loop by loop.
6. `fcn_VSkel_plotVertexSkeleton`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_polytopeShrinkFromEdges`: draw or return the holes too, from the output form of section 6.3.

## 4. How it is checked
1. The `polybuffer` check of `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m` BUG case 90002, with shapes that have holes (MATLAB's `polyshape` takes holes): the area left at every cut must agree. Shapes: the example of section 2; the hole off center (a join first, a split later); two holes; a hole in an L shape; a hole with a sharp corner.
2. The example of section 2 as a case with hand-worked cuts (0, 0.5, 2, 2.5) and pieces.
3. These cases are written first, and fail until the code is built.
4. The full suite and the 450 random shapes of `claudeRun_finalCheckW008.m`, plus random rings, after each step.
5. Checks against outside tools: section 5.

## 5. Checks against outside tools (added 2026-12-13 11:22, Sean's request, D017)
**(User to Claude)** 11:22: "another way that we can check if the methodology is correct is we can use an erosion tool. And treat the polytope essentially as an image. This is going to be a numerical method and inexact. But it does give outside validation that the fundamentals of the technique are working ... I'm wondering, as we work through these test cases, if we should add a testing item somewhere around section 4 against external tools that are similar, such as this?"

**(Claude to user)** 11:22. Yes. Each outside tool checks something different, and none of them is this library's method, which is the point:
1. **Erosion of an image** (Sean's suggestion). The shape is drawn on a fine grid of pixels; a pixel is kept at cut c if its center is more than c from every wall. This is the textbook erosion by a disk. It is computed directly (the distance from each pixel center to each wall), so it needs no toolbox; MATLAB's `bwdist` in the Image Processing Toolbox would do the same faster, if the repo may depend on it. What it must show: (a) for a convex shape, the same region as the skeleton, to within about one pixel along the outline; (b) for any shape, the skeleton's region lies inside the eroded one, since at an inward corner erosion rounds the corner while the skeleton keeps it sharp and so cuts a little more. The expected gap at each inward corner can be worked out exactly (a corner with interior angle a between 180 and 360 degrees leaves c^2 (tan(b) - b) more in the erosion, with b = (a - 180)/2 in radians), so the check is not just "close", it is "close, and off by the known amount".
2. **`polybuffer` with round corners** (`'JointType','round'`): the same disk erosion as item 1, but exact, without pixels. Item 1 checks it, and it then checks the skeleton quickly, so the slow image check need not run on every shape.
3. **`polybuffer` with mitered corners** (`'JointType','miter'`), as BUG case 90002 already does: the same sharp corners as the skeleton, except where a sharp tip hits a wall (cases 4004, 4005), which `polybuffer` lets pass through.
Where: one TEST case per tool in `script_test_fcn_VSkel_polytopeFindVertexSkeleton.m`, run on shapes from the test-shape helper (section 8 step 2); the image check on a few small shapes only, since it is slow.

## 6. Input form (decided 2026-12-13 11:00, D015)
1. **Holes are given in the cell array of loops** (Q021 A): each loop closed (first row repeated at the end); outer loops counter-clockwise, holes clockwise. `fcn_VSkel_polytopeFindVertexSkeleton` finds which outer loop each hole lies inside. The fill function's habit of turning loops counter-clockwise must not be applied to holes.
2. **A counter-clockwise loop inside another is an error** (Q023 A), with a message saying the inner loop runs the wrong way for a hole. Case 5001 moves to the fail conditions of its test script; the ring of section 2 replaces it.
3. **Output: vertices and faces** (Q025 A, 11:10, D016). Each `vertexSkeleton(depth).polytope(k)` is one piece with the fields `Vertices` (one row per vertex), `Faces` (in 2D one row per edge, `[start end]`, the inside on its left; in 3D one row per polygon) and `vector_direction_of_unit_cut` (one row per vertex). Holes are just more faces. Two vertices may sit at the same place and stay separate rows. Chosen because the same fields carry over to 3D and higher (D004), and no outside code reads `vertexSkeleton` yet. Every reader in this repo changes: `fcn_VSkel_plotVertexSkeleton`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_polytopeShrinkFromEdges_fast`, the demo and the test scripts. A helper chains the edges into loops for the code that needs them in order. (E: whether the old lower-case `vertices` field is kept beside them for a while is left to the build; Claude's default is no, so that old code fails loudly.)

## 7. Holes that are not inside the shape (raised by Sean 2026-12-13 11:08; decided 11:10, Q026 A, D016)
**(User to Claude)** 11:08: "There's another factor to check for, and that is if a hole is defined that cuts into a polytope representation but is not completely contained within the polytope. In other words, it's a cutaway technically and not a complete whole. We need to think about this particular case because the user may not check this. We probably don't want to always fail out if this common issue occurs."

**(Claude to user)** 11:08. The cases a user can give by mistake, and what each should become:
1. **A cutaway:** a hole that crosses the outline. It should become a notch: the outline itself bends inward, and there is no hole.
2. **A hole that cuts right through:** it should split the shape into two (or more) pieces.
3. **A hole wholly outside the shape:** it should be ignored.
4. **Holes that overlap each other:** they should become one hole.
5. **A hole that touches the outline at a point or along an edge:** it should become a notch, as in 1.
Proposed: one clean-up step at the start of `fcn_VSkel_polytopeFindVertexSkeleton`, using MATLAB's own `polyshape` (base MATLAB, already used by the tests): the shape is the union of the outer loops minus the union of the holes, and the loops are read back from the result. That one step handles all five cases, and also outer loops that overlap. Whenever it changes what was given, it gives a MATLAB warning that names the loop and says what was done ("Hole 2 crosses the outline; it was cut out of the outline as a notch"), with an identifier (`VSkel:holeNotInside`), so a user who expects it can turn it off with `warning('off','VSkel:holeNotInside')`. Q023's error (a counter-clockwise loop inside another) is checked before the clean-up and stays an error.
Cost: `polyshape` can move vertices by rounding (it merges points closer than about 1e-12 of the shape's size, and drops points on a straight line); the clean-up runs only when a hole is not wholly inside an outer loop, so ordinary inputs come through untouched. Checked by test cases for each of the five, against `polybuffer` areas.
Speed (Sean, 11:22): "Sean has had some pretty significant frustration with this tool because it is exceptionally slow compared to hand-coded equivalents." So `polyshape` is the first version only, kept behind one internal function so it can be swapped; a faster hand-coded clean-up is its own later item (W012, Someday), measured against `polyshape` for speed and checked against it for results.

## 8. Plan
1. ~~Sean answers the open questions.~~ Done 11:10 (D015, D016; section 6, 7).
2. **First: a test-shape helper** (Sean, 11:22: "Sean likes the idea of creating a wide range of test cases and indeed a helper function to save and generate these might be useful. As well, this should be one of the first tasks"). A function, for example `fcn_VSkel_loadTestShape`, that gives a shape by name (the dumbbell, the comb, the ring, a cutaway...) from one EDIT HERE list, and makes random shapes of a chosen kind (convex, right-angled, sharp-tipped, with holes) from a seed, so a failure can be repeated. Every test script and the outside checks of section 5 draw their shapes from it, so a shape that once broke the code is kept and reused everywhere.
   - **(User to Claude)** 11:28: "be sure to include cases that cause challenging situations, for example: vertex collisions with each other, with edges, degenerate cases, etc. ... randomly generated shapes ... would not, for example, frequently generate vertex-to-vertex collisions when eroding non-convex objects. ... the test cases are used to validate the code, but in some particular circumstances, the test cases themselves are motivated by sections of code that would otherwise not be run."
   - **(Claude to user)** 11:29. So the named shapes come first and are built on purpose, one or more per event the code must handle, each listing the event, the function and part of the code it is meant to reach, and its cut distances worked out by hand where possible. Random shapes only add volume. The catalogue to start from:
     1. Edge collapse: one corner lost (goofy shape); all corners at once (square, regular hexagon).
     2. Parallel walls meeting: the shape becomes a line (rectangle, the neck of the dumbbell).
     3. A sharp inward tip landing on a wall (dumbbell; split).
     4. Two inward tips meeting each other, vertex on vertex (test case 4003).
     5. A tip landing exactly on the end of a wall, at the moment that wall vanishes.
     6. Several splits at the same cut (comb, plus, T).
     7. Two vertices landing on one spot of a straight wall (off-center neck, B009's NaN), and a vertex in the middle of a straight wall (B017).
     8. Two separate pieces finishing at the same cut (two equal rooms).
     9. Events very close together but not equal (1e-9 apart), and events equal only to rounding, to test the tolerances.
     10. Degenerate inputs: a repeated vertex (an edge of length 0), three vertices in a line, a very thin spike, a triangle, a single point, a single line, clockwise input, very large and very small coordinates.
     11. Holes: a join (hole corner on the outer wall), a join and a split at the same cut (the ring of section 2), a hole's corner landing on an outer corner, two holes meeting, and the five cases of section 7.
   - **(User to Claude)** 12:44: "For the test-shape helper, especially for demos that illustrate functionality, it may be good to create a few test objects that illustrate multiple issues in the same object at once. This would require, most likely, a nonconvex initial object with complex shape." **(Claude to user)** 12:45: added as showcase shapes: one without holes (a floor plan: rooms and a corridor, tips that meet, a wing that becomes a line), one with holes (a warehouse with pillars, so joins and splits both happen), and one that also needs the clean-up (a cutaway notch plus an inner hole); each lists the events it causes, in order. The demo (W007) will use them.
   - **(User to Claude)** 12:59: "one idea to make this process easier to do would be to actually work backwards. That is, to build the vertex skeleton itself directly in a way that demonstrates key features, and then expand from that skeleton to create the actual object." **(Claude to user)** 13:00: used for exact events: start from the moment of the event (tips exactly touching, a vertex exactly on a wall), grow that seed outward by a known distance d with mitered corners; shrinking the grown shape brings it back to the seed at a cut of exactly d, so the expected cut is known exactly and the contact is exact. Caveat: d must be small enough that no edge vanishes while growing (checked by shrinking back).
   - **Finding code no case reaches:** MATLAB's own code coverage report (`matlab.unittest.plugins.CodeCoveragePlugin`, part of MATLAB) is run on the whole suite; any line of a `fcn_VSkel_*` function that no test runs is listed, and either gets a case built for it or is found to be dead code. The report is repeated after each step of the build.
     - **(Claude to user)** First run, 2026-12-15 03:45 (W014; `Project_VertexSkeleton\scratch\claudeRun_coverageW014.m`, summary `coverageW014.txt`, HTML report `scratch\coverageW014\`): 649 test cases. Lines run, per function: 28 functions from 69% to 97%; the lowest are `polytopeFindVertexSkeleton_2DConvex` 69% (the older convex-only method's debug plots), `polytopeFindUnitDirectionVectors` 78% and `polytopeFindEnclosedSpheres` 81% (3D code paths and debug plots); the main skeleton `polytopeFindVertexSkeleton` 92%, `polytopeMergeIntersectingVertices` 95%. Most unreached lines are of four kinds: debug printing (`flag_do_debug`, off by default), input-check errors no fail case triggers, 3D code, and debug plots. Done 04:31: each range got a TEST case (38 new) or a note in its function's TO-DO (debug printing, a switched-off debug plot, a 3D path, unreachable); coverage after: 71-100% (`coverageW014b.txt`); suite 687 pass. Found B028, B029.
3. Claude writes the failing test cases of section 4, the outside checks of section 5, and the five cases of section 7.
4. Builds, in order: the output form (section 6.3) for today's shapes, with every reader changed and the suite passing again; then section 3 items 3 (minimum sphere), 4 (merge), 5 (skeleton), 6 (drawing); then the clean-up of section 7; each step a commit with its tests.
5. GIFs of the ring, the off-center hole, two holes and a cutaway, for Sean to judge.
6. **The README** (W002, Sean, 11:22): explains the choices of this design to users, in four sections: shrinking convex polytopes; non-convex polytopes; polytopes with holes; and the clean-up, which turns any wrong input into one of the three cases before.
When: after the W003 sample test script (D013: the design comes before W003; when the build starts is Sean's call).

## Tests for the user
(none yet: section 8 step 5 will post the GIFs as a T-step)

## Open questions
### Question list
(none)

## Change log
- 2026-12-13 10:56, Claude: drafted (W010, D013).
- 2026-12-13 11:00, Sean, by click (D015):
  - **(Claude to user)** Q021: how are holes given? (A) a cell array of closed loops, outer loops counter-clockwise, holes clockwise, grouped by where they lie. (B) a structure per piece. (C) a MATLAB `polyshape`. **Answer: A.** Section 6.
  - **(Claude to user)** Q023: case 5001's counter-clockwise rectangle inside another? (A) an error that says so; the case moves to the fail conditions and a hole case replaces it. (B) treat any inner loop as a hole. **Answer: A.** Section 6.
- 2026-12-13 11:00 to 11:09, the output form (Q022, Q024, Q025) and holes not inside the shape (Q026), in full:

**Q022.** How are pieces with holes stored in the output `vertexSkeleton`?
(A) *Recommended.* `vertices` stays the outer loop (a matrix, as now) and a new field `holes` holds a cell array of the hole loops, with matching new fields for their cut vectors. Code that ignores the new fields keeps working on shapes without holes.
(B) `vertices` becomes a cell array of loops for a piece with holes. Simpler data, but every function that reads `vertices` must change.

**(User to Claude)** 11:00: "Can Claude explain the differences between these 2 choices using a function call and example, with explanation that goes into deeper detail on the differences (a paragraph)."

**(Claude to user)** 11:01. The example: the ring of section 2 at the start (depth 1), one piece with one hole. Its corners move 1 along x and 1 along y for each unit of cut: the outer corners inward, the hole's corners outward.

Under (A), a new field beside the old ones:
```matlab
P = vertexSkeleton(1).polytope(1);
P.vertices                     % [0 0; 10 0; 10 5; 0 5; 0 0]           outer loop, a matrix as now
P.vector_direction_of_unit_cut % [1 1; -1 1; -1 -1; 1 -1; 1 1]
P.holes                        % {[4 1; 4 4; 6 4; 6 1; 4 1]}           one cell per hole, clockwise
P.holes_vector_direction_of_unit_cut   % {[-1 -1; -1 1; 1 1; 1 -1; -1 -1]}
```
Under (B), the same field holds every loop:
```matlab
P.vertices                     % {[0 0; 10 0; 10 5; 0 5; 0 0]; [4 1; 4 4; 6 4; 6 1; 4 1]}
P.vector_direction_of_unit_cut % {[1 1; -1 1; -1 -1; 1 -1; 1 1]; [-1 -1; -1 1; 1 1; 1 -1; -1 -1]}
```
Every function that draws or measures a piece today does this, for a cut c past the depth's start (`fcn_VSkel_plotVertexSkeleton`, `fcn_VSkel_animateVertexSkeleton`, `fcn_VSkel_polytopeShrinkFromEdges_fast`, the tests):
```matlab
moved = P.vertices + P.vector_direction_of_unit_cut*c;
area  = polyarea(moved(:,1), moved(:,2));
```
The difference is in how a function that has not yet been taught about holes behaves. Under (A) that line still runs, for every shape: for shapes without holes nothing changes at all, and other IVSG repos that read `vertexSkeleton` keep working. But for a ring it quietly gives the wrong answer: it moves and measures only the outer loop, so the area comes out 6 too large at c = 0 (the hole's 2 x 3 is not taken off) and a plot shows no hole, with no error to say so. Each function must then be updated on purpose, and a test with a hole is the only thing that catches one that was missed. Under (B) the same line stops with an error ("Operator '+' is not supported for operands of type 'cell'") the first time it meets a piece with a hole, so a missed function cannot go unnoticed; the price is that `vertices` is a matrix for some pieces and a cell array for others, so every reader needs an `iscell` check (or every piece becomes a cell, which changes all readers, holes or not). In this repo the readers are few (the four named above), and section 3.6 updates them in either case; the choice matters most for code outside this repo that reads `vertexSkeleton`, which (A) protects and (B) breaks loudly. Claude still recommends (A), with a hole case in each reader's test script as the guard against a missed update.

**(User to Claude)** 11:05: "Currently, there's no outside repos that use this code. But there soon will be. Which representation seems the clearest? Now that Claude knows that there's no outside Callers. And so we have all the flexibility to define the arguments right now."

**(Claude to user)** 11:06. Then neither (A) nor (B): the clearest is a third form, **every piece is always a cell array of loops**, outer loop first, holes after, with the cut vectors in a matching cell array; a piece without holes is a cell with one loop. Q024 replaces Q022 with this option added. Why it is clearest:
1. One rule for every piece, so no reader ever asks "matrix or cell?" (B's weakness) and none can forget the holes (A's weakness): the loop over loops is the same code whether there are holes or not.
2. It matches how the skeleton works: every wall moves inward the same way, outer loop or hole; only the direction tells them apart. Measuring is uniform too: the signed area (counter-clockwise positive, clockwise negative) of all loops added up is the piece's area, holes taken off by themselves.
3. It matches the input form of Q021 (a cell array of closed loops).
4. The cost is paid once, now, while no outside code depends on it: every reader of `vertexSkeleton` in this repo and the test checks that read `.vertices(:,1)` change from a matrix to a cell. Old code fails loudly on the new form, so no change can be missed.

**Q024.** How are pieces stored in the output `vertexSkeleton`, now that no outside code depends on it? (Replaces Q022.)
(A) *Recommended.* Always a cell array of loops: `vertices = {outer; hole1; ...}` and `vector_direction_of_unit_cut = {...}` to match; a piece without holes is `{outer}`.
(B) `vertices` stays the outer loop, a matrix; a new field `holes` holds the holes (Q022's A).
(C) `vertices` is a matrix for a piece without holes and a cell array of loops for a piece with holes (Q022's B).

**(User to Claude)** 11:06: "As another factor to consider in terms of defining the arguments, in another version of this same repo, when this one is done, we are wanting to extend this into 3D and perhaps even higher dimensions. That might shape the choice of the variable representations in this 2D case so that compatibility with higher dimensional representations is fairly obvious."

**(Claude to user)** 11:07. That points to a fourth form, the one MATLAB's `patch` uses and this repo's 3D code already uses (`polyPatch.Vertices`, `polyPatch.Faces`): **a list of vertices, and a list of boundary faces, each face given by the numbers of its vertices.** The boundary of a region in n dimensions is made of (n-1)-dimensional faces: in 2D a face is an edge (D012, already decided), in 3D a polygon. For the ring:
```matlab
P = vertexSkeleton(1).polytope(1);
P.Vertices                      % [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]   one row per vertex
P.Faces                         % [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]       one row per edge, inside on its left
P.vector_direction_of_unit_cut  % [1 1; -1 1; -1 -1; 1 -1; -1 -1; -1 1; 1 1; 1 -1]   one row per vertex
```
1. **Holes need nothing of their own:** a hole is just more edges, and each edge's direction says which side is inside. In 3D a cavity is just more faces. So "outer loop", "hole" and "loop" never appear in the data, in any dimension.
2. **The same fields in 3D:** `Vertices` becomes N x 3 and each row of `Faces` lists a polygon's corners instead of an edge's two ends. Code written for the 2D form reads the same in 3D.
3. **Measuring works face by face, in any dimension:** the area is half the sum, over the edges, of (x_start*y_end - x_end*y_start); in 3D the same sum over faces gives the volume. No chaining into loops is needed.
4. **Costs:** (a) a reader that wants the loops in order (to fill a shape, or for the B009 walk) calls a small helper that chains the edges; (b) two vertices can sit at the same place (where a join or split happens) and must stay separate rows, so the fill function's merging of vertices by position must not be used here; (c) every reader in this repo changes once, now, as with Q024's A.

Q025 replaces Q024 with this option added.

**Q025.** How are pieces stored in the output `vertexSkeleton`, with 3D and higher to come? (Replaces Q024.)
(A) *Recommended.* Vertices and faces: `Vertices` (one row per vertex), `Faces` (in 2D one row per edge, `[start end]`, inside on its left; in 3D one row per polygon), `vector_direction_of_unit_cut` (one row per vertex). Holes are just more faces.
(B) Always a cell array of loops, outer first, holes after (Q024's A). Clear in 2D; in 3D a piece would become a cell array of closed surfaces, each itself needing faces.
(C) `vertices` stays the outer loop, a matrix, plus a `holes` field (Q022's A).

**Q026.** What happens when a hole is not wholly inside the shape (a cutaway, a hole cutting right through, a hole outside, overlapping holes)? (Section 7.)
(A) *Recommended.* Clean up with `polyshape` (shape = outer loops minus holes) and go on, with a warning naming each loop that was changed; the warning can be turned off by its identifier.
(B) The same clean-up, with no warning.
(C) Stop with an error naming the hole.

- 2026-12-13 11:10, Sean, by click (D016): **Q025 A** (replaces Q022 and Q024, which were not answered), **Q026 A**. The whole exchange is above, from Q022 on. Sections 6.3 and 7.
- 2026-12-13 11:22, Sean's review of the design (D017), and Claude's changes: section 5 (checks against outside tools: image erosion, `polybuffer` round and miter) added, which also fills the gap Claude's renumbering had left at section 5; section 7's note on `polyshape`'s speed and W012; section 8 step 2 (the test-shape helper, first) and step 6 (the README in four sections); later steps renumbered.
- 2026-12-13 13:39, built (W010 parts 1 and 2): the output form and converters, the test-shape helper (58 named shapes, showcase and grown shapes), the minimum-sphere step over several loops, the join in the merge (two point IDs for the two visits), pieces with holes in the skeleton, the new clean-up function `fcn_VSkel_polytopeCleanLoops` (Q023 error, `polyshape` clean-up with warning, D021's repeated and on-a-wall vertices and clockwise outline), D021's relative tolerance, holes drawn by the plot and animation and kept by the shrink function (`.holes`). Checks: the ring's cuts [0 0.5 2 2.5], the `polybuffer` areas of every hole and clean-up shape in the helper plus 10 random ones. Section 2.4 corrected (four pieces at depth 2). Not done: the image-erosion and round-`polybuffer` checks of section 5 and the code coverage report of section 8 step 2 (left for later; the mitered `polybuffer` check covers every shape).
- 2026-12-13 11:29, Sean's note on the test-shape helper (D018): named shapes built on purpose for each event, a catalogue of eleven kinds of event, and a code coverage report to find code no case reaches (section 8 step 2).

## Sources
- `Documents/Claude/work_queue.md`: W010, B009, B014.
- `Functions/script_test_fcn_VSkel_polytopeFindEnclosedSpheres.m` case 2001 (the ring and its hand-worked radii).
- Aichholzer, Aurenhammer, Alberts, Gärtner, "A novel type of skeleton for polygons", J. Universal Computer Science 1(12), 1995: the straight skeleton, with its split events (from Claude's background knowledge; not opened in this session).
