
# PathPlanning_MapTools_VertexSkeleton

<!--
The following template is based on:
Best-README-Template
Search for this, and you will find!
>
<!-- PROJECT LOGO -->
<br />
<p align="center">

  <h2 align="center"> PathPlanning_MapTools_VertexSkeleton
  </h2>

  <pre align="center">
    <img src="./Images/VSkel_nonconvex.gif" alt="a floor plan shrinking along its vertex skeleton" width="480" height="360">
    <figcaption>A floor plan shrinking: every wall moves inward at the same speed, and the corners follow the vertex skeleton (orange).</figcaption>
</pre>

  <p align="center">
    The purpose of this code is to shrink polytopes (polygons, for now) by moving every wall inward at the same speed, and to find the paths their corners follow while they shrink: the polytope's <b>vertex skeleton</b>. Once the skeleton is known, the shape at any cut distance is quick to find, without the numerical errors and the cost of eroding an image of the shape. It is used in IVSG path planning and map tools, for example to keep a path a set distance away from the walls of a warehouse or the obstacles in a field.
    <br />
  </p>
</p>

***

<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary><h2 style="display: inline-block">Table of Contents</h2></summary>
  <ol>
    <li><a href="#about-the-project">About the Project</a></li>
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li><a href="#structure">Repo Structure</a>
      <ul>
        <li><a href="#directories">Top-Level Directories</a></li>
        <li><a href="#dependencies">Dependencies</a></li>
      </ul>
    </li>
    <li><a href="#how-the-shrinking-works">How the Shrinking Works</a>
      <ul>
        <li><a href="#1-convex-polytopes">1. Convex polytopes</a></li>
        <li><a href="#2-non-convex-polytopes">2. Non-convex polytopes</a></li>
        <li><a href="#3-polytopes-with-holes">3. Polytopes with holes</a></li>
        <li><a href="#4-cleaning-up-the-input">4. Cleaning up the input</a></li>
        <li><a href="#5-the-weighted-straight-skeleton">5. The weighted straight skeleton</a></li>
      </ul>
    </li>
    <li><a href="#background-and-literature">Background and Literature</a></li>
    <li><a href="#functions">Functions</a></li>
    <li><a href="#usage">Usage</a>
      <ul>
        <li><a href="#general-usage">General Usage</a></li>
        <li><a href="#examples">Examples</a></li>
      </ul>
    </li>
    <li><a href="#future-work">Future Work</a></li>
    <li><a href="#license">License</a></li>
    <li><a href="#major-release-versions">Major Release Versions</a></li>
    <li><a href="#release-notes">Release Notes</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>

***

<!-- ABOUT THE PROJECT -->
## About The Project

Shrinking a shape by a fixed distance from all its walls comes up all the time in path planning: a robot of radius r can go anywhere in a room that the room, shrunk by r, still covers. The common way to do this is to treat the shape as an image and erode it, which is slow and only as accurate as the pixels. This library works on the polygon itself.

Every wall moves inward, at the same speed, perpendicular to itself. The corners then move along straight lines. A corner keeps going until something changes: two corners meet, a corner hits another wall, or a piece of the shape disappears. At each such **event** the shape is rebuilt and the corners set off along new lines. The set of all these straight paths is the **vertex skeleton**. The library finds it once, with every event and the cut distance at which it happens, and then draws the shape at any cut in one step.

Words used throughout:
* **Cut distance** (or cut): how far every wall has moved inward, in meters.
* **Depth**: one stage of the skeleton, between two events.
* **Piece**: one connected part of the shape at a given depth (a shape can split into several pieces).

The goal: complete and well-tested operations in 2D. This library is 2D only; 3D and higher dimensions are for a separate repository, whose starting code is set aside in `Archive3D/`.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB 2025b or higher. Why? The code uses Name=Value arguments and `arguments` blocks throughout.

2. Clone (or download) the repo, into any folder:
   ```sh
   git clone https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton VertexSkeleton
   ```
3. Run the main code in the root of the folder (`script_demo_VSkel.m`). It puts this repo's own folders on the MATLAB path; nothing is downloaded, and no internet is needed. (To use the functions in another project, it is enough to put the `Functions` folder on the path.)
4. Confirm it works! `script_demo_VSkel` ends with a menu of demos; pick one and watch its figure.

**Troubleshooting**
* *An old `Utilities` folder* (from releases before the library was standalone) is no longer used, and can be deleted.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories
The following are the top level directories within the repository:
<ul>
	<li>/Functions folder: Every function, each with its own test script beside it (<code>script_test_fcn_VSkel_...m</code>).</li>
	<li>/DemoScripts folder: Demos run from the main demo's menu, each showing its work as a list of panels in one figure, with buttons to step back and forward.</li>
	<li>/Data folder: Data files used by the demos and tests.</li>
	<li>/Documents folder: An explanation of each menu demo (<code>Documentation_VSkel_DemoExplanation_...md</code>), design documents (<code>Documentation_VertexSkeleton_...md</code>), and slide decks describing the library.</li>
	<li>/Images folder: The images and animations in this README and in the demo explanations.</li>
	<li>/Archive3D folder: 3D code set aside for a future 3D repo (not part of the library, never on the path; see its README). The library is 2D only.</li>
	<li>/Studies folder: research studies of the skeleton, kept so their results can be rerun (not part of the library, never on the path; see its README).</li>
</ul>

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

### Dependencies

None: the library needs only MATLAB (2025b; no toolbox is known to be needed). `dependencies.json` at the repo root stays, as an empty list (`[]`), so that tools that look for it see that nothing is needed. Each function checks its inputs with the library's own `fcn_VSkel_checkInput`, declared in its `arguments` block. Earlier releases used the IVSG libraries DebugTools, PathClass and GeometryClass; since 2026-12-15 their few uses are done inside this library.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- HOW THE SHRINKING WORKS -->
## How the Shrinking Works

The four sections below build on each other: a convex shape has the simplest events; a non-convex shape adds splits; holes add joins; and the clean-up turns any messy input into one of those three cases. The animations were made with `fcn_VSkel_animateVertexSkeleton`: the filled shape is the current cut, the light gray outlines are earlier cuts, the orange lines are the vertex skeleton, and the animation pauses briefly where the number of moving corners changes and longer where the number of pieces changes.

### 1. Convex polytopes

In a convex shape, every corner moves inward. The only event is an **edge collapse**: an edge gets shorter as its two corners approach each other, and when they meet it vanishes, so the shape loses a corner. The shape stays one piece, ending as a point (or as a line, where two walls are parallel, as in a rectangle). Give the corners counter-clockwise, as a matrix with the first corner repeated at the end.

<pre align="center">
  <img src="./Images/VSkel_convex.gif" alt="a convex shape shrinking" width="480" height="360">
  <figcaption>A convex six-sided shape: it loses one corner at each event, and ends as a point.</figcaption>
</pre>

### 2. Non-convex polytopes

A non-convex shape has inward-pointing (reflex) corners. Such a corner moves faster than its walls and can hit a wall on the far side: a **split**, where the shape breaks into two pieces that then shrink on their own. Two inward corners can also meet each other, and several splits can happen at the same cut. Where two parallel walls meet (the corridor between two rooms, a thin wing), the part between them becomes a **line segment** that keeps shrinking towards its middle.

<pre align="center">
  <img src="./Images/VSkel_nonconvex.gif" alt="a floor plan shrinking" width="480" height="360">
  <figcaption>A floor plan: rooms split apart at the corridor, a notch's tip meets another tip, and a thin wing becomes a line.</figcaption>
</pre>

### 3. Polytopes with holes

Give a shape with holes as a cell array of closed loops: the outer loop counter-clockwise, each hole clockwise. A hole's walls move into the material, so a hole **grows**. When a hole's corner reaches a wall of another loop, the two loops **join** into one loop, and where the hole meets the walls on both sides the shape splits. Each piece of the output is stored the same way, holes or not (see `fcn_VSkel_polytopeFindVertexSkeleton`): `Vertices` (one row per corner), `Faces` (one row per edge, `[start end]`, the inside on its left) and `vector_direction_of_unit_cut` (how each corner moves per meter of cut). A hole is just more faces; the same fields carry over to 3D, where a face is a polygon.

<pre align="center">
  <img src="./Images/VSkel_holes.gif" alt="a warehouse with pillars shrinking" width="480" height="360">
  <figcaption>A warehouse with pillars: the pillar holes grow, join the walls and each other, and the floor splits into pieces.</figcaption>
</pre>

### 4. Cleaning up the input

Users rarely give perfect input, so `fcn_VSkel_polytopeCleanLoops` runs first and turns any input into one of the three cases above:
* repeated corners (an edge of length 0) and corners in the middle of a straight wall are removed;
* an outer loop given clockwise is turned counter-clockwise, with a warning (`VSkel:loopClockwise`);
* a hole that is not wholly inside its outer loop is cut out of the outline with MATLAB's `polyshape`, with a warning (`VSkel:holeNotInside`): a hole crossing the outline becomes a notch, a hole cutting right through splits the shape, a hole outside is ignored, overlapping holes become one;
* a counter-clockwise loop inside another is an error (`VSkel:holeWrongDirection`): it is neither a hole nor a separate shape.

A warning can be turned off by its identifier, for example `warning('off','VSkel:holeNotInside')`. Events closer together than 1e-10 times the shape's size count as one event.

<pre align="center">
  <img src="./Images/VSkel_cleanup.gif" alt="a shape cleaned up then shrinking" width="480" height="360">
  <figcaption>A hole that cuts into the outline becomes a notch; a hole inside stays a hole.</figcaption>
</pre>

### 5. The weighted straight skeleton

So far every wall moves inward at the same speed. In the **weighted straight skeleton**, wall i moves at its own speed wᵢ: after a "time" t it has moved wᵢ·t. A wall that is dangerous for a robot (a drop-off, a hot oven, a busy aisle) gets a larger weight, so the shrunk shape, and its middle line, keep further away from it.

The change to the mathematics is small, because every step of the skeleton is a set of linear equations:
* **An event** is three walls meeting. With each wall's inward unit normal **n**ᵢ and a point **p**ᵢ on it, the meeting point **c** and time t solve, one row per wall,
  `[nᵢ  −wᵢ] [c; t] = nᵢ·pᵢ`.
  With all weights 1 this is exactly what `fcn_VSkel_polytopeFindEnclosedSpheres` solves (`A = [normals -ones(3,1)]`); weights only replace the column of −1s by −wᵢ.
* **A corner's velocity d**, between walls a and b, solves `[nₐ; n_b] d = [wₐ; w_b]` (with all weights 1, the right-hand side is [1; 1]).

<pre align="center">
  <img src="./Images/VSkel_weighted_rectangle.png" alt="unweighted and weighted skeletons of a rectangle" width="720" height="272">
  <figcaption>A 10 x 5 rectangle. Left: all walls weight 1, the middle line at height 2.5. Right: the bottom wall (red) has weight 3, so its corners move along (±1, 3), the rectangle squeezes to a line at t = 1.25, and the middle line sits at height 3.75: three times as far from the dangerous wall as from the top.</figcaption>
</pre>

<pre align="center">
  <img src="./Images/VSkel_weighted_rectangle.gif" alt="a weighted rectangle shrinking" width="480" height="360">
  <figcaption>The weighted rectangle shrinking (the title's "cut distance" is the time t; wall i has moved wᵢ·t).</figcaption>
</pre>

**Seeing the weights.** `fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, Weights=w, WeightColors='blues')` colors each wall by its weight: light blue for the lowest to dark blue for the highest, or, with `WeightColors='greenred'`, green to red (two schemes, since some readers cannot tell green from red). An edge keeps its wall's color through every join and split, because it always lies on its wall's line; each corner's path takes the average color of the walls that define it; a color bar gives the lowest and highest weight.

<pre align="center">
  <img src="./Images/VSkel_weightColors_twoRooms.png" alt="two rooms with a weighted corridor wall, in both color schemes" width="720" height="480">
  <figcaption>Two rooms joined by a corridor whose bottom wall has weight 3, in both color schemes. The corridor closes nearer its top wall, and the paths of the weighted wall's corners take the in-between color.</figcaption>
</pre>

<pre align="center">
  <img src="./Images/VSkel_weightColors_floorPlan.png" alt="the floor plan with three weight levels, in both color schemes" width="720" height="480">
  <figcaption>The floor plan with one wall of weight 3, two of weight 2 and the rest 1.</figcaption>
</pre>

<pre align="center">
  <img src="./Images/VSkel_weightColors_floorPlan_blues.gif" alt="the weighted floor plan shrinking, blue colors" width="480" height="360">
  <img src="./Images/VSkel_weightColors_twoRooms_greenred.gif" alt="the weighted two rooms shrinking, green to red colors" width="480" height="360">
  <figcaption>The same shapes shrinking: the floor plan in blues, the two rooms in green to red.</figcaption>
</pre>

Status: `fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=w)` computes it for one loop, convex or not, or for a shape with holes (a cell array of loops, and one list of weights per loop), and returns the same output form as `fcn_VSkel_polytopeFindVertexSkeleton`, so the plot, animation and pruning functions work on it unchanged. It is checked three ways: with all weights 1 it gives exactly the library's skeleton on every single-loop test shape; with random weights every edge lies on its wall's moved line and the area shrinks at the rate the weights predict (dA/dt = −Σ wᵢ·lengthᵢ); and a first prototype matched a weighted erosion of a pixel image. Two parallel walls with different weights that come to lie on one line, where the weighted skeleton is not uniquely defined, are merged into one wall whose weight the option `ParallelWeightRule` sets (`'average'`, the default, `'max'` or `'min'`). A third output, `skeletonInfo`, says whether a run stayed in the cases known to work (`Zone` is `'works'`) or met a case that is defined here but not confirmed by any source (`'uncertain'`: such a merge, two walls of different weights meeting head-on, or two nearly parallel walls of different weights), with a warning the first time each kind is met; `Documents/Documentation_VertexSkeleton_weightedLimits.md` draws these zones from the literature. The literature (below) also warns that with unequal weights a non-convex skeleton may have cycles and crossings; that is not yet studied here.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- LITERATURE -->
## Background and Literature

The vertex skeleton in this library is what the literature calls the **straight skeleton**: the trace of a polygon's corners as its edges move inward at the same speed, each staying parallel to itself. The papers below are the main steps in its history, with what each one added. The links lead to the paper or to its publisher's record.

**The medial axis: where the idea comes from**
1. **Blum, H. (1967). "A transformation for extracting new descriptors of shape."** In *Models for the Perception of Speech and Visual Form*, MIT Press, pp. 362–380. Introduced the medial axis, the points with more than one closest point on a shape's boundary, through a "grassfire" picture: a fire lit along the boundary burns inward at the same speed everywhere, and the medial axis is where the fronts meet. With the distance at each point it describes the shape completely. This is the idea that shrinking from the walls reveals a shape's middle. ([background](https://en.wikipedia.org/wiki/Medial_axis))
2. **Lee, D. T. (1982). "Medial axis transformation of a planar shape."** *IEEE Trans. Pattern Analysis and Machine Intelligence* 4(4), 363–369. Gave an O(n log n) algorithm for the medial axis of a polygon with n edges, through its Voronoi diagram. Near an inward (reflex) corner the medial axis is made of parabolic arcs, which is one reason the straight skeleton (all straight lines) is easier to compute with. ([record](https://doi.org/10.1109/TPAMI.1982.4767267))
3. **Ó'Dúnlaing, C., and Yap, C. K. (1985). "A 'retraction' method for planning the motion of a disc."** *Journal of Algorithms* 6(1), 104–111. Planned the motion of a disc-shaped robot among polygonal obstacles by moving it onto the Voronoi diagram, the paths furthest from the obstacles, in O(n log n) time. It is the classic link between "middle-most paths" and robot path planning: such paths are safe, though not the shortest. ([record](https://doi.org/10.1016/0196-6774(85)90021-5))

**The straight skeleton**

4. **Aichholzer, O., Aurenhammer, F., Alberts, D., and Gärtner, B. (1995). "A novel type of skeleton for polygons."** *Journal of Universal Computer Science* 1(12), 752–761. Introduced the straight skeleton: pieces of angle bisectors that split a polygon's inside into one region per edge, like a tree. For a convex polygon it equals the medial axis; for a non-convex one it has only straight segments. It also gave the first application, the roof over a building's walls. ([paper](https://www.jucs.org/jucs_1_12/a_novel_type_of.html))
5. **Aichholzer, O., and Aurenhammer, F. (1996). "Straight skeletons for general polygonal figures in the plane."** *COCOON 1996*, Lecture Notes in Computer Science 1090, pp. 117–126. Extended the straight skeleton from simple polygons to general planar straight-line figures, which covers holes and line segments inside a shape, with an O(n³ log n) algorithm. Applications include terrain from a river map and roofs. ([record](https://doi.org/10.1007/3-540-61332-3_144))
6. **Felkel, P., and Obdržálek, Š. (1998). "Straight skeleton implementation."** *Spring Conference on Computer Graphics*, pp. 210–218. One of the first practical, event-driven algorithms: the wavefront is advanced from one edge event or split event to the next, as this library does. Later work showed the algorithm has flaws in some cases, but it was the basis of the widely used CGAL code (item 12), much changed to make it work correctly. ([paper](https://www.sthu.org/misc/SKRW14/papers/Felkel_1998_StraightSkeletonImplementation.pdf))
7. **Eppstein, D., and Erickson, J. (1999). "Raising roofs, crashing cycles, and playing pool: applications of a data structure for finding pairwise interactions."** *Discrete & Computational Geometry* 22(4), 569–592. The first sub-quadratic algorithm, O(n^(8/5+ε)), built on a data structure for finding the next of many pairwise events. It also stated that the same algorithm builds **weighted** straight skeletons, where edges move at different constant speeds: the first appearance of the weighted form. ([record](https://doi.org/10.1007/PL00009479))
8. **Cheng, S.-W., and Vigneron, A. (2007). "Motorcycle graphs and straight skeletons."** *Algorithmica* 47, 159–182. Showed that the hard part of the straight skeleton, where the reflex corners go, is a "motorcycle graph" (points moving in straight lines and stopping where they hit another's track), and used it for an O(n√n log² n) expected-time algorithm. Later work (Cheng, Mencel and Vigneron, "A faster algorithm for computing straight skeletons", 2014) made the reduction faster and deterministic. ([record](https://doi.org/10.1007/s00453-006-1229-7))
9. **Huber, S., and Held, M. (2012). "A fast straight-skeleton algorithm based on generalized motorcycle graphs."** *International Journal of Computational Geometry & Applications*. Turned the motorcycle-graph idea into a robust, fast implementation (the code "Bone") for industrial-size inputs, much faster and leaner in memory than earlier codes. A good source on the practical difficulties (degenerate cases, rounding) that this library also meets. ([paper](https://www.sthu.org/research/publications/files/HuHe12.pdf))
10. **Barequet, G., Eppstein, D., Goodrich, M. T., and Vaxman, A. (2008). "Straight skeletons of three-dimensional polyhedra."** *ESA 2008*, Lecture Notes in Computer Science 5193, pp. 148–160. Took the straight skeleton to 3D: showed that defining it for general polyhedra is ambiguous and proposed a consistent rule, showed its size can grow faster than quadratically, and gave algorithms for voxel-based and axis-parallel polyhedra. The starting point for this library's planned 3D work. ([record](https://doi.org/10.1007/978-3-540-87744-8_13))
11. **Palfrader, P., and Held, M. (2015). "Computing mitered offset curves based on straight skeletons."** *Computer-Aided Design and Applications* 12(4), 414–424. Showed how to get mitered offsets (the shrunk shape at any distance, with sharp corners, as this library's `fcn_VSkel_polytopeShrinkFromEdges` returns) directly from a straight skeleton, which is the same "find once, cut anywhere" idea used here.
12. **CGAL: "2D Straight Skeleton and Polygon Offsetting"** (Cacciola, F., with Loriot, S., and Rouxel-Labbé, M., in recent versions). The open-source C++ library most used in practice for straight skeletons of polygons with holes, and for inward and outward offsets; recent versions support positive weights per edge (a larger weight moves that edge's front faster). Useful as an outside reference to check results against. ([documentation](https://doc.cgal.org/6.1/Straight_skeleton_2/index.html))

**The weighted straight skeleton**

13. **Biedl, T., Held, M., Huber, S., Kaaser, D., and Palfrader, P. (2015). "Weighted straight skeletons in the plane."** *Computational Geometry: Theory and Applications* 48(2), 120–133. The main study of the weighted form: it showed that with unequal weights the skeleton of a simple polygon may contain cycles and crossings (unlike the unweighted tree), and gave conditions on the weights or the polygon under which it stays a planar tree. Essential reading before extending this library's weighted prototype to non-convex shapes. ([open access](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4235777/))
14. **Biedl, T., Held, M., Huber, S., Kaaser, D., and Palfrader, P. (2015). "A simple algorithm for computing positively weighted straight skeletons of monotone polygons."** *Information Processing Letters* 115(2), 243–247. A simple O(n log n) algorithm for positive weights when the polygon is monotone, far below the general bound of item 7. ([open access](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4308025/))
15. **Kelly, T., and Wonka, P. (2011). "Interactive architectural modeling with procedural extrusions."** *ACM Transactions on Graphics* 30(2). Used weighted straight skeletons (a different slope per wall) to model realistic roofs, dormers and overhangs; Kelly's later thesis introduced a "mixed weighted straight skeleton". An example of weights used to shape the result on purpose, as a robot planner would use them to avoid dangerous walls. ([paper](https://eprints.gla.ac.uk/48707/1/48707.pdf))
16. **Eder, G., and Held, M. (2018). "Computing positively weighted straight skeletons of simple polygons based on a bisector arrangement."** *Information Processing Letters* 132, 28–32. An algorithm for positively weighted straight skeletons of general simple polygons, building the skeleton from the arrangement of the weighted bisectors. ([record](https://doi.org/10.1016/j.ipl.2017.12.001))
17. **Held, M., and Palfrader, P. (2016). Additively weighted straight skeletons** (arXiv 1604.03362). Studies skeletons where edges start their motion with an offset (additive weights) as well as at different speeds, with roofs of buildings as the application; it also surveys the earlier weighted work. ([preprint](https://arxiv.org/abs/1604.03362))

*How this list was made: each reference was checked against its publication record (publisher, DOI or an author's page) on 2026-12-13; the one-line summaries come from the papers' abstracts and from how later papers describe them, not from a full reading of every paper.*

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions

Every function takes its optional inputs as Name=Value pairs, with `FigNum` last: a figure number plots the result, `FigNum=-1` runs in fast mode (no input checks, no plot). The older positional form (`..., fig_num)`) still works for existing code. Each function's header explains its inputs and outputs, and its test script (`script_test_fcn_VSkel_<name>.m`) shows worked examples.

**The main functions**
* `fcn_VSkel_polytopeFindVertexSkeleton` - finds the vertex skeleton: the cut distance of every event, and the pieces at every depth; a third output, `flatCut`, is the cut at which no area is left. A detailed outline of 1000 corners takes about 2 s.
* `fcn_VSkel_polytopeShrinkFromEdges` (and `_fast`) - the shape after a given cut, one polytope per piece; reuses a skeleton found earlier.
* `fcn_VSkel_polytopeCleanLoops` - cleans up the input (section 4).
* `fcn_VSkel_animateVertexSkeleton` - an animated GIF of the shrinking (the animations above). Options: `FrameCuts` (any list of cuts; a negative cut grows the shape outward, by any amount), `ShowLeftovers`, and the label options below.
* `fcn_VSkel_plotVertexSkeleton` - plots a skeleton. Options: `VertexLabels`, `EdgeLabels` (labels on the original shape).
* `fcn_VSkel_plotLabels` - labels a shape drawn at a cut: corners V₁, V₂, ... (`VertexLabels`), edges E₁, E₂, ... (`EdgeLabels`), each `true` or a style structure, and the cut c and expansion e (`CutLabel`, `CutLabelFormat`, `ExpansionZeroCut`); `LabelTracking` keeps the labels on the original shape or lets them ride on the shrinking one, and `LabelShrink` makes riding labels smaller as the shape shrinks. See its help for every option.
* `fcn_VSkel_storeSkeleton`, `fcn_VSkel_shapeAtCut` - a skeleton found once, stored with each stretch's outlines chained (`storeSkeleton`), then the shape at any cut in one multiply-add (`shapeAtCut`): closed loops with a NaN row between them, ready for `plot` or `fill`. This is the fast reuse of a mapped site's skeleton (menu demos 7 and 8).
* `fcn_VSkel_shapeAtCutDirect` - the shape at one cut, straight from its loops, without finding the skeleton. Faster for up to about five cuts of a shape; for more, find and store the skeleton once. Menu demo 14.
* `fcn_VSkel_decomposeToConvex` - cuts a non-convex shape, holes included, into convex pieces that touch each other. The cuts start at the inward corners and need only the skeleton's first step. `CutStyle` chooses among four ways, all valid: `'paths'`, `'bisectors'`, `'walls'`, `'pairs'` (usually the fewest pieces). Menu demo 13.
* `fcn_VSkel_skeletonOfPieces` - the skeleton of the whole shape, as a list of paths, from its convex pieces, each solved by itself. About 10 times faster than all at once on a long map of 600 corners, but slower on a compact shape such as a star. `GlueStyle` chooses which walls each piece counts; only the default, `'reach'`, gives the whole shape's skeleton on every shape.
* `fcn_VSkel_movingCornersFromLoops`, `fcn_VSkel_movingCornersAtCut`, `fcn_VSkel_movingCornersToSkeleton` - the skeleton of a long shape, such as a building's or a warehouse's map, much faster (about 3 times at 200 corners, 10 times at 1100). `FromLoops` gives a compact list of moving corners, about 1 MB for a map of 10,000 corners; `AtCut` gives the outline at any one cut from it; `ToSkeleton` turns it into the usual skeleton, for routes, pruning and plots. On compact shapes, such as a star or a bush, they are slower: use `fcn_VSkel_polytopeFindVertexSkeleton` there.
* `fcn_VSkel_predictChange` - where an edit to a shape can change its skeleton, without finding either skeleton. Menu demo 12.
* `fcn_VSkel_fieldBuild`, `fcn_VSkel_fieldAtValue` - a field of separate shapes, each with its own skeleton found once (`fieldBuild`), then the whole field at one value (`fieldAtValue`): every shape cut by the same amount (`Alignment='cut'`, thin shapes vanish first), or every shape grown from its own seed by the same amount (`Alignment='expansion'`). Where shapes meet, `Contact` lets them overlap (the default), merge, merge into one new skeleton, or stop the whole field; outputs list which shapes touch. Past its original outline a shape grows through the open space around it, for any amount. Menu demo 10.
* `fcn_VSkel_animateField` - a field at many values, one frame each, in a figure or saved as a GIF.
* `fcn_VSkel_shapeAtExpansion` - one shape grown from its seed by an expansion e; with `PruneDepths=N`, from its skeleton without its first N stretches of cut (used in a study; to prune whole branches, use the next function).
* `fcn_VSkel_shapeFromPrunedSkeleton` - a simpler shape: the outer branches of the skeleton are pruned `Levels` times (one level is every branch from a corner to the first junction), and the shape is rebuilt from the rest, with sharp corners and flat ends.
* `fcn_VSkel_openSpaceSkeleton` - how a shape grows outward, for any amount: the skeleton of the open space around it, stored so that `fcn_VSkel_shapeAtCut` reads the grown shape from it.
* `fcn_VSkel_outwardSkeleton` - the same growth in the form of a skeleton, for cuts below 0; the animation and the labels use it to draw and number a grown shape.
* `fcn_VSkel_polytopeFindWeightedSkeleton` - the weighted straight skeleton: each wall moves at its own speed (section 5), also for shapes with holes (a cell array of loops, with one list of weights per loop). Each piece also says which wall every edge lies on (`wallIndex`) and the weight it moves at (`wallWeight`). Options: `Weights`, `ParallelWeightRule`; a third output, `skeletonInfo`, says whether the run stayed in the cases known to work.
* `fcn_VSkel_pruneVertexSkeleton` - removes dead-end branches of a skeleton, leaving its middle corridors, for example the walkway around the pillars of a warehouse; a fourth output, `clearances`, gives how far each path is from the nearest wall.
* `fcn_VSkel_findHallwayRoute` - a route for a round robot from a start to a goal, along the hallways of a skeleton: only through hallways it fits, at least its radius from every wall. If there is no route, it says why. Options: `RobotRadius`, `LeaveWhenGoalSeen`. Menu demo 15.
* `fcn_VSkel_loadTestShape` - named test shapes, each made to cause particular events, and random shapes from a seed. `fcn_VSkel_loadTestShape('list')` lists them. `'rooms and hallways'` is a map of any length (`NumRooms`).
* `fcn_VSkel_demoPanels` - shows a demo as panels in one figure: it plays by itself, with buttons (and keys) to step back and forward, pause, play slower or faster, jump along a progress bar and close, and a "Panel 3 of 9, step 7 of 52" count so a reader can be pointed to an exact place (used by the menu demos). It comes from the IVSG Templates repo (template v1.10), as do `fcn_VSkel_demoMenu` (the menu of demos, in its own figure) and `fcn_VSkel_demoIcon` (the buttons' drawn icons).

**The steps of the skeleton** (called by `fcn_VSkel_polytopeFindVertexSkeleton`; useful for understanding or debugging it)
* `fcn_VSkel_polytopeFindUnitDirectionVectors` - the inward direction of each wall, and how each corner moves per meter of cut.
* `fcn_VSkel_polytopeFindMaxEdgeCut` - the cut at which each edge vanishes.
* `fcn_VSkel_findCornerWallHits` - the cut at which each corner lands on each wall, all at once.
* `fcn_VSkel_polytopeFindEnclosedSpheres`, `fcn_VSkel_findEdgePermutations` - the same as a list for each corner, and a second method to compare with (used in debug mode).
* `fcn_VSkel_polytopeFindMinimumEnclosedSphere` - the next event: the smallest of those cuts (used in debug mode; the skeleton itself keeps each corner's next landing from one event to the next).
* `fcn_VSkel_polytopeMergeIntersectingVertices` - rebuilds the shape at an event (merges, splits and joins).

**The first step only** (no event is searched for; used by the convex pieces, the direct cut and the prediction)
* `fcn_VSkel_findFirstStep` - how every wall and corner starts to move, and which corners point inward.
* `fcn_VSkel_findInwardPaths` - where each inward corner's path runs and stops, and how far each wall's strip reaches.
* `fcn_VSkel_wallHeights` - how far each wall must move in to reach any given point.

**Support functions**
* `fcn_VSkel_polytopeFacesFromLoops`, `fcn_VSkel_polytopeLoopsFromFaces` - convert between closed loops and `Vertices` + `Faces`.
* `fcn_VSkel_fillPolytopeFieldsFromVertices`, `fcn_VSkel_polytopeFillStructureFromVertices` - fill polytope structures from their corners.
* `fcn_VSkel_polytopeCentroidAndArea`, `fcn_VSkel_polytopeFindVertexAngles` - centroid, area and corner angles.
* `fcn_VSkel_polytopeFirstOutwardCut` - how far a shape can be grown outward (a negative cut) before its corners change: a wall shrinks to nothing, or two parts of the outline meet.
* `fcn_VSkel_plotPolytopes`, `fcn_VSkel_plotPolytopeDetails` - plotting.
* `fcn_VSkel_checkInput` - the input check every function uses, written to sit in an `arguments` block (for example `vertices {fcn_VSkel_checkInput(vertices,'2column_of_numbers')}`); about a microsecond a call.
* `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex`, `fcn_VSkel_plotVertexSkeleton_2DConvex` - an older, faster method for convex shapes only.

### Plotting and animation options

One example call for each option, on the two rooms of the test shapes (`loops = fcn_VSkel_loadTestShape('two rooms'); [cuts, skeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);`). Menu demo 9 shows them all, step by step.

* Plot the skeleton with the original corners and walls labelled: `fcn_VSkel_plotVertexSkeleton(cuts, skeleton, VertexLabels=true, EdgeLabels=true, FigNum=1);`
* Label a shape drawn at one cut, with the cut and expansion line below: `fcn_VSkel_plotLabels(cuts, skeleton, 0.4, VertexLabels=true, CutLabel='both', FigNum=2);`
* Animate, labels held on the original shape: `fcn_VSkel_animateVertexSkeleton(cuts, skeleton, LabelTracking='original', VertexLabels=true, EdgeLabels=true, CutLabel='both', FigNum=3);`
* Animate, labels riding on the shrinking shape and getting smaller with it: `fcn_VSkel_animateVertexSkeleton(cuts, skeleton, LabelTracking='inherit', LabelShrink=true, VertexLabels=true, FigNum=4);`
* Animate from a negative cut (the shape grown outward first) to past the last event: `fcn_VSkel_animateVertexSkeleton(cuts, skeleton, FrameCuts=linspace(-0.6, 3.3, 60), ShowLeftovers=true, CutLabel='both', CutLabelFormat='worded', FigNum=5);`

Each function's help lists every option and its default; `Documents/Documentation_VertexSkeleton_labelOptions.md` explains how the labels were designed.

![Animated: the two rooms shrink inside fixed corner and edge labels; below the drawing, the c and e line counts c up and e down without changing width.](Images/VSkel_labels_animateOriginal_W020.gif)

![Animated: the shape starts grown outward, shrinks to its original outline, its neck closes and it splits; merged corners take the smallest number; past the last event only the c and e line remains, with a negative expansion.](Images/VSkel_labels_animateInherit_W020.gif)

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- USAGE EXAMPLES -->
## Usage

### General Usage

Each of the functions has an associated test script, using the convention

```sh
script_test_fcn_VSkel_fcnname
```

where `fcnname` is the function name as listed above. As well, each function has a header with its inputs and outputs: type `help fcn_VSkel_fcnname`. A typical use:

```matlab
% A rectangle with a hole: outer loop counter-clockwise, hole clockwise,
% each closed (first corner repeated at the end)
shape = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};

% Find the vertex skeleton, and plot it in figure 1
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shape, FigNum=1);

% Save an animation of the shrinking
fcn_VSkel_animateVertexSkeleton(cut_distance, vertexSkeleton, GifFile='ring.gif');
```

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

### Examples

1. Run the main script to set up the workspace and see the demos:

   ```sh
   script_demo_VSkel
   ```

   It opens a menu of fifteen demos, in its own figure: click a demo, or press Enter to run the next one not yet shown. The demos are a short course, in order. Each plays by itself, then waits; the buttons along the bottom of its figure step back and forward, pause, play slower or faster, jump along the progress bar, and close the demo, and the text at the top says where you are ("Panel 3 of 11, step 42 of 51"). Each has an explanation of what to notice, panel by panel:

   1. What the skeleton is, on a convex shape: [explanation](Documents/Documentation_VSkel_DemoExplanation_convex.md)
   2. Non-convex shapes: inward corners, splits and lines: [explanation](Documents/Documentation_VSkel_DemoExplanation_nonconvex.md)
   3. Shapes with holes: [explanation](Documents/Documentation_VSkel_DemoExplanation_holes.md)
   4. Fixing poorly drawn outlines and holes: [explanation](Documents/Documentation_VSkel_DemoExplanation_cleanup.md)
   5. Finding the walkway by pruning the skeleton, in three buildings: [explanation](Documents/Documentation_VSkel_DemoExplanation_walkway.md)
   6. The weighted skeleton: [explanation](Documents/Documentation_VSkel_DemoExplanation_weighted.md)
   7. Timing: a robot probing a field of bushes, finding the skeletons again against reusing them: [explanation](Documents/Documentation_VSkel_DemoExplanation_timing.md)
   8. The skeleton, `polybuffer` and an eroded image, on a floor plan and a bush: do they give the same shape, which is faster without and with the skeleton found beforehand, and which finds the cut where a shape splits: [explanation](Documents/Documentation_VSkel_DemoExplanation_methods.md)
   9. Labels: which corner is which, the cut and expansion line, growing outward: [explanation](Documents/Documentation_VSkel_DemoExplanation_labels.md)
   10. A field of shapes, cut or grown by one distance together, and where they meet: [explanation](Documents/Documentation_VSkel_DemoExplanation_fields.md)
   11. How a skeleton's time grows with corners and convexity, predicted and measured: [explanation](Documents/Documentation_VSkel_DemoExplanation_scaling.md)
   12. A local change to a shape changes its skeleton only nearby, and where is known beforehand, on a long map of rooms and hallways: [explanation](Documents/Documentation_VSkel_DemoExplanation_locality.md)
   13. Non-convex shapes cut into convex pieces, guided by the inward corners; how much of the original skeleton each piece's own skeleton holds; the whole skeleton from the pieces, and the time it saves: [explanation](Documents/Documentation_VSkel_DemoExplanation_convexPieces.md)
   14. The shape at one cut, straight from its walls, with no skeleton: how, and when it is faster: [explanation](Documents/Documentation_VSkel_DemoExplanation_directCut.md)
   15. A robot's way through a building: a potential field gets stuck, the skeleton's hallways do not: [explanation](Documents/Documentation_VSkel_DemoExplanation_potentialFields.md)

   To open a demo at the panel an explanation names, after `script_demo_VSkel` has run once:

   ```matlab
   demoStartPanel = 6; script_demo_VSkel_holes
   ```

2. Run any of the test scripts to see the many cases each function is tested on, for example:

   ```sh
   script_test_fcn_VSkel_polytopeFindVertexSkeleton
   ```

3. Before a release, the main script's section "Check if repo is ready for release" runs every test script.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

## Future Work

* **Very large outlines** (100,000 corners and more, such as a bush with every leaf): skeletons found region by region, only as deep as a robot can push.
* **3D and higher dimensions:** in a separate repository; its starting code is set aside in `Archive3D/`. The output form (`Vertices` + `Faces`) is chosen so that the same fields carry over to polyhedra.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

## Major release versions

This code is still in development (alpha testing).

* **VSkel_2026_12_27** - skeletons of long maps 3 to 10 times faster, from a compact list of moving corners; a shape grown outward is drawn right however far it grows; merged weighted walls show their merged weight; the demos' newer player and menu.
* **VSkel_2026_12_26b** - much faster skeletons on detailed shapes; rooms with several pillars and almost symmetric shapes no longer stop with an error; weighted skeletons with holes; convex pieces, hallway routes, the shape at one cut and the reach of a change as new functions; menu demos 11 to 15.
* **VSkel_2026_12_26** - almost symmetric shapes no longer hang or give wrong skeletons; fields of shapes (menu demo 10); the demos' new navigator and menu figure; the true clearance and the cut at which a shape is flat as outputs.
* **VSkel_2026_12_16b** - standalone: needs nothing but MATLAB (no DebugTools, PathClass or GeometryClass; the demo sets itself up); 2D only, the 3D code set aside in `Archive3D/`; inputs checked by `fcn_VSkel_checkInput`; skeletons about a third faster; label numbers of walls on one line fixed.
* **VSkel_2026_12_16** - the weighted skeleton's known-to-work zone (parallel walls merged by a rule, `skeletonInfo`), stored skeletons as library functions, menu demo 9 (labels), a faster edge cut without PathClass, four small fixes.
* **VSkel_2026_12_15** - menu demos 7 and 8, labels for plots and animations, IVSG BOOTSTRAP v1.5.
* **VSkel_2026_12_14b** - a fix: a fresh clone installs and runs whatever its folder is called (the installer from DebugTools_2026_12_14), and the README's installation steps and troubleshooting cover the two install errors seen with VSkel_2026_12_14.
* **VSkel_2026_12_14** - the first release on the IVSG template: 2D vertex skeletons of convex and non-convex shapes, with holes, cleaned-up input, the weighted skeleton for one loop, pruning to find walkways, animations, and six menu demos with explanations. Details in the release notes below.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

## Release notes

### VSkel_2026_12_27

**2026_12_27, by Sean Brennan (drafted with Claude)**
* Skeletons of long shapes, such as the map of a building or a warehouse, are much faster: about 3 times at 200 corners, 7 at 550 and 10 at 1100. New `fcn_VSkel_movingCornersFromLoops` gives the skeleton as a compact list of moving corners (about 1 MB for a map of 10,000 corners); `fcn_VSkel_movingCornersAtCut` gives the outline at any one cut from it; `fcn_VSkel_movingCornersToSkeleton` turns it into the usual skeleton, the same event for event, for routes, pruning, storing and plots. On compact shapes, such as a star or a bush, they are slower than `fcn_VSkel_polytopeFindVertexSkeleton`: use that one there (section 10 of `Documents/Documentation_VertexSkeleton_research_convexPieces.md`)
* A single shape grown outward (a negative cut) is drawn and labelled right however far it grows, in `fcn_VSkel_animateVertexSkeleton` and `fcn_VSkel_plotLabels`. Before, its outline crossed itself past the first outward event, with a warning. New `fcn_VSkel_outwardSkeleton` gives this growth in the form of a skeleton
* What looks different when growing outward: exactly at an event, the shape is drawn as it is just after it; separate pieces that grow into each other join
* Fixed (B047): a shape whose outline touches itself at a point grew wrongly from the start, with no warning
* Weighted skeletons: each piece now gives the weight every edge moves at (`wallWeight`), and `WeightColors` uses it. Before, two parallel walls merged into one were coloured by the first wall's weight
* The demos' player and menu are those of the IVSG Templates repo's v1.10: the menu's Close button works while a demo runs, a demo opens beside the menu, and every step starts with a clean plot. One slowdown in it is fixed here (B048). Menu titles are shorter, so each fits its row
* Known limits: a weighted shape grown outward is exact only up to its first outward event, and warns past it; the new functions for long shapes take no weights, and stop with an error on the rare, almost symmetric shapes that rounding spoils

### VSkel_2026_12_26b

**2026_12_26b, by Sean Brennan (drafted with Claude)**
* Much faster on detailed shapes: an outline of 200 corners takes about 0.2 s instead of 16 s, and one of 1000 corners about 2 s. Every corner is tested against every wall at once (`fcn_VSkel_findCornerWallHits`), and each corner's next landing is kept between events. New option `ReuseHitsFrom` (section 3b of `Documents/Documentation_VertexSkeleton_research_speed.md`)
* Fixed (B040): a corner far from a wall that has just shrunk to nothing no longer counts as landing on it
* Fixed (B041): the output `clearances` of `fcn_VSkel_pruneVertexSkeleton` was too small near inward corners, such as those of pillars (never too large). It is now the distance to the nearest wall at each end of a path
* Fixed (B043): rooms with three or more pillars that meet each other before they meet the outer walls stopped with the error `VSkel:holeWithoutOuter` or `VSkel:noNextEvent`. Any number of holes can now join at one event
* Fixed (B039): some almost symmetric shapes (stars, plus shapes, pillars set round a centre, with corners off by about a billionth of the size) stopped with `VSkel:noNextEvent` or lost a corner with no message
* Fixed (B044): the weighted skeleton stopped with `VSkel:weightedNoEvent` on some rooms with several pillars
* Fixed (B042): the weighted skeleton of one loop very far from the origin (past 20,000 times its size) could be wrong with no message; it now warns, as it does for several loops. Move such a shape near the origin first
* Fixed (B045): about 1 in 400 plus shapes with corners off by a billionth to a millionth of the size stopped with an error, or gave a flat cut that was too large with no message; some rooms with needle-like holes lost up to 1 percent of their area at one event. A piece narrower than 1e-8 of the shape's size is now given as the line segments it has shrunk to, as for the exact shape, so the last cut of an almost symmetric shape can be larger than before
* New check (B046): the skeleton now checks that the area just before and just after every event is the same. Where rounding has spoiled it (seen only in rooms with needle-like holes that all point at one place), it is found again with every corner moved by about a billionth of the shape's size, with the warning `VSkel:cornersMoved`. The result is then that of a shape this close to the one given
* The weighted skeleton takes shapes with holes: `fcn_VSkel_polytopeFindWeightedSkeleton` with a cell array of loops, and one list of weights per loop. One-loop results are unchanged; the error `VSkel:weightedHoles` is gone. Menu demo 6 shows two examples with pillars
* New `fcn_VSkel_findHallwayRoute`: a route for a round robot along the hallways of a skeleton; menu demo 15 shows it against a potential field, which gets stuck
* New `fcn_VSkel_shapeAtCutDirect`: the shape at one cut without finding the skeleton; menu demo 14 shows how, and when it is faster
* New `fcn_VSkel_decomposeToConvex`: a non-convex shape as convex pieces, cut in one of four ways; and `fcn_VSkel_skeletonOfPieces`: the whole skeleton from the pieces, much faster than all at once on long shapes, slower on compact ones (menu demo 13)
* New `fcn_VSkel_predictChange`: where an edit can change the skeleton, known without finding it (menu demo 12)
* New `fcn_VSkel_findFirstStep`, `fcn_VSkel_findInwardPaths`, `fcn_VSkel_wallHeights`: the skeleton's first step only, which the functions above are built on
* New test shape `'rooms and hallways'`, a map of any length
* New menu demo 11: how the time grows with corners and convexity. The menu's last five demos are in a new order
* No dashed or dotted lines in the menu demos any more
* Three studies in `Studies/`: convex pieces, updating a skeleton after an edit, and potential fields

### VSkel_2026_12_26

**2026_12_26, by Sean Brennan (drafted with Claude)**
* Fixed (B037, reported by MapGenClassLibrary): almost symmetric shapes, such as a turned L with rounded corners, made `fcn_VSkel_polytopeFindVertexSkeleton` run forever, and some gave points outside the shape with no warning. If rounding ever leaves a piece with no next event, the function now stops with the error `VSkel:noNextEvent`
* Fixed (B038, reported by MapGenClassLibrary): `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex` stopped at some turned right angles
* Fixed (B036): `fcn_VSkel_polytopeFirstOutwardCut` also finds two parts of one outline growing into each other
* New output `clearances` of `fcn_VSkel_pruneVertexSkeleton`: the distance to the nearest wall. The cut is not that distance after two parallel walls meet, as its help said before (B034)
* New output `flatCut` of `fcn_VSkel_polytopeFindVertexSkeleton` (third) and `..._2DConvex` (fourth): the cut at which no area is left. A 2 x 1 rectangle is flat at 0.5, while its last cut is 1
* Growing a shape outward for any amount: `fcn_VSkel_openSpaceSkeleton` finds the skeleton of the open space around it, since the shape grows exactly as that space shrinks
* Simpler shapes: `fcn_VSkel_shapeFromPrunedSkeleton` prunes whole branches of the skeleton and rebuilds the shape from the rest, with flat ends
* Fields of shapes: `fcn_VSkel_fieldBuild`, `fcn_VSkel_fieldAtValue`, `fcn_VSkel_animateField`, and `fcn_VSkel_shapeAtExpansion`; menu demo 10, which ends with a visual summary and prints its calls to copy
* The demos play in the Templates repo's navigator, and the menu is a figure; demo 9's summary panel is rebuilt as four labelled tiles
* Checked: every test script (896 cases), every menu demo, 450 random shapes, and 1644 almost symmetric shapes; the 70 stored test shapes keep their cuts. Finding a skeleton takes about 20% longer than before

### VSkel_2026_12_16b

**2026_12_15c, by Sean Brennan (drafted with Claude)**
* Standalone (W040, W041): the library and its demo need nothing but MATLAB. PathClass and GeometryClass are no longer used (their few uses are done inside the library); every input check is the library's own `fcn_VSkel_checkInput`, declared in each function's `arguments` block where the input is required (about 0.2 microseconds a call, against 28 for DebugTools' check); `script_demo_VSkel` puts the repo's folders on the path and runs its own menu instead of the IVSG bootstrap; the `Installer` folder is gone; `dependencies.json` stays, empty
* 2D only (W043): the 3D code is cut out of the eight functions that held it; whole copies of them, with their 3D tests, are set aside in `Archive3D/` (never on the path) for a future 3D repo. 3-column input now stops with an error that says so
* Faster (W038): `fcn_VSkel_polytopeFindEnclosedSpheres` solves all its three-wall systems at once instead of one at a time; the skeletons of the 65 test shapes take about 0.76 s instead of 1.12 s on the development computer (a snapshot), with the same results
* Fixed (B032): with `LabelTracking='inherit'`, walls on one line but in different places (two rooms' tops) keep their own numbers
* Checked: the skeletons of 165 shapes (65 test shapes, 100 random) are the same before and after these changes; every test script, every menu demo and 450 random shapes, on a fresh copy with nothing but MATLAB on the path

### VSkel_2026_12_16

**2026_12_15b, by Sean Brennan (drafted with Claude)**
* The weighted skeleton says where it is known to work (W017; `Documents/Documentation_VertexSkeleton_weightedLimits.md`): two walls of different weights on one straight line are merged into one wall, whose weight the new option `ParallelWeightRule` sets (`'average'`, the default, `'max'` or `'min'`), instead of an error; a third output, `skeletonInfo`, gives `Zone` (`'works'` or `'uncertain'`) and lists every merge, every pair of nearly parallel walls of different weights (under 1 degree, also warned about) and every head-on squeeze of walls of different weights
* `fcn_VSkel_storeSkeleton` and `fcn_VSkel_shapeAtCut`: store a skeleton once, then get the shape at any cut in one multiply-add (moved out of menu demo 8, W032)
* Menu demo 9, labels: which corner and wall is which, the cut and expansion line, growing outward (W034)
* `fcn_VSkel_polytopeFindMaxEdgeCut` solves every edge at once, with the same results, and no longer calls PathClass (W033)
* Fixed: a repeated corner in `fcn_VSkel_fillPolytopeFieldsFromVertices` (B028); a wrong warning in the convex-only method (B029); `plot3` without z values (B030); face colours that depended on the open figure (B031)
* README section "Plotting and animation options"; the positional figure-number input is called `figNumPositional` inside the code (callers unchanged)
* From the run of 2026-12-15 (after VSkel_2026_12_15): every file on IVSG template v1.5 (W030); the sliver seen against polybuffer explained (one polybuffer call is not a wavefront, W029); 38 new test cases for lines no test ran (W014)

### VSkel_2026_12_15

**2026_12_14c, by Sean Brennan (drafted with Claude)**
* Menu demo 7, timing: a robot probing a field of bushes, finding the skeletons again against reusing them (W025; next release)
* Menu demo 8, methods: four questions for the skeleton, polybuffer and an eroded image (same shape? faster without and with pre-computing? which finds the first split?), on a floor plan and a bush (W025, D038)
* Clean-up repairs a loop that crosses itself, with a warning (B026); test shapes 'single bush' and 'random bush'
* IVSG BOOTSTRAP v1.5 copied verbatim from Templates_2026_12_14 (W028, B024): the folder is checked before the install; a Utilities DebugTools is used only if it holds the installer; no pause under -batch. The rest of this file is still main demo v1.4

**2026_12_15, by Sean Brennan (drafted with Claude)** (not in the demo's history at the time; added here from the release)
* Labels for the skeleton plots and animations: `fcn_VSkel_plotLabels` (corners V₁, V₂, ..., edges E₁, E₂, ..., and the cut and expansion; labels held on the original shape or riding on the shrinking one, merged corners keeping the smallest number; `LabelShrink`), with the same options in `fcn_VSkel_animateVertexSkeleton` and `fcn_VSkel_plotVertexSkeleton` (W020)
* `FrameCuts` in the animator: any list of cuts, negative ones growing the shape outward; `fcn_VSkel_polytopeFirstOutwardCut`
* `fcn_VSkel_plotVertexSkeleton` no longer prints vertex numbers at every depth (ask for labels with `VertexLabels=true`); thinner paths, dashed event outlines and a legend

### VSkel_2026_12_14b

**2026_12_14b, by Sean Brennan (drafted with Claude)**
* Fixed: on a fresh clone, `script_demo_VSkel` stopped before installing anything, with "Invalid use of operator." in `fcn_DebugTools_autoInstallRepos`, because git names the clone's folder after the repo, `ivsg-psu-PathPlanning_MapTools_VertexSkeleton`, and the installer could not use a folder name with minus signs. The `Installer` folder now holds the installer from DebugTools_2026_12_14, which can. Tested on a copy in such a folder, run twice (first install, then a run with the installed libraries).
* The README's installation steps clone into a folder named `VertexSkeleton`, and a Troubleshooting section covers both install errors seen with VSkel_2026_12_14 (the one above, and an old DebugTools left in `Utilities`).

### VSkel_2026_12_14

**2026_12_11, by Sean Brennan (drafted with Claude)**
* Moved the main script `script_demo_VSkel.m` to the IVSG template, release v1.4 (main demo v1.4, bootstrap v1.3), from Errata_MATLAB_Templates:
  * The 2023 zip installer and its list of pinned library zips are replaced by the IVSG BOOTSTRAP block, the `Installer` folder, and `dependencies.json` (PathClass and GeometryClass: the libraries the functions call; GetUserInputPath and PlotRoad are no longer installed, as no function calls them).
  * Settings moved to "Settings for this repo (EDIT HERE)"; the PlotRoad settings are kept, commented out, under "Settings for installed libraries (EDIT HERE)".
  * The demo code moved to `DemoScripts/`, run from the demo menu at the end of the main script; the placeholder vertexSkeleton structure (dummy numbers) was removed.
  * `DemoScripts` added to the folders put on the path.
  * ExpectedRelease set to 2025b; the demo menu's memory file, `Data/answersSoFar_VSkel_demo.mat`, is git-ignored.
  * Tested 2026-12-11 in R2025b: install from an empty `Utilities` folder, the moved demo, and the menu.
* The file `fcn_VSkel_polytopeFindVertexSkeleton_2Dconvex.m` was renamed `..._2DConvex.m` to match its function name. `Functions/script_test_all_functions.m` removed: the main script's "Check if repo is ready for release" section does its job.

**2026_12_13, by Sean Brennan (drafted with Claude)**
* The 2D test failures that predated the migration fixed: every test script passes.
* Every function takes its options as Name=Value pairs (`FigNum` last); the older positional calls still work.
* Shapes with holes: holes as clockwise loops, joins and splits, pieces stored as `Vertices` + `Faces`; the clean-up of badly drawn input, `fcn_VSkel_polytopeCleanLoops`; named test shapes, `fcn_VSkel_loadTestShape`.
* Animated GIFs of the shrinking, `fcn_VSkel_animateVertexSkeleton`, with optional colours by wall weight.
* The weighted straight skeleton for one loop, convex or not, `fcn_VSkel_polytopeFindWeightedSkeleton`.
* Pruning a skeleton to its walkway, `fcn_VSkel_pruneVertexSkeleton`.
* The README rewritten: how the shrinking works, with animations, and the background literature.

**2026_12_14, by Sean Brennan (drafted with Claude)**
* Six demos on the main script's menu, a short course in order: the convex skeleton, non-convex shapes, holes, the clean-up of badly drawn input, the walkway found by pruning (three buildings: loops only, branches only, a loop and branches), and the weighted skeleton. Each has an explanation file, `Documents/Documentation_VSkel_DemoExplanation_<name>.md`, that cites its panels and steps.
* The demos show their work as panels, `fcn_VSkel_demoPanels`: back and forward buttons, slower and faster, and a panel and step count. The original shape is light gray, the shape at a cut blue, holes and the outside white; a piece squeezed to a line or a point is drawn as thick as the walls that made it.
* The older shrinkFromEdges demo was removed; the first demo shows `fcn_VSkel_polytopeShrinkFromEdges` instead.
* Two walkway test shapes added to `fcn_VSkel_loadTestShape`.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- CONTACT -->
## Contact

Sean Brennan - sbrennan@psu.edu

Project Link: [https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton](https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton)

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->
