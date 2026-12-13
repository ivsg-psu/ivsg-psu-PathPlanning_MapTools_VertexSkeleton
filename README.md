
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
      </ul>
    </li>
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

The goal, in order: complete and well-tested operations in 2D first; then 3D and higher dimensions, possibly in a separate repository.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB 2025b or higher. Why? The code uses Name=Value arguments and `arguments` blocks throughout.

2. Clone the repo
   ```sh
   git clone https://github.com/ivsg-psu/ivsg-psu-PathPlanning_MapTools_VertexSkeleton
   ```
3. Run the main code in the root of the folder (`script_demo_VSkel.m`). The first time, it downloads the libraries this code needs into a `Utilities` folder and puts them, and this repo's own folders, on the MATLAB path. It needs internet access the first time.
4. Confirm it works! `script_demo_VSkel` ends with a menu of demos; pick one and watch its figure.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
### Directories
The following are the top level directories within the repository:
<ul>
	<li>/Functions folder: Every function, each with its own test script beside it (<code>script_test_fcn_VSkel_...m</code>).</li>
	<li>/DemoScripts folder: Demos run from the main demo's menu, each showing its work in one narrating figure.</li>
	<li>/Data folder: Data files used by the demos and tests.</li>
	<li>/Documents folder: Design documents (<code>Documentation_VertexSkeleton_...md</code>) and slide decks describing the library.</li>
	<li>/Images folder: The images and animations in this README.</li>
	<li>/Installer folder: The installer the main demo uses to download the libraries.</li>
	<li>/Utilities folder: The downloaded libraries (made by the main demo; not in git).</li>
</ul>

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

### Dependencies

* [Errata_Tutorials_DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools) - The DebugTools repo is used for the initial automated folder setup, and for input checking and general debugging calls within subfunctions.
* [PathPlanning_PathTools_PathClassLibrary](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - path and intersection functions.
* [PathPlanning_GeomTools_GeomClassLibrary](https://github.com/ivsg-psu/PathPlanning_GeomTools_GeomClassLibrary) - geometry functions (circles, planes).

The list lives in `dependencies.json` at the repo root; `script_demo_VSkel` installs the latest release of each into `./Utilities/`, so there is nothing to install by hand.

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

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions

Every function takes its optional inputs as Name=Value pairs, with `FigNum` last: a figure number plots the result, `FigNum=-1` runs in fast mode (no input checks, no plot). The older positional form (`..., fig_num)`) still works for existing code. Each function's header explains its inputs and outputs, and its test script (`script_test_fcn_VSkel_<name>.m`) shows worked examples.

**The main functions**
* `fcn_VSkel_polytopeFindVertexSkeleton` - finds the vertex skeleton: the cut distance of every event, and the pieces at every depth.
* `fcn_VSkel_polytopeShrinkFromEdges` (and `_fast`) - the shape after a given cut, one polytope per piece; reuses a skeleton found earlier.
* `fcn_VSkel_polytopeCleanLoops` - cleans up the input (section 4).
* `fcn_VSkel_animateVertexSkeleton` - an animated GIF of the shrinking (the animations above).
* `fcn_VSkel_plotVertexSkeleton` - plots a skeleton.
* `fcn_VSkel_loadTestShape` - named test shapes, each made to cause particular events, and random shapes from a seed. `fcn_VSkel_loadTestShape('list')` lists them.

**The steps of the skeleton** (called by `fcn_VSkel_polytopeFindVertexSkeleton`; useful for understanding or debugging it)
* `fcn_VSkel_polytopeFindUnitDirectionVectors` - the inward direction of each wall, and how each corner moves per meter of cut.
* `fcn_VSkel_polytopeFindMaxEdgeCut` - the cut at which each edge vanishes.
* `fcn_VSkel_polytopeFindEnclosedSpheres`, `fcn_VSkel_findEdgePermutations` - the cut at which each corner would touch each other wall.
* `fcn_VSkel_polytopeFindMinimumEnclosedSphere` - the next event: the smallest of those cuts.
* `fcn_VSkel_polytopeMergeIntersectingVertices` - rebuilds the shape at an event (merges, splits and joins).

**Support functions**
* `fcn_VSkel_polytopeFacesFromLoops`, `fcn_VSkel_polytopeLoopsFromFaces` - convert between closed loops and `Vertices` + `Faces`.
* `fcn_VSkel_fillPolytopeFieldsFromVertices`, `fcn_VSkel_polytopeFillStructureFromVertices` - fill polytope structures from their corners.
* `fcn_VSkel_polytopeCentroidAndArea`, `fcn_VSkel_polytopeFindVertexAngles` - centroid, area and corner angles.
* `fcn_VSkel_plotPolytopes`, `fcn_VSkel_plotPolytopeDetails` - plotting.
* `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex`, `fcn_VSkel_plotVertexSkeleton_2DConvex` - an older, faster method for convex shapes only.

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

2. Run any of the test scripts to see the many cases each function is tested on, for example:

   ```sh
   script_test_fcn_VSkel_polytopeFindVertexSkeleton
   ```

3. Before a release, the main script's section "Check if repo is ready for release" runs every test script.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

## Future Work

* **Faster clean-up:** MATLAB's `polyshape`, used by the clean-up when a hole is not wholly inside, is slow; a hand-coded replacement is planned.
* **More outside checks:** comparing the skeleton against image erosion and against `polybuffer` with round corners, and a code coverage report to find code no test reaches.
* **3D and higher dimensions:** the output form (`Vertices` + `Faces`) is chosen so that the same fields carry over to polyhedra; this work starts once 2D is complete, possibly in a separate repository.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#pathplanning_maptools_vertexskeleton">Back to top</a>

***

## Major release versions

This code is still in development (alpha testing)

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
