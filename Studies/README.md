# Studies

Research studies of the vertex skeleton, kept so their results can be rerun and checked. They are not part of the library: this folder is never on the MATLAB path, and nothing in `Functions/` calls it.

Each study writes its numbers (`.txt`, `.mat`) to a folder in the computer's temporary folder, `VSkel_Studies`, and its figures to the repo's `Images/` folder, where the results files embed them. Rerunning a study redraws those figures.

To run one, from MATLAB, with this repo's main demo run once first (it sets the path):

```matlab
run('<repo>/Studies/script_study_VSkel_pruneW046.m')
```

| Study | What it measures | Results file |
|---|---|---|
| `script_study_VSkel_lastEdgeBoxW045.m` | The skeleton's last edge as the major axis of an object's own bounding box | `Documents/Documentation_VertexSkeleton_research_lastEdge.md` |
| `script_study_VSkel_clearanceW046.m` | The cut against the true distance to the walls (bug B034) | `Documents/Documentation_VertexSkeleton_research_pruning.md` |
| `script_study_VSkel_pruneW046.m` | Pruned skeletons expanded back, seen by a camera at a distance | `Documents/Documentation_VertexSkeleton_research_pruning.md` |
| `script_study_VSkel_pruneLadderW046.m` | The ladder of shapes from pruning by significance | `Documents/Documentation_VertexSkeleton_research_pruning.md` |
| `script_study_VSkel_convexW047.m` | Cuts from the inward corners into convex pieces, and gluing their skeletons | `Documents/Documentation_VertexSkeleton_research_convexPieces.md` |
| `script_study_VSkel_convexTimeW047.m` | The time the convex-pieces method takes | `Documents/Documentation_VertexSkeleton_research_convexPieces.md` |
| `script_study_VSkel_neighbourClipW055.m` | Convex pieces clipped by the walls that can reach them, against the library's skeleton event by event (needs no demo run first) | `Documents/Documentation_VertexSkeleton_research_convexPieces.md`, section 6 |
| `script_study_VSkel_localityW048.m` | How far a local edit's changes to the skeleton reach | `Documents/Documentation_VertexSkeleton_research_locality.md` |
| `script_study_VSkel_localUpdate.m` | Updating a skeleton after an edit instead of finding it again: is it exact, and how much work does it save | `Documents/Documentation_VertexSkeleton_research_locality.md`, sections 6 and 7 |
| `script_study_VSkel_potentialFieldsW057.m` | Whether the skeleton's hallways get a stalled potential field to its goal, against random escapes, following the hallways alone, and a Voronoi graph | `Documents/Documentation_VertexSkeleton_research_potentialFields.md` |

Helpers: `fcn_VSkel_studyDrawnShapes.m` (the five drawn outlines, from `fcn_VSkel_loadTestShape`), `fcn_VSkel_studyConvexGlue.m` (the gluing step of the convex-pieces study), `fcn_VSkel_studyLocalUpdate.m` (the event simulator of the local update study).

`fcn_VSkel_studyLocalUpdateDemoData.m` turns the results of `script_study_VSkel_localUpdate.m` into `Data/demoData_VSkel_localUpdate.mat`, which menu demo 13 shows. Run it again after the study has changed.

`script_study_VSkel_localUpdate.m` was written on 2026-12-26 (card #4) and does not need the main demo run first. `setenv('VSKEL_STUDY_QUICK','1')` before it gives a short trial that draws no figures.

The scripts were moved here on 2026-12-17 (Sean's Q172 A, D069) from Claude's work folder; only their paths changed.
