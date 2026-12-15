# Archive3D: 3D code set aside for a future 3D repo

This folder is **not part of the VertexSkeleton library** and is **never put on the MATLAB path**. VertexSkeleton is a 2D library: it does not help 3D code, and it does not expect help from 3D code (Sean Brennan, 2026-12-15). The 3D work is to become a repo of its own later; this folder keeps the starting point for it.

## What is here
`Functions/` holds whole copies, as they were on 2026-12-15 (branch commit `ed82d19`, the state after release `VSkel_2026_12_16` plus the standalone work), of the eight functions that held 3D code, each with its test script:

| Function | Its 3D code |
|---|---|
| `fcn_VSkel_polytopeFindUnitDirectionVectors` | the 3D branches (face normals, edge traversal, unit cuts of 3D vertices) |
| `fcn_VSkel_plotPolytopeDetails` | 3D plotting (`plot3`, `quiver3`, z labels) |
| `fcn_VSkel_polytopeFillStructureFromVertices` | 3D structures (faces of cubes, pyramids) and their plots |
| `fcn_VSkel_findEdgePermutations` | the 3D branch of the permutation search |
| `fcn_VSkel_polytopeFindEnclosedSpheres` | 3-column inputs (the 3D case itself was never written: it stops with an error) |
| `fcn_VSkel_polytopeFindMaxEdgeCut` | 3-column inputs only |
| `fcn_VSkel_polytopeFindMinimumEnclosedSphere` | 3-column inputs only |
| `fcn_VSkel_polytopeMergeIntersectingVertices` | 3-column inputs only |

In the live library (`Functions/` at the repo root) the 3D code has been cut out of these functions, which now take 2D (N x 2) input only. The copies here are the full versions, 2D and 3D together.

## Using them later
- They call other functions of this library (for example `fcn_VSkel_checkInput`, `fcn_VSkel_polytopeCentroidAndArea`) as they were at that commit. The simplest start for the 3D repo: copy this folder and those functions at commit `ed82d19`, then rename them to the new repo's prefix.
- Their test scripts include the 3D test cases (cubes and pyramids in the FillStructure and UnitDirectionVectors test scripts, for example).
- Why the 3D code was set aside, and where it sat: `Documents/Documentation_VertexSkeleton_3Dstaging.md` section 2; decision D060 in `Documents/Claude/decisions.md`; card W043 in `Documents/Claude/work_queue.md`.

## Do not
- Do not add this folder to the path: its functions have the same names as the live 2D ones and would hide them.
- Do not edit these copies as part of VertexSkeleton work: they are a record, not code under maintenance.
