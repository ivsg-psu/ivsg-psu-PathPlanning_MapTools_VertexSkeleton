# Design: staging the 3D code in its own folder (W036, Q101)

*How the library's 3D code moves into a folder named for 3D work without leaving it orphaned when the 2D code changes. Words: a **3D branch** is code inside a function that runs only for 3-column vertices; a **2D path** is code every 2D skeleton runs through.*

**Status:** SUPERSEDED, 2026-12-15 11:34 (D060). Sean, 11:29: "The goal of this code set is not to help 3D code, nor to expect help from 3D code. Any 3D codes in this repo should be intentionally set aside with the intent to create a new repo later." So none of the options in section 3 is taken: the 3D branches are cut out of the 2D functions, and whole copies of today's files go to `Archive3D/`, off the path (Q134 B, Q138 A; card W043). Section 2's survey is still the list of where the 3D code is.

## Review now
(nothing)

## 1. What it is for

**(User to Claude)** Sean, Q101 (2026-12-15, D048): "Stage into a folder explicitly named for 3D work, ensuring that the functions that are callers and dependents are noted so that changes to function IO definitions are mirrored during fixes into the 3D work where possible, so that the 3D codes are not orphaned via edits to the 2D codes".

## 2. What the survey found (2026-12-15 05:27)

Method: a MATLAB text search (L004) over every `.m` file in `Functions/`, `DemoScripts/`, `Data/` and the main demo, for 3D markers in code lines (`3==dimension`, `2or3column`, `plot3`, `quiver3`, `(:,3)`, `zlabel`, ...), and every caller of each function. Script `Project_VertexSkeleton\scratch\claudeRun_survey3D_W036.m`, log `survey3D_W036.txt`. Each line below was checked by reading the code; `(:,3)` in EnclosedSpheres (a column of a solution table) and MaxEdgeCut (the z part of a 2D cross product) are not 3D and are left out.

**No function is 3D-only.** The 3D code is branches inside functions the 2D skeleton also runs:

| Function | 3D code | On the 2D path? | 3D state |
|---|---|---|---|
| `fcn_VSkel_polytopeFindUnitDirectionVectors` | branches at lines 361, 517-528, 633-824 | yes (every skeleton step) | runs for some shapes; a cube stops ("Edge found in 3D that has no matching reverse traversal", B030 probe) |
| `fcn_VSkel_plotPolytopeDetails` | lines 372, 490, 520-525, 681, 752-766, 795 | plotting only | 3D vertices stop at `error('Need to fix this.')` (B030) |
| `fcn_VSkel_polytopeFillStructureFromVertices` | lines 399, 426, 432 | no (3D structures and plots) | TEST cases 20003-20008 build 3D structures (cubes, pyramids) and pass |
| `fcn_VSkel_findEdgePermutations` | lines 500-567 | yes (via EnclosedSpheres) | has a 3D branch |
| `fcn_VSkel_polytopeFindEnclosedSpheres` | line 347 | yes (78% of the skeleton's time) | `error('3D case not yet coded for filling in edges')` |
| `fcn_VSkel_polytopeFindMaxEdgeCut`, `..._MinimumEnclosedSphere`, `..._MergeIntersectingVertices` | accept 3 columns in their input checks only | yes | stop later ("not yet coded for anything other than 2D") |

So "move the 3D code to a 3D folder" cannot mean moving files: every file holding 3D code is also 2D code.

## 3. Options

1. **(A) Take the 3D branches out into helpers** in a folder `Functions3D/` (not on the 2D path's file list): for example `fcn_VSkel3D_unitDirectionVectors`, called from the 2D function's `else` branch. The 2D function keeps its inputs and outputs; the helper takes the same ones. Each 2D function's header lists its 3D helper (DEPENDENCIES), and each helper's header lists its 2D caller, so an input/output change to one names the other. A test checks the pairs (every `fcn_VSkel3D_*` names its caller and the caller names it), so the list cannot drift.
   - For: the 2D functions get shorter; the 3D code is in one folder; nothing is copied, so nothing orphans.
   - Against: five 2D-path functions are edited (their behaviour must not change: today's 2D tests and the 58-shape comparison of W033 guard that).
2. **(B) Copy the five functions into `Functions3D/` as 3D versions** and cut the 3D branches from the 2D ones.
   - Against: two copies of the shared code drift apart, which is the orphaning Q101 asks to avoid.
3. **(C) Leave the code where it is; add only the cross-reference** (each function with a 3D branch marked in its header as `3D branch: lines ...`, and a list in this file), and stage files later when 3D work starts (W005).

## 4. Proposed plan (option A)
1. Sean answers Q123.
2. One function at a time, UnitDirectionVectors first (the largest branch): take the branch out into its helper, run that function's tests and the full suite, compare skeletons on every test shape with the code before (the W033 method).
3. A test of the cross-reference (step 1 of option A).
4. `Functions3D/` goes on the path in the bootstrap's `ProjectFolders` (an EDIT HERE section of the demo, MUST 7), or is called only by full name if Sean prefers it off the path.

## Tests for the user
(none yet)

## Open questions

### Question list
(none open)

## Change log
- 2026-12-15 about 5:55 AM, Claude: first write (W036, Q101), from the survey of 05:27.
- 2026-12-15 about 8:12 AM: Q123 answered A by Sean (D051). As asked: **Q123.** The 3D code is branches inside five functions on the 2D path (section 2), not separate files. How should it be staged (Q101)? (A) *Recommended:* the branches taken out into `fcn_VSkel3D_*` helpers in `Functions3D/`, one function at a time in a later run, each 2D function and its helper naming each other, with a test that checks the pairs; (B) copies of the five functions as 3D versions; (C) only the cross-reference now, the move when 3D work starts (W005).
- 2026-12-15 11:34: superseded before any code moved (D060, Q134 B, Q138 A): the 3D code is cut out and set aside in `Archive3D/` for a future 3D repo, not kept as helpers.
