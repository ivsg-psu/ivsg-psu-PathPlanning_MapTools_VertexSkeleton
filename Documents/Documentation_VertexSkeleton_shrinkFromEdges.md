# Design: shrinking a polytope from its edges, on the non-convex vertex skeleton

*For `fcn_VSkel_polytopeShrinkFromEdges` and `fcn_VSkel_polytopeShrinkFromEdges_fast` (W008, bug B008, D010). Laid out from `Documentation_VertexSkeleton_template.md`.*

**Status:** BUILT, 2026-12-11 11:51, Claude (design agreed 11:42: Q014 to Q017, D010, D011). Tests: section 4.

## Review now

- Nothing waiting. One reading to confirm when convenient: Sean's two flags (Q015, Q016) are built as one, `flag_keepCollapsed` (section 3).

## 1. What it is for

Shrinking a polytope moves every edge inward by the same distance, `edge_cut`. The vertex skeleton is computed once per polytope (the slow part), and then any cut is fast: find the skeleton stage (depth) the cut falls in, then move that stage's vertices the rest of the way.

## 2. Why it must change (B008)

- The shrink functions were written for the convex-only skeleton, which returns `[new_vertices, new_projection_vectors, cut_distance]` (one polytope per stage, cell arrays). That code is now `fcn_VSkel_polytopeFindVertexSkeleton_2DConvex`.
- `fcn_VSkel_polytopeFindVertexSkeleton` was rewritten in 2025 for non-convex shapes. It returns `[cut_distance, vertexSkeleton]`; at each depth, `vertexSkeleton(depth).polytope(k)` holds `vertices` (closed, N+1 rows), `vector_direction_of_unit_cut` and `min_cut` (how far that polytope can shrink before it changes shape). **One shape can split into several polytopes** (a dumbbell splits into two).
- The shrink functions still ask it for three outputs: 11 of their 13 test cases fail. Sean chose to move them to the new skeleton (Q014 B, D010).

## 3. Proposed interface

```matlab
[shrunk_polytopes, cut_distance, vertexSkeleton] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut)
[...] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut, fig_num)
[...] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut, cut_distance, vertexSkeleton)
[...] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut, cut_distance, vertexSkeleton, fig_num)
[...] = fcn_VSkel_polytopeShrinkFromEdges(shrinker, edge_cut, cut_distance, vertexSkeleton, flag_keepCollapsed, fig_num)
```

- **Inputs:** `shrinker`, a polytope structure (its `vertices` closed, counter-clockwise); `edge_cut`, the distance (m) every edge moves inward. Optional: `cut_distance` and `vertexSkeleton` from an earlier call or from `fcn_VSkel_polytopeFindVertexSkeleton`, to skip the slow step (both, or `[]` for both); `flag_keepCollapsed` (default 0; D011); `fig_num` last (`-1` = fast mode, as now). The positional forms follow the function's present style; the Name=Value form comes with W006.
- **Outputs:** `shrunk_polytopes`, a 1-by-n structure array, one polytope per piece left after the cut (n = 1 until the shape splits), each with the standard fields filled by `fcn_VSkel_fillPolytopeFieldsFromVertices` (the `_fast` variant fills only `vertices`, as now). Empty (0-by-0, field `vertices`) when nothing is left. Then the skeleton, for reuse.
- **Steps:**
  1. Skeleton: given, or `fcn_VSkel_polytopeFindVertexSkeleton(shrinker.vertices, -1)`.
  2. Depth: the last stage whose `cut_distance` is at or below `edge_cut`; the residual cut is `edge_cut - cut_distance(depth)`.
  3. Each piece `k` at that depth: `vertices + vector_direction_of_unit_cut * residual`. If the residual is beyond the piece's `min_cut`, it has vanished: left out (Q015 A), or with `flag_keepCollapsed` kept at `min_cut`, the point or segment it collapsed to (Q015 B). A piece of 2 or 3 rows (a point or segment, no area) is left out (Q016 A), or with the flag kept (Q016 B).
  4. With the flag, the points that pieces collapsed to at earlier depths are kept too (the skeleton drops a finished point from the next depth on).
  5. Fill the fields of the pieces with area (points and segments keep only `vertices`); plot the shrinker (red) and the results (blue) when `fig_num` is given, as now.
- **One calculation, one place:** `fcn_VSkel_polytopeShrinkFromEdges` calls `fcn_VSkel_polytopeShrinkFromEdges_fast` for steps 1 to 4, then fills the fields; `_fast` takes the same inputs (its `fig_num` is accepted and ignored, as it never plots).
- **Callers to change** (found by search, 2026-12-11): `fcn_VSkel_polytopeShrinkFromEdges_fast.m` (same change), `Functions/script_test_fcn_VSkel_polytopeShrinkFromEdges.m` (13 cases rewritten to the new outputs), `DemoScripts/script_demo_VSkel_shrinkFromEdges.m` (passes a 2DConvex skeleton today; Q017). No other repo is known to call them (E: VertexSkeleton's CLAUDE.md names no dependent repos).

## 4. How it is checked

- Code tests in `Functions/script_test_fcn_VSkel_polytopeShrinkFromEdges.m`:
  - The old cases, on the new outputs: the vertical wall stays vertical for a small cut (9001); a large cut stays convex (9002); a cut past the end returns an empty array (9003, 1003); repeated cuts (9004); a random polytope (9005); square values checked exactly (1001: vertices moved in by 0.1, area 4.8²); no figure and fast mode (1004); the speed comparison, which now also runs `_fast` (1006).
  - BUG 90001: the non-convex "H" shape splits into two mirror-image pieces at a cut of 0.5. The left piece's edges are at 0.5 and 9.5, and its tip is at x = 5.25 − 0.5·√17/4 (worked by hand from the notch edge x = 4 + y/4). Passing the returned skeleton back in gives the same vertices.
  - BUG 90002: `flag_keepCollapsed`. Square cut 2.6: empty by default, the centre point (2.5, 2.5) with the flag. The H shape cut 9: two points.
  - BUG 90003: `_fast` gives the same vertices as the full version, with only the `vertices` field.
  - BUG 90004: the old 2DConvex skeleton input is refused.
- Not tested: points that collapsed at an *earlier* depth while another piece continues, kept with the flag (section 3, step 4). The shapes at hand split into pieces that collapse together; a lopsided H would test it. `fcn_VSkel_polytopeFindVertexSkeleton` cannot yet split a two-room "dumbbell" (bug B009).
- The demo `DemoScripts/script_demo_VSkel_shrinkFromEdges.m`, run hidden.
- Measured values before the tests were written: `Project_VertexSkeleton\scratch\probeShrinkB008.txt` (script `claudeRun_probeShrinkB008.m`).

## 5. Plan

1. ~~Sean answers Q014~~ (B, 11:37).
2. ~~Sean answers Q015 to Q017~~ (11:42, D011).
3. Claude writes the change, test cases first (they fail), then the code; full test run.
4. Sean looks at the demo's figure (T-step, if the demo's picture changes).

## Tests for the user

(none yet; section 5 step 4 adds one if the demo's picture changes)

## Open questions

### Question list

(none)

## Change log

- 2026-12-11 11:37, Claude: file started for B008 after Sean's Q014 B.
- 2026-12-11 11:42, Sean, in the chat (D011):
  - **(Claude to user)** Q015: a cut past the point where a piece vanishes? (A) left out; a cut past the whole skeleton returns an empty array. (B) kept as the point or segment it collapsed to. (C) error. **Answer: "(A) but a flag input allows (B) behavior optionally".**
  - **(Claude to user)** Q016: pieces that are only a point or segment at the depth reached? (A) left out. (B) kept, with whatever fields can be filled. **Answer: "(A) with (B) behavior set by an optional input flag".**
  - **(Claude to user)** Q017: the old 2DConvex skeleton input? (A) dropped; the demo changed. (B) both-form. **Answer: A.**
  - Section 3 updated: one flag, `flag_keepCollapsed`, for both (E: Claude's reading).
- 2026-12-11 11:50, Claude: built. `_fast` holds the calculation; the full version calls it, then fills the fields. Fix found by probing: the full version passes `is_nonconvex = 1` to `fcn_VSkel_fillPolytopeFieldsFromVertices`, because a piece of a non-convex shape can itself be non-convex (that flag only turns off the fill function's error). Test cases rewritten (section 4); the demo's call changed.

## Sources

- `Functions/fcn_VSkel_polytopeFindVertexSkeleton.m` (outputs, lines 24-63; how pieces split and vanish, lines 282-359).
- `Functions/fcn_VSkel_polytopeShrinkFromEdges.m`, `_fast.m` (current code).
- `Documents/Claude/work_queue.md`, B008.
