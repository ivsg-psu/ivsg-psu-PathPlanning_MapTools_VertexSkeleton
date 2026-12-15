# Questions for the next unattended run (2026-12-15)

*Sean asked at 4:39 AM: "Please queue up next questions, up to 30, that allow another unattended run." Each question says what it unblocks; options are lettered, the recommended one first. Answer in the chat by ID ("Q095 B, Q101 C"), or "all recommended", with exceptions. Unanswered questions are run on their recommended answer, and each run's choices are recorded in `Documents/Claude/decisions.md`.*

**Status:** ANSWERED. Q121-Q123 answered 2026-12-15 about 8:12 AM (D051), Q124 by 8:30 AM (D052); moved to the Change log.

## A. The weighted skeleton (card W017; design file `Documentation_VertexSkeleton_weightedLimits.md`)
These three are already in the design file (section "Open questions"); repeated here so one reply covers all.

- **Q092.** Nearly parallel adjacent walls of different weights: (A) *Recommended:* warn under 1 degree (the corner then moves over 57 times faster than its walls), naming the walls; (B) refuse under 1 degree; (C) no check.

- **Q093.** Holes with positive weights: (A) *Recommended:* their own design next, after the gating; (B) leave refused for now; (C) build directly.

- **Q094.** Telling the caller which zone a run was in: (A) *Recommended:* a field `Zone` ('works' or 'uncertain') plus a warning the first time a run enters an uncertain case; (B) only the warning; (C) neither.

- **Q095.** May Claude build the gating of the design's section 5 (with its tests) in the next unattended run, on the answers to Q092-Q094, before Sean has reviewed the design itself (T011)? (A) *Recommended:* yes; Sean reviews design and code together in the next merge; (B) no, design review first.

## B. Bugs found overnight
- **Q096.** B028: `fcn_VSkel_fillPolytopeFieldsFromVertices` cannot finish its "degenerate polytope" branch (it sets the vertices to NaN, then calls a function that refuses NaN). (A) *Recommended:* fix it: the branch fills the fields with NaN without calling the centroid function, with a BUG case; (B) make it a clear error instead ("a polytope with a repeated corner is not supported"); (C) leave it.

- **Q097.** B029: the old convex-only method (`fcn_VSkel_polytopeFindVertexSkeleton_2DConvex`) warns wrongly for a shape that ends in a line segment. (A) *Recommended:* fix the warning's prediction, with a BUG case; (B) remove the warning; (C) leave it (see Q098).

- **Q098.** The convex-only method itself (an older, faster method; 71% of its lines tested; the main method handles convex shapes too). (A) *Recommended:* keep it, with B029 fixed, and say in the README when to use it (faster, convex only); (B) mark it deprecated in its header and README, to be removed at a later release; (C) move it to an `Archive` folder now.

- **Q099.** Two faults the template subagent noticed but left: `fcn_INTERNAL_plotND` in `fcn_VSkel_plotPolytopeDetails` calls `plot3` with x and y only (3D input would error), and `fcn_VSkel_polytopeFillStructureFromVertices` calls `lines` with no argument (it reads, and in older MATLAB can open, the current figure). (A) *Recommended:* fix both, each with a test, as B030 and B031; (B) record them as bugs only; (C) leave them.

## C. Code that no test runs (from the coverage notes in each function's TO-DO)
- **Q100.** Debug plots switched off in code (`if 1==0` blocks, about 150 lines, most in `polytopeFindEnclosedSpheres` and `polytopeFindUnitDirectionVectors`). (A) *Recommended:* leave them (they help when debugging, and they are noted); (B) remove them, shortening the files; (C) move them into one debug-plot helper per function.

- **Q101.** The 3D code paths (in `polytopeFindUnitDirectionVectors`, `polytopeFindEnclosedSpheres`, `plotPolytopeDetails`): 3D is not a goal now (D046). (A) *Recommended:* leave them in place, untested, as noted; (B) make every 3D input a clear error ("3D is not supported yet") so no half-working path is reached; (C) move the 3D code to an `Archive` folder.

## D. New library functions from the demos
- **Q102.** Demo 8 stores the skeleton with each stretch's loops chained once, so the shape at any cut is one multiply-add (21-44 times faster than polybuffer). It lives only inside the demo. (A) *Recommended:* make it two library functions, `fcn_VSkel_storeSkeleton` (skeleton to stored form) and `fcn_VSkel_shapeAtCut` (stored form and a cut to the closed outlines), each with a test script; the demo then calls them; (B) one function doing both; (C) leave it in the demo.

- **Q103.** Sean's field scenarios (D041): a field of shapes eroded by one cut, and a field grown from seed skeletons by one expansion. (A) *Recommended:* a design file first (`Documentation_VertexSkeleton_fields.md`: inputs, the two alignments, plotting and animation of a field built on `fcn_VSkel_plotLabels` and the animator), no code; (B) design and build a first `fcn_VSkel_animateField`; (C) not yet.

- **Q104.** A menu demo for the labels and negative cuts (labels riding on the shape, the cut and expansion line, a shape grown outward then shrunk): (A) *Recommended:* yes, menu demo 9 with its explanation file, built like demos 7-8 (panels, pictures in the explanation); (B) only a README section with the GIFs from the label design file; (C) neither.

- **Q105.** Label crowding (labels of near corners overlap; noted in `fcn_VSkel_plotLabels`' TO-DO). (A) *Recommended:* leave as is for now (LabelShrink helps; random shapes crowd little, T010b); (B) a simple fix: skip a label that would overlap one already drawn, with an option to turn this on; (C) a full placement search.

## E. Speed
- **Q106.** `fcn_VSkel_polytopeFindMaxEdgeCut` is the slowest step (the demo's TO-DO: it calls PathClass's intersection one pair at a time, in a loop). (A) *Recommended:* rewrite it vectorized in this repo, checked against today's results on every test shape, which would also drop the PathClass dependency if nothing else uses it; (B) only time it and report where the time goes; (C) leave it.

- **Q107.** W012 (a faster clean-up than MATLAB's polyshape) is a Someday card. (A) *Recommended:* leave it Someday; (B) do it in the next run, measured against polyshape on every test shape.

## F. The calling convention
- **Q108.** Every function still accepts the old positional `fig_num` besides `FigNum=` (both forms, W006). (A) *Recommended:* keep both for now; list every caller of the positional form in this repo and its known dependants, as the first step to removing it later; (B) remove the positional form now (may break other repos' callers); (C) keep both with no plan.

## G. Documentation
- **Q109.** The README's Functions list has grown; the label options and stored-skeleton functions (if Q102 A) add more. (A) *Recommended:* a README section "Plotting and animation options" with one example call each and the label GIFs (Figures 6-10 of the label design file); (B) only the one-line entries; (C) a separate `Documents/Documentation_VertexSkeleton_functions.md`.

- **Q110.** Demo explanation files for the menu demos 1-6 predate the label options. (A) *Recommended:* leave them (they still describe those demos correctly); (B) review all for stale statements and update.

## H. Other repos
- **Q111.** The navigator offer (W026) waits on DebugTools and Templates. When their sessions run, what should this repo do with an accepted DebugTools navigator? (A) *Recommended:* switch the menu demos to the DebugTools function at the next release that has it, and retire `fcn_VSkel_demoPanels` (kept until then); (B) keep both; (C) decide when the receipt comes.

- **Q112.** MapGen (where the shrinking code came from, 2025) still has its own older copy. (A) *Recommended:* send MapGen a change request pointing to VertexSkeleton's release as the maintained version (and the polybuffer-is-not-a-wavefront note); (B) do nothing.

## I. How the next run works
- **Q113.** Order of the next run's work. (A) *Recommended:* bugs first (Q096-Q099), then W017 gating (Q095), then Q102 (stored-skeleton functions), then Q106 (speed), then Q104 (demo 9), then design files (Q103); stop when usage nears the limit; (B) Sean gives the order.

- **Q114.** Release at the end of the run? (A) *Recommended:* yes: Claude prepares the merge request and the release notes for VSkel_2026_12_16 (or the next date); Sean merges and releases; (B) merge only, release later.

- **Q115.** Subagents: the last run used two (the template's plot handles, the coverage cases), each checked by Claude afterwards. (A) *Recommended:* yes, for large mechanical work, checked the same way (tests, diff of what changed); (B) no subagents.

- **Q116.** Weekly usage is at about 22-25%. Hold point for this run? (A) *Recommended:* stop starting new cards at 60% of the weekly limit (leaves room for the rest of the week); (B) at 95% (L001); (C) another value, in the chat.

- **Q117.** If a card hits a question that only Sean can answer mid-run: (A) *Recommended:* take the recommended option, record the question in this file's style for the morning, and go on; (B) skip that card and go to the next.

## J. Raised during the run of 2026-12-15 (Q117 A: the recommended option is being used; answer to change it)

## Change log
- 2026-12-15 04:40, Claude: written (25 questions, Q092-Q094 repeated from the weighted design file).
- 2026-12-15 5:09-5:14 AM: Q092-Q094, Q114, Q115, Q117, Q120 answered by Sean, all A (D050); all others answered at 4:41-4:57 AM (D048).
- 2026-12-15 about 5:46 AM, Claude: section J added (Q121, Q122), raised during the run.
- 2026-12-15 about 8:12 AM: Q121 B, Q122 A, Q123 A answered by Sean by click (D051). The questions as asked:
  - **Q121.** PathClass is no longer called by any library function: `fcn_VSkel_polytopeFindMaxEdgeCut` was its only caller, and it now finds the edge cuts itself, with the same results on all 58 test shapes (W033). Should `dependencies.json` drop PathClass? (A) *Recommended, in use:* not in this run: keep it until a fresh install without it is tested on the outside computer (T007 style), since nothing here shows whether GeometryClass or the installer needs it; then drop it in its own small change; (B) drop it now, in this run's merge; (C) keep it for good (the test script's PathClass check, TEST case 20011, uses it when present). **Answer: B** (dropped on branch `claude/2026-12-15-VertexSkeleton-records`, W039).
  - **Q122.** The profiler (2026-12-15 05:42, `scratch\profileW033.txt`) shows the slowest step is not the max edge cut (13% of the skeleton's time on the bush) but `fcn_VSkel_polytopeFindEnclosedSpheres` (78%), where MATLAB's `rank` alone is called 55,268 times for one 56-edge shape. Card W033 was done as asked (edge cut vectorized). Next? (A) *Recommended:* a new card: replace those `rank` calls with a direct 2x2 test (a determinant against a scaled tolerance), checked against today's results on every test shape, as W033 was; (B) leave speed for now (L002: a snapshot, not a target); (C) a wider speed review of EnclosedSpheres. **Answer: A** (card W038).
  - **Q123.** In `Documentation_VertexSkeleton_3Dstaging.md` (W036): how to stage the 3D code, which is branches inside five 2D-path functions. (A) *Recommended:* take them out into `fcn_VSkel3D_*` helpers in a later run; (B) copies; (C) only a cross-reference now. Nothing moves until answered. **Answer: A**.
- 2026-12-15 between 8:18 and 8:30 AM: Q124 answered B by Sean by click (D052). The question as asked:
  - **Q124.** B032: with `LabelTracking='inherit'`, two walls on one straight line but in different places (the two rooms' tops after the split) get the same number (demo 9, panel 4). (A) *Recommended, in use:* leave the rule as it is in this run and say so in demo 9's explanation; fix it next run by matching an edge to the old wall that lies on the same line AND covers the same stretch of it, with a BUG case; (B) fix it now; (C) keep the rule (smallest number per line) as designed. **Answer: B** (fixed the same day, BUG case 90001 of the plotLabels test script).
