# Design: fields of shapes, one cut for all or one expansion for all

*Words:*
- **field:** a set of separate shapes (its members), each with its own skeleton.
- **cut c:** how far a member's walls have moved inward.
- **expansion e:** how far it has grown back from its last point or segment, its seed.
- **final cut C:** a member's last event.
- **depth (level):** the stretch of cut between two events; level-N paths are the vertex paths traced during depth N.

**Status:** BUILT by 2026-12-17 01:39 (plan steps 1-5, unattended run, Q165 A, D069), on branch `claude/2026-12-17-VertexSkeleton-fields`. Reviewed 2026-12-17 00:09 and 1:05 AM (D065-D070).

## Review now
**(Claude to user)**
- The menu demo, T014c in `Documentation_VSkel_DemoExplanation_fields.md`.
- Choices Claude made, for review: the option name `Contact`; 'mergeSkeleton' merges each group once (section 3).

## 1. What it is for
- **Sean's two scenarios (D041, 2026-12-15 00:09):**
  - a field of shapes eroded by **one cut**, where members vanish at different times, so some get a negative e;
  - a field **grown from seed skeletons by one e**, which gives each member its own cut.
- **The limit Sean set:** "we need to be careful about not over-constraining the definition such that future plotting goals cannot be achieved easily."
- **The direction (Q103, D048):** "(B), but highly functionalized".
- **Not here:** pruned skeletons. They belong to tests on one polytope's expansion (section 4, D067).

## 2. One member, in numbers
For member i:
- `C_i`: its final cut, `cut_distance(end)` of its skeleton.
- `c_i`: the cut it is drawn at; `e_i = Z_i - c_i` its expansion, where `Z_i` is the cut at which e = 0. As in `fcn_VSkel_plotLabels`, `Z_i` defaults to `C_i`, and a field may pass one `Z` for every member (`ExpansionZeroCut`).
- Drawn at `0 <= c_i < C_i`: its outline from the stored skeleton (`fcn_VSkel_shapeAtCut`), exact.
- `c_i >= C_i`: gone. With `ShowLeftovers` true, its final points and segments are drawn, as in the animator.
- **Exception, the seed:** with `Alignment='expansion'` at e = 0 (so `c_i = C_i`), each member's seed (its final points and segments) is drawn whatever `ShowLeftovers` says, since the seed is what that alignment grows from.
- `c_i < 0`: grown outward past the original through the open space around it, by `-c_i`, for any amount (`fcn_VSkel_openSpaceSkeleton`; Q189 A, `Documentation_VertexSkeleton_research_openSpace.md`). It no longer stops at its first closed gap (the rule of Q174 A until 2026-12-26).
- **B034 matters here:** after two parallel walls meet, the library's cut keeps growing along the segment they leave, so `C_i` can be larger than the member's true clearance (an L with arms 1.5 wide ends at cut 2.0, not 0.75; `Project_VertexSkeleton\scratch\claudeRun_cornersQ148.m`, 2026-12-16). In the 'cut' alignment such a member stays "alive" as a zero-area segment well after its area is gone. `fcn_VSkel_polytopeFindVertexSkeleton`'s `flatCut` output gives the cut at which the area is gone (Q178 A).

## 3. The two alignments
1. **One cut for all** (`Alignment='cut'`, the default, Q147 A): every member is drawn at `c_i = c`. As c grows, the thinnest members vanish first. Their e, counted from the common `Z`, turns negative once c passes their final cut.
2. **One expansion for all** (`Alignment='expansion'`, Sean's growth field): every member is drawn at `c_i = C_i - e`.
   - At e = 0, every member is its seed.
   - At `e = C_i`, member i is its original shape. Thick members reach theirs later than thin ones.
   - Past that, `c_i < 0`: the member grows beyond its original (section 2).

**The value list** is any vector, the same as `FrameCuts` in the animator.

**Members that meet** (Q149, D066: "Allow all options with a flag input, and default is A"; Q166 C, Q167, D069), option `Contact=` (name: Claude's pick):
1. `'overlap'` (default): drawn overlapping, each on its own skeleton; outputs list which members touch (`touching`) and the groups that touch directly or through others (`groups`). Touching means the areas overlap, or the boundaries come within 1E-9 of the field's size (polyshape's `overlaps` alone misses shared edges and corners, measured 2026-12-17).
2. `'merge'`: touching members are drawn as one shape, the union of their outlines at this value (each still on its own skeleton).
3. `'mergeSkeleton'`: touching members become one new shape at the moment they first touched (found by halving the interval of growth), with its own skeleton; the rest of the growth is that shape growing. Limits: each group is merged once, at the first touch of any two of its members; a joined shape that cannot be skeletonized falls back to 'merge' with a warning.
4. `'stop'`: in Sean's words, "Whole field stops growing" (Q167): at the first touch anywhere, every member is drawn where it was then.

## 4. Pruned skeletons: a later test set on one polytope, not a field option
*(D067, D068; Sean, 2026-12-17 00:07.)*

**Superseded 2026-12-26:** Sean's "levels" are whole branches, from a corner to the first junction, not stretches of cut (T014b). That pruning is `fcn_VSkel_shapeFromPrunedSkeleton` (`Documentation_VertexSkeleton_research_openSpace.md`). The rest of this section describes the older rule, kept for its study.
- **Pruning N levels** (by depth, Q164 A): remove every vertex path of depths 1..N. The pruned tree's outermost shape is the shape at `cut_distance(N+1)`.
- **Expanding the pruned tree:** from its seed out to that shape, it matches the full tree exactly (they are the same tree there). Past it, the pruned tree has no more branches, so its vertices keep moving outward along their own unit-cut vectors, backwards. It stays a sharp-edged polytope with fewer vertices than the original.
- **Sean's example:** a skeleton with 7, 5, 3 vertices in depths 0-1, 1-3.5, 3.5-5 (C = 5). Pruned by 1 level, it equals the original for e from 0 to 4; for e between 4 and 5 it moves 5 vertices outward where the original has 7.
- **Purpose:** to see how pruning affects the similarity of the expanded object to the original (Q103's "lossy feature-compression" question).
- **Not to be confused with** the W046 study's significance pruning and circle rebuild, or with `fcn_VSkel_pruneVertexSkeleton`'s `Levels` (dead-end graph branches): neither is this rule.
- **Weakest point, tested:** moving the vertices outward is exact only until the outline starts to cross itself. On the drawn horse pruned by 2 and 3 depths it did, two feet meeting head-on, before the wall-length rule noticed (B036); `fcn_VSkel_shapeAtExpansion` now also watches for a corner reaching a wall of its own loop, and stops there.
- **Built:** `fcn_VSkel_shapeAtExpansion(storedSkeleton, e, PruneDepths=N)` (Q168 A); results in `Documentation_VertexSkeleton_research_pruneByDepth.md`: one corner fewer per depth, area off 0-7% for N up to 2, larger and erratic beyond, mostly from pruned tips growing into spikes.

## 5. Proposed functions
1. `field = fcn_VSkel_fieldBuild(loopsList, (Names=...), (FigNum=...))`
   - Finds each member's skeleton once and keeps everything later calls need: `Loops`, `Cuts`, `Skeleton`, `Stored` (`fcn_VSkel_storeSkeleton`), `FinalCut`, `Outward` (how it grows past its original).
   - `loopsList` is a cell array, one entry per member, each a cell of loops as `fcn_VSkel_polytopeFindVertexSkeleton` takes them (holes allowed).
2. `[outlines, cuts, expansions, touching, groups] = fcn_VSkel_fieldAtValue(field, value, (Alignment='cut'), (Contact='overlap'), (ExpansionZeroCut=[]), (ShowLeftovers=false), (FigNum=...))`
   - Gives one entry per member: its outline (closed loops with NaN rows, as `fcn_VSkel_shapeAtCut` gives), and its c and e; `touching` lists the pairs of members that touch, `groups` the members that touch directly or through others.
   - It is quick for 'overlap', one multiply-add per member, so it can run in a loop.
3. `[frameOutlines, frameCuts, frameExpansions] = fcn_VSkel_animateField(field, values, (Alignment=...), (Contact=...), (ExpansionZeroCut=...), (ShowLeftovers=...), (FieldLabels='none'|'cut'|'expansion'|'both'), (GifFile=...), (TotalSeconds=8), (EndHold=1), (FrameSize=[640 360]), (FigNum=...))`
   - One frame per value, every member filled; default values: 41 from 0 to the largest final cut ('cut') or to 1.3 times it ('expansion', Q175 B).
   - With `FieldLabels` (default 'none', Q169 A), each member's c or e is written at its centre. `fcn_VSkel_plotLabels` labels one shape below the axes, so a field needs labels at the members.
   - A GIF if `GifFile` is given (the animator's option name), built the way `fcn_VSkel_animateVertexSkeleton` builds its frames.
4. `[outlinePoints, thisCut, flagStopped] = fcn_VSkel_shapeAtExpansion(storedSkeleton, e, (PruneDepths=0), (ExpansionZeroCut=[]), (FigNum=...))`: one shape at expansion e, optionally pruned by depth (section 4).

All four follow the template (Name=Value options, FigNum last, fast mode with -1). Each has its own test script.

## 6. Code tests planned (not user tests)
- One member, 'cut': the outline equals `fcn_VSkel_shapeAtCut` at every value.
- 'expansion' at `e = C_i`: each member equals its original. At e = 0: its seed (zero area), drawn even with `ShowLeftovers` false.
- Two members of different thickness, 'cut': the thin one is empty past its final cut, the thick one is not.
- Two members that grow into each other: `touching` lists the pair; 'overlap' draws both whole.
- Negative cut past a closed gap: the member goes on growing, its area as worked by hand.
- Old/new calling forms, wrong inputs, fast mode: the template's usual cases.
- Pruning tests (section 4) are planned with the expansion function, not here.

## 7. Plan
1. ~~`fcn_VSkel_fieldBuild` and `fcn_VSkel_fieldAtValue` with both alignments and `Contact='overlap'` (with the touching list), with tests.~~ 2026-12-17 00:31.
2. ~~`fcn_VSkel_animateField`.~~ between 1:12 and 1:23 AM. Its look is judged in the menu demo (T014).
3. ~~`Contact='merge'`, `'mergeSkeleton'` and `'stop'`; the outward stop (Q174 A).~~ about 1:12 AM.
4. ~~A single-shape expansion function (`fcn_VSkel_shapeAtCut` refuses negative cuts, so a new one: `fcn_VSkel_shapeAtExpansion`), then the pruning test set of section 4.~~ by 1:28 AM (the study's own time stamp); B036 found and fixed in it.
5. ~~A menu demo (Q171 A).~~ by 1:39 AM: menu item 10, `DemoScripts/script_demo_VSkel_fields.m`.

## Tests for the user
- **T014c** is in the demo's explanation file, `Documentation_VSkel_DemoExplanation_fields.md` (the look and order of the fields demo).

## Open questions
*None open.*

## Change log
- 2026-12-16 05:47: first version (Claude, card W035, unattended run; Q139 "Card 3 design, and if time permits, an implementation").
- 2026-12-17 00:09: reviewed with Sean (Claude edited after Q163 A, DONE EDITING).
  - **Q147** (names of the alignments, default): A, 'cut' and 'expansion', default 'cut' (D065).
  - **Q148** (pruned members drawn with round corners, full ones mitered): Sean, "Not enough context in this question for Sean to answer ... Images would help". Claude's picture check (`claudeRun_cornersQ148.m`) found the premise wrong: with nothing pruned, the circle rebuild equals the full member; corners turn round only where branches are pruned. Asked again as **Q162**; Sean: "'a pruned member rebuilt from circles' is very confusing. All expansions are built from vertex skeletons which do not contain circles?" Both withdrawn: pruning was put here by mistake (D067).
  - **Q149** (members that grow into each other): "Allow all options with a flag input, and default is A" (D066); section 3.
  - **Q163** (may Claude edit this file): A.
  - **Q164** (pruning rule): A, by depth stage (D068); section 4.
  - Section 4 rewritten (circle rebuild and significance pruning removed; `Representation` and `Tau` options removed); the seed rule and B034 note added to section 2.
- 2026-12-17 01:39: plan steps 1-5 built unattended (Q165 A). Answers recorded in D069: Q166 C (both merge kinds), Q167 ("Whole field stops growing"), Q168 A (a new single-shape function), Q169 A, Q171 A, Q173 (all three kinds of shape), Q174 A (stop at the first outward event), Q175 B (grow past the originals). Sections 2, 3, 4, 5 and 7 updated to what was built; B036 found and fixed in `fcn_VSkel_shapeAtExpansion`.

- 2026-12-26 03:30, Claude: members grow through the open space (Q189 A), section 2; section 4 marked superseded (Q190 A).

## Sources
- D041 (Sean's field scenarios, the cut and expansion label), D048 (Q103 "(B), but highly functionalized"), D062 (the 2026-12-16 queue), D065-D068 (this review).
- `Documents/Documentation_VertexSkeleton_labelOptions.md` (ExpansionZeroCut, negative cuts).
- `Documents/Documentation_VertexSkeleton_research_pruning.md` (B034; its significance pruning is not the rule of section 4).
