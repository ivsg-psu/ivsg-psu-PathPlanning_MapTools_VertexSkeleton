# Design: fields of shapes, one cut for all or one expansion for all

*Words:*
- **field:** a set of separate shapes (its members), each with its own skeleton.
- **cut c:** how far a member's walls have moved inward.
- **expansion e:** how far it has grown back from its last point or segment, its seed.
- **final cut C:** a member's last event.
- **depth (level):** the stretch of cut between two events; level-N paths are the vertex paths traced during depth N.

**Status:** DESIGN, reviewed 2026-12-17 00:09 (Q147, Q149, Q164 answered; D065-D068). Plan step 1 may be built now.

## Review now
**(Claude to user)**
- Section 4 is rewritten (D067): pruning is not part of the fields; it is a later test set on one polytope's expansion.
- Section 3: the name of the contact option (`Contact=`) is Claude's pick.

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
- `c_i < 0`: grown outward past the original by the generic rule: each original corner moves by c times its unit-cut vector. This is exact until the first outward event (`fcn_VSkel_polytopeFirstOutwardCut`), and one warning is given per member past it (D041, Q075 A).
- **B034 matters here:** after two parallel walls meet, the library's cut keeps growing along the segment they leave, so `C_i` can be larger than the member's true clearance (an L with arms 1.5 wide ends at cut 2.0, not 0.75; `Project_VertexSkeleton\scratch\claudeRun_cornersQ148.m`, 2026-12-16). In the 'cut' alignment such a member stays "alive" as a zero-area segment well after its area is gone. Q145 decides whether that changes.

## 3. The two alignments
1. **One cut for all** (`Alignment='cut'`, the default, Q147 A): every member is drawn at `c_i = c`. As c grows, the thinnest members vanish first. Their e, counted from the common `Z`, turns negative once c passes their final cut.
2. **One expansion for all** (`Alignment='expansion'`, Sean's growth field): every member is drawn at `c_i = C_i - e`.
   - At e = 0, every member is its seed.
   - At `e = C_i`, member i is its original shape. Thick members reach theirs later than thin ones.
   - Past that, `c_i < 0`: the member grows beyond its original (section 2).

**The value list** is any vector, the same as `FrameCuts` in the animator.

**Members that meet** (Q149, D066: "Allow all options with a flag input, and default is A"), option `Contact=` (name: Claude's pick):
1. `'overlap'` (default): drawn overlapping, each on its own skeleton; an optional output lists which members touch at each value.
2. `'merge'`: touching members become one shape, and the skeleton of that union is found anew.
3. `'stop'`: each member stops where it first touches another.

## 4. Pruned skeletons: a later test set on one polytope, not a field option
*(D067, D068; Sean, 2026-12-17 00:07.)*
- **Pruning N levels** (by depth, Q164 A): remove every vertex path of depths 1..N. The pruned tree's outermost shape is the shape at `cut_distance(N+1)`.
- **Expanding the pruned tree:** from its seed out to that shape, it matches the full tree exactly (they are the same tree there). Past it, the pruned tree has no more branches, so its vertices keep moving outward along their own unit-cut vectors, backwards. It stays a sharp-edged polytope with fewer vertices than the original.
- **Sean's example:** a skeleton with 7, 5, 3 vertices in depths 0-1, 1-3.5, 3.5-5 (C = 5). Pruned by 1 level, it equals the original for e from 0 to 4; for e between 4 and 5 it moves 5 vertices outward where the original has 7.
- **Purpose:** to see how pruning affects the similarity of the expanded object to the original (Q103's "lossy feature-compression" question).
- **Not to be confused with** the W046 study's significance pruning and circle rebuild, or with `fcn_VSkel_pruneVertexSkeleton`'s `Levels` (dead-end graph branches): neither is this rule.
- **Weakest point:** moving the vertices outward is exact only until their paths cross; a deep notch may make the pruned outline cross itself before the original's expansion is reached. `fcn_VSkel_polytopeFirstOutwardCut` finds where, and a test will show it.
- **When:** after a single-polytope expansion function exists (plan step 4).

## 5. Proposed functions
1. `field = fcn_VSkel_fieldBuild(loopsList, (Names=...), (FigNum=...))`
   - Finds each member's skeleton once and keeps everything later calls need: `Loops`, `Cuts`, `Skeleton`, `Stored` (`fcn_VSkel_storeSkeleton`), `FinalCut`, `FirstOutwardCut`.
   - `loopsList` is a cell array, one entry per member, each a cell of loops as `fcn_VSkel_polytopeFindVertexSkeleton` takes them (holes allowed).
2. `[outlines, cuts, expansions, touching] = fcn_VSkel_fieldAtValue(field, value, (Alignment='cut'), (Contact='overlap'), (ExpansionZeroCut=[]), (ShowLeftovers=false), (FigNum=...))`
   - Gives one entry per member: its outline (closed loops with NaN rows, as `fcn_VSkel_shapeAtCut` gives), and its c and e; `touching` lists the pairs of members that touch.
   - It is quick for 'overlap', one multiply-add per member, so it can run in a loop.
3. `fcn_VSkel_animateField(field, values, (Alignment=...), (Contact=...), (FieldLabels='none'|'cut'|'expansion'|'both'), (FileName=...), (FigNum=...))`
   - One frame per value, every member filled.
   - With `FieldLabels`, each member's c or e is written at its centre. `fcn_VSkel_plotLabels` labels one shape below the axes, so a field needs labels at the members.
   - A GIF if `FileName` is given, built the way `fcn_VSkel_animateVertexSkeleton` builds its frames.

All three follow the template (Name=Value options, FigNum last, fast mode with -1). Each has its own test script.

## 6. Code tests planned (not user tests)
- One member, 'cut': the outline equals `fcn_VSkel_shapeAtCut` at every value.
- 'expansion' at `e = C_i`: each member equals its original. At e = 0: its seed (zero area), drawn even with `ShowLeftovers` false.
- Two members of different thickness, 'cut': the thin one is empty past its final cut, the thick one is not.
- Two members that grow into each other: `touching` lists the pair; 'overlap' draws both whole.
- Negative cut past the first outward event: one warning per member.
- Old/new calling forms, wrong inputs, fast mode: the template's usual cases.
- Pruning tests (section 4) are planned with the expansion function, not here.

## 7. Plan
1. `fcn_VSkel_fieldBuild` and `fcn_VSkel_fieldAtValue` with both alignments and `Contact='overlap'` (with the touching list), with tests.
2. `fcn_VSkel_animateField`; then a user test of how a field animation looks.
3. `Contact='merge'` and `'stop'`.
4. A single-polytope expansion function (if `fcn_VSkel_shapeAtCut` with negative cuts does not already serve; not yet checked), then the pruning test set of section 4.
5. A menu demo, if Sean wants one.

## Tests for the user
*None yet: nothing is built. The first will be the look of a field animation (plan step 2).*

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

## Sources
- D041 (Sean's field scenarios, the cut and expansion label), D048 (Q103 "(B), but highly functionalized"), D062 (the 2026-12-16 queue), D065-D068 (this review).
- `Documents/Documentation_VertexSkeleton_labelOptions.md` (ExpansionZeroCut, negative cuts).
- `Documents/Documentation_VertexSkeleton_research_pruning.md` (B034; its significance pruning is not the rule of section 4).
