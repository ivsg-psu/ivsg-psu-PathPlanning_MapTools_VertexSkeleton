# Design: fields of shapes, one cut for all or one expansion for all

*Words:*
- **field:** a set of separate shapes (its members), each with its own skeleton.
- **cut c:** how far a member's walls have moved inward.
- **expansion e:** how far it has grown back from its last point or segment, its seed.
- **final cut C:** a member's last event.

**Status:** DESIGN, 2026-12-16, drafted by Claude (card W035, unattended run, D062). No code yet. The build waits on this review (Q147-Q149), except the parts marked "defaults Claude may build".

## Review now
**(Claude to user)**
- Sections 3 and 4: the two alignments and the two ways of drawing a member (full or pruned).
- Section 5: the three functions proposed.
- Open questions Q147-Q149.

## 1. What it is for
- **Sean's two scenarios (D041, 2026-12-15 00:09):**
  - a field of shapes eroded by **one cut**, where members vanish at different times, so some get a negative e;
  - a field **grown from seed skeletons by one e**, which gives each member its own cut.
- **The limit Sean set:** "we need to be careful about not over-constraining the definition such that future plotting goals cannot be achieved easily."
- **The direction (Q103, D048):** "(B), but highly functionalized", with this first use: "comparisons of expansions of Vskeletons using increasingly pruned (L1 pruned, then L2 pruned, etc.) versions of an original tree, to show how removal of the different branch levels, while expanding outward by the same distance as original object, creates a secondary low-fidelity version of the same object ... test Vgraph as a lossy feature-compression system."
- **What card W046 (2026-12-16) found** (`Documents/Documentation_VertexSkeleton_research_pruning.md`) shapes section 4 here:
  - expanding a pruned skeleton works when each skeleton point grows to its own clearance;
  - pruning by significance gives a smoother ladder than pruning by level.

## 2. One member, in numbers
For member i:
- `C_i`: its final cut, `cut_distance(end)` of its skeleton.
- `c_i`: the cut it is drawn at; `e_i = Z_i - c_i` its expansion, where `Z_i` is the cut at which e = 0. As in `fcn_VSkel_plotLabels`, `Z_i` defaults to `C_i`, and a field may pass one `Z` for every member (`ExpansionZeroCut`).
- Drawn at `0 <= c_i < C_i`: its outline from the stored skeleton (`fcn_VSkel_shapeAtCut`), exact.
- `c_i >= C_i`: gone. With `ShowLeftovers` true, its final points and segments are drawn, as in the animator.
- `c_i < 0`: grown outward past the original by the generic rule: each original corner moves by c times its unit-cut vector. This is exact until the first outward event (`fcn_VSkel_polytopeFirstOutwardCut`), and one warning is given per member past it (D041, Q075 A).

## 3. The two alignments
1. **One cut for all** (`Alignment='cut'`, Sean's erosion field): every member is drawn at `c_i = c`. As c grows, the thinnest members vanish first. Their e, counted from the common `Z`, turns negative once c passes their final cut.
2. **One expansion for all** (`Alignment='expansion'`, Sean's growth field): every member is drawn at `c_i = C_i - e`.
   - At e = 0, every member is its seed.
   - At `e = C_i`, member i is its original shape. Thick members reach theirs later than thin ones.
   - Past that, `c_i < 0`: the member grows beyond its original (section 2).

**Defaults Claude may build:**
- The value list is any vector, the same as `FrameCuts` in the animator.
- Members that meet are drawn overlapping. The field does not merge them; that would be a new skeleton of the union, a different question (Q149).

## 4. Two ways to draw a member
1. **Full** (`Representation='full'`, the default): the member's own skeleton outline at `c_i`, a mitered offset with sharp corners (sections 2-3).
2. **Pruned** (`Representation='pruned'`, `Tau=` a share of the member's size): the skeleton graph pruned by significance, as in card W046 (an arc is removed while its length minus the rise of its radius is below τ). Then:
   - **At expansion e,** each kept skeleton point p, with clearance `r(p)` = min(cut, true distance to the outline) (B034), is drawn as a circle of radius `r(p) - c_i` when that is positive. Here `c_i = C_i - e`, or the common cut.
   - **The union of the circles** is the member. At `e = C_i` with τ = 0 it rebuilds the original to 0.03% of its area (W046).
   - **This is Sean's "expanding outward by the same distance as original object":** the pruned member grows by the same e as the full one, so the two can be compared at every e.
   - **The corners are round, not mitered,** so a full member and a pruned member with τ = 0 differ slightly at sharp corners while c > 0. Q148 asks whether that is acceptable.

## 5. Proposed functions
1. `field = fcn_VSkel_fieldBuild(loopsList, (Names=...), (FigNum=...))`
   - Finds each member's skeleton once and keeps everything later calls need: `Loops`, `Cuts`, `Skeleton`, `Stored` (`fcn_VSkel_storeSkeleton`), `FinalCut`, `FirstOutwardCut`, and for pruning `Nodes`, `Edges`, `Radius`, `Arcs`.
   - `loopsList` is a cell array, one entry per member, each a cell of loops as `fcn_VSkel_polytopeFindVertexSkeleton` takes them (holes allowed for 'full').
2. `[outlines, cuts, expansions] = fcn_VSkel_fieldAtValue(field, value, (Alignment='cut'), (Representation='full'), (Tau=0), (ExpansionZeroCut=[]), (ShowLeftovers=false), (FigNum=...))`
   - Gives one entry per member: its outline (closed loops with NaN rows, as `fcn_VSkel_shapeAtCut` gives), and its c and e.
   - It is quick for 'full', one multiply-add per member, so it can run in a loop.
3. `fcn_VSkel_animateField(field, values, (Alignment=...), (Representation=...), (Tau=...), (FieldLabels='none'|'cut'|'expansion'|'both'), (FileName=...), (FigNum=...))`
   - One frame per value, every member filled.
   - With `FieldLabels`, each member's c or e is written at its centre. `fcn_VSkel_plotLabels` labels one shape below the axes, so a field needs labels at the members.
   - A GIF if `FileName` is given, built the way `fcn_VSkel_animateVertexSkeleton` builds its frames.

All three follow the template (Name=Value options, FigNum last, fast mode with -1). Each has its own test script.

## 6. Code tests planned (not user tests)
- One member, 'cut': the outline equals `fcn_VSkel_shapeAtCut` at every value.
- 'expansion' at `e = C_i`: each member equals its original. At e = 0: its seed (zero area).
- Two members of different thickness, 'cut': the thin one is empty past its final cut, the thick one is not.
- Pruned with τ = 0 at `e = C_i`: area within 0.1% of the original, nothing outside (W046's check).
- Pruned area never exceeds full area at the same e, for c ≥ 0 (inner shapes, W046).
- Negative cut past the first outward event: one warning per member.
- Old/new calling forms, wrong inputs, fast mode: the template's usual cases.

## 7. Plan
1. After this review: `fcn_VSkel_fieldBuild` and `fcn_VSkel_fieldAtValue` with 'full' and both alignments, with tests. These are the defaults Claude may build if Sean says go before answering Q147-Q149.
2. 'pruned' representation (after Q146 and Q148).
3. `fcn_VSkel_animateField`, and a field version of the W046 comparison (one tree, full and τ ladder, grown by the same e).
4. A menu demo, if Sean wants one.

## Tests for the user
*None yet: nothing is built. The first will be the look of a field animation (step 3 of the plan).*

## Open questions
**(Claude to user)**

**Q147.** The two alignments are named `Alignment='cut'` (one cut for all) and `Alignment='expansion'` (one e for all, members grown from their seeds). (A) *Recommended:* these names, default 'cut'; (B) default 'expansion'; (C) other names, in Sean's words.

**Q148.** A pruned member is drawn with round corners (circles around skeleton points), a full member with sharp mitered corners. So at τ = 0 the two differ slightly at sharp corners while c > 0. (A) *Recommended:* accept it, and say so in the help; a pruned member is a low-fidelity stand-in anyway; (B) draw full members the round way too when compared with pruned ones (an option `CornerStyle='round'`); (C) find a mitered rule for pruned members (research, not known to exist).

**Q149.** Members that grow into each other are drawn overlapping. (A) *Recommended:* overlap, with an optional output listing which members touch at each value; (B) merge touching members into one shape and find its skeleton anew (a different question: the skeleton of the union); (C) stop each member where it first touches another.

## Change log
- 2026-12-16 05:47: first version (Claude, card W035, unattended run; Q139 "Card 3 design, and if time permits, an implementation").

## Sources
- D041 (Sean's field scenarios, the cut and expansion label), D048 (Q103 "(B), but highly functionalized"), D062 (tonight's queue).
- `Documents/Documentation_VertexSkeleton_labelOptions.md` (ExpansionZeroCut, negative cuts).
- `Documents/Documentation_VertexSkeleton_research_pruning.md` (expansion by clearance, significance pruning, B034).
