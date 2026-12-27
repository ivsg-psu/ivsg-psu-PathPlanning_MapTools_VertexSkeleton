# Research: growing a shape by shrinking the open space around it

*Sean's experiment of 2026-12-26 2:55 AM, from his second review of menu demo 10 (T014b). Run by Claude outside the demo, as asked. Since then built into the library and the demo (Q189 A, Q190 A; section 3).*

## Review now
- **(Claude to user)** Section 3, what was built. Its look is judged in menu demo 10 (T014c, in `Documentation_VSkel_DemoExplanation_fields.md`).

**Short answer**
1. **The idea holds.** Put the horse in a very large box and find the vertex skeleton of the space between them. That skeleton gives the horse's growth, past the gap where the demo stops it, with no rule about "crossing itself".
2. **The horse does settle.** After a last event it is a fixed polygon that only gets larger, as Sean expected.
3. **The demo's stop was a limit of its method, not of the horse.** It kept the original set of corners and only slid them outward, which is right until the first corner vanishes. The open-space skeleton removes that corner and goes on.
4. **Panel 6 did not prune what Sean means by N = 1.** It removed a slice of cut, not whole branches. The library already has the branch pruning Sean describes, in `fcn_VSkel_pruneVertexSkeleton`.

## 1. The open-space skeleton
**Method.** The shape, scaled to 3 m, is a hole in a square box; `fcn_VSkel_polytopeFindVertexSkeleton` finds the skeleton as for any shape with a hole. The hole's outline at a cut c is the shape grown by c, as long as the box has not reached it.

![The horse grown by 0, 0.043, 0.15, 0.4, 1 and 3 m, with the open-space skeleton in gray: the legs' gaps fill, the outline loses corners, from 50 to 16](../Images/VSkel_research_openSpace_horse.png)

![The tree grown by the same amounts (its old stop at 0.090 m): from 26 to 12 corners](../Images/VSkel_research_openSpace_tree.png)

**What happens at the horse's first event (0.043 m)?** One short wall between the tail and the leg shrinks to nothing. Nothing crosses there: one corner goes, and growth goes on. When the feet meet, the space between two legs becomes a closed pocket, which shrinks away on its own.

**Does it settle?** Yes. With boxes of 600, 6,000 and 60,000 m the events are the same:

| Shape | Corners at the start | Events | Last event, grown by | Corners after it | Of these, inward |
|---|---|---|---|---|---|
| drawn horse | 49 | 32 | 22 m | 14 | 4 |
| drawn tree | 26 | 16 | 10 m | 10 | 4 |
| drawn dog | 28 | 13 | 28 m | 12 | 3 |
| single bush | 56 | 40 | 150 m | 16 | 7 |

- The final polygon is not the convex hull: some inward corners stay for good, as the L's does.
- "Unchanging" means the same walls and corners; the polygon still grows, and sharp tips (the horse's ear) move out fastest.
- The last events come late, when two almost parallel walls are left. Most of the change is over by 1 m.

**Checks**
- Against MATLAB's `polybuffer` (sharp corners, 200 steps), at 11 amounts per shape: the grown area agrees to 3e-9 of the area for the horse, tree, dog and L, and to 6e-5 for the bush.
- A box twice as large changes no event it shares with the smaller one.
- Time: 0.4 s for the horse and the bush, 0.1 s for the tree and the dog, once per shape.

**Limits.** The box must be large enough for the growth wanted: they meet at about a third to a half of the distance between them, sooner for a shape with a sharp tip.

## 2. Pruning by branches
**What went wrong.** The rule in panel 6 is the one recorded on 2026-12-17 (Q164 A, D068): a level is one stretch of cut between two events. Sean's own words that night were "a diagram whose outermost branches have been trimmed by N levels" (D067), which is what he describes again now: N = 1 removes every branch from a corner to its first junction. Claude's Q164 offered the stretch-of-cut reading, and its record sets the branch rule aside. The code follows the record; the record does not say what Sean meant.

![Top: the tree's skeleton with the pruned branches red, at Levels 0 to 3; bottom: the shape rebuilt from what is left with circles](../Images/VSkel_research_openSpace_branchPruning.png)

- **Levels = 1** removes all 26 corner branches, whole. **Levels = 2** leaves only a piece of the trunk, and **Levels = 3** nothing.
- The bottom row rebuilds the shape with circles along the kept paths, each as large as the clearance there: 99.1% (all of it, but for the drawing's coarse circles), 97.6%, 37.1% and 0% of the area. It never goes outside the original, but its ends are round.
- Sean also asked for a sharp-edged result (D067). At a twig's end, pruning removes the end wall, and the two side walls that are left are almost parallel, so sharp growth makes a long spike. Q190 A: a flat wall closes the end (section 3).

## 3. What was built
**`fcn_VSkel_openSpaceSkeleton(loops, MaxGrowth=...)`** finds the open-space skeleton, making the box as large as the growth needs, and stores it so that `fcn_VSkel_shapeAtCut` reads the grown shape at any growth. It also handles holes (they shrink as the shape grows), islands inside holes, and several shapes at once. The field functions use it, so no member of a field stops any more. Checked against `polybuffer` on the horse, tree, dog, a ring and a U (areas within 1e-6), and by hand on a notch, a hole, an island and two squares.

**`fcn_VSkel_shapeFromPrunedSkeleton(cuts, skeleton, Levels=N)`** prunes N levels of whole branches and rebuilds the shape: the strip from each kept path out to its two walls is put back; where branches were pruned, the walls beside the gap run on to one corner if they turn by about 110 degrees or less, and otherwise a flat wall closes the gap, as far out from the junction as the walls are.

![The tree pruned by one level: left, every branch from a corner to its first junction in red; right, the rebuilt tree, almost the original, with flat ends](../Images/VSkel_demo_fields_panel7_step2.png)

| Shape | N = 0 | N = 1: missing, extra | N = 2: missing, extra |
|---|---|---|---|
| drawn tree | exact | 0.2%, 0.1% | 61%, 0.8% |
| drawn horse | exact | 0.2%, 0.1% | 35%, 0% |
| drawn dog | exact | 0%, 0.3% | 33%, 0.2% |
| showcase floor plan | exact | 0.6%, 0.9% | 67%, 0% |
| single bush | exact | 0.5%, 0.7% | 6.0%, 3.8% |

- **One level costs almost nothing; two levels cost whole limbs.** At N = 2 the branches that went are the twigs and legs themselves. At N = 3 nothing is left of the tree, horse, dog or floor plan (an error says so).
- **Weak point:** the flat end is a choice, not a fact about the shape. A pointed end (the tree's sharpest twig) comes back blunt, and at N = 2 a flat end can stick out a little past the original.
- The older rule by stretches of cut stays in `fcn_VSkel_shapeAtExpansion` for its study; its option is now called `PruneDepths`, so that "levels" means branches everywhere.

## Plan
1. ~~The two functions, the field functions and demo 10, with tests (Q189 A, Q190 A).~~ 2026-12-26.
2. ~~The animator and the labels, when given negative cuts for a single shape.~~ 2026-12-26 (W070): they use `fcn_VSkel_outwardSkeleton`, which puts this skeleton in the library's usual form (`Documentation_VertexSkeleton_labelOptions.md`, section 8). Not done: weighted skeletons.

## Tests for the user
- (none here; T014c is in the demo's explanation)

## Open questions
(none open)

## Change log
- 2026-12-26 03:30, Claude: Q189 answered A (grow through the open space, in this release; the other choices were a later release, or keeping the stop) and Q190 answered A (flat ends; the others were round ends from circles, or side walls run on to a sharp point), both by Sean, 2026-12-26 shortly after 3:00 AM. Built; section 3 added.
- 2026-12-26 02:58, Claude: first version.

## Sources
- Scripts in `Project_VertexSkeleton\scratch`: `claudeRun_openSpace.m` (checks), `claudeRun_openSpace2.m` (settling, pictures); run 2026-12-26.
- D067, D068 (`Documents/Claude/decisions.md`); `Documentation_VertexSkeleton_research_pruneByDepth.md`.
