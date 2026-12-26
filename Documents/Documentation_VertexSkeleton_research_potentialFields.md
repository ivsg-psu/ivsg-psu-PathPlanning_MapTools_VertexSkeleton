# Research: vertex skeletons with potential fields (literature)

Card W049 (G5, draft), 2026-12-16. Written by Claude for Sean Brennan during the unattended run of 2026-12-16 (D062). Web search snippets only (Q141 A): no paper was read in full tonight.
- Each claim says whether it came from a search snippet or from Claude's memory.
- Memory items are **unverified** and listed for an attended read.

## Review now
**(Claude to user)**
- The short answer.
- Section 3, what seems new with the straight skeleton.
- Section 4, the reading list for an attended session.
- Q154 is at the end.

**Sean's question (2026-12-16 05:19):** has combining vertex skeletons with potential fields for obstacle avoidance been done? It resembles Voronoi diagrams combined with potential fields, used to escape local minima when they are detected. Sean suspects the same can be done here, perhaps with the hallways (the walkway of `fcn_VSkel_pruneVertexSkeleton`).

**Short answer:**
- **With Voronoi diagrams and medial axes, yes, often,** since at least the early 1990s. Three lines of work:
  - **hybrids:** a global search on the Voronoi graph, a local potential field;
  - **navigation functions built from a skeleton of free space,** free of local minima;
  - **potentials shaped by the Voronoi diagram,** which hold a vehicle in the middle of free space (Stanford's "Voronoi field").
- **With the straight skeleton (mitered offsets, this library), no prior use in planning was found.** The straight skeleton appears in planning work only for offsetting, for example UAV coverage around no-fly zones. That is a limit of tonight's search, not proof of absence.
- **What the straight skeleton would add** (section 3):
  - **a field that is exactly polygonal:** its level sets are the mitered offsets;
  - **weights:** a heavier wall pushes the field away, which no Voronoi method in the snippets offers;
  - **a stored form** read in one multiply-add;
  - **local updates** (card #6).

## 1. What the search found (snippets)
1. **Voronoi valleys are potential minima.** A 1992 paper by Hwang and Ahuja, *IEEE Transactions on Robotics and Automation*, notes that with a potential-field representation of free space, "the valleys of potential minima define the Voronoi diagram". Their planner searches globally along those valleys and refines locally with the field. This is the classic form of Sean's idea. [potential field TRA 1992](https://migrate2wp.web.illinois.edu/html-files-to-import/publications/potential_field_TRA_1992.pdf)
2. **Where local minima lie on the Voronoi graph:** course notes say that for robots of finite size, the critical points and lines of the Voronoi diagram are where Voronoi paths have local minima. [CMU 15-381 lecture](https://www.andrew.cmu.edu/course/15-381/lectures/Lecture-12-Motion.pdf)
3. **A Voronoi-plus-potential-field hybrid that redefines the repulsive field to avoid local minima,** with the Voronoi part keeping the robot out of concave traps (year not confirmed). [acta.uni-obuda.hu](https://acta.uni-obuda.hu/8_10.pdf)
4. **Voronoi Uncertainty Fields** (Ok, Ansari, Gallagher, Dellaert; ICRA 2013 by the file name): Voronoi vertices as waypoints on the top level, a potential field below. "The global planner will pull the robot out of this state", the trap. [Ok13icra.pdf](https://dellaert.github.io/files/Ok13icra.pdf)
5. **Escaping by random walks:** Barraquand and Latombe's randomized planner escapes potential minima by random walks. [Random sampling scheme](https://www.academia.edu/145890460/A_Random_Sampling_Scheme_for_Path_Planning)
6. **Voronoi roadmaps with sampled "bridges"** (Foskey, Garber, Lin, Manocha, UNC). Their paper also notes that the generalized Voronoi diagram can guide a potential-field planner (the cited source was not identified). [icra2k.pdf](https://gamma.cs.unc.edu/VORONOI/icra2k_paper/icra2k.pdf)
7. **A Voronoi-shaped potential in a car's planner:** a 2019 paper on hybrid-state A* uses a cost based on the Voronoi diagram, with its edges as a reference path, "similar characteristics as the potential introduced by Dolgov et al. (2008)". Dolgov, Thrun and colleagues planned Stanford's Urban Challenge car "Junior" through parking lots, and Toyota patents by Dolgov and Thrun process a generalized Voronoi diagram of a parking lot. [arXiv 1911.03139](https://arxiv.org/pdf/1911.03139), [Dolgov et al. 2008](https://cdn.aaai.org/Workshops/2008/WS-08-10/WS08-10-006.pdf), [patent US8392117](https://patents.google.com/patent/US8392117)
8. **A skeleton grown by wavefront, with a potential spread from it,** and a section on escaping local minima (a DTIC thesis on channel-based navigation; only its table of contents was seen). [ADA326069](https://apps.dtic.mil/sti/pdfs/ADA326069.pdf)
9. **Straight skeletons in planning: only for offsetting.** A UAV coverage paper offsets no-fly zones by the straight skeleton because it "maintains sharp corners". A coverage-planning thesis has a section relating the straight skeleton to the generalized Voronoi graph (contents only). [arXiv 2411.07053](https://arxiv.org/pdf/2411.07053), [Waterloo thesis](https://uwspace.uwaterloo.ca/bitstream/handle/10012/12240/Brown_Stanley.pdf?sequence=3)

## 2. From Claude's memory (unverified; to read in an attended session)
- **Latombe's NF2 navigation function** (*Robot Motion Planning*, 1991; Barraquand, Langlois, Latombe 1992). On a grid:
  - a wavefront from the obstacles finds the skeleton of free space;
  - a potential is spread along the skeleton from the goal, then outward from the skeleton;
  - the result has no local minima, and its paths keep to the middle of free space.

  This is very close to "a skeleton plus a potential field, using the hallways". Item 8 above may be a later use of it.
- **Rimon and Koditschek's navigation functions** (1992): fields built to have no local minima but the goal, for spheres and star-shaped worlds (snippet 3 of the medial-axis search agrees in outline).
- **Dolgov, Thrun et al. 2010 (IJRR),** the "Voronoi field" in Junior's planner. As remembered, the potential grows near obstacles and falls to zero on the Voronoi edges, scaled so that it matters only within a set distance of obstacles. Unlike a plain repulsive field, it keeps the car in the middle of narrow passages without blocking them. The exact formula is not checked.

## 3. What the straight skeleton could add
These are claims to test, not results.
1. **A ready-made field: the roof.** The time at which the shrinking front passes a point is its cut, and this "roof" over the shape is a terrain: each point is swept once (Biedl et al. 2015, Lemma 4, quoted in `Documentation_VertexSkeleton_weightedLimits.md` section 3).
   - The roof is low at the walls and high in the middle. Its ridges are the skeleton; its peaks are the skeleton's last points.
   - As a repulsive field, the roof (or a function of it) has level sets that are exactly the mitered offsets: polygons with sharp corners, not the rounded offsets of the Euclidean distance.
   - Going uphill on the roof leads to a ridge, the hallway, without getting stuck on a slope. But the peaks are local maxima where a robot following the field would stop, just as with Voronoi vertices. So it is no navigation function by itself.
2. **Hallways from the skeleton graph, the global level.** The walkway (the 2-core of the graph) and its clearances give a roadmap with safety margins, as the Voronoi roadmap does in items 1, 4 and 6. Path on the hallway graph, potential field near the robot: the hybrid of item 4 with the straight skeleton in place of the Voronoi diagram.
   - **Caveat B034:** along line-segment stretches the stored cut is not the clearance (`Documentation_VertexSkeleton_research_pruning.md` section 3). It must be fixed first.
3. **Weights: a direction-dependent safety margin.** In the weighted skeleton a heavier wall moves in faster, so the hallway keeps further from it ("keep away from the road edge, less from the fence"). No Voronoi method in the snippets weights its obstacles this way. The weighted Voronoi diagrams exist but are curved; the weighted straight skeleton stays polygonal.
4. **Speed and updates.**
   - The stored skeleton gives the shape at any cut in one multiply-add (`fcn_VSkel_shapeAtCut`).
   - A local change of the map changes the skeleton only within two rings of faces (card #6), so the field and the hallways can be updated locally.
   - The convex-piece rule (card #5) gives the shape at one cut with no skeleton at all, for rooms and corridors.
5. **Escaping local minima, Sean's suggestion:**
   - **How:** when a local potential field stalls, step to the nearest hallway (go up the roof) and follow the hallway graph toward the goal, then hand back to the field. This is items 1 and 4's scheme on the straight skeleton.
   - **What a test should check:** that every stall point of a typical field (a concave obstacle) has a path uphill to a hallway that leads on to the goal. That is true whenever the hallway graph is connected between the robot's region and the goal's, which the weighted case keeps by Lemma 15 for shapes with holes.

## 4. Reading list for an attended session
1. Hwang and Ahuja 1992, *A potential field approach to path planning*, IEEE TRA (the link in section 1 item 1).
2. Latombe 1991, *Robot Motion Planning*, the chapter on potential fields (NF1, NF2); Barraquand, Langlois, Latombe 1992.
3. Dolgov, Thrun, Montemerlo, Diebel 2010, *Path planning for autonomous vehicles in unknown semi-structured environments*, IJRR (the Voronoi field; the 2008 workshop version is linked above).
4. Ok, Ansari, Gallagher, Dellaert 2013, *Path planning with uncertainty: Voronoi uncertainty fields*, ICRA.
5. Rimon and Koditschek 1992, *Exact robot navigation using artificial potential functions*, IEEE TRA.
6. The DTIC thesis ADA326069 (skeleton by wavefront, potential from it, escape).

## 5. The study's plan (written 2026-12-26 before any run)
Card W057, Q154 A (D070). Script: `Studies/script_study_VSkel_potentialFieldsW057.m`.

**Question.** When a potential field stalls, does stepping to the nearest hallway of the skeleton and following it get the robot to its goal (section 3 item 5)? Is that better than the simpler choices: escaping at random, or following the hallway with no field at all?

### 5.1 The setting
- **Robot:** a disc of radius 0.2 m, moving in steps of 0.05 m, that knows the whole map. No speed limits, turning limits or sensor noise.
- **Maps:** `showcase warehouse` (20 x 10 m, 2 pillars, a dock notch), `warehouse with perimeter pillars` (24 x 14 m, 7 pillars), `showcase floor plan with loop` (1 m corridors, rooms), and one map of the study's own, `U rack` (20 x 12 m, a U-shaped rack open to the west: the concave obstacle Q154 asks for).
- **Pairs:** 200 random start and goal pairs per map, at least 3 m apart, each at least 0.3 m from every wall. Seed 2 for the comparison; seed 1, 50 pairs per map, for tuning. Tuning pairs are never used in the comparison.
- **Distances to walls** are true distances. The cut is never used as a distance (B034).
- **The hallway graph:** `fcn_VSkel_pruneVertexSkeleton` with `Levels=1` (corner branches removed, dead-end rooms kept). An edge is used only if the robot fits along all of it.

### 5.2 The methods
| Name | What it does | From |
|---|---|---|
| Field | Attraction to the goal, repulsion from the nearest wall; always steps downhill | the plain baseline |
| Shaped field | The same, with a repulsion that falls to zero on the hallway | section 1 item 7; section 2, Voronoi field (formula from memory, not checked) |
| Random escape | Field; at a stall, a random walk, then the field again | section 1 item 5 |
| Hallway escape | Field; at a stall, straight to the nearest hallway the robot can reach, along it toward the goal, then the field again | section 3 item 5, Sean's idea |
| Hallway first | Route on the hallway graph from the start; the field pulls to a point moving ahead along the route | section 1 item 4; section 3 item 2 |
| Hallway only | The route on the graph, no field | the skeleton-based navigation function in its simplest form |

- The two hallway methods without a moving pull (escape, only) are run a second time on a **Voronoi graph** of the same walls (from closely spaced wall points), since the document's question is what the straight skeleton adds to a known scheme.
- **A stall** is measured, not guessed: no point on circles of 0.05 m and 0.01 m around the robot (64 directions) has a lower potential.
- The plain field's repulsion is faded out near the goal, so that a goal near a wall is not a stall by construction. This is a common correction (from Claude's memory, not looked up); without it the baseline would look worse than it needs to.

### 5.3 Fair tuning
Every method with a field gets the same budget: 12 settings of repulsion strength and range, then 4 of its own setting. The setting kept has the highest share of goals reached over all tuning pairs; ties (within 0.5 points) go to the shortest paths. The whole 12-setting table is reported, to show how much the result depends on it. The comparison is repeated with robot radii of 0.1, 0.3 and 0.4 m and with half the step.

### 5.4 Independent checks
1. **Distances:** the study's distance function against closely spaced points on the walls; and every path's smallest clearance recomputed that way.
2. **Length:** every path that reaches its goal must be at least as long as the shortest path of a point robot (visibility graph), which does not use the study's stepping code.
3. **Hallway edges:** `clearances` gives the ends of an edge only. The smallest distance along the whole edge is computed as well, and the two are compared.

### 5.5 Controls
- **Must fail:** the shape `two equal rooms` (two separate rooms), start in one, goal in the other. Any method that reports a goal reached is broken.
- **The plain field must fail:** start deep in the U rack, goal straight behind it.
- **The plain field must succeed:** start and goal in the open with nothing between them.

### 5.6 What would show the idea is wrong
1. **No problem to solve:** the tuned plain field stalls on fewer than 10% of pairs on most maps.
2. **It does not work:** a hallway escape fails on any pair joined by free space wide enough for the robot. Section 3 item 5 says *every* stall has a way out, so one failure that is not a coding error refutes that wording; more than 1% refutes the method.
3. **Any escape would do:** the random escape reaches as many goals, with median paths no more than 20% longer on the pairs where the field stalled.
4. **The field adds nothing:** hallway only reaches as many goals with paths as short, or shorter.
5. **Nothing new:** the Voronoi graph does as well on goals, length and clearance. The idea then holds, but it is not an argument for the straight skeleton.

### 5.7 The weighted part
Q154 A asked for weighted and unweighted. The weighted skeleton does not take holes yet (card #1), so it cannot run on these maps. It is tried on the hole-free `showcase floor plan` only: some walls get weight 2, and the hallway route's distance to those walls is compared with the unweighted route's. **It would be wrong if** the distance to the heavy walls does not grow.

## Open questions
**(Claude to user)** None yet.

## Change log
- 2026-12-26 04:29: section 5, the study's plan, added before any run (Claude, W057). Q154 closed, moved here:
  - **Q154.** Next step for skeleton plus potential fields? (A) *Recommended:* after B034 is fixed, a scratch study on the showcase warehouse: a simple attractive-repulsive field that stalls behind a concave obstacle, and the escape of section 3 item 5 by the hallway graph, weighted and unweighted; (B) first the attended read of section 4 (Latombe's NF2 above all), then decide; (C) leave it. **Answer (Sean Brennan, 2026-12-17, D070): "A, but B must happen as well".**
- 2026-12-16 05:59: first version (Claude, card W049, unattended run; web search snippets only, Q141 A).

## Sources
The links in section 1 (search results seen 2026-12-16), and:
- [Straight skeleton, Wikipedia](https://www.wikipedia.org/wiki/Straight_skeleton)
- [Aurenhammer and Walzl, Straight skeletons and mitered offsets of nonconvex polytopes](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7175731/)
- [Columbia, Robot path planning using generalized Voronoi diagrams](https://www.cs.columbia.edu/%7Epblaer/projects/path_planner/voronoi.html)
- [McGill roadmaps lecture](https://cim.mcgill.ca/~yiannis/417/2011/LectureSlides/05-o-RoadMaps.pdf)
- [The Bulldozer technique, local minima in APF navigation (arXiv 2512.23672)](https://arxiv.org/pdf/2512.23672)
