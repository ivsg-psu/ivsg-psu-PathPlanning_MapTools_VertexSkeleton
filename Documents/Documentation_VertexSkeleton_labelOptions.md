# Design: label options for the plotting tool (W020)

*Sean's request, kept here word for word so it need not be typed again. Not started: it waits until the W019 demo review (T004) is finished (Sean, 2026-12-14 06:13: "do not respond to this topic change until after we finish up the demo discussion"). Laid out from `Documentation_VertexSkeleton_template.md` once work starts.*

**Status:** DONE, 2026-12-15 02:02: T010b passed (D045). First built 01:19 (section 6); changed after T010 (D044, section 7). Designed 2026-12-14 23:58 to 2026-12-15 01:03 with Sean (D040-D043). Started on Sean's word at 11:57 PM ("let's get the plotting tool updated before doing the merge request"), on branch `claude/2026-12-14-VertexSkeleton-W025-timing`.

## Review now
- **(Claude to user)** T023: Figure 11 in section 8, a shape grown far outward, before and now.

## 1. The request

**(User to Claude)** Sean, 2026-12-14 06:13 (chat, ASIDE), verbatim:

> After Sean reviews the demos, our next task will be to update the plotting tool to allow additional optional inputs. Details are shared below, but do not respond to this topic change until after we finish up the demo discussion. Sharing details so that Sean does not have to type them again.
>
> The first optional input is a flag that puts a text area nearby the plotted object that labels the depth of cut or expansion from seed. Here depth of cut, c = 0, means the cutting depth into the original object is zero and c=1 means one unit of erosion has occurred. So c shows to the user increasing cut depth during animations. Similarly, expansion means the exact opposite of c. To explain e, let's assume that an object disappears into point locations (or noting, depending on settings) for c>10 - e.g. the longest main axis of the original object was 10. So e = 0 corresponds to c=10, and as e grows, the plot shows the object growing from the seed point(s) or from nothing (again, depending on settings), until at e=10, the shown object becomes the original object and thus corresponds to c=0. The goal is to show the user the duality between "cutting" and "expansion". In allowing options for the flag, can claude please suggest how to allow the user to specify the following permutations?
> Show: cut labeling only, show expansion labeling only, show both
> Format: plain (c = XXX, e = YYY) or worded (cut = XXX, expansion = YYY)
> If this doesn't make sense, please ask.
>
> The second set of optional inputs are intended to allow vertex and edge labeling and allow the user to changing the styling of these. Specifically, we will define flagLabelVertices and flagLabelEdges that, when turned on, label the vertices as V_1, V_2, V_3, ... V_N, where the numbers are underscored. Similarly, the edges, when the flag is activated, become E_1, E_2, E_3, etc. Suggest a default style where the coloring of each is grey, reserving a very light shade for the vertices and very dark shade for the edges. As well, let's allow the user to input the labeling styles. Sean is unsure of whether this should be done by specifying another set of optional inputs for styling, or instead of a true/false flag, allowing users to pass a structure as both the flag and styling? Claude's suggestion would help
>
> The styling that allows definition of key aspects of these labels including:
>
> * Whether the labels appear as subscripted numbers on the letters V and E ("subscripted"), or numbers only e.g. as 1, 2, 3, next to the vertices ("plain")
> * Whether the labels appear on the inside or outside of vertex, where in/out is defined relative to the interior of the enclosed space
> * Textbox properties
>    * The font size of the labels
>    * The color of the labels
>    * The background of the labels
>    * (anything else - of note: Sean has tools in other repos that allow the user to specify any field that relates to the textbox properties, and if the field exists in the handle for the textbox, the user's input sets this. This allows any textbox property available in MATLAB to be user-defined externally, as pass-through)
>
> Finally, Sean is uncertain where to document this feature of the function. His instinct is to put it in the README within the function-by-function description area (not sure if the template shows this clearly, if not, please discus). Another option is to add another MD file for function documentation within the Documents folder. Again, Claude's suggestion is helpful.

**(User to Claude)** Sean, 2026-12-15 00:09 (chat, on Q072), verbatim:

> One of the challenges with specifying the E parameter is that we may be soon dealing with some unique situations that might challenge the definition of E as being some function of a cut distance. Here's an example. One of the future plotting scenarios is that we might have a field of polytopes wherein we might apply a cut depth across the entire field and watch how the objects in that field, which are disconnected from each other, all eventually erode away to zero. But some will erode away before others. When we flip that concept and have expansion equals 0 when the entire field is eroded, the actual E value for some of the polytopes would be negative because they will not appear at an individual polytope level. until the field's e-value got large enough. In other words, we would have an e-value for the entire field of polytopes and perhaps a separate one for each individual polytope.
>
> Another situation is going to arise where we may be given again a field of separated vertex skeletons, and we will want to grow them out with an increasing e-value all at the same time, such that each of the vertex skeletons is like a seed of a crystal, and the field of polytopes starts off as disconnected and very simplistic shapes but the shapes become more complicated as the e-value increases. In this example, the fields e-value and each individual vertex skeleton e-value matches.
>
> This suggests that the plotting tool for an individual vertex skeleton needs to be able to ingest negative e-values and cut values far larger than the one that would erode the entire object to zero. That way we could build out field plotting tools that use the individual polytope plotting tools as helpers. Does this make sense?
>
> Sharing these future directions because it affects how we define the E value in this particular plotting utility, and that we need to be careful about not over-constraining the definition such that future plotting goals cannot be achieved easily.

## 2. Questions Claude is to answer (after T004)
1. How the user picks the cut/expansion label permutations (show: cut, expansion, both; format: plain or worded).
2. Vertex and edge labels: a separate styling option, or one option that is both the flag and the style (a structure); default greys (very light for vertices, very dark for edges); pass-through of any text property.
3. Where to document the feature: the README's function list, or its own Markdown file in `Documents/`.
4. Claude to confirm with Sean which plotting function(s) "the plotting tool" means (E: `fcn_VSkel_animateVertexSkeleton` and/or `fcn_VSkel_plotVertexSkeleton`; not yet asked).

## 3. What the code does now, and Claude's suggestions (2026-12-14 23:58)

**(Claude to user)** What exists (read from the code, 23:55):
- `fcn_VSkel_plotVertexSkeleton` draws every depth's outline and its vertex arrows, and **always** numbers every vertex at every depth with a plain number (`text(..., sprintf('%.0d', k))`, in the piece's colour). It has no options besides `FigNum`.
- `fcn_VSkel_animateVertexSkeleton` draws the shrinking shape frame by frame (GIF), with options for timing, the skeleton, the frame size and wall weights. It has no labels.
- `fcn_VSkel_plotPolytopeDetails` already has vertex and face (edge) label flags inside its `PlotFormatting` structure (`V1`, `F1`, plain, one colour). `fcn_VSkel_plotPolytopes` has none.

Suggestions (Claude):
1. **Which functions** (section 2 item 4): the two skeleton plotters, `fcn_VSkel_plotVertexSkeleton` and `fcn_VSkel_animateVertexSkeleton`, with the same option names, drawn by one new shared function (`fcn_VSkel_plotLabels`, with its own test script) so the label rules live in one place. In `plotVertexSkeleton` the vertex numbers become an option, off by default; that changes the picture existing callers get (the demos and tests are the only callers found here).
2. **The cut and expansion label** (section 2 item 1): two options. `CutLabel` = `'none'` (default), `'cut'`, `'expansion'` or `'both'`; `CutLabelFormat` = `'plain'` (`c = 0.40 m`, `e = 1.20 m`) or `'worded'` (`cut = 0.40 m`, `expansion = 1.20 m`). The expansion is measured back from the end: e = (the cut at which the shape is finished, the last event) − c, so e = 0 where the shape has shrunk away and e = the last event's cut at the original shape. (Sean's example used the longest axis, 10; the cut at which a shape vanishes is its largest inscribed radius, not its axis, so the last event's cut is used.)
3. **Vertex and edge labels** (section 2 item 2): one option each that is both the flag and the style. `VertexLabels` = `false` (default), `true` (default style), or a structure; likewise `EdgeLabels`. The structure's fields: `Form` (`'subscripted'`, V₁ as `V_{1}` in TeX, the default; or `'plain'`, 1), `Side` (`'outside'`, the default, or `'inside'` the enclosed area), and any text property MATLAB's `text` accepts (`FontSize`, `Color`, `BackgroundColor`, `Margin`, ...), passed straight through; an unknown field is an error that names it. A structure is one option, not two, so a caller cannot set a style while the flag is off, and a style can be saved and reused as one variable.

**(Claude to user) Negative cuts, measured 2026-12-15 00:18** (`scratch\claudeRun_negativeCutW020.m`, log `negativeCutW020.txt`). Sean's proposal (00:18): for c < 0, move the original corners by c × their unit-cut vectors (depth 1). Each edge then moves outward by exactly |c|, the mitered outward offset. Checked against `polybuffer`'s outward mitered offset:
- **Square (convex):** equal at every c tried, down to −2 m (difference 0 to 3e-14 m²). A convex shape has no outward events, so it is exact for every negative c.
- **Floor plan:** equal within 1e-7 m² down to −1.0 m. The first outward event, where an edge beside an inward notch shrinks to zero length, is at c = −1.39 m. At −2 m the generic outline differs by 1.2 m² (it crosses itself where polybuffer closes the notch).
- **Single bush:** equal within 2e-8 m² down to −0.05 m. Its first outward event is at c = −0.09 m (its notches are small). Past it, the difference grows: 0.035 m² at −0.2 m, 2.8 m² at −2 m.
So the rule is exact up to the first outward event and generic past it, as Sean accepts. That event is cheap to find: each edge's length changes linearly with c.

## 4. Label style mock-ups (Q077, 2026-12-15 00:23)

**(Claude to user)** Sean (Q077): "Let's mock up some ideas before committing the function spec. Functions work best if design work happens first." One L-shaped room (6 corners), its skeleton (orange) and the shape at a cut of 0.4 m (pale blue). Vertex labels sit at the original corners, edge labels at the middle of each original edge, pushed outside the area (or inside, bottom middle and right), with a cut or expansion label in the upper right corner in each of its four forms. Made by `scratch\claudeRun_labelMockupsW020.m`.

![Six tiles: M1 black-on-light-grey vertex boxes and white-on-dark-grey edge boxes; M2 light grey vertex text and dark edge text, no boxes; M3 white boxes with a light grey (vertex) or dark (edge) border; M4 grey and black text on white boxes with no border; then M1's and M2's colours with plain numbers placed inside the area.](../Images/VSkel_labelMockups_W020.png)

**Figure 1.** First mock-up sheet: four label styles (M1-M4) and two inside placements.

What Claude sees in them:
1. **M1 shaded boxes:** the clearest split between V and E, readable over the skeleton's lines, but the dark edge boxes are heavy and draw the eye away from the shape.
2. **M2 grey text, no box:** the lightest look, closest to Sean's words. The light grey vertex labels fade where they cross a line (V₄, V₂ against the orange paths).
3. **M3 outlined white boxes:** readable and calm; the border shade tells V from E. It adds 12 small boxes to a 6-corner shape.
4. **M4 grey text on white:** like M2, but the white box hides any line under the text. It also cuts gaps into the walls (E₁, E₄, E₆), which can be read as gaps in the shape.
5. **Inside, plain (bottom middle and right):** inside labels crowd the narrow arms and sit on the skeleton. Outside reads better as the default, as proposed.

**(User to Claude)** Sean, 2026-12-15 00:31: "Sean is trying to think of situations where the background to the objects might not be white, because this would be a particular situation to think about filled text boxes. One of the first impressions, though, is that having the edge colors match between the font and the edges themselves is really useful. Can Claude put up a panel that has the vertex font color match the vertex skeleton orange trace? Just trying to get a sense of what that would look like in terms of readability, particularly for the labels that are inside the boundary."

**(Claude to user)** Second sheet, 2026-12-15 00:32 (`scratch\claudeRun_labelMockups2W020.m`): vertex labels in the skeleton's orange, edge labels in the walls' black; outside and inside; on white, on a green background (a vegetation map) and on a dark one (a satellite image or dark map).

![Six tiles: N1 orange vertex and black edge labels outside; N2 the same inside; N3 inside in bold; N4 bold outside on green; N5 bold inside on green; N6 the matched colours in white boxes with matching borders on a dark background.](../Images/VSkel_labelMockups2_W020.png)

**Figure 2.** Second mock-up sheet: label colours matched to what they label (N1-N6), on white, green and dark backgrounds.

What Claude sees in them:
1. **Matched colours, outside (N1, N4):** easy to read; a label's colour says what it labels. Bold (N4) holds up on green.
2. **Inside (N2, N3, N5): the vertex labels land on their own skeleton paths.** A vertex's inside direction is exactly the path it travels, so an orange label sits on an orange line (V₁, V₂, V₃, V₆ are hard to read; bold does not fix it). If inside stays an option, an inside vertex label must be moved off its path (for example, beside it, between the path and an edge), not along it.
3. **Dark background (N6):** black text cannot be read on it; white boxes with a border in the label's colour keep both the match and the reading. On white or light backgrounds the boxes are not needed.

**(User to Claude)** Sean, 2026-12-15 00:43: "It's unclear to Sean how choice A works for backgrounds such as green. Only bold options were shown, not plain, in the template. Can a mockup show option A specifically for all the panels (N3 drops in prev. panel, N4 and N5 get rebuilt, assume N6 remains same?)"

**(Claude to user)** Third sheet, 2026-12-15 00:45 (`scratch\claudeRun_labelMockups3W020.m`): option A (matched colours, normal weight, no box) everywhere; columns white, green, dark; rows outside, inside.

![Five tiles: option A outside on white and on green, N6's boxed labels on dark (unchanged), option A inside on white and on green.](../Images/VSkel_labelMockups3_W020.png)

**Figure 3.** Third mock-up sheet: option A (matched colours, normal weight, no box) on every background.

What Claude sees in them:
1. **Outside on green (N4a):** still readable at normal weight. The black edge labels are as clear as on white; the orange vertex labels have less contrast on green than on white, but every one can be read.
2. **Inside (N2, N5a):** the background hardly matters, since inside labels sit on the shape's own light fill. The problem is the overlap with the skeleton paths, the same on both backgrounds.
3. So option A (no box) works on white and light colours. Dark backgrounds need the boxes (N6), which the user can set through the style structure.

Sean chose Q079 A (matched colours, no box) on the card, 2026-12-15 about 12:46 AM.

**(User to Claude)** Sean, 2026-12-15 00:46: "Can Claude mock up what choices A, B, and C look like for Q080?"

**(Claude to user)** Fourth sheet, 2026-12-15 00:47 (`scratch\claudeRun_labelMockups4W020.m`), in option A's colours, with the edge labels inside in all three: (A) each vertex label turned halfway from its path toward the next edge; (B) vertex labels outside; (C) vertex labels along the path. A first try at (A) put the labels on the walls; this one moves them further out along the same direction.

![Three tiles: (A) vertex labels between path and wall, (B) vertex labels outside the corners, (C) vertex labels on their paths.](../Images/VSkel_labelMockups4_W020.png)

**Figure 4.** Fourth mock-up sheet: the three choices for inside vertex labels (Q080, Q081).

What Claude sees in them:
1. **(A) beside the path:** better than (C), but not clean. At this cut the gap between a path and its wall near a corner is only a few label-heights wide, so V₁, V₂ and V₆ still touch a line, and V₄ (the inward corner) falls into the pale blue shape. A placement that clears every line would have to check for room, which is more code than a label option deserves.
2. **(B) vertex labels outside:** every vertex label is clear, while the edge labels inside still show the inside choice. The cleanest of the three.
3. **(C) along the path:** the labels sit on their own orange paths; hard to read.

## 5. Function spec (draft, 2026-12-15 00:50; D040-D042)

**(Claude to user)** Written before any code, as Sean asked. Its last two open points, Q082 and Q083, were answered on 2026-12-15 (D043; "Numbering" below).

**New: `fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, thisCut, ...)`**, which draws the labels for the shape at the cut `thisCut` into the current axes (or `Axes=`) and returns the text handles. It is used by both plotters and can be called on its own by field tools later (Sean, 00:09).
- `thisCut`: any number (D041). From 0 to the last event, it uses the skeleton's depths. Past the last event, there are no corners to label (or the leftover points and segments, by option). Below 0, it moves the original corners outward by `thisCut` times their unit-cut vectors, with one warning past the shape's first outward event. (Since 2026-12-26 the shape can grow by any amount, with no warning: section 8.)
- `CutLabel`: `'none'` (default), `'cut'`, `'expansion'` or `'both'`. `CutLabelFormat`: `'plain'` (`c = 0.40 m`) or `'worded'` (`cut = 0.40 m`). `ExpansionZeroCut`: the cut at which e = 0, by default the last event; e = `ExpansionZeroCut` − `thisCut`, so e may be negative. The label sits in the upper right corner of the axes, in a white box with a thin grey border (as on the sheets).
- `VertexLabels`, `EdgeLabels`: `false` (default), `true` or a style structure (D040). Fields: `Form` (`'subscripted'`, the default, V₁ as `V_{1}`; or `'plain'`, 1); `Side` (edge labels only, `'outside'` default or `'inside'`; vertex labels are always outside, D042); any MATLAB text property, passed through. An unknown field is an error naming it. Defaults (D042): vertex labels `Color` the skeleton's orange [0.9 0.4 0.1], edge labels black, `FontSize` 9, no box.
- `FigNum` last, as the template has it.

**`fcn_VSkel_animateVertexSkeleton`** gains `FrameCuts` (any vector of cuts, D041), plus the label options above, passed to `fcn_VSkel_plotLabels` at each frame.

**`fcn_VSkel_plotVertexSkeleton`** gains `VertexLabels` and `EdgeLabels`. Its always-on numbers at every depth go (D040). It draws no single cut, so it takes no `CutLabel`.

**Numbering (D043):**
- `plotVertexSkeleton` labels the original shape only (Q083 A).
- The animation (and `fcn_VSkel_plotLabels`) takes `LabelTracking` (Q084 A). `'original'` (default) puts the labels on the original corners and walls, held still, while the shape shrinks inside. `'inherit'` makes the labels ride on the moving shape by Sean's minimum rule: when corners merge, the survivor takes the smallest of their numbers; at a split, both new corners keep the number of the corner that split; an edge keeps the number of the wall it lies on, and the smallest if two walls come onto one line and cover the same stretch of it (walls on one line but in different places, such as two rooms' tops, keep their own numbers: B032, Q124 B, D052). At each event the plotter matches each new corner to the old corners that arrive at the same point, and each new edge to the old edge on the same line that covers part of it. The skeleton finder is not changed.

## 6. Built (2026-12-15 01:19)

**(Claude to user)** As section 5, with these choices made while building:
- **A new function, `fcn_VSkel_polytopeFirstOutwardCut`,** gives the first outward event. Both the animation and the labels need it, so it lives in one place. Its test checks a U-shape (−0.5 exactly), a square and an L-shape (none), polybuffer's area before the event, and the floor plan (−1.387 m).
- **The animation:**
  - `FrameCuts` keeps the order given.
  - `ShowLeftovers` (default false) keeps the end points and segments past the last event.
  - When `CutLabel` is shown, it replaces the title "Cut distance ...".
  - With labels, the margin round the shape is larger (12% instead of 5%) and the GIF gets more colours (section 7).
- **Label numbering:** corners and walls are numbered in the order of the skeleton's first depth (the input after its clean-up). Each label's number is in its `UserData`, so tests and later tools can read it.
- **Tests:**
  - `fcn_VSkel_plotLabels`: 2 DEMO cases, 6 TEST cases, 3 FAST cases. One TEST case labels the floor plan at every depth with `'inherit'` and checks that each edge's number names a wall parallel to it.
  - The animation: TEST cases 20013 (FrameCuts) and 20014 (labels).
  - `plotVertexSkeleton`: TEST case 20005 (labels), and 20003 now checks that nothing is labelled by default.
  - All pass.

The first pictures (01:19) were replaced after Sean's review T010. Figures 5 to 10 are in section 7.

## 7. Changes after T010, and the pictures (2026-12-15 01:58)

**(User to Claude)** Sean, 2026-12-15 01:40 (T010), in short: the c and e box should have no border, since it was confused with the grey "archived" outlines; it must never cover a label, so it goes centred below the drawing; it keeps fixed decimals and a place for the sign, so it never changes width and its words do not move. Two more typical examples were asked for: a random convex shape with 7 sides, and a non-convex one of about 7, since the square rooms are "likely a worst case". The figures are to be numbered. In the two-rooms plot, the skeleton lines were "a little too thick and overpowering", and the yellow and magenta squares confusing. "Colors and readability are overall very good." Q085 A: the event outlines stay, thin, dashed and light, with a legend. Q086 B, with Sean at 01:48: "the goal is to wrap up this plotting work and move on": `LabelShrink` now. D044.

**(Claude to user)** What changed:
- **The c and e box:**
  - It sits centred below the drawing, below the axes and their tick labels, in every plot, with no border.
  - It uses a fixed-width font. Every number gets the same width, with a space kept for the minus sign and the same decimals (3 significant figures of the last event). An animation passes in the range of all its frames (`CutLabelRange`), so the box's words never move.
- **`LabelShrink`** (`'inherit'` only): each piece's labels get smaller with the piece, at the piece's size against the original's, with the distance from the shape scaled too. They never go below 7 points (`true`; 5 until T010b, D045) or a size given.
- **`plotVertexSkeleton`:** the paths are 1.5 points wide (were 3). The shape at each event (the yellow and magenta squares: the two rooms at a cut of 0.5 m, when the neck has become a segment) is now thin, dashed and light. A legend names the three kinds of line.
- **GIF colours:** the background's own colour is always kept exactly in the GIF's colour map, and a GIF with labels gets 256 colours. Before, the background could be lumped in with a light shade of a line and came out grey or tinted. That was also why the older GIFs' background was grey (about 0.945): not, as Claude first thought, the way frames are captured.
- **Tests:** `fcn_VSkel_plotLabels` TEST 20003 now checks the box's place, border, font and fixed width; new TEST 20007 checks `LabelShrink`. `plotVertexSkeleton` TEST 20003 checks the thinner paths, the dashed event outlines and the legend. All pass.

![The two rooms' skeleton: the original outline solid with corner dots; the rooms at the first event dashed and light (yellow, magenta); thin vertex paths; orange corner labels V_1 to V_12 and black edge labels E_1 to E_12 outside; a legend below.](../Images/VSkel_labels_plotVertexSkeleton_W020.png)

**Figure 5.** Two rooms joined by a neck, `fcn_VSkel_plotVertexSkeleton(..., VertexLabels=true, EdgeLabels=true)`. Labels crowd in the narrow neck (V₁₀ with E₁₀, V₃ with E₂).

![Animated: the two rooms shrink inside fixed corner and edge labels; below the drawing, the c and e line counts c up and e down without changing width.](../Images/VSkel_labels_animateOriginal_W020.gif)

**Figure 6.** The two rooms, labels held on the original shape (`LabelTracking='original'`, `CutLabel='both'`).

![Animated: the shape starts grown outward, shrinks to its original outline, its neck closes and it splits; merged corners take the smallest number; past the last event only the c and e line remains, with a negative expansion.](../Images/VSkel_labels_animateInherit_W020.gif)

**Figure 7.** The two rooms, labels riding on the shape (`LabelTracking='inherit'`, `CutLabelFormat='worded'`), from a cut of −0.6 m (grown outward first) to 0.3 m past the last event. The worst case for crowding: four corners and four edges meet at once in each square room.

![Animated: a random 7-cornered convex shape shrinks to a point; its corner labels ride on the corners and drop out as corners merge, its edge labels on the edges.](../Images/VSkel_labels_convex7_W020.gif)

**Figure 8.** A random convex shape with 7 corners (`fcn_VSkel_loadTestShape('random convex', Seed=3)`; 5 events, the last at 3.12 m), `LabelTracking='inherit'`.

![Animated: a random 7-cornered shape with two inward corners shrinks, splits into two pieces, and each shrinks to a point; the labels ride on the shape.](../Images/VSkel_labels_nonconvex7_W020.gif)

**Figure 9.** A random non-convex shape with 7 corners, 2 of them inward (7 random angles and distances of 2.5 to 5 m from the centre, seed 318 of `scratch\claudeRun_labelPicturesW020.m`; 5 events, up to 2 pieces, the last event at 1.84 m), `LabelTracking='inherit'`.

![Animated: the same shape as Figure 9, its labels getting smaller as the pieces shrink, down to 7 points.](../Images/VSkel_labels_nonconvex7shrink_W020.gif)

**Figure 10.** Figure 9 with `LabelShrink=true` (retaken with the 7-point minimum after T010b).

What Claude sees in them:
1. **Figures 8 and 9 crowd far less than Figure 7,** as Sean expected: corners merge one or two at a time, and each merge removes a label.
2. **Figure 10:** the labels shrink smoothly. At the 480 × 360 GIF size, the first 5-point minimum was barely readable in the last frames, so the minimum is now 7 points (Sean, T010b).
3. **Figure 8's random shape has two corners very close together** (top left, V₆ and V₇), so their labels touch from the start. That is the shape, not the labels.

## 8. Growing outward past the first event (W070, 2026-12-26)

**(Claude to user)** Until now, a negative cut moved the original corners outward. That is right only up to the first outward event, where a wall vanishes or a gap closes; past it the outline crossed itself, with a warning. Now the animation and the labels get the grown shape from the skeleton of the open space around it, as the fields do, so it is right however far it grows.

![Two rows, before and now. Top: the horse grown by 0.3 m; before, its outline crosses itself between and below the legs; now, the legs are one block with a small closed-off gap under the belly. Bottom: the two rooms grown by 2.6 m; before, two white notches with labels piled up at them; now, a plain rectangle with labels V1, V2, V6, V7, V8, V12 and E1, E5, E6, E7, E11, E12.](../Images/VSkel_labels_outwardGrowth_W070.png)

**Figure 11.** The drawn horse grown by 0.3 m, and the two rooms grown by 2.6 m (first outward events at 0.035 m and 2 m), with `LabelTracking='inherit'`. Black: the original shape.

- **The numbers follow the same rule as when shrinking** (section 5). In Figure 11 the notches between the rooms close: corners V₂ and V₅ meet and the smaller number stays, as do V₈ and V₁₁; the walls of the notches go with their labels. The two halves of the top keep E₁₁ and E₇, since they are in different places on one line.
- **New function `fcn_VSkel_outwardSkeleton`** gives the skeleton for cuts below 0 in the library's usual form. Both plotting functions use it. Its first stretch is the original shape itself, so nothing changes up to the first outward event, and nothing at all for a convex shape.
- **Exactly at an event** the shape is now drawn as it is just after it (the U at -1.00 m is a plain block, without the slit), as it always was for cuts above 0.
- **Separate pieces** that grow into each other now join; before, they were drawn on top of each other.
- **Still limited:** a weighted skeleton (walls at different speeds) is exact only up to its first outward event, and still warns past it.
- **Checked by code:** the areas agree with `polybuffer` in small steps (U, two rooms, horse, ring, tree, bush; to 3e-9 of the area). On all 69 stored shapes with an area, grown up to their own size, no event changes the area, and every edge lies on the line of the wall its number names, moved out by the growth.

## Plan
1. ~~After T004: Claude's suggestions on section 2, as numbered questions.~~ Section 3, 2026-12-14 23:58; Q071-Q073.
2. ~~After the answers: the documentation place and the default greys (section 2 items 2-3), then build, test (one test case per option value), pictures in this file, full check.~~ Built 2026-12-15 01:19 (section 6); full check and commit next.
3. ~~Sean reviews the pictures and GIFs in section 6 (T010).~~ Minor edits, 2026-12-15 1:40 AM (section 7, D044).
4. ~~The T010 edits, the new figures, full check, commit (section 7); then T010b.~~ T010b passed, Sean 2026-12-15 2:01 AM: "use 7 point minimum ... The inheritance of vertices is intuitive and seems to work well." (D045)

## Tests for the user
- **T023** (2026-12-26, W070) Look at Figure 11 in section 8 (no MATLAB needed). Code has checked that the outline and the numbers are right. Please judge:
  - Top right: does the horse read as the same horse, grown?
  - Bottom right: is it clear why V₂ and V₈ sit in the middle of the long walls, or would a reader expect no label there?
- **T010b** (2026-12-15, W020, retest of T010) Look at Figures 5 to 10 in section 7 (no MATLAB needed; they are made by the library's own functions). Code has already checked the c and e line's place, font and fixed width, `LabelShrink`'s sizes, and the plot's line widths and legend (the test scripts). Please judge:
  - The c and e line below the drawing (Figures 6 to 10): is it easy to read, and do its words stay still?
  - Figure 5: are the thinner paths and the dashed event outlines clear now?
  - Figures 8 and 9: does the minimum rule make the merges and the split easy to follow?
  - Figure 10: is `LabelShrink` worth keeping, and is a 5-point minimum right, or larger?

## Open questions

### Question list
- (none open)

## Change log
- 2026-12-26, Claude (W070): section 8 added; negative cuts are right for any amount (D089). T023 posted.
- 2026-12-26 22:00, Claude (card #1, W067): Q081 (what Side='inside' does for vertex labels; replaced Q080 after sheet 4) was still listed as open. Sean answered it A on 2026-12-15 (D042): `Side` moves edge labels only, and vertex labels are always outside. Also answered then: Q076 A (help text and a README line) and Q079 A (matched colours, no box); Q077 and Q078 were replaced after the mock-ups. Q082 and Q083 (section 5): D043.
- 2026-12-14 06:13, Claude: recorded Sean's request (W020), unanswered on purpose.
- 2026-12-14 11:58 PM, Claude: section 3, suggestions; Q071-Q073 asked.
- 2026-12-15 about 12:01 AM, Sean (clickable): Q071 A (both plotters, one shared helper), Q073 A (one option each, flag or structure); Q072 open for discussion. D040.
- 2026-12-15 00:09-00:19: Sean's field scenarios (section 1); Claude's e = reference cut − c (Q074, unanswered, replaced); Sean on negative cuts (00:18); measured (section 3); Q075 A, adopt with a warning past the first outward event. D041. Section 3 item 2 is replaced by D041.

## Sources
- Sean's chat message of 2026-12-14 06:13.
