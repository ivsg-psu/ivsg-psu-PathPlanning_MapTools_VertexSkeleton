# Design: label options for the plotting tool (W020)

*Sean's request, kept here word for word so it need not be typed again. Not started: it waits until the W019 demo review (T004) is finished (Sean, 2026-12-14 06:13: "do not respond to this topic change until after we finish up the demo discussion"). Laid out from `Documentation_VertexSkeleton_template.md` once work starts.*

**Status:** QUEUED, 2026-12-14 06:13, Sean Brennan (recorded by Claude).

## Review now
- **(Claude to user)** Nothing yet. Claude's suggestions on the three questions below come after the demo discussion.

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

## 2. Questions Claude is to answer (after T004)
1. How the user picks the cut/expansion label permutations (show: cut, expansion, both; format: plain or worded).
2. Vertex and edge labels: a separate styling option, or one option that is both the flag and the style (a structure); default greys (very light for vertices, very dark for edges); pass-through of any text property.
3. Where to document the feature: the README's function list, or its own Markdown file in `Documents/`.
4. Claude to confirm with Sean which plotting function(s) "the plotting tool" means (E: `fcn_VSkel_animateVertexSkeleton` and/or `fcn_VSkel_plotVertexSkeleton`; not yet asked).

## Plan
1. After T004: Claude's suggestions on section 2, as numbered questions.

## Tests for the user
(none yet)

## Open questions

### Question list
- (none asked yet; see section 2)

## Change log
- 2026-12-14 06:13, Claude: recorded Sean's request (W020), unanswered on purpose.

## Sources
- Sean's chat message of 2026-12-14 06:13.
