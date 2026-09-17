/* HyperplaneSplit.h -- Split a polytope along axis-parallel hyperplanes,
                      deriving the pieces' vertex tangent cones from those
                      of the original polytope.

   Copyright 2026 LattE contributors

   This file is part of LattE.

   LattE is free software; you can redistribute it and/or modify it
   under the terms of the version 2 of the GNU General Public License
   as published by the Free Software Foundation.

   LattE is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with LattE; if not, write to the Free Software Foundation,
   Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA.
*/

#ifndef HYPERPLANESPLIT_H
#define HYPERPLANESPLIT_H

#include <string>
#include <vector>

#include "cone.h"
#include "rational.h"
#include "barvinok/barvinok.h"

/* One axis-parallel cut, `x_{axis} = value'.  AXIS is 0-based. */
struct PolytopeCut
{
	int axis;
	RationalNTL value;

	PolytopeCut() : axis(0) {}
	PolytopeCut(int a, const RationalNTL &v) : axis(a), value(v) {}
};

/* One edge of a cell.  FROM and TO index the cell's cones in list order, and
   RAY is the index, among the rays of cone FROM, of the direction pointing at
   TO.  FROM < TO, so each edge appears once. */
struct CellEdge
{
	int from;
	int to;
	int ray;

	CellEdge() : from(0), to(0), ray(0) {}
	CellEdge(int f, int t, int r) : from(f), to(t), ray(r) {}
};

/* One cell of the subdivision.

   CONES are the vertex tangent cones, one per vertex, exactly as
   `--input-vertex-cones' expects them (not homogenized, not dualized).

   EDGES is the cell's edge graph, derived from CONES by ensureCellEdges and
   cached here because a cut that misses the cell leaves it valid.  It is what
   tells where the cut creates new vertices; it is never written to disk.

   SIMPLICES is empty unless the cell has been triangulated (triangulateCell).
   Entry i is then a list of simplicial cones, each carrying its determinant,
   triangulating the tangent cone of vertex i in CONES.

   SIGNS records, for each cut applied so far, whether this cell is on the
   `<=' side (-1) or the `>=' side (+1). */
struct SplitCell
{
	listCone *cones;
	std::vector<CellEdge> edges;
	std::vector<listCone *> simplices;
	std::vector<int> signs;

	SplitCell() : cones(NULL) {}
};

/* Number of vertices, i.e. of tangent cones, in CELL. */
int splitCellNumVertices(const SplitCell &cell);

/* Which side of `x_[cut.axis] = cut.value' the whole of CELL lies on: -1 when
   every vertex satisfies `x_axis <= value', +1 when every vertex satisfies
   `x_axis >= value', and 0 when the cut meets the cell's interior, so that a
   genuine split is needed.

   A cell that merely touches the hyperplane in a face counts as lying wholly on
   the far side: the near half would be lower dimensional and contributes no
   vertex cone, which is the conclusion splitCell reaches too, one cone at a
   time.  A cell contained in the hyperplane satisfies both `<=' and `>=' and is
   reported as +1, so that it is carried into the upper half rather than being
   claimed by both or by neither.

   One pass over the vertices, against the O(#vertices * #rays * #inequalities)
   of a split, so it is worth running before every split. */
int cellSideOfCut(const SplitCell &cell, const PolytopeCut &cut);

/* Release everything owned by CELL. */
void freeSplitCell(SplitCell &cell);

/* Fill CELL.EDGES, unless it is already filled.

   An extreme ray of the tangent cone at a vertex v runs along an edge, and for
   a bounded polytope exactly one vertex lies on the open ray `v + t*r, t > 0':
   two would put the nearer one inside a segment of the cell, where it could not
   be extreme.  So the far endpoint is found by iterating over vertices and rays.

   This relies on every ray being extreme.  A redundant ray may point through
   the interior of a face straight at another vertex, and would be taken for an
   edge. splitCell never produces one. */
void ensureCellEdges(SplitCell &cell, int numOfVars);

/* Fill CELL.SIMPLICES, unless it is already filled: a simplicial vertex cone is
   copied, any other is triangulated by the backend PARAMS selects.  Every later
   split keeps the cell triangulated. */
void triangulateCell(SplitCell &cell, int numOfVars, BarvinokParameters *params);

/* Chain the simplicial cones of CELL, vertex by vertex, into one list owned by
   the caller.  CELL.SIMPLICES is left empty. */
listCone *takeSimplicialCones(SplitCell &cell);

/* Split CELL along `x_[cut.axis] = cut.value'.

   LOWER receives `CELL & {x_axis <= value}' and UPPER receives
   `CELL & {x_axis >= value}'.  Both are closed and share the cut facet, which
   is what makes the pieces additive for volumes and integrals; it would double
   count lattice points, so the output is not suitable for `count'.

   An empty half comes back with `cones == NULL'.

   The vertex cones of the halves are derived from those of CELL:
   vertices strictly inside a halfspace keep their cone, edges whose endpoints
   lie strictly on either side contribute a new vertex whose cone is obtained by
   projecting the endpoint's rays along the edge into the hyperplane (see
   crossingCones), and vertices lying on the hyperplane have their cone
   intersected with the halfspace through its facet representation.

   A triangulated CELL gives triangulated halves: the simplicial cones
   of a vertex are carried over as-is if we can (cone entirely on one
   half-space, or cut through an edge), and if not it is triangulated
   after cutting.

   CELL is not modified as a cell, but its cached rays and edges are filled in
   if they were missing. */
void splitCell(SplitCell &cell, const PolytopeCut &cut, int numOfVars,
		BarvinokParameters *params, SplitCell &lower, SplitCell &upper);

/* Apply CUTS successively to CELL and append the non-empty results to CELLS.
   Up to 2^|CUTS| cells come back. Empty ones are dropped as they arise.

   CELL is consumed: on return it has been freed. */
void splitCellRepeatedly(SplitCell &cell, const std::vector<PolytopeCut> &cuts,
		int numOfVars, BarvinokParameters *params,
		std::vector<SplitCell> &cells);

#endif /* HYPERPLANESPLIT_H */
