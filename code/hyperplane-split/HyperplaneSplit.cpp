/* HyperplaneSplit.cpp -- Split a polytope along axis-parallel hyperplanes.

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

#include "HyperplaneSplit.h"

using namespace std;

/* ----------------------------------------------------------------- */

int splitCellNumVertices(const SplitCell &cell)
{
	return lengthListCone(cell.cones);
}

int cellSideOfCut(const SplitCell &cell, const PolytopeCut &cut)
{
	bool below = false, above = false;

	for (const listCone *cone = cell.cones; cone; cone = cone->rest)
	{
		const rationalVector *v = cone->vertex->vertex;
		RationalNTL coordinate(v->numerators()[cut.axis],
				v->denominators()[cut.axis]);
		coordinate.canonicalize();

		if (coordinate < cut.value)
			below = true;
		else if (coordinate > cut.value)
			above = true;
		if (below && above)
			return 0; /* the cut separates two vertices, so it really cuts */
	}

	/* Only one of the two can be set here, and neither is set exactly when
	   every vertex lies on the hyperplane; the cell then satisfies both
	   inequalities and is handed to the upper half by convention. */
	return below ? -1 : +1;
}

void freeSplitCell(SplitCell &cell)
{
	freeListCone(cell.cones);
	cell.cones = NULL;
	cell.edges.clear();
}
