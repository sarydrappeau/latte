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

/* Read vertex V as a vector of rationals. */
static vector<RationalNTL> vertexAsRationals(const rationalVector *v,
		int numOfVars)
{
	vector<RationalNTL> result(numOfVars);
	for (int i = 0; i < numOfVars; i++)
	{
		RationalNTL entry(v->numerators()[i], v->denominators()[i]);
		entry.canonicalize();
		result[i] = entry;
	}
	return result;
}

/* Collect the rays of CONE into a vector, for indexed access. */
static vector<vec_ZZ> rayVector(const listCone *cone)
{
	vector<vec_ZZ> rays;
	for (const listVector *r = cone->rays; r; r = r->rest)
		rays.push_back(r->first);
	return rays;
}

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

/* ----------------------------------------------------------------- */

/* Is W == V + t*RAY for some t > 0? */
static bool liesOnRay(const vector<RationalNTL> &v,
		const vector<RationalNTL> &w, const vec_ZZ &ray, int numOfVars)
{
	RationalNTL t;
	bool haveT = false;
	for (int i = 0; i < numOfVars; i++)
	{
		RationalNTL delta = w[i] - v[i];
		if (ray[i] == 0)
		{
			if (!(delta == RationalNTL()))
				return false;
			continue;
		}
		RationalNTL ti = delta / RationalNTL(ray[i], ZZ(INIT_VAL, 1));
		if (!haveT)
		{
			t = ti;
			haveT = true;
		}
		else if (!(ti == t))
			return false;
	}
	return haveT && sign(t) > 0;
}

void ensureCellEdges(SplitCell &cell, int numOfVars)
{
	if (!cell.edges.empty())
		return;

	vector<vector<RationalNTL> > vertices;
	vector<vector<vec_ZZ> > rays;
	for (listCone *cone = cell.cones; cone; cone = cone->rest)
	{
		vertices.push_back(vertexAsRationals(cone->vertex->vertex, numOfVars));
		rays.push_back(rayVector(cone));
	}

	/* Both endpoints of an edge carry its direction as an extreme ray, so
	   looking only forward still finds every edge, once. */
	for (size_t i = 0; i < vertices.size(); i++)
		for (size_t j = 0; j < rays[i].size(); j++)
			for (size_t k = i + 1; k < vertices.size(); k++)
				if (liesOnRay(vertices[i], vertices[k], rays[i][j], numOfVars))
				{
					cell.edges.push_back(CellEdge((int) i, (int) k, (int) j));
					break; /* at most one vertex lies on a ray */
				}
}
