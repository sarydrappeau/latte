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

#include <algorithm>
#include <cassert>
#include <map>

#include "HyperplaneSplit.h"
#include "LattException.h"
#include "dual.h"
#include "ramon.h"
#include "triangulation/triangulate.h"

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

/* Divide V by the gcd of its entries and return that gcd, so that a caller
   tracking a determinant knows what the row was divided by.  Leaves the zero
   vector alone, returning 1. */
static ZZ makePrimitive(vec_ZZ &v)
{
	ZZ g;
	g = 0;
	for (int i = 0; i < v.length(); i++)
		g = GCD(g, v[i]);
	if (g == 0)
		return ZZ(INIT_VAL, 1);
	if (g != 1)
		for (int i = 0; i < v.length(); i++)
			v[i] /= g;
	return g;
}

static bool isZeroVector(const vec_ZZ &v)
{
	for (int i = 0; i < v.length(); i++)
		if (v[i] != 0)
			return false;
	return true;
}

/* Collect the rays of CONE into a vector, for indexed access. */
static vector<vec_ZZ> rayVector(const listCone *cone)
{
	vector<vec_ZZ> rays;
	for (const listVector *r = cone->rays; r; r = r->rest)
		rays.push_back(r->first);
	return rays;
}

/* Build a cone with the given vertex and rays.  DETERMINANT is the determinant
   of RAYS when the caller already knows it, and zero when it does not (it is then recomputed) */
static listCone *makeCone(const vector<RationalNTL> &vertex,
		const vector<vec_ZZ> &rays, int numOfVars, const ZZ &determinant)
{
	listCone *cone = createListCone();
	cone->coefficient = 1;
	cone->vertex = new Vertex(new rationalVector(vertex));
	listVector **tail = &cone->rays;
	for (size_t i = 0; i < rays.size(); i++)
	{
		*tail = createListVector(rays[i]);
		tail = &(*tail)->rest;
	}
	cone->determinant = determinant;
	ensureConeDeterminant(cone, numOfVars);
	return cone;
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
	for (size_t i = 0; i < cell.simplices.size(); i++)
		freeListCone(cell.simplices[i]);
	cell.simplices.clear();
}

/* ----------------------------------------------------------------- */

/* The line through V along RAY, as a key shared by every point of the line and
   by both orientations of RAY: the primitive direction with its first nonzero
   entry k made positive, then V slid along the line to x_k = 0.  ORIENTATION
   receives the sign taken off the direction. */
static vector<ZZ> lineKey(const vector<RationalNTL> &v, const vec_ZZ &ray,
		int numOfVars, int &orientation)
{
	vec_ZZ direction = ray;
	makePrimitive(direction);
	int k = 0;
	while (IsZero(direction[k]))
		k++;
	orientation = sign(direction[k]);
	if (orientation < 0)
		direction = -direction;

	vector<ZZ> key;
	for (int i = 0; i < numOfVars; i++)
		key.push_back(direction[i]);
	RationalNTL t = v[k] / RationalNTL(direction[k], ZZ(INIT_VAL, 1));
	for (int i = 0; i < numOfVars; i++)
	{
		RationalNTL x = v[i] - t * RationalNTL(direction[i], ZZ(INIT_VAL, 1));
		key.push_back(x.getNumerator());
		key.push_back(x.getDenominator());
	}
	return key;
}

/* One end of a line: a vertex, one of its rays, and that ray's orientation. */
struct LineEnd
{
	int vertex;
	int ray;
	int orientation;

	LineEnd(int v, int r, int o) : vertex(v), ray(r), orientation(o) {}
};

static bool edgeBefore(const CellEdge &a, const CellEdge &b)
{
	return a.from < b.from || (a.from == b.from && a.ray < b.ray);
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

	map<vector<ZZ>, vector<LineEnd> > lines;
	for (size_t i = 0; i < vertices.size(); i++)
		for (size_t j = 0; j < rays[i].size(); j++)
		{
			int orientation;
			vector<ZZ> key = lineKey(vertices[i], rays[i][j], numOfVars,
					orientation);
			lines[key].push_back(LineEnd((int) i, (int) j, orientation));
		}

	/* The line of an edge meets the cell in that edge only, so it holds exactly
	   its two endpoints, whose rays point at each other. */
	for (map<vector<ZZ>, vector<LineEnd> >::const_iterator line = lines.begin();
			line != lines.end(); ++line)
	{
		const vector<LineEnd> &ends = line->second;
		if (ends.size() != 2 || ends[0].orientation == ends[1].orientation)
			continue;
		const LineEnd &from = ends[0].vertex < ends[1].vertex ? ends[0] : ends[1];
		const LineEnd &to = ends[0].vertex < ends[1].vertex ? ends[1] : ends[0];
		const vec_ZZ &ray = rays[from.vertex][from.ray];
		int k = 0;
		while (IsZero(ray[k]))
			k++;
		if (sign(vertices[to.vertex][k] - vertices[from.vertex][k]) != sign(ray[k]))
			continue;
		cell.edges.push_back(CellEdge(from.vertex, to.vertex, from.ray));
	}
	sort(cell.edges.begin(), cell.edges.end(), edgeBefore);
}

/* ----------------------------------------------------------------- */

/* Fill CONE->facets, using the cheap route for simplicial cones and the
   dualize-twice idiom otherwise. The convention is that the cone is
   { x : <x,f> <= 0 for every (normal of) facet f }. */
static void ensureFacets(listCone *cone, int numOfVars,
		BarvinokParameters *params)
{
	if (cone->facets != NULL)
		return;
	if (lengthListVector(cone->rays) == numOfVars)
	{
		computeDetAndFacetsOfSimplicialCone(cone, numOfVars);
		return;
	}
	dualizeCone(cone, numOfVars, params);
	dualizeCone(cone, numOfVars, params);
	assert(cone->facets != NULL);
}

/* Fill the rays of every cone in CONES that only carries its facets, which is
   how the vertex cones of an H-representation come out of ReadPolyhedron.
   The first dualization swaps facets into rays, the second computes the rays
   and swaps them back (same as integrate does in valuation.cpp). */
static void ensureRays(listCone *cones, int numOfVars,
		BarvinokParameters *params)
{
	for (listCone *cone = cones; cone; cone = cone->rest)
		if (cone->rays == NULL && cone->facets != NULL)
		{
			dualizeCone(cone, numOfVars, params);
			dualizeCone(cone, numOfVars, params);
			assert(cone->rays != NULL);
		}
}

/* Extreme rays of `cone(RAYS) intersected with { u : sign * u_axis <= 0 }',
   for a simplicial cone.

   Every pair of rays of a simplicial cone spans a 2-face, which meets
   the hyperplane in an extreme ray of the intersection. These are thus
   given by:

       let a_i = sign * (r_i)_axis
       keep the rays r_i where a_i <= 0
       add the rays a_j * r_i - a_i * r_j   for every (i, j) s.t. a_i < 0 < a_j

   both coefficients being positive, so the result lies in the cone, and the
   axis coordinates cancelling, so it lies in the hyperplane. */
static vector<vec_ZZ> cutSimplicialConeByHalfspace(const vector<vec_ZZ> &rays,
		int axis, int sign, int numOfVars)
{
	vector<vec_ZZ> result;
	vector<ZZ> a(rays.size());
	for (size_t i = 0; i < rays.size(); i++)
		a[i] = (sign > 0 ? rays[i][axis] : -rays[i][axis]);

	for (size_t i = 0; i < rays.size(); i++)
		if (a[i] <= 0)
			result.push_back(rays[i]);

	for (size_t i = 0; i < rays.size(); i++)
	{
		if (a[i] >= 0)
			continue;
		for (size_t j = 0; j < rays.size(); j++)
		{
			if (a[j] <= 0)
				continue;
			vec_ZZ w;
			w.SetLength(numOfVars);
			for (int k = 0; k < numOfVars; k++)
				w[k] = a[j] * rays[i][k] - a[i] * rays[j][k];
			makePrimitive(w);
			if (!isZeroVector(w))
				result.push_back(w);
		}
	}
	return result;
}

/* Extreme rays of `CONE intersected with { u : sign * u_axis <= 0 }'.

   A simplicial cone goes the cheap way above.  Otherwise the cone is
   { u : <u,f> <= 0 } over its facets f, so adding the halfspace just means
   adding one more facet; dualizing the enlarged facet set once turns it back
   into rays -- but with numOfVars + 1 facets that dualization is a full
   double-description run, on top of the inversion ensureFacets pays for.  The
   caller must have established that the result is full dimensional (see
   splitCell). */
static vector<vec_ZZ> cutConeByHalfspace(listCone *cone,
		const vector<vec_ZZ> &rays, int axis, int sign, int numOfVars,
		BarvinokParameters *params)
{
	if ((int) rays.size() == numOfVars)
		return cutSimplicialConeByHalfspace(rays, axis, sign, numOfVars);

	ensureFacets(cone, numOfVars, params);

	listCone *dual = createListCone();
	dual->vertex = new Vertex(new rationalVector(numOfVars));
	listVector **tail = &dual->rays;
	for (listVector *f = cone->facets; f; f = f->rest)
	{
		*tail = createListVector(f->first);
		tail = &(*tail)->rest;
	}
	vec_ZZ extra;
	extra.SetLength(numOfVars);
	extra[axis] = (sign > 0 ? 1 : -1);
	*tail = createListVector(extra);

	dualizeCone(dual, numOfVars, params);

	vector<vec_ZZ> result;
	for (listVector *r = dual->rays; r; r = r->rest)
	{
		vec_ZZ v = r->first;
		makePrimitive(v);
		if (!isZeroVector(v))
			result.push_back(v);
	}
	freeCone(dual);
	return result;
}

/* ----------------------------------------------------------------- */

/* Which of RAYS, the extreme rays of CONE, span a 2-face of CONE together with
   ray J.  In a simplicial cone every pair does.  Otherwise two extreme rays are
   adjacent exactly when no third one lies on every facet containing both. */
static vector<bool> raysAdjacentTo(listCone *cone, const vector<vec_ZZ> &rays,
		size_t j, int numOfVars, BarvinokParameters *params)
{
	vector<bool> adjacent(rays.size(), true);
	adjacent[j] = false;
	if ((int) rays.size() == numOfVars)
		return adjacent;

	ensureFacets(cone, numOfVars, params);
	vector<vector<bool> > onFacet(rays.size());
	for (size_t m = 0; m < rays.size(); m++)
		for (listVector *f = cone->facets; f; f = f->rest)
			onFacet[m].push_back(IsZero(rays[m] * f->first));

	for (size_t m = 0; m < rays.size(); m++)
		for (size_t k = 0; k < rays.size() && adjacent[m] && m != j; k++)
		{
			if (k == j || k == m)
				continue;
			bool onShared = true;
			for (size_t f = 0; f < onFacet[k].size() && onShared; f++)
				if (onFacet[j][f] && onFacet[m][f] && !onFacet[k][f])
					onShared = false;
			if (onShared)
				adjacent[m] = false;
		}
	return adjacent;
}

/* Return the rays and determinants of the two tangent cones at a
   point P interior to the edge `v + t*rays[j]'.  The tangent cone of
   the cell at P is T_v + R*r_j (T_v is the tangent cone at v, and R =
   real numbers). To compute the cut by the hyperplane, we project
   along r_j into the hyperplane every ray ADJACENT to it (see
   raysAdjacentTo):

       eps      = sign((r_j)_axis)
       w_{j,m}  = eps * ( (r_j)_axis * r_m  -  (r_m)_axis * r_j )     m adjacent to j
          (thus w_{j,m} is colinear to the projection of r_m parallel to r_j)
       T_p Q_lo = cone( -eps*r_j, { w_{j,m} } )
       T_p Q_hi = cone( +eps*r_j, { w_{j,m} } )

   The vectors w_{j,m} all lie in the cutting hyperplane and form the shared wall.

   SOURCEDET is the determinant of RAYS, or zero when there is none.
   When there is one, this means the source cone is simplicial, and so
   are both results. The two determinants of the pieces are deduced
   by simple algebra: reducing each w row modulo the first row turns
   it into (r_j)_axis * r_m, which leaves

       det(lower before makePrimitive) = (-eps) * |(r_j)_axis|^(numOfVars - 1)
                                         * (-1)^j * SOURCEDET

   the (-1)^j being the cost of moving row j to the front, and the upper cone
   differing from the lower one only in the sign of its first row.  makePrimitive
   then divides each row by its gcd, hence the division by their product. */
static void crossingCones(const vector<vec_ZZ> &rays, size_t j,
		const vector<bool> &adjacent, int axis, int numOfVars,
		const ZZ &sourceDet, vector<vec_ZZ> &lowerRays,
		vector<vec_ZZ> &upperRays, ZZ &lowerDet, ZZ &upperDet)
{
	const vec_ZZ &rj = rays[j];
	int eps = (rj[axis] > 0 ? 1 : -1);
	ZZ gcds;
	gcds = 1;

	vec_ZZ along = rj;
	for (int i = 0; i < numOfVars; i++)
		along[i] *= -eps;
	gcds *= makePrimitive(along);
	lowerRays.push_back(along);

	vec_ZZ opposite = along;
	for (int i = 0; i < numOfVars; i++)
		opposite[i] = -opposite[i];
	upperRays.push_back(opposite);

	for (size_t m = 0; m < rays.size(); m++)
	{
		if (!adjacent[m])
			continue;
		vec_ZZ w;
		w.SetLength(numOfVars);
		for (int i = 0; i < numOfVars; i++)
			w[i] = eps * (rj[axis] * rays[m][i] - rays[m][axis] * rj[i]);
		gcds *= makePrimitive(w);
		if (isZeroVector(w))
			continue;
		lowerRays.push_back(w);
		upperRays.push_back(w);
	}

	lowerDet = 0;
	upperDet = 0;
	if (sourceDet == 0 || (int) lowerRays.size() != numOfVars)
		return;

	ZZ det = power(abs(rj[axis]), numOfVars - 1) * sourceDet;
	if (eps > 0)
		det = -det;
	if (j % 2 == 1)
		det = -det;
	lowerDet = det / gcds;
	upperDet = -lowerDet;
}

/* ----------------------------------------------------------------- */

/* Do U and V point the same way? */
static bool sameDirection(const vec_ZZ &u, const vec_ZZ &v)
{
	int i = 0;
	while (i < u.length() && IsZero(u[i]))
		i++;
	if (i == u.length() || sign(u[i]) != sign(v[i]))
		return false;
	for (int k = 0; k < u.length(); k++)
		if (u[k] * v[i] != v[k] * u[i])
			return false;
	return true;
}

/* Simplicial cones with vertex VERTEX triangulating cone(RAYS), each carrying
   its determinant. */
static listCone *triangulateRays(const vector<RationalNTL> &vertex,
		const vector<vec_ZZ> &rays, int numOfVars, BarvinokParameters *params)
{
	const ZZ unknownDet;
	listCone *cone = makeCone(vertex, rays, numOfVars, unknownDet);
	if ((int) rays.size() == numOfVars)
		return cone;
	CollectingConeConsumer simplices;
	triangulateCone(cone, numOfVars, params, simplices);
	freeCone(cone);
	ensureConeDeterminants(simplices.Collected_Cones, numOfVars);
	return simplices.Collected_Cones;
}

/* The simplicial cones SIMPLICES, all with vertex VERTEX, intersected with
   { u : sign * u_axis <= 0 } and triangulated again.  A simplicial cone lying on
   the other side meets the halfspace in a face only, and is dropped. */
static listCone *cutSimplices(const vector<RationalNTL> &vertex,
		const listCone *simplices, int axis, int sign, int numOfVars,
		BarvinokParameters *params)
{
	listCone *result = NULL;
	listCone **tail = &result;
	for (const listCone *s = simplices; s; s = s->rest)
	{
		vector<vec_ZZ> rays = rayVector(s);
		bool inside = false, outside = false;
		for (size_t k = 0; k < rays.size(); k++)
		{
			int a = sign * NTL::sign(rays[k][axis]);
			if (a < 0)
				inside = true;
			else if (a > 0)
				outside = true;
		}
		if (!inside)
			continue;
		*tail = outside ? triangulateRays(vertex, cutSimplicialConeByHalfspace(
				rays, axis, sign, numOfVars), numOfVars, params) : copyCone(s);
		while (*tail)
			tail = &(*tail)->rest;
	}
	return result;
}

void triangulateCell(SplitCell &cell, int numOfVars, BarvinokParameters *params)
{
	if (!cell.simplices.empty())
		return;
	ensureRays(cell.cones, numOfVars, params);
	for (listCone *cone = cell.cones; cone; cone = cone->rest)
	{
		listCone *simplices;
		if (lengthListVector(cone->rays) == numOfVars)
			simplices = copyCone(cone);
		else
		{
			CollectingConeConsumer collected;
			triangulateCone(cone, numOfVars, params, collected);
			simplices = collected.Collected_Cones;
		}
		ensureConeDeterminants(simplices, numOfVars);
		cell.simplices.push_back(simplices);
	}
}

listCone *takeSimplicialCones(SplitCell &cell)
{
	listCone *all = NULL;
	listCone **tail = &all;
	for (size_t i = 0; i < cell.simplices.size(); i++)
	{
		*tail = cell.simplices[i];
		while (*tail)
			tail = &(*tail)->rest;
	}
	cell.simplices.clear();
	return all;
}

/* ----------------------------------------------------------------- */

void splitCell(SplitCell &cell, const PolytopeCut &cut, int numOfVars,
		BarvinokParameters *params, SplitCell &lower, SplitCell &upper)
{
	const int axis = cut.axis;

	listCone **lowerTail = &lower.cones;
	listCone **upperTail = &upper.cones;
	lower.cones = NULL;
	upper.cones = NULL;

	lower.signs = cell.signs;
	lower.signs.push_back(-1);
	upper.signs = cell.signs;
	upper.signs.push_back(+1);

	/* We will need the rays and determinants (facets are not
	   useful in fine for integration). We ensure the determinants
	   are computed here, hoping that we won't have to do much more
	   determinant computation later on in the process. */
	ensureRays(cell.cones, numOfVars, params);
	ensureConeDeterminants(cell.cones, numOfVars);

	/* First we discard the case when the whole polytope (cell)
	   is on one side of the hyperplane: then it is simply copied
	   to the corresponding side. */

	int wholeSide = cellSideOfCut(cell, cut);
	if (wholeSide != 0)
	{
		SplitCell &survivor = (wholeSide < 0 ? lower : upper);
		listCone **tail = &survivor.cones;
		for (listCone *cone = cell.cones; cone; cone = cone->rest)
		{
			*tail = copyCone(cone);
			tail = &(*tail)->rest;
		}
		survivor.edges = cell.edges;
		for (size_t i = 0; i < cell.simplices.size(); i++)
			survivor.simplices.push_back(copyListCone(cell.simplices[i]));
		return;
	}

	const bool triangulated = !cell.simplices.empty();

	ensureCellEdges(cell, numOfVars);

	/* Cutting a cone by the halfspace can turn a simplicial cone
	   into one that is not, so we keep a "zero" integer around to
	   feed to makeCone (signaling a case where the determinant
	   can't be passed on). */
	const ZZ unknownDet;

	/* Indexed access, needed because the edges name cones by position. */
	vector<listCone *> cones;
	vector<vector<RationalNTL> > vertices;
	for (listCone *cone = cell.cones; cone; cone = cone->rest)
	{
		cones.push_back(cone);
		vertices.push_back(vertexAsRationals(cone->vertex->vertex, numOfVars));
	}

	for (size_t i = 0; i < cones.size(); i++)
	{
		const vector<RationalNTL> &v = vertices[i];
		int side = sign(v[axis] - cut.value);
		vector<vec_ZZ> rays;

		if (side == 0)
		{
			rays = rayVector(cones[i]);
			bool goesDown = false, goesUp = false;
			for (size_t k = 0; k < rays.size(); k++)
			{
				if (rays[k][axis] < 0)
					goesDown = true;
				else if (rays[k][axis] > 0)
					goesUp = true;
			}
			if (!goesUp)
				side = -1;
			else if (!goesDown)
				side = +1;
		}

		if (side < 0)
		{
			*lowerTail = copyCone(cones[i]);
			lowerTail = &(*lowerTail)->rest;
			if (triangulated)
				lower.simplices.push_back(copyListCone(cell.simplices[i]));
		}
		else if (side > 0)
		{
			*upperTail = copyCone(cones[i]);
			upperTail = &(*upperTail)->rest;
			if (triangulated)
				upper.simplices.push_back(copyListCone(cell.simplices[i]));
		}
		else
		{
			*lowerTail = makeCone(v, cutConeByHalfspace(cones[i], rays, axis,
						1, numOfVars, params), numOfVars, unknownDet);
			lowerTail = &(*lowerTail)->rest;

			*upperTail = makeCone(v, cutConeByHalfspace(cones[i], rays, axis,
						-1, numOfVars, params), numOfVars, unknownDet);
			upperTail = &(*upperTail)->rest;

			if (triangulated)
			{
				lower.simplices.push_back(cutSimplices(v, cell.simplices[i], axis,
						1, numOfVars, params));
				upper.simplices.push_back(cutSimplices(v, cell.simplices[i], axis,
						-1, numOfVars, params));
			}
		}
	}

	/* An edge whose endpoints lie strictly on either side meets the hyperplane
	   once, in a point interior to it, and that point is a new vertex of both
	   halves. */
	for (size_t e = 0; e < cell.edges.size(); e++)
	{
		const CellEdge &edge = cell.edges[e];
		int fromSide = sign(vertices[edge.from][axis] - cut.value);
		int toSide = sign(vertices[edge.to][axis] - cut.value);
		if (fromSide * toSide >= 0)
			continue;

		const vector<RationalNTL> &v = vertices[edge.from];
		vector<vec_ZZ> rays = rayVector(cones[edge.from]);
		const vec_ZZ &ray = rays[edge.ray];

		RationalNTL tStar = (cut.value - v[axis])
				/ RationalNTL(ray[axis], ZZ(INIT_VAL, 1));
		vector<RationalNTL> p(numOfVars);
		for (int i = 0; i < numOfVars; i++)
			p[i] = v[i] + tStar * RationalNTL(ray[i], ZZ(INIT_VAL, 1));

		vector<vec_ZZ> lowerRays, upperRays;
		ZZ lowerDet, upperDet;
		vector<bool> adjacent = raysAdjacentTo(cones[edge.from], rays, edge.ray,
				numOfVars, params);
		crossingCones(rays, edge.ray, adjacent, axis, numOfVars,
				cones[edge.from]->determinant, lowerRays, upperRays, lowerDet,
				upperDet);

		*lowerTail = makeCone(p, lowerRays, numOfVars, lowerDet);
		lowerTail = &(*lowerTail)->rest;
		*upperTail = makeCone(p, upperRays, numOfVars, upperDet);
		upperTail = &(*upperTail)->rest;

		if (!triangulated)
			continue;

		/* The simplicial cones containing the edge cover the tangent cone near
		   it, so crossing each of them triangulates the cones at P. */
		listCone *lowerSimplices = NULL, *upperSimplices = NULL;
		listCone **lowerSimplex = &lowerSimplices, **upperSimplex = &upperSimplices;
		for (const listCone *s = cell.simplices[edge.from]; s; s = s->rest)
		{
			vector<vec_ZZ> sRays = rayVector(s);
			size_t k = 0;
			while (k < sRays.size() && !sameDirection(sRays[k], ray))
				k++;
			if (k == sRays.size())
				continue;

			vector<bool> others(sRays.size(), true);
			others[k] = false;
			vector<vec_ZZ> sLowerRays, sUpperRays;
			ZZ sLowerDet, sUpperDet;
			crossingCones(sRays, k, others, axis, numOfVars, s->determinant,
					sLowerRays, sUpperRays, sLowerDet, sUpperDet);

			*lowerSimplex = makeCone(p, sLowerRays, numOfVars, sLowerDet);
			lowerSimplex = &(*lowerSimplex)->rest;
			*upperSimplex = makeCone(p, sUpperRays, numOfVars, sUpperDet);
			upperSimplex = &(*upperSimplex)->rest;
		}
		if (lowerSimplices == NULL)
			THROW_LATTE_MSG(LattException::bug_Unknown, 1,
					"splitCell: no simplicial cone contains the edge ray");
		lower.simplices.push_back(lowerSimplices);
		upper.simplices.push_back(upperSimplices);
	}
}

/* ----------------------------------------------------------------- */

void splitCellRepeatedly(SplitCell &cell, const vector<PolytopeCut> &cuts,
		int numOfVars, BarvinokParameters *params, vector<SplitCell> &cells)
{
	/* Ensure at the beginning that every cone has its rays and determinant (if simplicial) computed.
	   These are passed on as much as possible to avoid recomputation of the determinant. */
	ensureRays(cell.cones, numOfVars, params);
	ensureConeDeterminants(cell.cones, numOfVars);

	vector<SplitCell> current;
	current.push_back(cell);
	cell.cones = NULL; /* ownership moved into `current' */
	cell.edges.clear();
	cell.simplices.clear();

	for (size_t c = 0; c < cuts.size(); c++)
	{
		vector<SplitCell> next;
		for (size_t i = 0; i < current.size(); i++)
		{
			/* A cell the cut does not straddle comes through unchanged, so
			   move it rather than splitting and copying it.  This is what
			   keeps a sequence of cuts along one axis linear: after c cuts
			   there are c+1 cells and only one of them meets the next cut, so
			   splitting every cell by every cut would do quadratically many
			   copies for linearly many real splits. */
			int side = cellSideOfCut(current[i], cuts[c]);
			if (side != 0)
			{
				SplitCell survivor = current[i]; /* ownership moves; no copy */
				survivor.signs.push_back(side);
				next.push_back(survivor);
				continue;
			}

			SplitCell lower, upper;
			splitCell(current[i], cuts[c], numOfVars, params, lower, upper);
			freeSplitCell(current[i]);
			if (lower.cones != NULL)
				next.push_back(lower);
			if (upper.cones != NULL)
				next.push_back(upper);
		}
		current.swap(next);
	}

	for (size_t i = 0; i < current.size(); i++)
		cells.push_back(current[i]);
}
