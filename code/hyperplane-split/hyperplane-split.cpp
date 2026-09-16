/* hyperplane-split.cpp -- Split a polytope along axis-parallel hyperplanes and
                         write each piece's vertex cones, for later use with
                         `integrate --input-vertex-cones=FILE'.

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

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <sys/stat.h>
#include <sys/types.h>

#include "barvinok/barvinok.h"
#include "LattException.h"
#include "HyperplaneSplit.h"
#include "print.h"
#include "ReadPolyhedron.h"

#include "gnulib/progname.h"

using namespace std;

static void show_help(ostream &out)
{
	out << "usage: hyperplane-split [OPTIONS] --cut=AXIS,VALUE ... "
			"--output-dir=DIR INPUTFILE" << endl << endl;
	out << "Splits the input polytope successively along each given "
			"axis-parallel hyperplane" << endl;
	out << "and writes every non-empty piece as a vertex-cone file, together "
			"with a" << endl;
	out << "manifest.  Feed a piece to `integrate' with "
			"--input-vertex-cones=FILE." << endl << endl;
	out << "  --cut=AXIS,VALUE     Cut along x_AXIS = VALUE.  AXIS is "
			"1-based; VALUE is an" << endl;
	out << "                       integer or a fraction such as -3/4.  "
			"Repeatable: k cuts" << endl;
	out << "                       give up to 2^k pieces, empty ones "
			"dropped." << endl;
	out << "  --output-dir=DIR     Where to write the pieces and "
			"manifest.json (created if" << endl;
	out << "                       needed).  Mandatory." << endl;
	out << "  --binary-cones       Write the pieces in LattE's binary cone "
			"encoding instead of" << endl;
	out << "                       text: the same header, then compact "
			"records.  The files are" << endl;
	out << "                       about half the size and several times "
			"faster to load, and" << endl;
	out << "                       every option that reads cone files "
			"accepts them." << endl;
	out << endl;
	out << "The pieces are closed and share their cut facets, which is right "
			"for volumes" << endl;
	out << "and integrals but double counts lattice points; do not feed them "
			"to `count'." << endl;
	out << endl;
	out << "Output format" << endl;
	out << "  DIR/manifest.json    dimension, the cuts, and one entry per "
			"piece giving its" << endl;
	out << "                       file name, its side of each cut (\"-\" or "
			"\"+\"), and its" << endl;
	out << "                       vertex count." << endl;
	out << "  DIR/piece-NNN.cones  LattE's cone-list format: a header saying "
			"what the file" << endl;
	out << "                       holds, then one block per vertex of the "
			"piece, holding" << endl;
	out << "                       that vertex and the extreme rays of the "
			"tangent cone" << endl;
	out << "                       there.  A file looks like" << endl;
	out << endl;
	out << "                         LattE cone file." << endl;
	out << "                         Format version: 1" << endl;
	out << "                         Ambient dimension: 2" << endl;
	out << "                         Homogenized: 0" << endl;
	out << "                         Dualized: 0" << endl;
	out << "                         Unbounded: 0" << endl;
	out << "                         ==========" << endl;
	out << "                         Cone." << endl;
	out << "                         Coefficient: 1" << endl;
	out << "                         Vertex: [1/2 1/2]" << endl;
	out << "                         Extreme rays:" << endl;
	out << "                         [1 -1]" << endl;
	out << "                         [-1 0]" << endl;
	out << "                         Determinant:-1" << endl;
	out << "                         Facets:" << endl;
	out << "                         []" << endl;
	out << "                         Dual determinant:0" << endl;
	out << "                         Lattice points in parallelepiped:" << endl;
	out << "                         []" << endl;
	out << "                         ==========" << endl;
	out << endl;
	out << "                       with the blocks separated by a blank line.  "
			"Vectors are" << endl;
	out << "                       bracketed and space-separated; only the "
			"vertex may carry" << endl;
	out << "                       fractions a/b.  \"[]\" is the empty list.  "
			"Coefficient is" << endl;
	out << "                       always 1 (these are genuine tangent cones, "
			"not a signed" << endl;
	out << "                       decomposition).  Determinant is an integer; "
			"0 means" << endl;
	out << "                       \"not computed\", which is what every "
			"non-simplicial cone" << endl;
	out << "                       carries.  Facets are emitted only when the "
			"input was a" << endl;
	out << "                       V-representation, and are outward normals "
			"with the cone" << endl;
	out << "                       on the non-positive side.  The header says "
			"these are" << endl;
	out << "                       vertex cones of a bounded polytope, so "
			"reading a piece" << endl;
	out << "                       with anything but --input-vertex-cones is "
			"an error rather" << endl;
	out << "                       than a wrong answer.  See print.cpp for the "
			"full" << endl;
	out << "                       description of the format." << endl;
	out << endl;
	out << "                       With --binary-cones the header instead says "
			"`Format version:" << endl;
	out << "                       2' and `Encoding: binary' and ends with the "
			"line `Binary data" << endl;
	out << "                       follows.', after which come binary cone "
			"records and an end" << endl;
	out << "                       marker, also described in print.cpp." << endl;
	out << endl;
	out << "Input options:" << endl;
}

/* Escape the few characters that can legitimately appear in a path and would
   break the manifest.  LattE writes plain ASCII filenames, so this is enough. */
static string jsonEscape(const string &s)
{
	string out;
	for (size_t i = 0; i < s.size(); i++)
	{
		if (s[i] == '"' || s[i] == '\\')
			out += '\\';
		out += s[i];
	}
	return out;
}

/* Write CONES to DIR/NAME, going through a temporary file so that an
   interrupted run cannot leave a half-written piece behind. */
static void writePieceAtomically(const string &dir, const string &name,
		listCone *cones, int numOfVars, bool binaryCones)
{
	string finalPath = dir + "/" + name;
	string tempPath = finalPath + ".tmp";
	/* Vertex cones of a bounded polytope: neither homogenized nor dualized.
	   The splitter refuses unbounded input, so a piece is bounded too. */
	ConeFileHeader header(numOfVars, /*homogenized:*/false, /*dualized:*/false,
			/*unbounded:*/false);
	header.binary = binaryCones;
	printListConeToFile(tempPath.c_str(), cones, numOfVars, header);
	if (rename(tempPath.c_str(), finalPath.c_str()) != 0)
	{
		cerr << "hyperplane-split: cannot rename `" << tempPath << "' to `"
				<< finalPath << "'." << endl;
		THROW_LATTE(LattException::fe_Open, 0);
	}
}

int main(int argc, char *argv[])
{
	set_program_name(argv[0]);

	BarvinokParameters parameters;
	ReadPolyhedronData read_polyhedron_data;
	vector<PolytopeCut> cuts;
	string outputDir;
	bool binaryCones = false;

	for (int i = 1; i < argc; i++)
	{
		if (strncmp(argv[i], "--cut=", 6) == 0)
		{
			string spec(argv[i] + 6);
			size_t comma = spec.find(',');
			if (comma == string::npos)
			{
				cerr << "hyperplane-split: --cut expects AXIS,VALUE, got `"
						<< spec << "'." << endl;
				return 1;
			}
			int axis = atoi(spec.substr(0, comma).c_str());
			if (axis < 1)
			{
				cerr << "hyperplane-split: --cut axis must be 1-based and "
						"positive, got " << axis << "." << endl;
				return 1;
			}
			cuts.push_back(PolytopeCut(axis - 1, RationalNTL(spec.substr(
					comma + 1))));
		}
		else if (strncmp(argv[i], "--output-dir=", 13) == 0)
		{
			outputDir = argv[i] + 13;
		}
		else if (strcmp(argv[i], "--binary-cones") == 0)
		{
			binaryCones = true;
		}
		else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0)
		{
			show_help(cerr);
			read_polyhedron_data.show_options(cerr);
			return 0;
		}
		else if (read_polyhedron_data.parse_option(argv[i]))
		{
		}
		else
		{
			cerr << "hyperplane-split: unknown argument `" << argv[i] << "'."
					<< endl;
			return 1;
		}
	}

	if (outputDir.empty())
	{
		cerr << "hyperplane-split: --output-dir=DIR is mandatory." << endl;
		return 1;
	}
	if (cuts.empty())
	{
		cerr << "hyperplane-split: at least one --cut=AXIS,VALUE is required."
				<< endl;
		return 1;
	}

	try
	{
		Polyhedron *poly = read_polyhedron_data.read_polyhedron(&parameters);
		const int numOfVars = poly->numOfVars;
		parameters.Number_of_Variables = numOfVars;

		if (poly->homogenized || poly->dualized)
		{
			cerr << "hyperplane-split: expected vertex tangent cones, but the "
					"input was read as a " << (poly->homogenized
					? "homogenized" : "dualized") << " representation."
					<< endl;
			return 1;
		}
		if (poly->unbounded)
		{
			cerr << "hyperplane-split: the input is unbounded; only bounded "
					"polytopes are supported." << endl;
			return 1;
		}

		for (size_t c = 0; c < cuts.size(); c++)
			if (cuts[c].axis >= numOfVars)
			{
				cerr << "hyperplane-split: cut axis " << cuts[c].axis + 1
						<< " exceeds the dimension " << numOfVars << "."
						<< endl;
				return 1;
			}

		SplitCell root;
		root.cones = poly->cones;
		poly->cones = NULL; /* ownership moves to the cell */

		vector<SplitCell> cells;
		splitCellRepeatedly(root, cuts, numOfVars, &parameters, cells);

		if (mkdir(outputDir.c_str(), 0777) != 0 && errno != EEXIST)
		{
			cerr << "hyperplane-split: cannot create `" << outputDir << "'."
					<< endl;
			return 1;
		}

		ostringstream manifest;
		manifest << "{\n";
		manifest << "  \"dimension\": " << numOfVars << ",\n";
		manifest << "  \"lattice_point_safe\": false,\n";
		manifest << "  \"encoding\": \""
				<< (binaryCones ? "binary" : "text") << "\",\n";
		manifest << "  \"cuts\": [\n";
		for (size_t c = 0; c < cuts.size(); c++)
		{
			manifest << "    { \"axis\": " << cuts[c].axis + 1
					<< ", \"value\": \"" << cuts[c].value << "\" }"
					<< (c + 1 < cuts.size() ? "," : "") << "\n";
		}
		manifest << "  ],\n";
		manifest << "  \"pieces\": [\n";

		for (size_t i = 0; i < cells.size(); i++)
		{
			char name[64];
			snprintf(name, sizeof(name), "piece-%03zu.cones", i);
			writePieceAtomically(outputDir, name, cells[i].cones, numOfVars,
					binaryCones);

			manifest << "    { \"file\": \"" << jsonEscape(name)
					<< "\", \"signs\": [";
			for (size_t c = 0; c < cells[i].signs.size(); c++)
				manifest << (c ? ", " : "")
						<< (cells[i].signs[c] < 0 ? "\"-\"" : "\"+\"");
			manifest << "], \"vertices\": " << splitCellNumVertices(cells[i])
					<< " }" << (i + 1 < cells.size() ? "," : "") << "\n";
		}
		manifest << "  ]\n}\n";

		string manifestFinal = outputDir + "/manifest.json";
		string manifestTemp = manifestFinal + ".tmp";
		{
			ofstream out(manifestTemp.c_str());
			if (!out)
			{
				cerr << "hyperplane-split: cannot write `" << manifestTemp
						<< "'." << endl;
				return 1;
			}
			out << manifest.str();
		}
		if (rename(manifestTemp.c_str(), manifestFinal.c_str()) != 0)
		{
			cerr << "hyperplane-split: cannot rename the manifest into place."
					<< endl;
			return 1;
		}

		cerr << "hyperplane-split: wrote " << cells.size() << " piece"
				<< (cells.size() == 1 ? "" : "s") << " to `" << outputDir
				<< "'." << endl;

		for (size_t i = 0; i < cells.size(); i++)
			freeSplitCell(cells[i]);
		delete poly;
	}
	catch (LattException &e)
	{
		cerr << "hyperplane-split: " << e.what() << endl;
		return 1;
	}

	return 0;
}
