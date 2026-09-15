/* test-cone-file-encoding.cpp -- Test if cone file encoding and
   decoding produce the same results in binary or decimal integer
   encodings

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

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cone.h"
#include "print.h"
#include "LattException.h"

using namespace std;

static int failures = 0;

#define CHECK(condition)						\
  do {									\
    if (!(condition)) {							\
      cerr << __FILE__ << ":" << __LINE__ << ": check failed: "	\
	   << #condition << endl;					\
      failures++;							\
    }									\
  } while (0)

static const int dim = 3;

/* Parse errors are reported on cerr before the exception is thrown; keep the
   expected ones out of the test log. */
class QuietCerr {
  ostringstream sink;
  streambuf *saved;
public:
  QuietCerr() : saved(cerr.rdbuf(sink.rdbuf())) {}
  ~QuietCerr() { cerr.rdbuf(saved); }
};

static vec_ZZ
vector3(const ZZ &a, const ZZ &b, const ZZ &c)
{
  vec_ZZ v;
  v.SetLength(3);
  v[0] = a;
  v[1] = b;
  v[2] = c;
  return v;
}

static vec_ZZ
vector3(long a, long b, long c)
{
  return vector3(to_ZZ(a), to_ZZ(b), to_ZZ(c));
}

/* Append V at the end of LIST. */
static void
push(listVector *&list, const vec_ZZ &v)
{
  listVector **end_p = &list;
  while (*end_p != NULL) end_p = &(*end_p)->rest;
  *end_p = new listVector(v);
}

/* Three cones covering what an encoding must carry: rational vertices,
   negative, multi-byte and very large entries, facets and lattice points
   present or absent, zero and non-zero determinants, the extreme int
   coefficient, and a vertex whose fractions are not in lowest terms. */
static listCone *
makeFixture()
{
  listCone *first = createListCone();
  first->coefficient = -1;
  first->vertex = new Vertex(new rationalVector(vector3(1, -3, 0),
						vector3(2, 4, 1)));
  push(first->rays, vector3(1, 0, 255));
  push(first->rays, vector3(-1, 256, -65536));
  push(first->rays, vector3(power2_ZZ(200), -power2_ZZ(64), to_ZZ(1)));
  first->determinant = -(power2_ZZ(100) + 1);
  push(first->facets, vector3(0, 0, -1));
  push(first->facets, vector3(2, 3, 5));
  first->dual_determinant = 12;
  push(first->latticePoints, vector3(0, 0, 0));
  push(first->latticePoints, vector3(1, 1, 1));

  listCone *second = createListCone();
  second->coefficient = 1;
  second->vertex = new Vertex(new rationalVector(vector3(4, 5, 6),
						 vector3(1, 1, 1)));
  push(second->rays, vector3(1, 0, 0));
  push(second->rays, vector3(0, 1, 0));
  push(second->rays, vector3(0, 0, 1));

  listCone *third = createListCone();
  third->coefficient = INT_MIN;
  third->vertex = new Vertex(new rationalVector(vector3(2, 3, 0),
						vector3(4, -6, 7)));
  push(third->rays, vector3(1, 1, 0));
  push(third->rays, vector3(0, 1, 1));
  push(third->rays, vector3(1, 0, 1));
  third->determinant = 2;

  first->rest = second;
  second->rest = third;
  return first;
}

static bool
sameList(const listVector *a, const listVector *b)
{
  for (; a != NULL && b != NULL; a = a->rest, b = b->rest)
    if (a->first != b->first) return false;
  return a == NULL && b == NULL;
}

/* Compare the fields that readConeFromFile restores. */
static bool
sameRestoredFields(const listCone *a, const listCone *b)
{
  return a->coefficient == b->coefficient
    && a->vertex->vertex->numerators() == b->vertex->vertex->numerators()
    && a->vertex->vertex->denominators() == b->vertex->vertex->denominators()
    && sameList(a->rays, b->rays)
    && a->determinant == b->determinant
    && sameList(a->facets, b->facets);
}

static string
binaryRecords(listCone *cones)
{
  ostringstream out;
  for (listCone *cone = cones; cone != NULL; cone = cone->rest)
    printConeToBinaryStream(out, cone, dim);
  printBinaryConeListEndToStream(out);
  return out.str();
}

/* Read every record in DATA; return true if the reader threw. */
static bool
binaryRecordsThrow(const string &data)
{
  QuietCerr quiet;
  istringstream in(data);
  try {
    listCone *cone;
    while ((cone = readConeFromBinaryStream(in)) != NULL)
      freeCone(cone);
  }
  catch (LattException &) {
    return true;
  }
  return false;
}

static string
bytes(const unsigned char *data, size_t size)
{
  return string((const char *) data, size);
}

/* ----------------------------------------------------------------- */

static void
testRecordRoundTrip()
{
  listCone *fixture = makeFixture();
  ostringstream text;
  for (listCone *cone = fixture; cone != NULL; cone = cone->rest)
    printConeToFile(text, cone, dim);
  istringstream text_in(text.str());
  istringstream binary_in(binaryRecords(fixture));

  vector<listCone *> from_text, from_binary;
  listCone *cone;
  while ((cone = readConeFromFile(text_in)) != NULL)
    from_text.push_back(cone);
  while ((cone = readConeFromBinaryStream(binary_in)) != NULL)
    from_binary.push_back(cone);

  CHECK(from_text.size() == 3);
  CHECK(from_binary.size() == 3);
  if (from_text.size() == 3 && from_binary.size() == 3) {
    for (int i = 0; i < 3; i++) {
      CHECK(sameRestoredFields(from_text[i], from_binary[i]));
      /* Written, but restored by neither reader. */
      CHECK(from_binary[i]->dual_determinant == 0);
      CHECK(from_binary[i]->latticePoints == NULL);
    }
    CHECK(sameRestoredFields(fixture, from_binary[0]));
    CHECK(sameRestoredFields(fixture->rest, from_binary[1]));
    /* The third vertex, 2/4 3/-6 0/7, comes back in lowest terms. */
    CHECK(from_binary[2]->vertex->vertex->numerators() == vector3(1, -1, 0));
    CHECK(from_binary[2]->vertex->vertex->denominators() == vector3(2, 2, 1));
    CHECK(from_binary[2]->coefficient == INT_MIN);
    CHECK(sameList(fixture->rest->rest->rays, from_binary[2]->rays));
  }
  for (size_t i = 0; i < from_text.size(); i++) freeCone(from_text[i]);
  for (size_t i = 0; i < from_binary.size(); i++) freeCone(from_binary[i]);
  freeListCone(fixture);
}

static void
testRecordTruncation()
{
  listCone *fixture = makeFixture();
  string data = binaryRecords(fixture);
  freeListCone(fixture);

  CHECK(!binaryRecordsThrow(data));
  size_t undetected = 0;
  for (size_t length = 0; length < data.size(); length++) {
    if (!binaryRecordsThrow(data.substr(0, length))) {
      if (undetected == 0)
	cerr << "Truncation to " << length << " of " << data.size()
	     << " bytes was not detected." << endl;
      undetected++;
    }
  }
  CHECK(undetected == 0);
}

static void
testMalformedRecords()
{
  /* Coefficient 1, vertex [1/1], and every list and determinant empty. */
  static const unsigned char minimal[] = {
    'C',
    0x02, 0x01,			/* coefficient 1 */
    0x01, 0x02, 0x01,		/* numerators [1] */
    0x01, 0x02, 0x01,		/* denominators [1] */
    0x00, 0x00, 0x00, 0x00, 0x00	/* rays, determinant, facets,
					   dual determinant, lattice points */
  };
  const string cone = bytes(minimal, sizeof(minimal));
  const string end = "E";

  CHECK(!binaryRecordsThrow(cone + end));
  CHECK(!binaryRecordsThrow(end));
  /* No end-of-list marker. */
  CHECK(binaryRecordsThrow(cone));
  /* Unknown tag. */
  CHECK(binaryRecordsThrow("X" + cone.substr(1) + end));

  /* Negative zero, without and with magnitude bytes. */
  static const unsigned char negative_zero[] = { 0x01 };
  static const unsigned char negative_zero_bytes[] = { 0x03, 0x00 };
  CHECK(binaryRecordsThrow("C" + bytes(negative_zero, 1)
			   + cone.substr(3) + end));
  CHECK(binaryRecordsThrow("C" + bytes(negative_zero_bytes, 2)
			   + cone.substr(3) + end));

  /* A coefficient of 2^40 does not fit in an int. */
  static const unsigned char big_coefficient[] = {
    0x0c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01 };
  CHECK(binaryRecordsThrow("C" + bytes(big_coefficient, 7)
			   + cone.substr(3) + end));

  /* An integer claiming 2^30 bytes is refused before allocating them. */
  static const unsigned char huge_integer[] = { 0x80, 0x80, 0x80, 0x80, 0x08 };
  CHECK(binaryRecordsThrow("C" + bytes(huge_integer, 5)));

  /* A varint too long for an unsigned long. */
  CHECK(binaryRecordsThrow("C" + string(11, (char) 0xff)));

  /* Zero denominators, encoded canonically and with a magnitude byte. */
  static const unsigned char zero_denominator[] = { 0x01, 0x00 };
  static const unsigned char zero_denominator_bytes[] = { 0x01, 0x02, 0x00 };
  CHECK(binaryRecordsThrow(cone.substr(0, 6) + bytes(zero_denominator, 2)
			   + cone.substr(9) + end));
  CHECK(binaryRecordsThrow(cone.substr(0, 6) + bytes(zero_denominator_bytes, 3)
			   + cone.substr(9) + end));

  /* One numerator, two denominators. */
  static const unsigned char two_denominators[] = {
    0x02, 0x02, 0x01, 0x02, 0x01 };
  CHECK(binaryRecordsThrow(cone.substr(0, 6) + bytes(two_denominators, 5)
			   + cone.substr(9) + end));

  /* Vectors of different dimensions.  The vertex above is one-dimensional,
     so a two-dimensional ray does not belong to this cone, and two rays of
     different lengths never do. */
  static const unsigned char one_ray_of_dimension_2[] = {
    0x01, 0x02, 0x02, 0x01, 0x02, 0x01 };
  static const unsigned char rays_of_mixed_dimension[] = {
    0x02, 0x01, 0x02, 0x01, 0x02, 0x02, 0x01, 0x02, 0x01 };
  CHECK(binaryRecordsThrow(cone.substr(0, 9)
			   + bytes(one_ray_of_dimension_2, 6)
			   + cone.substr(10) + end));
  CHECK(binaryRecordsThrow(cone.substr(0, 9)
			   + bytes(rays_of_mixed_dimension, 9)
			   + cone.substr(10) + end));
  /* Likewise for a facet and for a lattice point, which is read past. */
  CHECK(binaryRecordsThrow(cone.substr(0, 11)
			   + bytes(one_ray_of_dimension_2, 6)
			   + cone.substr(12) + end));
  CHECK(binaryRecordsThrow(cone.substr(0, 13)
			   + bytes(one_ray_of_dimension_2, 6)
			   + cone.substr(14) + end));

  /* A cone with no vertex at all is written as two empty vectors, and its
     rays are free to fix the dimension. */
  static const unsigned char no_vertex[] = {
    'C', 0x02, 0x01,		/* coefficient 1 */
    0x00, 0x00,			/* no numerators, no denominators */
    0x01, 0x02, 0x02, 0x01, 0x02, 0x01,	/* one ray, [1 1] */
    0x00, 0x00, 0x00, 0x00
  };
  CHECK(!binaryRecordsThrow(bytes(no_vertex, sizeof(no_vertex)) + end));
}

/* ----------------------------------------------------------------- */

static ConeFileHeader
vertexConeHeader(bool binary)
{
  ConeFileHeader header(dim, /*homogenized:*/false, /*dualized:*/false);
  header.binary = binary;
  return header;
}

static string
headerText(const ConeFileHeader &header)
{
  ostringstream out;
  printConeFileHeaderToFile(out, header);
  return out.str();
}

/* Read DATA as a whole file; return true if the reader threw. */
static bool
fileThrows(const string &data)
{
  QuietCerr quiet;
  istringstream in(data);
  try {
    freeListCone(readListConeFromStream(in));
  }
  catch (LattException &) {
    return true;
  }
  return false;
}

static void
testHeaderLines()
{
  const string text = headerText(vertexConeHeader(false));
  const string binary = headerText(vertexConeHeader(true));
  const string last_line = "Binary data follows.\n";

  CHECK(text.find("Format version: 1\n") != string::npos);
  CHECK(text.find("Encoding:") == string::npos);
  CHECK(text.find(last_line) == string::npos);
  CHECK(binary.find("Format version: 2\nEncoding: binary\n") != string::npos);
  CHECK(binary.size() > last_line.size()
	&& binary.compare(binary.size() - last_line.size(), last_line.size(),
			  last_line) == 0);
}

static void
testFileReaders()
{
  listCone *fixture = makeFixture();

  /* Text, with a header, through the whole-list reader. */
  {
    ostringstream out;
    printConeFileHeaderToFile(out, vertexConeHeader(false));
    for (listCone *cone = fixture; cone != NULL; cone = cone->rest)
      printConeToFile(out, cone, dim);
    istringstream in(out.str());
    ConeFileHeader header;
    listCone *cones = readListConeFromStream(in, &header);
    CHECK(header.present && !header.binary && header.version == 1);
    CHECK(lengthListCone(cones) == 3);
    if (lengthListCone(cones) == 3)
      CHECK(sameRestoredFields(fixture->rest, cones->rest));
    freeListCone(cones);
  }

  const string binary = headerText(vertexConeHeader(true))
    + binaryRecords(fixture);

  /* Binary, through the whole-list reader. */
  {
    istringstream in(binary);
    ConeFileHeader header;
    listCone *cones = readListConeFromStream(in, &header);
    CHECK(header.present && header.binary && header.version == 2);
    CHECK(header.numOfVars == dim && !header.homogenized);
    CHECK(lengthListCone(cones) == 3);
    if (lengthListCone(cones) == 3) {
      CHECK(sameRestoredFields(fixture, cones));
      CHECK(sameRestoredFields(fixture->rest, cones->rest));
    }
    freeListCone(cones);
  }

  /* Binary, cone by cone.  The collector prepends, so the second cone of
     the file is still second. */
  {
    istringstream in(binary);
    CollectingConeConsumer collector;
    ConeFileHeader header;
    readListConeFromFile(in, collector, &header);
    CHECK(header.binary);
    CHECK(lengthListCone(collector.Collected_Cones) == 3);
    if (lengthListCone(collector.Collected_Cones) == 3)
      CHECK(sameRestoredFields(fixture->rest,
			       collector.Collected_Cones->rest));
    freeListCone(collector.Collected_Cones);
  }

  /* An empty binary list. */
  {
    istringstream in(headerText(vertexConeHeader(true)) + "E");
    CHECK(readListConeFromStream(in) == NULL);
  }

  freeListCone(fixture);
}

static void
testHeaderRefusals()
{
  const string start = "LattE cone file.\n";
  const string end = "E";

  /* The minimal binary file, and a text file stating version 2. */
  CHECK(!fileThrows(start + "Format version: 2\nEncoding: binary\n"
		    "Binary data follows.\n" + end));
  CHECK(!fileThrows(start + "Format version: 2\nEncoding: text\n"
		    "No cones in list.\n"));

  CHECK(fileThrows(start + "Format version: 1\nEncoding: binary\n"
		   "Binary data follows.\n" + end));
  CHECK(fileThrows(start + "Format version: 2\nEncoding: base64\n"
		   "Binary data follows.\n" + end));
  CHECK(fileThrows(start + "Format version: 3\nEncoding: binary\n"
		   "Binary data follows.\n" + end));
  CHECK(fileThrows(start + "Format version: 2\nEncoding: binary\n" + end));
  CHECK(fileThrows(start + "Format version: 2\nBinary data follows.\n" + end));
}

/* ----------------------------------------------------------------- */

static const char *file_name = "test-cone-file-encoding.cones";
static const char *truncated_file_name = "test-cone-file-encoding-cut.cones";

static void
writeFile(const string &name, const string &data)
{
  ofstream out(name.c_str(), ios::out | ios::binary);
  out << data;
}

static string
readFile(const string &name)
{
  ifstream in(name.c_str(), ios::in | ios::binary);
  ostringstream data;
  data << in.rdbuf();
  return data.str();
}

/* Read NAME through the streaming producer, checking that it holds vertex
   cones; return the cones in file order. */
static listCone *
produceVertexCones(const string &name)
{
  ListConeReadingConeProducer producer(name);
  producer.SetExpectedHeader(ConeFileHeader(0, /*homogenized:*/false,
					    /*dualized:*/false),
			     "--input-vertex-cones");
  CollectingConeConsumer collector;
  try {
    producer.Produce(collector);
  }
  catch (...) {
    freeListCone(collector.Collected_Cones);
    throw;
  }
  /* The collector prepends; restore the order of the file. */
  listCone *reversed = NULL;
  while (collector.Collected_Cones != NULL) {
    listCone *cone = collector.Collected_Cones;
    collector.Collected_Cones = cone->rest;
    cone->rest = reversed;
    reversed = cone;
  }
  return reversed;
}

static bool
readersThrowOnFile(const string &name)
{
  QuietCerr quiet;
  bool producer_threw = false, list_reader_threw = false;
  try {
    freeListCone(produceVertexCones(name));
  }
  catch (LattException &) {
    producer_threw = true;
  }
  try {
    freeListCone(readListConeFromFile(name.c_str()));
  }
  catch (LattException &) {
    list_reader_threw = true;
  }
  return producer_threw && list_reader_threw;
}

static bool
sameRestoredLists(const listCone *a, const listCone *b)
{
  for (; a != NULL && b != NULL; a = a->rest, b = b->rest)
    if (!sameRestoredFields(a, b)) return false;
  return a == NULL && b == NULL;
}

static void
testBinaryFileWriters()
{
  /* The third fixture cone does not survive unchanged (its vertex gets
     reduced), so compare against the first two only. */
  listCone *fixture = makeFixture();
  freeListCone(fixture->rest->rest);
  fixture->rest->rest = NULL;
  const ConeFileHeader header = vertexConeHeader(true);
  const string expected = headerText(header) + binaryRecords(fixture);

  /* Whole list at once. */
  printListConeToFile(file_name, fixture, dim, header);
  CHECK(readFile(file_name) == expected);
  ConeFileHeader read_header;
  listCone *cones = readListConeFromFile(file_name, &read_header);
  CHECK(read_header.binary && read_header.numOfVars == dim);
  CHECK(sameRestoredLists(fixture, cones));
  freeListCone(cones);
  cones = produceVertexCones(file_name);
  CHECK(sameRestoredLists(fixture, cones));
  freeListCone(cones);

  /* Cone by cone; the file is complete once the consumer is gone. */
  remove(file_name);
  {
    PrintingConeConsumer writer(file_name, header);
    for (listCone *cone = fixture; cone != NULL; cone = cone->rest)
      writer.ConsumeCone(copyCone(cone));
    CHECK(writer.cone_count == 2);
  }
  CHECK(readFile(file_name) == expected);
  cones = produceVertexCones(file_name);
  CHECK(sameRestoredLists(fixture, cones));
  freeListCone(cones);

  /* An empty list. */
  printListConeToFile(file_name, NULL, dim, header);
  CHECK(readFile(file_name) == headerText(header) + "E");
  CHECK(readListConeFromFile(file_name) == NULL);

  /* Cut anywhere after the header, a file is refused by both readers. */
  size_t header_size = headerText(header).size();
  size_t undetected = 0;
  for (size_t length = header_size; length < expected.size(); length++) {
    writeFile(truncated_file_name, expected.substr(0, length));
    if (!readersThrowOnFile(truncated_file_name)) {
      if (undetected == 0)
	cerr << "A file cut to " << length << " of " << expected.size()
	     << " bytes was not refused." << endl;
      undetected++;
    }
  }
  CHECK(undetected == 0);

  remove(file_name);
  remove(truncated_file_name);
  freeListCone(fixture);
}

int
main()
{
  testRecordRoundTrip();
  testRecordTruncation();
  testMalformedRecords();
  testHeaderLines();
  testFileReaders();
  testHeaderRefusals();
  testBinaryFileWriters();
  if (failures) {
    cerr << failures << " check(s) failed." << endl;
    return 1;
  }
  cout << "All cone file encoding checks passed." << endl;
  return 0;
}
