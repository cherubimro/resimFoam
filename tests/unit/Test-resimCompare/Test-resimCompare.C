/*---------------------------------------------------------------------------*\
  resimFoam unit test: resimCompare -- the field readers and the statistics of
  the strict-0 verdict.  The source of resimCompare is compiled in here with
  its main renamed, so that its file-level functions can be called.  Files in
  a scratch directory (-dir).  Properties:
    readInternalField: ASCII and binary, scalar and vector, uniform; the
    values exactly
    readLabelList: ASCII and binary
    compareThroughMap: identical fields strict 0 and bit-identical; -0.0
    against +0.0 strict 0 but not bit-identical; a NaN counted and not
    strict 0; known differences give the exact max and rms; a map entry out
    of range and a window of the wrong size are refused
    listTimeDirs / resolveTime: numeric names only, by value; a time found by
    its value
\*---------------------------------------------------------------------------*/

#define main resimCompareMain
#include "resimCompare.C"
#undef main
#include "unitCheck.H"
#include <fstream>
#include <functional>

using namespace Foam;
using namespace resimUnit;

static void writeBytes(const std::string& f, const std::string& b) { std::ofstream os(f, std::ios::binary); os.write(b.data(), b.size()); }
static std::string hdr(const char* fmt, const char* cls)
{
    const std::string c(cls);
    return std::string("FoamFile\n{\n    version     2.0;\n    format      ") + fmt + ";\n    arch        \"LSB;label=32;scalar=64\";\n    class       " + cls + ";\n    object      f;\n}\n\n"
         + (c.find("Field") != std::string::npos ? "dimensions [0 0 0 0 0 0 0];\n\n" : "");
}
template<class F> static bool throwsResim(F f) { try { f(); } catch (const ResimError&) { return true; } catch (...) { return false; } return false; }

int main(int argc, char *argv[])
{
    argList::addOption("dir", "path", "scratch directory");
    argList::noParallel();
    argList::noCheckProcessorDirectories();
    argList args(argc, argv, false, false, false);
    const fileName D = args.get<fileName>("dir");
    rmDir(D); mkDir(D);

    auto guarded = [](const char* what, const std::function<void()>& f)
    {
        try { f(); }
        catch (const ResimError& e) { check(false, std::string(what) + ": unexpected exception: " + e.what()); }
        catch (const std::exception& e) { check(false, std::string(what) + ": unexpected exception: " + e.what()); }
    };

    Info<< "### readInternalField" << endl;
    guarded("readInternalField", [&]{
        writeBytes(D/"sA", hdr("ascii", "volScalarField") + "internalField   nonuniform List<scalar> \n4\n(\n1.5\n-2\n3e-07\n0\n)\n;\n\nboundaryField\n{\n}\n");
        const FieldData a = readInternalField(D/"sA");
        check(a.ncomp == 1 && !a.uniform && a.n == 4 && a.values == std::vector<double>({1.5, -2, 3e-7, 0}), "ASCII scalar: 4 values exactly");
        writeBytes(D/"vA", hdr("ascii", "volVectorField") + "internalField   nonuniform List<vector> \n2\n(\n(1 2 3)\n(-4 5.5 6000)\n)\n;\n\nboundaryField\n{\n}\n");
        const FieldData v = readInternalField(D/"vA");
        check(v.ncomp == 3 && v.n == 2 && v.values == std::vector<double>({1, 2, 3, -4, 5.5, 6e3}), "ASCII vector: 2 x 3 values exactly");
        writeBytes(D/"uA", hdr("ascii", "volScalarField") + "internalField   uniform 0.25;\n\nboundaryField\n{\n}\n");
        const FieldData u = readInternalField(D/"uA");
        check(u.uniform && u.values.size() == 1 && u.values[0] == 0.25, "uniform scalar");
        const std::vector<double> b = {0.1, -0.2, 1.0/3.0, -0.0, 1e300};
        writeBytes(D/"sB", hdr("binary", "volScalarField") + "internalField   nonuniform List<scalar> 5(" + std::string(reinterpret_cast<const char*>(b.data()), 40) + ");\n\nboundaryField\n{\n}\n");
        const FieldData bb = readInternalField(D/"sB");
        check(bb.binary && bb.n == 5 && std::memcmp(bb.values.data(), b.data(), 40) == 0, "binary scalar: 5 values equal to the bit (-0.0 kept)");
        writeBytes(D/"junk", "no header at all");
        check(throwsResim([&]{ readInternalField(D/"junk"); }), "a file without a FoamFile header is refused");
    });

    Info<< "### readLabelList" << endl;
    guarded("readLabelList", [&]{
        writeBytes(D/"mA", hdr("ascii", "labelList") + "4\n(\n3\n0\n2\n1\n)\n");
        const LabelListData a = readLabelList(D/"mA");
        check(!a.binary && a.values == std::vector<int64_t>({3, 0, 2, 1}), "ASCII: 3 0 2 1");
        const int32_t l[4] = {7, 1, 0, 5};
        writeBytes(D/"mB", hdr("binary", "labelList") + "4(" + std::string(reinterpret_cast<const char*>(l), 16) + ")\n");
        const LabelListData b = readLabelList(D/"mB");
        check(b.binary && b.labelBytes == 4 && b.values == std::vector<int64_t>({7, 1, 0, 5}), "binary, 32-bit labels: 7 1 0 5");
    });

    Info<< "### compareThroughMap" << endl;
    guarded("compareThroughMap", [&]{
        FieldData s; s.ncomp = 1; s.n = 6; s.values = {10, 11, 12, 13, 14, 15};
        FieldData w; w.ncomp = 1; w.n = 3; w.values = {12, 15, 10};
        const std::vector<int64_t> map = {2, 5, 0};
        const CmpStats e = compareThroughMap(s, w, map, "f");
        check(e.strictZero() && e.bitIdentical() && e.nVals == 3 && e.maxAbs == 0, "identical through the map: strict 0, bit-identical");
        FieldData z = w; z.values = {12, 15, -0.0}; FieldData s0 = s; s0.values[0] = 0.0;
        const CmpStats ez = compareThroughMap(s0, z, map, "f");
        check(ez.strictZero() && !ez.bitIdentical() && ez.nDiffWords == 1, "-0.0 against +0.0: strict 0, but one word differs");
        FieldData nn = w; nn.values[1] = std::nan("");
        const CmpStats en = compareThroughMap(s, nn, map, "f");
        check(!en.strictZero() && en.nNaN == 1 && en.nDiffVals == 1, "a NaN: counted, not strict 0");
        FieldData d = w; d.values = {12.5, 14, 10};
        const CmpStats ed = compareThroughMap(s, d, map, "f");
        check(ed.maxAbs == 1 && std::fabs(ed.rms() - std::sqrt((0.25 + 1)/3.0)) < 1e-15 && ed.nDiffVals == 2, "differences 0.5 and 1: max 1, rms " + num(ed.rms()));
        FieldData su; su.ncomp = 1; su.uniform = true; su.values = {12};
        FieldData wu = w; wu.values = {12, 12, 12};
        check(compareThroughMap(su, wu, map, "f").strictZero(), "a uniform source through the map");
        const std::vector<int64_t> badMap = {2, 9, 0};
        check(throwsResim([&]{ compareThroughMap(s, w, badMap, "f"); }), "a map entry out of range is refused");
        const std::vector<int64_t> shortMap = {2, 5};
        check(throwsResim([&]{ compareThroughMap(s, w, shortMap, "f"); }), "a window of another size than the map is refused");
        FieldData v3; v3.ncomp = 3; v3.n = 3; v3.values.assign(9, 0);
        check(throwsResim([&]{ compareThroughMap(s, v3, map, "f"); }), "a scalar against a vector is refused");
    });

    Info<< "### listTimeDirs / resolveTime" << endl;
    guarded("listTimeDirs", [&]{
        const fileName C = D/"case";
        for (const char* t : {"0", "0.02", "0.0201", "1e-3", "constant", "system", "0.5x"}) mkDir(C/t);
        const std::vector<TimeDirName> ts = listTimeDirs(C);
        std::string got; for (const auto& t : ts) got += t.name + " ";
        bool sorted = ts.size() == 4; for (size_t i = 1; sorted && i < ts.size(); ++i) sorted = ts[i - 1].value < ts[i].value;
        check(sorted && ts.front().name == "0" && ts.back().name == "0.0201", "numeric names only, by value: " + got);
        check(resolveTime(ts, "0.020100") == "0.0201" && resolveTime(ts, "0.001") == "1e-3" && resolveTime(ts, "0.3").empty(), "a time found by its value; an absent one gives nothing");
    });

    rmDir(D);
    return unitSummary("resimCompare");
}
