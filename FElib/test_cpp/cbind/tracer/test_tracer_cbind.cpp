// Test of the C binding to the registration of tracers of the SCALE library (scale_tracer),
// with a C++ main program: TracerRegist, TracerNum, TracerInqId, TracerGet, TracerFinalize.

#include <string>

#include "cpp_test_harness.hpp"
#include "scale_cbind_scalelib.hpp"

using namespace FElib::common;
using namespace FElib::test;

int main()
{
    ScaleSetup("test_tracer_cbind");
    const int ret = RunTestMain("test_tracer_cbind", [] {
        Check(TracerNum() == 0 && TracerInqId("PTracer") == -1, "no tracer at first");
        Check(TracerRegist("PTracer", "Passive tracer", "1") == 0, "the first index is 0");
        TracerAttr a;
        a.CV = 1407.0;
        a.CP = 1868.5;
        a.R = 461.5;
        a.ENGI0 = 2.5e6;
        a.advc = 0;
        a.mass = 1;
        Check(TracerRegist("QV", "Ratio of Water Vapor mass to total mass (Specific humidity)", "kg/kg", a) == 1,
              "the second index is 1");
        Check(TracerNum() == 2 && TracerInqId("PTracer") == 0 && TracerInqId("QV") == 1 && TracerInqId("QC") == -1,
              "TracerNum, TracerInqId");
        const TracerInfo p = TracerGet(0), q = TracerGet(1);
        Check(p.name == "PTracer" && p.desc == "Passive tracer" && p.unit == "1", "strings of the first tracer");
        Check(p.attr.CV == 0.0 && p.attr.CP == 0.0 && p.attr.R == 0.0 && p.attr.ENGI0 == 0.0 && p.attr.advc == 1 &&
                  p.attr.mass == 0,
              "attributes of a passive tracer (the defaults)");
        Check(q.name == "QV" && q.desc == "Ratio of Water Vapor mass to total mass (Specific humidity)" &&
                  q.unit == "kg/kg",
              "strings of the second tracer");
        Check(q.attr.CV == a.CV && q.attr.CP == a.CP && q.attr.R == a.R && q.attr.ENGI0 == a.ENGI0 &&
                  q.attr.advc == 0 && q.attr.mass == 1,
              "attributes of the second tracer");
        CheckThrows([] { TracerRegist("QV", "", ""); }, "a name that is already registered");
        CheckThrows([] { TracerRegist("", "", ""); }, "an empty name");
        CheckThrows([] { TracerRegist(std::string(200, 'x'), "", ""); }, "a name that is too long");
        CheckThrows([] { TracerRegist("X", std::string(1000, 'x'), ""); }, "a description that is too long");
        CheckThrows([] { TracerGet(2); }, "an index that is too large");
        CheckThrows([] { TracerGet(-1); }, "a negative index");
        Check(TracerNum() == 2, "nothing is registered by the calls that fail");
        TracerFinalize();
        Check(TracerNum() == 0 && TracerInqId("PTracer") == -1, "no tracer after TracerFinalize");
    });
    ScaleFinalize();
    return ret;
}
