#include "fpproc.h"

#include <cmath>
#include <iostream>

namespace {

bool check(const FPProc &post, int circuit, double expected, const char *name)
{
    const auto flux = post.GetFluxLinkage(circuit);
    if (std::abs(flux.re - expected) < 1e-12 && std::abs(flux.im) < 1e-12)
        return true;
    std::cerr << name << " expected " << expected << " Wb, got "
              << flux.re << " + " << flux.im << "i Wb\n";
    return false;
}

} // namespace

int main()
{
    // Two equal-area planar regions of unit depth. Constant nodal A makes
    // each region's linkage known independently of the field solver.
    FPProc post;
    post.Frequency = 0;
    post.Depth = 1;
    post.problemType = femm::PLANAR;
    post.circproplist.resize(3);
    for (auto &circuit : post.circproplist) {
        circuit.CircType = 0;
        circuit.Amps = 0;
    }
    // A definition may be unused, or have a label without mesh elements.
    bool emptyOK = check(post, 0, 0, "unused parallel");
    post.Frequency = 50;
    emptyOK &= check(post, 0, 0, "unused AC parallel");
    post.Frequency = 0;
    post.blocklist.resize(1);
    post.blocklist[0].InCircuit = 0;
    post.blocklist[0].Case = 0;
    emptyOK &= check(post, 0, 0, "empty conductive parallel");
    post.circproplist[0].CircType = 1;
    post.problemType = femm::AXISYMMETRIC;
    emptyOK &= check(post, 0, 0, "empty solid series");
    post.blocklist[0].Case = 1;
    emptyOK &= check(post, 0, 0, "empty stranded series");
    post.Frequency = 50;
    emptyOK &= check(post, 0, 0, "empty AC series");
    if (!emptyOK) return 1;

    post.Frequency = 0;
    post.problemType = femm::PLANAR;
    post.circproplist[0].CircType = 0;
    post.meshnode.resize(6);
    post.meshelem.resize(2);
    post.blocklist.resize(2);
    post.blockproplist.resize(2);
    for (int i = 0; i < 2; ++i) {
        auto &element = post.meshelem[i];
        element.blk = element.lbl = i;
        for (int j = 0; j < 3; ++j) {
            element.p[j] = 3 * i + j;
            auto &node = post.meshnode[element.p[j]];
            node.x = 2 * i + (j == 1);
            node.y = (j == 2);
            node.A = i == 0 ? 2.0 : 6.0;
        }
        post.blocklist[i].BlockType = i;
        post.blocklist[i].InCircuit = 0;
        post.blocklist[i].FillFactor = 0;
        post.blocklist[i].Case = 0;
        post.blockproplist[i].Cduct = i == 0 ? 1.0 : 3.0;
    }

    // Conductivity weighting gives (2 + 3*6)/4. With no conductivity the
    // current density is uniform, giving (2 + 6)/2 instead.
    bool ok = check(post, 0, 5.0, "conductive parallel");
    // The second region still has copper conductivity, but a winding
    // cannot carry bulk current from the shared voltage gradient.
    post.blocklist[1].Turns = 10;
    post.blocklist[1].FillFactor = 1;
    ok &= check(post, 0, 2.0, "solid and wound parallel");
    post.blocklist[1].Turns = 1;
    post.blocklist[1].FillFactor = 0;
    for (int i = 0; i < 2; ++i) {
        post.blocklist[i].Case = 1;
        post.blockproplist[i].Cduct = 0;
    }
    ok &= check(post, 0, 4.0, "nonconductive parallel");

    // Check V and linkage independently so two compensating phase errors
    // cannot pass by round-tripping the parallel voltage.
    post.Frequency = 50;
    const double omega = 2*std::acos(-1.0)*post.Frequency;
    const auto voltage = post.GetVoltageDrop(0);
    if (!(std::abs(voltage.re) < 1e-12 && std::abs(voltage.im - 4*omega) < 1e-10)) {
        std::cerr << "Expected parallel voltage j*omega*4\n";
        ok = false;
    }
    ok &= check(post, 0, 4.0, "AC parallel");
    post.circproplist[0].CircType = 1;
    post.blocklist[0].Turns = 1;
    post.blocklist[1].Turns = -1;
    ok &= check(post, 0, -4.0, "AC series with opposing turns");
    post.circproplist[0].CircType = 0;
    post.blocklist[1].Turns = 1;
    post.Frequency = 0;

    // Circuit 2 deliberately equals blocklist.size(). Passing the completed
    // loop index would silently return its 6 Wb when querying circuit 1.
    post.blocklist[0].InCircuit = 1;
    post.blocklist[1].InCircuit = 2;
    ok &= check(post, 1, 2.0, "first nonconductive circuit");
    ok &= check(post, 2, 6.0, "second nonconductive circuit");
    for (int i = 0; i < 2; ++i) {
        post.blocklist[i].Case = 0;
        post.blockproplist[i].Cduct = 58;
    }
    // A prescribed gradient is per metre for planar problems and
    // per radian for axisymmetric ones. It is shared by parallel blocks.
    post.circproplist[1].CircType = 2;
    post.blocklist[0].dVolts = -3;
    post.Depth = 2;
    if (post.GetVoltageDrop(1) != 6.) {
        std::cerr << "Expected planar prescribed voltage of 6 V\n";
        return 1;
    }
    post.problemType = femm::AXISYMMETRIC;
    if (!(std::abs(post.GetVoltageDrop(1).re - 6*std::acos(-1.0)) < 1e-12)) {
        std::cerr << "Incorrect axisymmetric prescribed voltage\n";
        return 1;
    }
    post.problemType = femm::PLANAR;
    post.Depth = 1;
    post.blocklist[0].dVolts = 0;
    post.circproplist[1].CircType = 0;
    ok &= check(post, 1, 2.0, "first conductive circuit");
    ok &= check(post, 2, 6.0, "second conductive circuit");
    // Axisymmetric nodes store 2*pi*r*A_phi. Use A_phi=2 throughout
    // and unequal areas so each region contributes its own area weight.
    post.problemType = femm::AXISYMMETRIC;
    post.LengthUnits = 3; // metres
    const double pi = std::acos(-1.0);
    for (auto &node : post.meshnode) {
        node.x += 1;
        node.A = 2*pi*node.x*2;
    }
    post.meshnode[5].y = 2;
    post.blocklist[0].InCircuit = post.blocklist[1].InCircuit = 0;
    post.blockproplist[0].Cduct = 1;
    post.blockproplist[1].Cduct = 3;
    const double weight = 0.5/(4.0/3) + 3.0/(10.0/3);
    ok &= check(post, 0, 4*pi*(0.5 + 3.0)/weight, "axisymmetric parallel");
    return ok ? 0 : 1;
}
