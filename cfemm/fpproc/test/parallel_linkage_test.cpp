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
    for (int i = 0; i < 2; ++i) {
        post.blocklist[i].Case = 1;
        post.blockproplist[i].Cduct = 0;
    }
    ok &= check(post, 0, 4.0, "nonconductive parallel");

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
    ok &= check(post, 1, 2.0, "first conductive circuit");
    ok &= check(post, 2, 6.0, "second conductive circuit");
    return ok ? 0 : 1;
}
