#ifndef XFEMM_TEST_LOCAL_PROFILE_H
#define XFEMM_TEST_LOCAL_PROFILE_H

#include "NativeLocalSchur.h"
#include <ostream>
#include <string>

namespace xfemm_test {

inline femm::GramStudy gramStudy(const std::string &mode)
{
    using Study = femm::GramStudy;
    if (mode == "split") return Study::Split;
    if (mode == "fused-reach") return Study::FusedReach;
    if (mode == "two-pass") return Study::TwoPass;
    if (mode == "reach") return Study::Reach;
    if (mode == "runs") return Study::Runs;
    if (mode == "reserve") return Study::Reserve;
    if (mode == "indexed") return Study::Indexed;
    if (mode == "combined") return Study::Combined;
    throw std::invalid_argument("unknown Gram study mode");
}

inline void printLocalProfile(std::ostream &out, const femm::NativeLocalTimings &t)
{
    out << " extract_s=" << t.extraction << " convert_s=" << t.conversion
        << " analyse_s=" << t.analysis << " numeric_s=" << t.numeric
        << " load_s=" << t.load << " panel_s=" << t.panel << " update_s=" << t.update
        << " gram_s=" << t.gram << " forward_entries=" << t.forwardEntries
        << " forward_s=" << t.forward << " product_s=" << t.product
        << " visits=" << t.visits << " gram_products=" << t.products
        << " layout_s=" << t.layout << " scatter_s=" << t.scatter << " boundary_s=" << t.boundary
        << " layout_builds=" << t.layoutBuilds << " layout_hits=" << t.layoutHits
        << " layout_bytes=" << t.layoutBytes
        << " insert_s=" << t.insertion << " stage_s=" << t.staging;
}

} // namespace xfemm_test
#endif
