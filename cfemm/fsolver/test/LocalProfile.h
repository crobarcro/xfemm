#ifndef XFEMM_TEST_LOCAL_PROFILE_H
#define XFEMM_TEST_LOCAL_PROFILE_H

#include "NativeLocalSchur.h"
#include <ostream>

namespace xfemm_test {

inline void printLocalProfile(std::ostream &out, const femm::NativeLocalTimings &t)
{
    out << " extract_s=" << t.extraction << " convert_s=" << t.conversion
        << " analyse_s=" << t.analysis << " numeric_s=" << t.numeric
        << " load_s=" << t.load << " panel_s=" << t.panel << " update_s=" << t.update
        << " gram_s=" << t.gram << " forward_entries=" << t.forwardEntries
        << " insert_s=" << t.insertion << " stage_s=" << t.staging;
}

} // namespace xfemm_test
#endif
