#ifndef OpenPDACLog_H
#define OpenPDACLog_H

#include "Time.H"

namespace Foam
{
    // 0 suppresses routine diagnostics, 1 reports packing,
    // 2 (default) retains the original per-correction reporting.
    inline label openPDACLogLevel(const Time& time)
    {
        return time.controlDict().lookupOrDefault<label>("openPDACLogLevel", 2);
    }
}

#endif
