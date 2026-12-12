#include "papi_utils.hpp"

#ifdef USE_PAPI
#include <papi.h>
#endif

// Initializes PAPI and starts L3 cache access and miss counters if supported.
PapiHandle papi_start_l3() {
    PapiHandle handle;
#ifdef USE_PAPI
    if (PAPI_library_init(PAPI_VER_CURRENT) == PAPI_VER_CURRENT) {
        int es = PAPI_NULL;
        if (PAPI_create_eventset(&es) == PAPI_OK &&
            PAPI_add_event(es, PAPI_L3_TCA) == PAPI_OK &&
            PAPI_add_event(es, PAPI_L3_TCM) == PAPI_OK &&
            PAPI_start(es) == PAPI_OK) {
            handle.event_set = es;
            handle.active = true;
        }
    }
#endif
    return handle;
}

// Stops PAPI L3 counters and populates total accesses, misses, and miss rate.
void papi_stop_l3(PapiHandle& handle, long long& l3_tca, long long& l3_tcm, double& miss_rate) {
    l3_tca = -1;
    l3_tcm = -1;
    miss_rate = -1.0;
#ifdef USE_PAPI
    if (handle.active) {
        long long values[2] = {0, 0};
        if (PAPI_stop(handle.event_set, values) == PAPI_OK) {
            l3_tca = values[0];
            l3_tcm = values[1];
            miss_rate = (l3_tca > 0) ? (static_cast<double>(l3_tcm) / static_cast<double>(l3_tca)) : -1.0;
        }
        PAPI_cleanup_eventset(handle.event_set);
        PAPI_destroy_eventset(&handle.event_set);
        handle.active = false;
    }
#else
    (void)handle;
#endif
}
