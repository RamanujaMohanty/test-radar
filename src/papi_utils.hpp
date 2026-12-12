#pragma once

struct PapiHandle {
    int event_set = -1;
    bool active = false;
};

// Initializes PAPI and starts L3 cache access and miss counters if supported.
PapiHandle papi_start_l3();

// Stops PAPI L3 counters and populates total accesses, misses, and miss rate.
void papi_stop_l3(PapiHandle& handle, long long& l3_tca, long long& l3_tcm, double& miss_rate);
