#pragma once

#ifdef THB_PROFILE_FREEVOLUME
#include <chrono>
#include <cstdio>

namespace fvprofile {
using Clock = std::chrono::steady_clock;
using Seconds = std::chrono::duration<double>;
}
#endif
