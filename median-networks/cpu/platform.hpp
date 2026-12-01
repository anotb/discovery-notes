#pragma once
#if defined(_WIN32)
#include <windows.h>
#define NOINLINE __declspec(noinline)
#define RESTRICT __restrict
inline bool pin_cpu(int id) {
    return id >= 0 && id < int(sizeof(DWORD_PTR)*8) &&
           SetThreadAffinityMask(GetCurrentThread(), DWORD_PTR(1) << id);
}
inline unsigned current_cpu() { return GetCurrentProcessorNumber(); }
inline long compiler_version() { return _MSC_FULL_VER; }
#elif defined(__linux__)
#include <sched.h>
#define NOINLINE __attribute__((noinline))
#define RESTRICT __restrict__
inline bool pin_cpu(int id) {
    if (id < 0 || id >= CPU_SETSIZE) return false;
    cpu_set_t cpus;
    CPU_ZERO(&cpus);
    CPU_SET(id, &cpus);
    return sched_setaffinity(0, sizeof(cpus), &cpus) == 0;
}
inline unsigned current_cpu() { return unsigned(sched_getcpu()); }
inline const char* compiler_version() { return __VERSION__; }
#else
#error This single-core benchmark supports Windows and Linux.
#endif
