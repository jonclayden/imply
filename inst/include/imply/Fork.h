#ifndef _IMPLY_FORK_H_
#define _IMPLY_FORK_H_

#ifndef _WIN32
#include <sys/types.h>
#include <unistd.h>

#include <cstdlib>
#endif

namespace imply {

namespace internal {

#ifndef _WIN32
// The process that loaded this library, recorded as it was loaded. This has to
// be a variable rather than a function static, which would only be initialised
// when first asked for, and that may be in the child
inline const pid_t loadingProcess = getpid();
#endif

} // namespace internal

// Whether this process was forked from an R session, by parallel::mclapply()
// for example. Such a process should not start threads. It is already one
// share of a larger piece of work, and neither libdispatch nor every OpenMP
// runtime can be used once a process has forked: libdispatch crashes.
//
// A library first loaded within the child cannot tell by itself, so imply's own
// workers also say so in the environment. The value is the worker's process
// ID, so that a new R session started from a worker, which would inherit the
// variable, is not mistaken for one
inline bool inForkedProcess ()
{
#ifdef _WIN32
    return false;
#else
    const pid_t current = getpid();
    if (current != internal::loadingProcess)
        return true;
    const char * const worker = std::getenv("IMPLY_WORKER");
    return worker != nullptr && std::strtol(worker, nullptr, 10) == static_cast<long>(current);
#endif
}

} // namespace imply

#endif
