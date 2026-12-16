#ifndef __NM_DIAG_H__
#define __NM_DIAG_H__
// Diagnostics from code that can run on a worker thread.  No R API may be called there (REprintf included), so
// inside a parallel region the line is kept in a buffer; the region's end (nmForEach) prints it on the thread
// that called the region.  Outside a parallel region the line is printed at once.
#include <R_ext/Print.h>
#include <cstdarg>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>
#include "rxomp.h"

inline std::mutex nmDiagMutex;
inline std::vector<std::string> nmDiagBuf;

static inline void nmDiagf(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static inline void nmDiagf(const char *fmt, ...) {
  char buf[512];
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(buf, sizeof(buf), fmt, ap);
  va_end(ap);
  if (!omp_in_parallel()) {
    REprintf("%s", buf);
    return;
  }
  std::lock_guard<std::mutex> lk(nmDiagMutex);
  if (nmDiagBuf.size() < 1000) nmDiagBuf.emplace_back(buf);
}

// Print what a region buffered; a no-op inside a parallel region (the enclosing one prints it)
static inline void nmDiagFlush() {
  if (omp_in_parallel()) return;
  std::vector<std::string> out;
  {
    std::lock_guard<std::mutex> lk(nmDiagMutex);
    out.swap(nmDiagBuf);
  }
  for (const std::string &s : out) REprintf("%s", s.c_str());
}
#endif // __NM_DIAG_H__
