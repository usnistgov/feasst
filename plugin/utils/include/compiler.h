#ifndef FEASST_UTILS_COMPILER_H_
#define FEASST_UTILS_COMPILER_H_

#include <cstdlib>  // defines __GLIBC__

// These macros depend on the compiler and are for loops over arrays that the
// compiler may vectorize.

/// A pointer argument with FEASST_RESTRICT does not overlap with the others.
#if defined(__GNUC__) || defined(__clang__)
  #define FEASST_RESTRICT __restrict__
#elif defined(_MSC_VER)
  #define FEASST_RESTRICT __restrict
#else
  #define FEASST_RESTRICT
#endif

/// Compile a function also for AVX2, and choose which to use when the library is
/// loaded, so that the default build is vectorized for the available processor.
/// Without FMA, the results do not depend on which is used.
/// The function is not inlined, so it should contain the entire loop.
/// Define FEASST_NO_CLONES to disable.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && \
    defined(__GLIBC__) && !defined(__AVX2__) && !defined(FEASST_NO_CLONES)
  #define FEASST_CLONES __attribute__((target_clones("avx2", "default")))
#else
  #define FEASST_CLONES
#endif

#endif  // FEASST_UTILS_COMPILER_H_
