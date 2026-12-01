/**
 * @file   openmp_flags_reach_user_code.cc
 *
 * @brief  Records a known difference with upstream cRacklet 64520a3
 *
 * Since PR #5, a target that links cRacklet built with OpenMP is compiled with
 * the OpenMP flags, so _OPENMP is defined in user code and OpenMP pragmas take
 * effect. Upstream passed -fopenmp to the linker only. As a consequence the
 * unchanged upstream examples/003_3d_asperity/single_asp_3d.cc (commit
 * 64520a3cec59c8c3db0bd5d5636395d969005c71) no longer compiles: it uses an
 * undeclared variable in code under `#if defined (_OPENMP)`. See
 * docs/compatibility.md.
 *
 * The test compat_openmp_flags_reach_user_code compiles this file in OpenMP
 * builds. It fails when the flags stop reaching user code; the difference is
 * then gone and docs/compatibility.md must be updated.
 */
#include "spectral_model.hh"

#if !defined(_OPENMP)
#error "OpenMP flags no longer reach user code: update docs/compatibility.md"
#endif

int main() { return 0; }
