#===============================================================================
# One executable per case (bench_<case>), all in this binary directory next to
# the kernel files and input data they read from the working directory.
#===============================================================================

set(BENCHMARK_CASES
  asperity_3d
  asperity_restart_3d
  bimaterial_3d
  rate_state_3d
  rough_surface_3d
  bimaterial_2d
  rate_state_2d
  viscoelastic_2d
  mode2_slip_weakening
  mode2_rate_state
  )

foreach(_case ${BENCHMARK_CASES})
  add_cracklet_simulation(bench_${_case} ${_case}.cc)
endforeach()

# Kernels for both Poisson ratios, as top (nu_.XX_*.dat) and bottom
# (nu_.XX_*b.dat) material.
foreach(_nu 33 35)
  copy_kernel_files(${_nu} FALSE)
  copy_kernel_files(${_nu} TRUE)
endforeach()

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/../../examples/007_rough_surfaces/microcontacts_profile.txt
  ${CMAKE_CURRENT_BINARY_DIR}/microcontacts_profile.txt COPYONLY)
