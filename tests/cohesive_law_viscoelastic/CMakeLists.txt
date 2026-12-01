include_directories(${cRacklet_SOURCE_DIR}/src)

register_cRacklet_test(test_convergence_high_vlim "Viscoelastic fracture with high limiting velocity")
register_cRacklet_test(test_cohesive_viscoelastic "Viscoelastic fracture with low limiting velocity")

copy_input_file(input_viscoelastic.cra)
copy_input_file(input_high_vlim.cra)

copy_kernel_files(35 FALSE)
