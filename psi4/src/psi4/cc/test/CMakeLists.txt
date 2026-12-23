# Standalone test of cachelist.cc. It is compiled in directly, because with unity
# builds linking to the cc archive would pull in most of the cc modules. The rest
# of the link line, stubs included, is that of the libpsio round-trip test.
#
# Only the executable is defined here. See ctest registration in
# `tests/cc-cachelist/` (an add_test() in this scope would not register at all:
# psi4-core is a separate ExternalProject that never calls enable_testing()).
add_executable(cachelist_test.x cachelist_test.cc ../cachelist.cc ../../libpsio/test/stubs.cc)
target_link_libraries(cachelist_test.x PRIVATE psio psi4util options ciomr)
