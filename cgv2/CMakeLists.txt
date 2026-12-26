add_library(cgv2_force_sets STATIC
  src/ForceSet.cpp src/Capabilities.cpp src/SectorAdapter.cpp
  src/StateExport.cpp)
target_include_directories(cgv2_force_sets PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/inc)
target_link_libraries(cgv2_force_sets PUBLIC gausscode_core)
target_compile_options(cgv2_force_sets PRIVATE -Wall -Wextra)

add_executable(TestCgv2ForceSet tests/TestCgv2ForceSet.cpp)
target_link_libraries(TestCgv2ForceSet PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2ForceSet PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2ForceSet PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2ForceSet COMMAND TestCgv2ForceSet)
set_tests_properties(TestCgv2ForceSet PROPERTIES LABELS "cgv2;fast;inventory")

add_executable(TestCgv2Capabilities tests/TestCgv2Capabilities.cpp)
target_link_libraries(TestCgv2Capabilities PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2Capabilities PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2Capabilities PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2Capabilities COMMAND TestCgv2Capabilities)
set_tests_properties(TestCgv2Capabilities PROPERTIES LABELS "cgv2;fast;capability")

add_executable(TestCgv2Adapter tests/TestCgv2Adapter.cpp)
target_link_libraries(TestCgv2Adapter PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2Adapter PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2Adapter PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2Adapter COMMAND TestCgv2Adapter)
set_tests_properties(TestCgv2Adapter PROPERTIES LABELS "cgv2;slow;adapter")

add_executable(TestCgv2StateExport tests/TestCgv2StateExport.cpp)
target_link_libraries(TestCgv2StateExport PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2StateExport PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2StateExport PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2StateExport COMMAND TestCgv2StateExport)
set_tests_properties(TestCgv2StateExport PROPERTIES
  LABELS "cgv2;fast;state")

add_executable(TestCgv2GoldenRows tests/TestCgv2GoldenRows.cpp)
target_link_libraries(TestCgv2GoldenRows PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2GoldenRows PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2GoldenRows PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2GoldenRows COMMAND TestCgv2GoldenRows)
set_tests_properties(TestCgv2GoldenRows PROPERTIES
  LABELS "cgv2;slow;golden")

# CLI source lives in cpp/app with the other executables (R233); the
# target stays in this subdirectory so it can link cgv2_force_sets and the
# established build/cgv2/gausscode-cgv2 output path is preserved.
add_executable(gausscode-cgv2 ../cpp/app/GausscodeCgv2.cpp)
target_link_libraries(gausscode-cgv2 PRIVATE cgv2_force_sets gausscode_cli gausscode_core)
target_compile_options(gausscode-cgv2 PRIVATE -Wall -Wextra)

add_executable(TestCgv2Cli tests/TestCgv2Cli.cpp)
target_link_libraries(TestCgv2Cli PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2Cli PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2Cli PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
  CGV2_BINARY="$<TARGET_FILE:gausscode-cgv2>"
  CGV1_BINARY="$<TARGET_FILE:gausscode>")
add_dependencies(TestCgv2Cli gausscode-cgv2 gausscode)
add_test(NAME TestCgv2Cli COMMAND TestCgv2Cli)
set_tests_properties(TestCgv2Cli PROPERTIES LABELS "cgv2;fast;cli")

add_executable(TestCgv2Invariants tests/TestCgv2Invariants.cpp)
target_link_libraries(TestCgv2Invariants PRIVATE cgv2_force_sets gausscode_core)
target_compile_options(TestCgv2Invariants PRIVATE -Wall -Wextra)
target_compile_definitions(TestCgv2Invariants PRIVATE
  CGV2_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
add_test(NAME TestCgv2Invariants COMMAND TestCgv2Invariants)
set_tests_properties(TestCgv2Invariants PROPERTIES
  LABELS "cgv2;slow;invariants")

# R255: Set-0 core golden rows are regenerated from temporary
# zero-strength-contact copies of the default inventories.
add_executable(TestTwoRunnerGolden ../cpp/tests/TestTwoRunnerGolden.cpp)
target_link_libraries(TestTwoRunnerGolden PRIVATE
  cgv2_force_sets gausscode_services gausscode_engine_analytic
  gausscode_core)
target_compile_options(TestTwoRunnerGolden PRIVATE -Wall -Wextra)
target_compile_definitions(TestTwoRunnerGolden PRIVATE
  GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
  CGV2_BINARY="$<TARGET_FILE:gausscode-cgv2>")
add_dependencies(TestTwoRunnerGolden gausscode-cgv2)
add_test(NAME TestTwoRunnerGolden COMMAND TestTwoRunnerGolden)
set_tests_properties(TestTwoRunnerGolden PROPERTIES
  LABELS "cgv2;slow;golden;two-runner")

# Match the top-level native-test OpenMP pin.
set_property(TEST TestCgv2ForceSet TestCgv2Capabilities TestCgv2Adapter
  TestCgv2StateExport TestCgv2GoldenRows TestCgv2Invariants TestCgv2Cli
  TestTwoRunnerGolden
  APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=1")
