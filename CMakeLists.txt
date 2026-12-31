cmake_minimum_required(VERSION 3.20)

# Default to GNU g++ when available (and the user did not explicitly select
# a compiler through -DCMAKE_CXX_COMPILER or the CXX environment variable).
# On macOS this avoids Apple clang's separate libomp setup; on Linux g++ is
# the usual system compiler. A missing g++ falls back to CMake's default.
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  find_program(GAUSSCODE_DEFAULT_GXX
               NAMES g++ g++-15 g++-14 g++-13 g++-12
               HINTS /opt/local/bin /opt/homebrew/bin /usr/local/bin)
if(GAUSSCODE_DEFAULT_GXX)
    set(CMAKE_CXX_COMPILER "${GAUSSCODE_DEFAULT_GXX}" CACHE FILEPATH
        "C++ compiler (defaults to GNU g++ when available)")
endif()
endif()

project(gausscode VERSION 0.4.0 LANGUAGES CXX)
message(STATUS "C++ compiler: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION} (${CMAKE_CXX_COMPILER})")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(GAUSSCODE_OPENMP "Enable OpenMP in the kernel" ON)
option(GAUSSCODE_NATIVE "Build for the host CPU (-march=native)" OFF)
option(GAUSSCODE_BUILD_BENCHMARK_TESTS
       "Register the opt-in slow benchmark CTest suite (label benchmark)"
       OFF)
set(GAUSSCODE_NN2B_DIR "" CACHE PATH
    "fdv2 repository root for the opt-in fdv2 consistency test")

if(APPLE AND EXISTS "/opt/local")
  list(APPEND CMAKE_PREFIX_PATH "/opt/local" "/opt/local/lib/lapack")
endif()

if(APPLE AND EXISTS "/opt/local/lib/lapack/liblapack.dylib")
  # MacPorts lapack/openblas set, as in fdv2's common.makefile. Use the
  # headers that belong with those libraries: a default find_path picks the
  # Xcode SDK vecLib headers on macOS.
  set(BLAS_LIBRARIES "/opt/local/lib/lapack/libcblas.dylib")
  set(LAPACK_LIBRARIES "/opt/local/lib/lapack/liblapack.dylib")
  find_path(LAPACKE_INCLUDE_DIR NAMES lapacke.h
            PATHS /opt/local/include NO_DEFAULT_PATH)
  find_path(CBLAS_INCLUDE_DIR NAMES cblas.h
            PATHS /opt/local/include/lapack NO_DEFAULT_PATH)
  find_library(LAPACKE_LIBRARY NAMES lapacke
               PATHS /opt/local/lib/lapack NO_DEFAULT_PATH)
else()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
  find_path(LAPACKE_INCLUDE_DIR NAMES lapacke.h)
  find_path(CBLAS_INCLUDE_DIR NAMES cblas.h PATH_SUFFIXES lapack openblas)
  find_library(LAPACKE_LIBRARY NAMES lapacke
               HINTS ${LAPACK_LIBRARY_DIRS} ${CMAKE_PREFIX_PATH})
endif()
if(NOT LAPACKE_INCLUDE_DIR OR NOT CBLAS_INCLUDE_DIR OR NOT LAPACKE_LIBRARY)
  message(FATAL_ERROR "LAPACKE/CBLAS not found: install liblapacke-dev libopenblas-dev on Linux or `sudo port install lapack +openblas` on macOS, or pass -DLAPACKE_INCLUDE_DIR=... -DCBLAS_INCLUDE_DIR=... -DLAPACKE_LIBRARY=...")
endif()

set(GAUSSCODE_COMPILE_FLAGS "")
set(GAUSSCODE_LINK_LIBS ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} ${LAPACKE_LIBRARY})
if(GAUSSCODE_NATIVE)
  list(APPEND GAUSSCODE_COMPILE_FLAGS "-march=native")
endif()
if(GAUSSCODE_OPENMP)
if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    find_library(GAUSSCODE_OMP_LIB omp
                 HINTS /opt/local/lib/libomp /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib)
    find_path(GAUSSCODE_OMP_INC omp.h
              HINTS /opt/local/include/libomp /opt/homebrew/opt/libomp/include /usr/local/opt/libomp/include)
if(GAUSSCODE_OMP_LIB AND GAUSSCODE_OMP_INC)
      list(APPEND GAUSSCODE_COMPILE_FLAGS "-Xpreprocessor" "-fopenmp" "-I${GAUSSCODE_OMP_INC}")
      list(APPEND GAUSSCODE_LINK_LIBS ${GAUSSCODE_OMP_LIB})
      message(STATUS "OpenMP: libomp at ${GAUSSCODE_OMP_LIB}")
else()
      message(STATUS "OpenMP: libomp not found, serial build")
endif()
else()
    find_package(OpenMP)
if(OpenMP_CXX_FOUND)
      list(APPEND GAUSSCODE_COMPILE_FLAGS ${OpenMP_CXX_FLAGS})
      list(APPEND GAUSSCODE_LINK_LIBS ${OpenMP_CXX_LIBRARIES})
      message(STATUS "OpenMP: ${OpenMP_CXX_FLAGS} (${OpenMP_CXX_LIBRARIES})")
else()
      message(STATUS "OpenMP: not found, serial build")
endif()
endif()
endif()

find_package(Git QUIET)
add_custom_target(gausscode_version ALL
  COMMAND ${CMAKE_COMMAND}
          -DVERSION=${PROJECT_VERSION}
          -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
          -DOUTPUT=${CMAKE_BINARY_DIR}/generated/gausscode/GeneratedVersion.h
          -DGIT=${GIT_EXECUTABLE}
          -P ${CMAKE_SOURCE_DIR}/cmake/Version.cmake
  BYPRODUCTS ${CMAKE_BINARY_DIR}/generated/gausscode/GeneratedVersion.h
  COMMENT "Stamping gausscode version")

add_library(gausscode_core STATIC
  cpp/src/Angular.cpp
  cpp/src/Basis.cpp
  cpp/src/BasisGen.cpp
  cpp/src/Cluster.cpp
  cpp/src/ClusterSpin.cpp
  cpp/src/Blocks.cpp
  cpp/src/ExplicitSpin.cpp
  cpp/src/Interaction.cpp
  cpp/src/Geometry.cpp
  cpp/src/Hash.cpp
  cpp/src/PhysConst.cpp
  cpp/src/JobFile.cpp
  cpp/src/Internal.cpp
  cpp/src/L2Coupled.cpp
  cpp/src/SpinLocal.cpp
  cpp/src/Symmetry.cpp
  cpp/src/Taylor.cpp
  cpp/src/Kernel.cpp
  cpp/src/Memory.cpp
  cpp/src/MetricMap.cpp
  cpp/src/Orbital.cpp
  cpp/src/Perturbation.cpp
  cpp/src/Projector.cpp
  cpp/src/MultiForce.cpp
  cpp/src/Sector.cpp
  cpp/src/Solver.cpp
  cpp/src/Version.cpp
  cpp/src/Fixture.cpp
  cpp/src/SeparableScattering.cpp
  cpp/src/Csv.cpp
  cpp/src/TableOutput.cpp
  cpp/src/GaussianKernel.cpp)
target_include_directories(gausscode_core PUBLIC
  cpp/inc ${CMAKE_BINARY_DIR}/generated
  ${LAPACKE_INCLUDE_DIR} ${CBLAS_INCLUDE_DIR})
add_dependencies(gausscode_core gausscode_version)
target_compile_options(gausscode_core PRIVATE -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})
target_link_libraries(gausscode_core PUBLIC ${GAUSSCODE_LINK_LIBS})

add_library(gausscode_cli STATIC
  cpp/src/Cli.cpp
  cpp/src/JobSchema.cpp
  cpp/src/FixtureIo.cpp
  cpp/src/RunnerMetadata.cpp)
target_link_libraries(gausscode_cli PUBLIC gausscode_core)
target_compile_options(gausscode_cli PRIVATE -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

# R254: two-runner layering targets following the plan module map. The
# model/engine API ports are header-only interfaces; the analytic engine and
# services compile behind them; runner command modules depend on services.
add_library(gausscode_model INTERFACE)
target_include_directories(gausscode_model INTERFACE
  cpp/inc ${CMAKE_BINARY_DIR}/generated)
target_link_libraries(gausscode_model INTERFACE gausscode_core)

add_library(gausscode_engine_api INTERFACE)
target_link_libraries(gausscode_engine_api INTERFACE gausscode_model)

# R264: shared engine helpers, A=2..4 analytic engine, A=5/6 cluster engine
# and the combined Set-0 core engine used by both runners.
add_library(gausscode_engine_support STATIC
  cpp/src/EngineSupport.cpp)
target_link_libraries(gausscode_engine_support PUBLIC
  gausscode_engine_api gausscode_core)
target_compile_options(gausscode_engine_support PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

add_library(gausscode_engine_analytic STATIC
  cpp/src/EngineAnalytic.cpp)
target_link_libraries(gausscode_engine_analytic PUBLIC
  gausscode_engine_support gausscode_engine_api gausscode_core)
target_compile_options(gausscode_engine_analytic PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

add_library(gausscode_engine_cluster STATIC
  cpp/src/EngineCluster.cpp)
target_link_libraries(gausscode_engine_cluster PUBLIC
  gausscode_engine_support gausscode_engine_api gausscode_core)
target_compile_options(gausscode_engine_cluster PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

add_library(gausscode_engine_set0 STATIC
  cpp/src/Set0CoreEngine.cpp)
target_link_libraries(gausscode_engine_set0 PUBLIC
  gausscode_engine_analytic gausscode_engine_cluster
  gausscode_engine_api gausscode_model gausscode_core)
target_compile_options(gausscode_engine_set0 PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

# R262: typed basis service plus its thin metadata-driven CLI adapter.
# Kept separate from gausscode_services so basis-only binaries do not pull
# the cgv2 force-set adapter through the runner services.
add_library(gausscode_basis_service STATIC
  cpp/src/BasisService.cpp
  cpp/src/BasisCli.cpp)
target_link_libraries(gausscode_basis_service PUBLIC
  gausscode_cli gausscode_core)
target_compile_options(gausscode_basis_service PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

add_library(gausscode_services STATIC
  cpp/src/CoreForceSet.cpp
  cpp/src/RunnerServices.cpp)
target_link_libraries(gausscode_services PUBLIC
  gausscode_engine_api gausscode_cli gausscode_core)
target_include_directories(gausscode_services PUBLIC
  cpp/inc ${CMAKE_BINARY_DIR}/generated)
target_compile_options(gausscode_services PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})

# App entry points live in a separate legacy-only library so the default
# build never compiles the old cgv1 orchestration, inventory or driver code.

# R254: shared two-runner command framework (no service CLIs).
add_library(gausscode_runner STATIC
  cpp/src/RunnerCommands.cpp
  cpp/src/RunnerEasy.cpp
  cpp/src/RunnerExpert.cpp)
target_link_libraries(gausscode_runner PUBLIC
  gausscode_services gausscode_basis_service gausscode_engine_set0
  gausscode_engine_analytic gausscode_engine_cluster
  gausscode_engine_api gausscode_model gausscode_cli gausscode_core)
target_compile_options(gausscode_runner PRIVATE
  -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})
target_include_directories(gausscode_runner PUBLIC
  cpp/inc ${CMAKE_BINARY_DIR}/generated)

# R292: default binaries are the two-runner Set-0 stack. The temporary
# gausscode-easy name is retired; gausscode is now the high-level runner.
add_executable(gausscode cpp/app/Gausscode.cpp)
target_link_libraries(gausscode PRIVATE gausscode_runner)
target_compile_options(gausscode PRIVATE -Wall -Wextra)

add_executable(gausscode-expert cpp/app/GausscodeExpert.cpp)
target_link_libraries(gausscode-expert PRIVATE gausscode_runner)
target_compile_options(gausscode-expert PRIVATE -Wall -Wextra)


enable_testing()

# Default test executables link only the default core and receive the new
# runner binary paths.
function(gausscode_add_test_executable name)
  add_executable(${name} cpp/tests/${name}.cpp)
  target_link_libraries(${name} PRIVATE gausscode_cli gausscode_core)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
  target_compile_definitions(${name} PRIVATE
    GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
    GAUSSCODE_FIXTURE_DIR="${CMAKE_SOURCE_DIR}/cpp/tests/fixtures"
    GAUSSCODE_BINARY="$<TARGET_FILE:gausscode>"
    GAUSSCODE_EXPERT_BINARY="$<TARGET_FILE:gausscode-expert>")
  add_dependencies(${name} gausscode gausscode-expert)
  set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS ${name})
endfunction()

function(gausscode_add_test name)
  cmake_parse_arguments(ARG "" "" "LABELS" ${ARGN})
  gausscode_add_test_executable(${name})
  add_test(NAME ${name} COMMAND ${name})
if(ARG_LABELS)
    set_tests_properties(${name} PROPERTIES LABELS "${ARG_LABELS}")
endif()
endfunction()

# Default core/physics tests (no legacy CLI or legacy driver dependency).
gausscode_add_test(TestKernel LABELS "shared;fast")
gausscode_add_test(TestMetricMap LABELS "shared;fast")
gausscode_add_test(TestSymmetry LABELS "shared;fast")
gausscode_add_test(TestSpinLocal LABELS "shared;fast")
gausscode_add_test(TestIterative LABELS "shared;fast")
gausscode_add_test(TestProjector LABELS "shared;fast")
gausscode_add_test(TestRadialReference LABELS "shared;fast")
gausscode_add_test(TestReplayParity LABELS "shared;fast")
gausscode_add_test(TestAngular LABELS "shared;fast")
gausscode_add_test(TestBlocks LABELS "shared;fast")
  gausscode_add_test(TestExplicitSector LABELS "shared;fast")
gausscode_add_test(TestJobSchema LABELS "shared;fast;cli")
gausscode_add_test(TestSeparableScattering LABELS "shared;fast")
gausscode_add_test(TestOrbital LABELS "shared;fast")
  gausscode_add_test(TestPerturbation LABELS "shared;fast")
  gausscode_add_test(TestTaylor LABELS "shared;fast")
gausscode_add_test(TestSector LABELS "shared;fast")
gausscode_add_test(TestSpinTensor LABELS "shared;fast")


# R254/R263/R264: two-runner engine contract test.
add_executable(TestTwoRunnerEngine cpp/tests/TestTwoRunnerEngine.cpp)
target_link_libraries(TestTwoRunnerEngine PRIVATE
  gausscode_engine_set0 gausscode_engine_analytic gausscode_engine_cluster
  gausscode_cli gausscode_core)
target_compile_options(TestTwoRunnerEngine PRIVATE -Wall -Wextra)
target_compile_definitions(TestTwoRunnerEngine PRIVATE
  GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS TestTwoRunnerEngine)
add_test(NAME TestTwoRunnerEngine COMMAND TestTwoRunnerEngine)
set_tests_properties(TestTwoRunnerEngine PROPERTIES
  LABELS "shared;fast;set0;two-runner")

# R254/R261: metadata-driven two-runner CLI slice test.
add_executable(TestTwoRunnerCli cpp/tests/TestTwoRunnerCli.cpp)
target_link_libraries(TestTwoRunnerCli PRIVATE gausscode_runner)
target_compile_options(TestTwoRunnerCli PRIVATE -Wall -Wextra)
target_compile_definitions(TestTwoRunnerCli PRIVATE
  GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
  GAUSSCODE_BINARY="$<TARGET_FILE:gausscode>"
  GAUSSCODE_EXPERT_BINARY="$<TARGET_FILE:gausscode-expert>")
add_dependencies(TestTwoRunnerCli gausscode gausscode-expert)
set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS TestTwoRunnerCli)
add_test(NAME TestTwoRunnerCli COMMAND TestTwoRunnerCli)
set_tests_properties(TestTwoRunnerCli PROPERTIES
  LABELS "shared;fast;cli;set0;two-runner")

# R265/R292: Set-0 core golden-row contract test.
add_executable(TestTwoRunnerGolden cpp/tests/TestTwoRunnerGolden.cpp)
target_link_libraries(TestTwoRunnerGolden PRIVATE
  gausscode_services gausscode_engine_set0 gausscode_cli gausscode_core)
target_compile_options(TestTwoRunnerGolden PRIVATE -Wall -Wextra)
target_compile_definitions(TestTwoRunnerGolden PRIVATE
  GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS TestTwoRunnerGolden)
add_test(NAME TestTwoRunnerGolden COMMAND TestTwoRunnerGolden)
set_tests_properties(TestTwoRunnerGolden PROPERTIES
  LABELS "shared;slow;golden;two-runner;set0")


set(GAUSSCODE_CTEST_JOBS "12" CACHE STRING
    "Parallel ctest jobs for check-default, check-heavy and check-all")
set(GAUSSCODE_CTEST_DEFAULT_COMMAND
    ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
    -j${GAUSSCODE_CTEST_JOBS} -LE "heavy|benchmark" --output-on-failure)
set(GAUSSCODE_CTEST_HEAVY_COMMAND
    ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
    -j${GAUSSCODE_CTEST_JOBS} -L heavy --output-on-failure)

add_custom_target(check-fast
  COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
          -j${GAUSSCODE_CTEST_JOBS}
          -LE "slow|heavy|benchmark" --output-on-failure
  VERBATIM)
add_custom_target(check-default
  COMMAND ${GAUSSCODE_CTEST_DEFAULT_COMMAND}
  VERBATIM)
# Kept as an alias (R167): check-full was renamed check-default.
add_custom_target(check-full
  COMMAND ${CMAKE_COMMAND} -E echo
          "check-full is an alias for check-default"
  VERBATIM)
add_dependencies(check-full check-default)
add_custom_target(check-heavy
  COMMAND ${GAUSSCODE_CTEST_HEAVY_COMMAND}
  VERBATIM)

  set(GAUSSCODE_CHECK_SETS 0)
foreach(N IN LISTS GAUSSCODE_CHECK_SETS)
  add_custom_target(check-set${N}
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -j${GAUSSCODE_CTEST_JOBS} -L set${N} -LE "slow|heavy"
            --output-on-failure
    VERBATIM)
  add_custom_target(check-set${N}-full
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -j${GAUSSCODE_CTEST_JOBS} -L set${N} --output-on-failure
    VERBATIM)
endforeach()

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy, threadpoolctl"
    RESULT_VARIABLE GAUSSCODE_PY_OK OUTPUT_QUIET ERROR_QUIET)
if(GAUSSCODE_PY_OK EQUAL 0)
    set(GAUSSCODE_PY_DEPS_OK TRUE)
    add_test(NAME ExportFixtures
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/legacy/scripts/export_basis.py
              --large --out ${CMAKE_BINARY_DIR}/fixtures)
    set_tests_properties(ExportFixtures PROPERTIES
      FIXTURES_SETUP deuteron_fixtures LABELS "setup;fast")
    set_tests_properties(TestReplayParity PROPERTIES
      FIXTURES_REQUIRED deuteron_fixtures
      ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
    set_tests_properties(TestRadialReference PROPERTIES
      FIXTURES_REQUIRED deuteron_fixtures
      ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
    set_tests_properties(TestIterative PROPERTIES
      FIXTURES_REQUIRED deuteron_fixtures
      ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
    # Heavy scan fixtures (A=6 at 902/1102 shapes, default n-alpha) run
    # only under the label `heavy`: ctest -L heavy. The default suite keeps
    # the small, default-basis and reduced n-alpha fixtures.
    add_test(NAME ExportHeavyFixtures
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/legacy/scripts/export_basis.py
              --heavy --out ${CMAKE_BINARY_DIR}/fixtures/heavy)
    set_tests_properties(ExportHeavyFixtures PROPERTIES
      FIXTURES_SETUP heavy_fixtures LABELS "setup;heavy")
    add_test(NAME TestReplayHeavy COMMAND TestReplayParity)
    set_tests_properties(TestReplayHeavy PROPERTIES
      FIXTURES_REQUIRED heavy_fixtures
      ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures/heavy;GAUSSCODE_FIXTURES_ONLY=1"
      LABELS "shared;heavy")
else()
    message(STATUS "legacy reference Python deps missing: fixture generation tests skipped")
endif()
  # O47 Python tooling tests (standard library core; no fixture export).
  add_test(NAME TestGausscodeReport
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/scripts/tests/test_gausscode_report.py)
  set_tests_properties(TestGausscodeReport PROPERTIES
    LABELS "shared;fast;cli"
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  add_test(NAME TestFitH03nf
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/scripts/tests/test_fit_h0_3nf.py)
  set_tests_properties(TestFitH03nf PROPERTIES
    LABELS "shared;fast;cli"
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endif()

# Optional benchmark suite (R293). These tests are slow, exercise the
# committed benchmark specifications under examples/benchmarks/, and are
# excluded from the default/heavy/set gates unless requested with
# -DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON and `ctest -L benchmark` (or the
# check-benchmarks target). Benchmarks keep the default OpenMP environment.
if(GAUSSCODE_BUILD_BENCHMARK_TESTS)
if(Python3_Interpreter_FOUND)
    set(GAUSSCODE_BENCHMARK_DEPENDS gausscode gausscode-expert)
    add_test(NAME BenchmarkPT1
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/calibrate_pt1_derivative_pair.py
              --benchmark
              ${CMAKE_SOURCE_DIR}/examples/benchmarks/CG_3H_4He_PT1_Benchmarks.txt
              --binary $<TARGET_FILE:gausscode-expert>)
    add_test(NAME BenchmarkTrineutron
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/benchmarks/benchmark_trineutron.py
              --binary $<TARGET_FILE:gausscode-expert>)
    add_test(NAME BenchmarkTetraneutron
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/benchmarks/benchmark_tetraneutron.py
              --binary $<TARGET_FILE:gausscode-expert>)
    add_test(NAME BenchmarkSU4FiniteA
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/benchmarks/benchmark_su4_finite_a.py
              --expert-binary $<TARGET_FILE:gausscode-expert>
              --core-binary $<TARGET_FILE:gausscode>)
    add_test(NAME Benchmark4NL1
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/benchmarks/benchmark_4n_l1.py)
    set_tests_properties(
      BenchmarkPT1 BenchmarkTrineutron BenchmarkTetraneutron
      BenchmarkSU4FiniteA Benchmark4NL1 PROPERTIES
      LABELS "benchmark;slow"
      SKIP_RETURN_CODE 77
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_custom_target(check-benchmarks
      COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
              -L benchmark --output-on-failure
      VERBATIM)
    add_dependencies(check-benchmarks ${GAUSSCODE_BENCHMARK_DEPENDS})
else()
    message(STATUS
      "GAUSSCODE_BUILD_BENCHMARK_TESTS=ON requires Python3: benchmark tests skipped")
endif()
endif()

# Opt-in consistency check against fdv2's PhysConst and JobFile: needs the
# fdv2 tree (../faddeev/fdv2) with its built nn2b/obj/libnn2b.a. fdv2 is
# built with the MacPorts g++ (libstdc++), so the check is a standalone
# executable compiled with that compiler from our JobFile/PhysConst
# sources plus the fdv2 archive.
if(GAUSSCODE_NN2B_DIR AND EXISTS "${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a")
  # The archive must match the C++ runtime fdv2 was built with: fdv2 uses
  # g++ (libstdc++), i.e. the system g++ on Linux and the MacPorts g++ on
  # macOS. Override with -DGAUSSCODE_FDV2_CXX=/path/to/g++ if needed.
if(APPLE)
    find_program(GAUSSCODE_FDV2_CXX NAMES g++-mp-15 g++-mp-14 g++-mp-13
                 g++-15 g++-14 g++-13 g++-12 g++-11)
else()
    find_program(GAUSSCODE_FDV2_CXX NAMES g++ c++)
endif()
if(GAUSSCODE_FDV2_CXX)
    set(GAUSSCODE_FDV2_TEST ${CMAKE_BINARY_DIR}/TestPhysConstFdv2)
    add_custom_command(
      OUTPUT ${GAUSSCODE_FDV2_TEST}
      COMMAND ${GAUSSCODE_FDV2_CXX} -std=c++17 -O2 -Wall -Wextra
              -I${CMAKE_SOURCE_DIR}/cpp/inc
              -I${CMAKE_SOURCE_DIR}/cpp/tests
              -I${GAUSSCODE_NN2B_DIR}
              -I${GAUSSCODE_NN2B_DIR}/nn2b/inc
              -I${GAUSSCODE_NN2B_DIR}/inc
              "-DGAUSSCODE_NN2B_DIR=\"${GAUSSCODE_NN2B_DIR}\""
              ${CMAKE_SOURCE_DIR}/cpp/tests/TestPhysConstFdv2.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/PhysConst.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/JobFile.cpp
              ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a
              -o ${GAUSSCODE_FDV2_TEST}
      DEPENDS ${CMAKE_SOURCE_DIR}/cpp/tests/TestPhysConstFdv2.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/PhysConst.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/JobFile.cpp
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/PhysConst.h
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/JobFile.h
              ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a
      VERBATIM)
    add_custom_target(TestPhysConstFdv2Build ALL
                      DEPENDS ${GAUSSCODE_FDV2_TEST})
    add_test(NAME TestPhysConstFdv2 COMMAND ${GAUSSCODE_FDV2_TEST})
    set_tests_properties(TestPhysConstFdv2 PROPERTIES LABELS "shared;fast")

else()
    message(STATUS "no MacPorts g++ found: TestPhysConstFdv2 skipped")
endif()
elseif(GAUSSCODE_NN2B_DIR)
  message(STATUS "GAUSSCODE_NN2B_DIR is set but ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a is missing: TestPhysConstFdv2 skipped")
endif()

# Native tests use one OpenMP thread each under parallel CTest; the Python
# fixture generators and heavy scans keep the default environment (the
# legacy kernel export and heavy scans are OpenMP-sensitive).
get_property(_gausscode_tests DIRECTORY PROPERTY TESTS)
foreach(_test IN LISTS _gausscode_tests)
  get_property(_labels TEST ${_test} PROPERTY LABELS)
  if(_labels MATCHES "heavy" OR _labels MATCHES "benchmark"
     OR _test MATCHES "^Export")
    continue()
  endif()
  set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=1")
endforeach()

# Gate targets build every test program before running so stale binaries
# cannot pass a gate. Program targets are collected at registration.
get_property(GAUSSCODE_GATE_DEPENDS GLOBAL PROPERTY GAUSSCODE_TEST_PROGRAMS)
list(APPEND GAUSSCODE_GATE_DEPENDS gausscode gausscode-expert)
foreach(_extra TestPhysConstFdv2Build)
  if(TARGET ${_extra})
    list(APPEND GAUSSCODE_GATE_DEPENDS ${_extra})
endif()
endforeach()
list(REMOVE_DUPLICATES GAUSSCODE_GATE_DEPENDS)
  set(GAUSSCODE_GATE_TARGETS
    check-fast check-default check-heavy
    check-set0 check-set0-full)
foreach(_gate IN LISTS GAUSSCODE_GATE_TARGETS)
  add_dependencies(${_gate} ${GAUSSCODE_GATE_DEPENDS})
endforeach()

if(GAUSSCODE_PY_DEPS_OK)
  add_custom_target(check-all
    COMMAND ${GAUSSCODE_CTEST_DEFAULT_COMMAND}
    COMMAND ${GAUSSCODE_CTEST_HEAVY_COMMAND}
    COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_SOURCE_DIR}/legacy
            ${Python3_EXECUTABLE} -m unittest discover -s tests
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/legacy/scripts/check_examples.py
    VERBATIM)
  add_dependencies(check-all ${GAUSSCODE_GATE_DEPENDS})
else()
  message(STATUS "legacy Python deps missing: check-all target skipped")
endif()
