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
option(GAUSSCODE_BUILD_LEGACY_CLI
       "Build the opt-in legacy cgv1/cgv2 CLIs, force-set core and tests" OFF)
option(GAUSSCODE_BUILD_EXTENDED_PHYSICS
       "Build the opt-in extended backend (SVM, table/EFT kernels, TableForce/TableSolver)"
       OFF)
if(GAUSSCODE_BUILD_LEGACY_CLI AND NOT GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  message(STATUS
    "GAUSSCODE_BUILD_LEGACY_CLI=ON implies GAUSSCODE_BUILD_EXTENDED_PHYSICS=ON")
  set(GAUSSCODE_BUILD_EXTENDED_PHYSICS ON CACHE BOOL
      "Build the opt-in extended backend (SVM, table/EFT kernels, TableForce/TableSolver)"
      FORCE)
endif()
option(GAUSSCODE_BUILD_BENCHMARK_TESTS
       "Register the opt-in slow docs benchmark CTest suite (label benchmark)"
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

# R294/R296/R297: extended backend (SVM kernel sources, table/EFT kernels
# and the extended TableForce/TableSolver/tables seams). This is a leaf
# library: default core, engines, services, runners and binaries must not
# link or include it (checked by TestDefaultIsolation).
if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  add_library(gausscode_extended STATIC
    cpp/src/ClusterSpinTable.cpp
    cpp/src/DWave.cpp
    cpp/src/EftOperators.cpp
    cpp/src/ExplicitMomentum.cpp
    cpp/src/ExplicitSpinTable.cpp
    cpp/src/ExplicitTensor.cpp
    cpp/src/Momentum.cpp
    cpp/src/ResponseSvm.cpp
    cpp/src/SpinLocalTable.cpp
    cpp/src/Svm.cpp
    cpp/src/SvmInternal.cpp
    cpp/src/TableForce.cpp
    cpp/src/TablePotential.cpp
    cpp/src/TableSolver.cpp)
  target_link_libraries(gausscode_extended PUBLIC gausscode_core)
  target_include_directories(gausscode_extended PUBLIC
    ${CMAKE_SOURCE_DIR}/cpp/inc-extended)
  target_compile_options(gausscode_extended PRIVATE
    -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})
  add_dependencies(gausscode_extended gausscode_version)
endif()

# R292: legacy drivers/table/inventory/force-set materialization and their
# SVM-spec entry points are compiled only for the opt-in legacy CLI build.
# The default core above contains only the analytic Set-0 numerical kernels
# and runtime needed by gausscode and gausscode-expert.
if(GAUSSCODE_BUILD_LEGACY_CLI)
  add_library(gausscode_legacy_core STATIC
    legacy/cpp/src/ForceSetMaterialize.cpp
    legacy/cpp/src/OperatorInventory.cpp
    legacy/cpp/src/PerturbativeSector.cpp
    legacy/cpp/src/PpiProduction.cpp
    legacy/cpp/src/ResponseShapeSvm.cpp
    legacy/cpp/src/SvmSpec.cpp)
  target_link_libraries(gausscode_legacy_core PUBLIC
    gausscode_core gausscode_extended)
  target_include_directories(gausscode_legacy_core
    PUBLIC ${CMAKE_SOURCE_DIR}/legacy/cpp/inc
    PRIVATE ${CMAKE_SOURCE_DIR}/cpp/src)
  target_compile_options(gausscode_legacy_core PRIVATE
    -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})
  add_dependencies(gausscode_legacy_core gausscode_version)
endif()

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
if(GAUSSCODE_BUILD_LEGACY_CLI)
  add_library(gausscode_apps STATIC
    legacy/cpp/src/SvmCli.cpp
    legacy/cpp/src/GausscodeMain.cpp
    legacy/cpp/src/GausscodeDirectHandler.cpp
    legacy/cpp/src/GausscodeLegacyHandler.cpp)
  target_link_libraries(gausscode_apps PUBLIC
    gausscode_cli gausscode_core gausscode_legacy_core gausscode_basis_service)
  target_compile_options(gausscode_apps PRIVATE
    -Wall -Wextra ${GAUSSCODE_COMPILE_FLAGS})
endif()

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

if(GAUSSCODE_BUILD_LEGACY_CLI)
  # Legacy facade under the legacy directory so the default gausscode target
  # keeps its new meaning even in a legacy-enabled build. The other legacy
  # app binaries keep their established target/file names.
  add_executable(gausscode-cgv1 legacy/cpp/app/GausscodeCgv1.cpp)
  target_link_libraries(gausscode-cgv1 PRIVATE gausscode_apps)
  target_compile_options(gausscode-cgv1 PRIVATE -Wall -Wextra)
  set_target_properties(gausscode-cgv1 PROPERTIES
    OUTPUT_NAME gausscode
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/legacy")

  add_executable(gausscode-basis legacy/cpp/app/GausscodeBasis.cpp)
  target_link_libraries(gausscode-basis PRIVATE gausscode_apps)
  target_compile_options(gausscode-basis PRIVATE -Wall -Wextra)

  add_executable(gausscode-svm legacy/cpp/app/GausscodeSvm.cpp)
  target_link_libraries(gausscode-svm PRIVATE gausscode_apps)
  target_compile_options(gausscode-svm PRIVATE -Wall -Wextra)

  add_executable(gausscode-direct legacy/cpp/app/GausscodeDirect.cpp)
  target_link_libraries(gausscode-direct PRIVATE gausscode_apps)
  target_compile_options(gausscode-direct PRIVATE -Wall -Wextra)

  add_executable(gausscode-legacy legacy/cpp/app/GausscodeLegacy.cpp)
  target_link_libraries(gausscode-legacy PRIVATE gausscode_apps)
  target_compile_options(gausscode-legacy PRIVATE -Wall -Wextra)
endif()

enable_testing()

# R292: default test executables link only the default core and receive the
# new runner binary paths. Legacy test executables (defined below only when
# GAUSSCODE_BUILD_LEGACY_CLI=ON) link gausscode_legacy_core and receive the
# historical cgv1 binary paths under the same macro names.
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

function(gausscode_add_legacy_test_executable name)
  cmake_parse_arguments(ARG "" "SOURCE" "" ${ARGN})
  if(ARG_SOURCE)
    set(_source "${ARG_SOURCE}")
  else()
    set(_source "legacy/cpp/tests/${name}.cpp")
  endif()
  add_executable(${name} ${_source})
  target_link_libraries(${name} PRIVATE
    gausscode_cli gausscode_legacy_core gausscode_core)
  target_include_directories(${name} PRIVATE ${CMAKE_SOURCE_DIR}/cpp/tests)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
  target_compile_definitions(${name} PRIVATE
    GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
    GAUSSCODE_FIXTURE_DIR="${CMAKE_SOURCE_DIR}/cpp/tests/fixtures"
    GAUSSCODE_BUILD_LEGACY_CLI=1
    GAUSSCODE_BINARY="$<TARGET_FILE:gausscode-cgv1>"
    GAUSSCODE_BASIS_BINARY="$<TARGET_FILE:gausscode-basis>"
    GAUSSCODE_SVM_BINARY="$<TARGET_FILE:gausscode-svm>"
    GAUSSCODE_DIRECT_BINARY="$<TARGET_FILE:gausscode-direct>"
    GAUSSCODE_LEGACY_BINARY="$<TARGET_FILE:gausscode-legacy>")
  add_dependencies(${name}
    gausscode-cgv1 gausscode-basis gausscode-svm
    gausscode-direct gausscode-legacy)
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

function(gausscode_add_legacy_test name)
  cmake_parse_arguments(ARG "" "" "LABELS" ${ARGN})
  gausscode_add_legacy_test_executable(${name})
  add_test(NAME ${name} COMMAND ${name})
  if(ARG_LABELS MATCHES "legacy")
    set_tests_properties(${name} PROPERTIES LABELS "${ARG_LABELS}")
  elseif(ARG_LABELS)
    set_tests_properties(${name} PROPERTIES LABELS "${ARG_LABELS};legacy")
  else()
    set_tests_properties(${name} PROPERTIES LABELS "legacy")
  endif()
endfunction()

# R297: table/EFT/backend tests link the opt-in extended library and are
# registered only when GAUSSCODE_BUILD_EXTENDED_PHYSICS=ON.
function(gausscode_add_extended_test name)
  cmake_parse_arguments(ARG "" "" "LABELS" ${ARGN})
  add_executable(${name} cpp/tests/${name}.cpp)
  target_link_libraries(${name} PRIVATE gausscode_extended)
  target_compile_options(${name} PRIVATE -Wall -Wextra)
  target_compile_definitions(${name} PRIVATE
    GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
    GAUSSCODE_FIXTURE_DIR="${CMAKE_SOURCE_DIR}/cpp/tests/fixtures"
    GAUSSCODE_BUILD_EXTENDED_PHYSICS=1
    GAUSSCODE_BINARY="$<TARGET_FILE:gausscode>"
    GAUSSCODE_EXPERT_BINARY="$<TARGET_FILE:gausscode-expert>")
  add_dependencies(${name} gausscode gausscode-expert)
  set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS ${name})
  add_test(NAME ${name} COMMAND ${name})
  if(ARG_LABELS MATCHES "extended")
    set_tests_properties(${name} PROPERTIES LABELS "${ARG_LABELS}")
  elseif(ARG_LABELS)
    set_tests_properties(${name} PROPERTIES LABELS "${ARG_LABELS};extended")
  else()
    set_tests_properties(${name} PROPERTIES LABELS "extended")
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
if(GAUSSCODE_BUILD_LEGACY_CLI)
  # Shared core test with an old-CLI fixture block guarded by
  # GAUSSCODE_BUILD_LEGACY_CLI; link legacy core so the legacy block runs.
  gausscode_add_legacy_test_executable(TestExplicitSector
    SOURCE cpp/tests/TestExplicitSector.cpp)
  add_test(NAME TestExplicitSector COMMAND TestExplicitSector)
  set_tests_properties(TestExplicitSector PROPERTIES LABELS "shared;fast;legacy")
else()
  gausscode_add_test(TestExplicitSector LABELS "shared;fast")
endif()
gausscode_add_test(TestJobSchema LABELS "shared;fast;cli")
gausscode_add_test(TestSeparableScattering LABELS "shared;fast")
gausscode_add_test(TestOrbital LABELS "shared;fast")
if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  # Core analytic perturbation/Taylor cases stay in the default suite; these
  # sources compile their table/EFT cases only when extended is enabled.
  gausscode_add_extended_test(TestPerturbation LABELS "shared;fast")
  gausscode_add_extended_test(TestTaylor LABELS "shared;fast")
else()
  gausscode_add_test(TestPerturbation LABELS "shared;fast")
  gausscode_add_test(TestTaylor LABELS "shared;fast")
endif()
gausscode_add_test(TestSector LABELS "shared;fast")
gausscode_add_test(TestSpinTensor LABELS "shared;fast")

if(GAUSSCODE_BUILD_LEGACY_CLI)
  # Legacy CLI/driver/force-set tests: opt-in with the old CLI build.
  gausscode_add_legacy_test(TestCli LABELS "shared;cli;slow")
  gausscode_add_legacy_test(TestJobFile LABELS "shared;fast;cli")
  gausscode_add_legacy_test(TestReport LABELS "shared;fast;cli")
  gausscode_add_legacy_test_executable(TestCluster)
  gausscode_add_legacy_test(TestPerturbativeLevels LABELS "shared;slow")
  gausscode_add_legacy_test(TestOperatorInventory
    LABELS "shared;fast;inventory")
  gausscode_add_legacy_test(TestSet0Inventory LABELS "set0;fast;inventory")
  gausscode_add_legacy_test(TestSet1Inventory LABELS "set1;fast;inventory")
  gausscode_add_legacy_test(TestSet2Inventory LABELS "set2;fast;inventory")
  gausscode_add_legacy_test(TestSet0A3A4 LABELS "set0;slow;a3a4")
  gausscode_add_legacy_test(TestSet0A5A6 LABELS "set0;slow;a5a6")
  gausscode_add_legacy_test(TestSet0A2 LABELS "set0;slow;a2")
  gausscode_add_legacy_test(TestSet2A2 LABELS "set2;slow;a2")
  gausscode_add_legacy_test(TestSet0Cli LABELS "set0;fast;cli")
  gausscode_add_legacy_test(TestSet2Cli LABELS "set2;fast;cli")
  gausscode_add_legacy_test(TestSet1Cli LABELS "set1;fast;cli")
  gausscode_add_legacy_test(TestSet1A3A4 LABELS "set1;slow;a3a4")
  gausscode_add_legacy_test(TestSet1A5A6 LABELS "set1;slow;a5a6")
  gausscode_add_legacy_test(TestSet2A3A4 LABELS "set2;slow;a3a4")
  gausscode_add_legacy_test(TestSet2A5A6 LABELS "set2;slow;a5a6")
  gausscode_add_legacy_test(TestSet0Examples
    LABELS "set0;examples;fast;cli")
  gausscode_add_legacy_test(TestSet1Examples
    LABELS "set1;examples;fast;cli")
  gausscode_add_legacy_test(TestSet2Examples
    LABELS "set2;examples;fast;cli")
  gausscode_add_legacy_test(TestPpiH0 LABELS "shared;fast")
  gausscode_add_legacy_test(TestBasisGen LABELS "shared;fast")
  gausscode_add_legacy_test(TestBasisCli LABELS "shared;fast;cli")
  gausscode_add_legacy_test(TestSvmApp LABELS "shared;fast;cli")
  gausscode_add_legacy_test(TestDirectApp LABELS "shared;fast;cli")
  gausscode_add_legacy_test(TestLegacyApp LABELS "shared;fast;cli")
  gausscode_add_legacy_test_executable(TestSvm)
  gausscode_add_legacy_test(TestResponseSvm LABELS "shared;fast")
  gausscode_add_legacy_test(TestProductionBasis LABELS "shared;fast")
  gausscode_add_legacy_test_executable(TestTargetForces)
  gausscode_add_legacy_test(TestExampleJobs LABELS "examples;fast;cli")
endif()

# R254/R263/R264: two-runner engine contract test. The legacy-oracle
# comparisons run only when the opt-in legacy core is built.
add_executable(TestTwoRunnerEngine cpp/tests/TestTwoRunnerEngine.cpp)
target_link_libraries(TestTwoRunnerEngine PRIVATE
  gausscode_engine_set0 gausscode_engine_analytic gausscode_engine_cluster
  gausscode_cli gausscode_core)
if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  target_link_libraries(TestTwoRunnerEngine PRIVATE gausscode_extended)
  target_compile_definitions(TestTwoRunnerEngine PRIVATE
    GAUSSCODE_BUILD_EXTENDED_PHYSICS=1)
endif()
if(GAUSSCODE_BUILD_LEGACY_CLI)
  target_link_libraries(TestTwoRunnerEngine PRIVATE gausscode_legacy_core)
  target_compile_definitions(TestTwoRunnerEngine PRIVATE
    GAUSSCODE_BUILD_LEGACY_CLI=1)
endif()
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
if(GAUSSCODE_BUILD_LEGACY_CLI)
  target_compile_definitions(TestTwoRunnerCli PRIVATE
    GAUSSCODE_LEGACY_BASIS_BINARY="$<TARGET_FILE:gausscode-basis>")
  add_dependencies(TestTwoRunnerCli gausscode-basis)
endif()
set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS TestTwoRunnerCli)
add_test(NAME TestTwoRunnerCli COMMAND TestTwoRunnerCli)
set_tests_properties(TestTwoRunnerCli PROPERTIES
  LABELS "shared;fast;cli;set0;two-runner")

# R265/R292: Set-0 core golden-row contract test. The engine-vs-golden
# comparison is always built; legacy-driver provenance regeneration runs
# only when the opt-in legacy core is available.
add_executable(TestTwoRunnerGolden cpp/tests/TestTwoRunnerGolden.cpp)
target_link_libraries(TestTwoRunnerGolden PRIVATE
  gausscode_services gausscode_engine_set0 gausscode_cli gausscode_core)
if(GAUSSCODE_BUILD_LEGACY_CLI)
  target_link_libraries(TestTwoRunnerGolden PRIVATE gausscode_legacy_core)
  target_compile_definitions(TestTwoRunnerGolden PRIVATE
    GAUSSCODE_BUILD_LEGACY_CLI=1)
endif()
target_compile_options(TestTwoRunnerGolden PRIVATE -Wall -Wextra)
target_compile_definitions(TestTwoRunnerGolden PRIVATE
  GAUSSCODE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
set_property(GLOBAL APPEND PROPERTY GAUSSCODE_TEST_PROGRAMS TestTwoRunnerGolden)
add_test(NAME TestTwoRunnerGolden COMMAND TestTwoRunnerGolden)
set_tests_properties(TestTwoRunnerGolden PROPERTIES
  LABELS "shared;slow;golden;two-runner;set0")

if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  # R297: table/EFT/SVM tests live with the extended backend, not in the
  # default core test surface.
  gausscode_add_extended_test(TestDWave LABELS "shared;fast")
  gausscode_add_extended_test(TestEftOperators LABELS "shared;fast")
  gausscode_add_extended_test(TestMomentum LABELS "shared;fast")
  gausscode_add_extended_test(TestExplicitTensor LABELS "shared;fast")
  gausscode_add_extended_test(TestExplicitMomentum LABELS "shared;slow")
  gausscode_add_extended_test(TestExtendedBackend
    LABELS "shared;fast;extended")
endif()

# Section-filtered CTest entries for the three monolithic numerical tests.
# The aggregate binaries are legacy-only and are not registered as default
# CTest tests; they are available through the manual check-*-all targets.
if(GAUSSCODE_BUILD_LEGACY_CLI)
set(GAUSSCODE_SECTION_TESTS
  "TestTargetForces|a3a4|TestTargetForcesA3A4|shared,slow,target,a3a4"
  "TestTargetForces|a5a6|TestTargetForcesA5A6|shared,slow,target,a5a6"
  "TestTargetForces|a5a6_d5|TestTargetForcesA5A6D5|shared,slow,target,a5a6"
  "TestTargetForces|a5a6_d6|TestTargetForcesA5A6D6|shared,slow,target,a5a6"
  "TestTargetForces|a5a6_sd6|TestTargetForcesA5A6SD6|shared,slow,target,a5a6"
  "TestTargetForces|a5a6_sep|TestTargetForcesA5A6Sep|shared,slow,target,a5a6"
  "TestTargetForces|stageab|TestTargetForcesStageAB|shared,slow,target,stageab"
  "TestSvm|core|TestSvmCore|shared,slow,svm,core"
  "TestSvm|reference|TestSvmReference|shared,slow,svm,reference"
  "TestSvm|cluster_spin|TestSvmClusterSpin|shared,slow,svm,svmcluster"
  "TestSvm|cluster_l2|TestSvmClusterL2|shared,slow,svm,svmcluster"
  "TestSvm|cluster_stageb|TestSvmClusterStageB|shared,slow,svm,svmcluster"
  "TestSvm|cluster_sep|TestSvmClusterSep|shared,slow,svm,svmcluster"
  "TestSvm|table|TestSvmTable|shared,slow,svm,table"
  "TestSvm|cli|TestSvmCli|shared,slow,svm,cli"
  "TestSvm|cli_cluster|TestSvmCliCluster|shared,slow,svm,cli"
  "TestSvm|l1|TestSvmL1|shared,slow,svm,l1"
  "TestCluster|states|TestClusterStates|shared,slow,cluster,states"
  "TestCluster|solves|TestClusterSolves|shared,slow,cluster,solves"
  "TestCluster|l2|TestClusterL2|shared,slow,cluster,l2"
  "TestCluster|pt|TestClusterPt|shared,slow,cluster,pt"
  "TestCluster|pt_ppi|TestClusterPtPpi|shared,slow,cluster,pt"
  "TestCluster|pt_stageb5|TestClusterPtStageB5|shared,slow,cluster,pt"
  "TestCluster|pt_stageb6|TestClusterPtStageB6|shared,slow,cluster,pt"
  "TestCluster|cli|TestClusterCli|shared,slow,cluster,cli"
  "TestCluster|separable|TestClusterSeparable|shared,slow,cluster,separable")
set(CLUSTER_SECTION_TESTS
  TestClusterStates TestClusterSolves TestClusterL2 TestClusterPt
  TestClusterPtPpi TestClusterPtStageB5 TestClusterPtStageB6
  TestClusterCli TestClusterSeparable)
set(GAUSSCODE_SECTION_MANIFEST "")
foreach(spec IN LISTS GAUSSCODE_SECTION_TESTS)
  string(REPLACE "|" ";" parts "${spec}")
  list(GET parts 0 exe)
  list(GET parts 1 section)
  list(GET parts 2 testname)
  list(GET parts 3 labels_text)
  string(REPLACE "," ";" labels "${labels_text}")
  list(APPEND labels legacy)
  add_test(NAME ${testname} COMMAND ${exe} --section ${section})
  set_tests_properties(${testname} PROPERTIES LABELS "${labels}")
  string(APPEND GAUSSCODE_SECTION_MANIFEST
    "${exe}|${section}|${testname}|${labels_text}\n")
endforeach()
file(WRITE ${CMAKE_BINARY_DIR}/test_section_manifest.txt
  "${GAUSSCODE_SECTION_MANIFEST}")
add_test(NAME TestSectionManifest
  COMMAND ${CMAKE_COMMAND}
    -DMANIFEST=${CMAKE_BINARY_DIR}/test_section_manifest.txt
    -DCTEST_FILE=${CMAKE_BINARY_DIR}/CTestTestfile.cmake
    -DBUILD_DIR=${CMAKE_BINARY_DIR}
    -P ${CMAKE_SOURCE_DIR}/cmake/CheckTestSections.cmake)
set_tests_properties(TestSectionManifest PROPERTIES
  LABELS "shared;fast;manifest;legacy")
endif()

set(GAUSSCODE_CTEST_JOBS "12" CACHE STRING
    "Parallel ctest jobs for check-default, check-heavy and check-all")
set(GAUSSCODE_CTEST_DEFAULT_COMMAND
    ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
    -j${GAUSSCODE_CTEST_JOBS} -LE "heavy|benchmark" --output-on-failure)
set(GAUSSCODE_CTEST_HEAVY_COMMAND
    ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
    -j${GAUSSCODE_CTEST_JOBS} -L heavy --output-on-failure)

if(GAUSSCODE_BUILD_LEGACY_CLI)
  add_custom_target(check-target
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -L target --output-on-failure
    DEPENDS TestTargetForces
    VERBATIM)
  add_custom_target(check-svm
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -L svm --output-on-failure
    DEPENDS TestSvm
    VERBATIM)
  add_custom_target(check-cluster
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -L cluster --output-on-failure
    DEPENDS TestCluster
    VERBATIM)
  add_custom_target(check-target-all
    COMMAND $<TARGET_FILE:TestTargetForces>
    DEPENDS TestTargetForces
    VERBATIM)
  add_custom_target(check-svm-all
    COMMAND $<TARGET_FILE:TestSvm>
    DEPENDS TestSvm
    VERBATIM)
  add_custom_target(check-cluster-all
    COMMAND $<TARGET_FILE:TestCluster>
    DEPENDS TestCluster
    VERBATIM)
endif()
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
if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  add_custom_target(check-extended
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -j${GAUSSCODE_CTEST_JOBS} -L extended --output-on-failure
    VERBATIM)
endif()
if(GAUSSCODE_BUILD_LEGACY_CLI)
  add_custom_target(check-legacy
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR}
            -j${GAUSSCODE_CTEST_JOBS} -L legacy --output-on-failure
    VERBATIM)
endif()

if(GAUSSCODE_BUILD_LEGACY_CLI)
  set(GAUSSCODE_CHECK_SETS 0 1 2)
else()
  set(GAUSSCODE_CHECK_SETS 0)
endif()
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
    if(GAUSSCODE_BUILD_LEGACY_CLI)
      set_tests_properties(TestCli PROPERTIES
        FIXTURES_REQUIRED deuteron_fixtures
        ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
      set_tests_properties(TestJobFile PROPERTIES
        FIXTURES_REQUIRED deuteron_fixtures
        ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
      set_tests_properties(${CLUSTER_SECTION_TESTS} PROPERTIES
        FIXTURES_REQUIRED deuteron_fixtures
        ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures")
      set_tests_properties(TestExampleJobs PROPERTIES
        FIXTURES_REQUIRED deuteron_fixtures
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    endif()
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
    if(GAUSSCODE_BUILD_LEGACY_CLI)
      add_test(NAME TestCliHeavy COMMAND TestCli)
      set_tests_properties(TestCliHeavy PROPERTIES
        FIXTURES_REQUIRED "deuteron_fixtures;heavy_fixtures"
        ENVIRONMENT "GAUSSCODE_FIXTURES=${CMAKE_BINARY_DIR}/fixtures;GAUSSCODE_HEAVY_FIXTURES=${CMAKE_BINARY_DIR}/fixtures/heavy"
        LABELS "shared;heavy")
    endif()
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
  if(GAUSSCODE_BUILD_LEGACY_CLI)
    add_test(NAME TestGausscodeRun
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/tests/test_gausscode_run.py)
    set_tests_properties(TestGausscodeRun PROPERTIES
      LABELS "shared;fast;cli;legacy"
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_test(NAME TestGausscodeUi
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/tests/test_gausscode_ui.py)
    set_tests_properties(TestGausscodeUi PROPERTIES
      LABELS "shared;fast;cli;legacy"
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_test(NAME TestFitH03nf
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/tests/test_fit_h0_3nf.py)
    set_tests_properties(TestFitH03nf PROPERTIES
      LABELS "shared;fast;cli;legacy"
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  endif()
endif()

# Optional documentation benchmark suite (R293). These tests are slow,
# exercise the committed docs/ benchmark specifications, and are excluded
# from the default/heavy/set gates unless requested with
# -DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON and `ctest -L benchmark` (or the
# check-benchmarks target). Benchmarks keep the default OpenMP environment.
if(GAUSSCODE_BUILD_BENCHMARK_TESTS)
  if(Python3_Interpreter_FOUND)
    set(GAUSSCODE_BENCHMARK_DEPENDS gausscode gausscode-expert)
    add_test(NAME BenchmarkPT1
      COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/scripts/calibrate_pt1_derivative_pair.py
              --benchmark
              ${CMAKE_SOURCE_DIR}/docs/CG_3H_4He_PT1_Benchmarks.txt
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
    if(GAUSSCODE_BUILD_LEGACY_CLI AND GAUSSCODE_PY_DEPS_OK)
      add_test(NAME BenchmarkNalphaHO
        COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/scripts/benchmarks/benchmark_n_alpha_ho.py
                --binary $<TARGET_FILE:gausscode-cgv1>)
      set_tests_properties(BenchmarkNalphaHO PROPERTIES
        LABELS "benchmark;slow"
        SKIP_RETURN_CODE 77
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
      list(APPEND GAUSSCODE_BENCHMARK_DEPENDS gausscode-cgv1)
    else()
      message(STATUS
        "BenchmarkNalphaHO requires GAUSSCODE_BUILD_LEGACY_CLI=ON and numpy/scipy/threadpoolctl: skipped")
    endif()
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

    # Producer provenance: fdv2 commit (+dirty) and a hash of nn2b/inc.
    execute_process(COMMAND git -C "${GAUSSCODE_NN2B_DIR}" rev-parse
                            --short=8 HEAD
                    OUTPUT_VARIABLE NN2B_COMMIT
                    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(COMMAND git -C "${GAUSSCODE_NN2B_DIR}" status --porcelain
                            --untracked-files=no
                    OUTPUT_VARIABLE NN2B_STATUS ERROR_QUIET)
    if(NN2B_STATUS)
      string(APPEND NN2B_COMMIT "+dirty")
    endif()
    file(GLOB NN2B_HEADERS "${GAUSSCODE_NN2B_DIR}/nn2b/inc/*.h")
    list(SORT NN2B_HEADERS)
    set(NN2B_HEADER_TEXT "")
    foreach(h ${NN2B_HEADERS})
      file(READ "${h}" content)
      string(APPEND NN2B_HEADER_TEXT "${content}")
    endforeach()
    string(SHA256 NN2B_HEADER_HASH "${NN2B_HEADER_TEXT}")

    # ExportNN: standalone NN table exporter (P4a, plan sec. 13).
    set(GAUSSCODE_EXPORT_NN ${CMAKE_BINARY_DIR}/ExportNN)
    add_custom_command(
      OUTPUT ${GAUSSCODE_EXPORT_NN}
      COMMAND ${GAUSSCODE_FDV2_CXX} -std=c++17 -O2 -Wall -Wextra
              -I${CMAKE_SOURCE_DIR}/cpp/inc
              -I${CMAKE_BINARY_DIR}/generated
              -I${GAUSSCODE_NN2B_DIR}
              -I${GAUSSCODE_NN2B_DIR}/nn2b/inc
              -I${GAUSSCODE_NN2B_DIR}/inc
              "-DGAUSSCODE_FDV2_COMMIT=\"${NN2B_COMMIT}\""
              "-DGAUSSCODE_FDV2_HEADER_HASH=\"${NN2B_HEADER_HASH}\""
              ${CMAKE_SOURCE_DIR}/cpp/tools/ExportNN.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/Hash.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/PhysConst.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/JobFile.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/Version.cpp
              ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a
              -o ${GAUSSCODE_EXPORT_NN}
      DEPENDS ${CMAKE_SOURCE_DIR}/cpp/tools/ExportNN.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/Hash.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/PhysConst.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/JobFile.cpp
              ${CMAKE_SOURCE_DIR}/cpp/src/Version.cpp
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/Hash.h
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/PhysConst.h
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/JobFile.h
              ${CMAKE_SOURCE_DIR}/cpp/inc/gausscode/Version.h
              ${NN2B_HEADERS}
              ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a
      VERBATIM)
    add_custom_target(ExportNNBuild ALL DEPENDS ${GAUSSCODE_EXPORT_NN})
    add_dependencies(ExportNNBuild gausscode_version)

    # Producer-table test: committed tables against a fresh ExportNN run,
    # signed S-D reference, withheld interpolation point. Table tests are
    # part of the extended suite (R297).
    if(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
      gausscode_add_extended_test(TestNNProducer LABELS "shared;fast")
      target_compile_definitions(TestNNProducer PRIVATE
        GAUSSCODE_EXPORT_NN_BIN="${GAUSSCODE_EXPORT_NN}")
      add_dependencies(TestNNProducer ExportNNBuild)
    else()
      message(STATUS
        "TestNNProducer requires GAUSSCODE_BUILD_EXTENDED_PHYSICS=ON: skipped")
    endif()
  else()
    message(STATUS "no MacPorts g++ found: TestPhysConstFdv2/ExportNN skipped")
  endif()
elseif(GAUSSCODE_NN2B_DIR)
  message(STATUS "GAUSSCODE_NN2B_DIR is set but ${GAUSSCODE_NN2B_DIR}/nn2b/obj/libnn2b.a is missing: TestPhysConstFdv2/ExportNN skipped")
endif()

if(GAUSSCODE_BUILD_LEGACY_CLI)
  add_subdirectory(legacy/cpp/cgv2)
endif()

# R297 dependency-rule gate: default core/engines/services/runner/apps and
# default binaries carry no extended table/EFT/SVM headers or symbols.
set(_default_isolation_sources
  cpp/app/Gausscode.cpp cpp/app/GausscodeExpert.cpp)
foreach(_target gausscode_core gausscode_cli gausscode_engine_support
        gausscode_engine_analytic gausscode_engine_cluster gausscode_engine_set0
        gausscode_basis_service gausscode_services gausscode_runner)
  get_target_property(_srcs ${_target} SOURCES)
  foreach(_src IN LISTS _srcs)
    if(_src MATCHES "\\.cpp$")
      list(APPEND _default_isolation_sources "${_src}")
    endif()
  endforeach()
endforeach()
list(REMOVE_DUPLICATES _default_isolation_sources)
set(_default_isolation_manifest
  "${CMAKE_BINARY_DIR}/default_isolation_sources.txt")
file(WRITE "${_default_isolation_manifest}" "")
foreach(_src IN LISTS _default_isolation_sources)
  get_filename_component(_abs "${_src}" ABSOLUTE BASE_DIR "${CMAKE_SOURCE_DIR}")
  file(APPEND "${_default_isolation_manifest}" "${_abs}\n")
endforeach()
add_test(NAME TestDefaultIsolation
  COMMAND ${CMAKE_COMMAND}
    -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
    -DNM=${CMAKE_NM}
    -DCORE_LIB=$<TARGET_FILE:gausscode_core>
    -DBINARIES=$<TARGET_FILE:gausscode>|$<TARGET_FILE:gausscode-expert>
    -DSOURCES_FILE=${_default_isolation_manifest}
    -P ${CMAKE_SOURCE_DIR}/cmake/CheckDefaultIsolation.cmake)
set_tests_properties(TestDefaultIsolation PROPERTIES
  LABELS "shared;fast;isolation")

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
# cannot pass a gate. Program targets are collected at registration; the
# cgv2 tests live in the subdirectory added above.
get_property(GAUSSCODE_GATE_DEPENDS GLOBAL PROPERTY GAUSSCODE_TEST_PROGRAMS)
list(APPEND GAUSSCODE_GATE_DEPENDS gausscode gausscode-expert)
if(GAUSSCODE_BUILD_LEGACY_CLI)
  list(APPEND GAUSSCODE_GATE_DEPENDS
    gausscode-cgv1 gausscode-basis gausscode-svm gausscode-direct
    gausscode-legacy gausscode-cgv2)
endif()
foreach(_extra TestPhysConstFdv2Build ExportNNBuild
        TestCgv2ForceSet TestCgv2Capabilities TestCgv2Adapter
        TestCgv2StateExport TestCgv2GoldenRows TestCgv2Invariants
        TestCgv2Cli)
  if(TARGET ${_extra})
    list(APPEND GAUSSCODE_GATE_DEPENDS ${_extra})
  endif()
endforeach()
list(REMOVE_DUPLICATES GAUSSCODE_GATE_DEPENDS)
if(GAUSSCODE_BUILD_LEGACY_CLI)
  set(GAUSSCODE_GATE_TARGETS
    check-fast check-default check-heavy check-extended check-legacy
    check-set0 check-set1 check-set2
    check-set0-full check-set1-full check-set2-full)
elseif(GAUSSCODE_BUILD_EXTENDED_PHYSICS)
  set(GAUSSCODE_GATE_TARGETS
    check-fast check-default check-heavy check-extended
    check-set0 check-set0-full)
else()
  set(GAUSSCODE_GATE_TARGETS
    check-fast check-default check-heavy
    check-set0 check-set0-full)
endif()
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
