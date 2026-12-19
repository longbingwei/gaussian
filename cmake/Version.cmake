# Build-time version/commit stamp for gausscode (invoked by the
# gausscode_version custom target). Rewrites the generated header only when
# its content changes so routine builds do not recompile consumers.
if(GIT AND EXISTS "${GIT}")
  execute_process(
    COMMAND "${GIT}" -C "${SOURCE_DIR}" rev-parse --short=8 HEAD
    OUTPUT_VARIABLE COMMIT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  execute_process(
    COMMAND "${GIT}" -C "${SOURCE_DIR}" status --porcelain --untracked-files=no
    OUTPUT_VARIABLE DIRTY
    ERROR_QUIET)
  if(NOT COMMIT)
    set(COMMIT "unknown")
  elseif(DIRTY)
    string(APPEND COMMIT "-dirty")
  endif()
else()
  set(COMMIT "unknown")
endif()
set(CONTENT "// Generated at build time from the CMake project version and git;
// do not edit. See cmake/Version.cmake.
#ifndef GAUSSCODE_GENERATED_VERSION_H
#define GAUSSCODE_GENERATED_VERSION_H
#define GAUSSCODE_VERSION \"${VERSION}\"
#define GAUSSCODE_COMMIT \"${COMMIT}\"
#endif
")
set(SAME FALSE)
if(EXISTS "${OUTPUT}")
  file(READ "${OUTPUT}" OLD)
  if(OLD STREQUAL CONTENT)
    set(SAME TRUE)
  endif()
endif()
if(NOT SAME)
  get_filename_component(OUTPUT_DIR "${OUTPUT}" DIRECTORY)
  file(MAKE_DIRECTORY "${OUTPUT_DIR}")
  file(WRITE "${OUTPUT}" "${CONTENT}")
endif()
