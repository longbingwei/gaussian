# R297/R298 dependency-rule gate: default core/engines/services/runner/apps
# must not include extended/table/EFT/SVM or legacy headers or carry their
# symbols. Stable extended headers live only under cpp/inc-extended; legacy
# headers live only under legacy/cpp/inc.
if(NOT DEFINED SOURCE_DIR OR NOT DEFINED NM OR NOT DEFINED CORE_LIB OR
   NOT DEFINED BINARIES OR NOT DEFINED SOURCES_FILE)
  message(FATAL_ERROR "CheckDefaultIsolation: missing arguments")
endif()

set(_extended_headers
  Momentum.h TablePotential.h EftOperators.h ExplicitMomentum.h
  ExplicitTensor.h DWave.h Svm.h ResponseSvm.h)
foreach(_h IN LISTS _extended_headers)
  if(EXISTS "${SOURCE_DIR}/cpp/inc/gausscode/${_h}")
    message(FATAL_ERROR
      "default include root still contains moved header cpp/inc/gausscode/${_h}")
  endif()
  if(EXISTS "${SOURCE_DIR}/legacy/cpp/inc/gausscode/${_h}")
    message(FATAL_ERROR
      "legacy include root contains extended header legacy/cpp/inc/gausscode/${_h}")
  endif()
  if(NOT EXISTS "${SOURCE_DIR}/cpp/inc-extended/gausscode/${_h}")
    message(FATAL_ERROR
      "extended include root is missing cpp/inc-extended/gausscode/${_h}")
  endif()
endforeach()

set(_legacy_headers
  SvmSpec.h ResponseSvmSpec.h GausscodeInternal.h OperatorInventory.h
  PerturbativeSector.h ForceSetMaterialize.h PpiProduction.h SvmCli.h
  GausscodeMain.h)
foreach(_h IN LISTS _legacy_headers)
  if(EXISTS "${SOURCE_DIR}/cpp/inc/gausscode/${_h}")
    message(FATAL_ERROR
      "default include root still contains legacy header cpp/inc/gausscode/${_h}")
  endif()
  if(EXISTS "${SOURCE_DIR}/cpp/inc-extended/gausscode/${_h}")
    message(FATAL_ERROR
      "extended include root still contains legacy header cpp/inc-extended/gausscode/${_h}")
  endif()
  if(NOT EXISTS "${SOURCE_DIR}/legacy/cpp/inc/gausscode/${_h}")
    message(FATAL_ERROR
      "legacy include root is missing legacy/cpp/inc/gausscode/${_h}")
  endif()
endforeach()

file(STRINGS "${SOURCES_FILE}" _sources)
foreach(_src IN LISTS _sources)
  if(NOT EXISTS "${_src}")
    message(FATAL_ERROR "missing default source in manifest: ${_src}")
  endif()
  file(READ "${_src}" _text)
  if(_text MATCHES
     "#include[ \t]+\"gausscode/(extended/|Momentum\\.h|TablePotential\\.h|EftOperators\\.h|ExplicitMomentum\\.h|ExplicitTensor\\.h|DWave\\.h|Svm\\.h|ResponseSvm\\.h|SvmSpec\\.h|ResponseSvmSpec\\.h|GausscodeInternal\\.h|OperatorInventory\\.h|PerturbativeSector\\.h|ForceSetMaterialize\\.h|PpiProduction\\.h|SvmCli\\.h|GausscodeMain\\.h)")
    message(FATAL_ERROR
      "default source includes forbidden extended/legacy header: ${_src}")
  endif()
endforeach()

# Public core headers must not pull extended/table/EFT/SVM/legacy headers.
file(GLOB _public_headers "${SOURCE_DIR}/cpp/inc/gausscode/*.h")
foreach(_hdr IN LISTS _public_headers)
  file(READ "${_hdr}" _text)
  if(_text MATCHES
     "#include[ \t]+\"gausscode/(extended/|Momentum\\.h|TablePotential\\.h|EftOperators\\.h|ExplicitMomentum\\.h|ExplicitTensor\\.h|DWave\\.h|Svm\\.h|ResponseSvm\\.h|SvmSpec\\.h|ResponseSvmSpec\\.h|GausscodeInternal\\.h|OperatorInventory\\.h|PerturbativeSector\\.h|ForceSetMaterialize\\.h|PpiProduction\\.h|SvmCli\\.h|GausscodeMain\\.h)")
    message(FATAL_ERROR
      "default public header includes forbidden extended/legacy header: ${_hdr}")
  endif()
endforeach()

set(_forbidden
  "Svm|ResponseSvm|ReferenceSvm|selectResponseSvm|TableForce|TableSolver|readNNTable|writeNNTable|tableContentDigest|TablePotential|momentumPairOperator|momentumExplicit|momentumSpinLocalPotential|ExplicitTensor|ExplicitMomentum|EftOperators|eftContactTable|eftOpeTable|DWave|solvePairOrbital|pairOrbitalOperators|buildClusterPairWavePotential|buildClusterLinearPairWavePotential|buildClusterScalarQuadratic|buildClusterQuadraticQuadratic|clusterNNTableTerms|tableAlphaGrounds|su4TablePotential|spinLocalTablePotential|clusterTablePotential|explicitSectorTablePotential")

function(check_no_forbidden file)
  if(NOT EXISTS "${file}")
    message(FATAL_ERROR "CheckDefaultIsolation: missing ${file}")
  endif()
  execute_process(COMMAND "${NM}" "${file}"
                  OUTPUT_VARIABLE _out ERROR_QUIET RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "CheckDefaultIsolation: nm failed on ${file}")
  endif()
  string(REGEX MATCHALL "${_forbidden}" _hits "${_out}")
  if(_hits)
    list(REMOVE_DUPLICATES _hits)
    list(LENGTH _hits _n)
    list(GET _hits 0 _first)
    message(FATAL_ERROR
      "default artifact ${file} contains ${_n} forbidden table/EFT/SVM symbol(s), e.g. ${_first}")
  endif()
endfunction()

check_no_forbidden("${CORE_LIB}")
string(REPLACE "|" ";" _bins "${BINARIES}")
foreach(_bin IN LISTS _bins)
  check_no_forbidden("${_bin}")
endforeach()
