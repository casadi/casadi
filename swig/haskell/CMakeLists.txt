cmake_minimum_required(VERSION 3.10.2)

# Three-stage build, as swig/rust:
#   SWIG_EXPORT  -- run SWIG only; emit casadiHASKELL_wrap.cxx and the Haskell modules into gen/
#   SWIG_IMPORT  -- compile the pre-generated wrapper against an already-built core
#   neither      -- run SWIG inline, then build
# The Haskell package (casadi.cabal, made from casadi.cabal.in and gen/modules.txt) loads
# libcasadi_haskell_wrap at run time: CASADI_HASKELL_LIB, else the default library search.

set(_iface    ${PROJECT_SOURCE_DIR}/swig/casadi.i)
set(_wrap_dir ${CMAKE_CURRENT_SOURCE_DIR}/gen)

if(SWIG_IMPORT)
  message(STATUS "SWIG_IMPORT: compiling pre-generated Haskell wrapper; SWIG not invoked")
  set(_out_dir ${_wrap_dir})
else()
  execute_process(COMMAND ${SWIG_EXECUTABLE} -help OUTPUT_VARIABLE _swig_help ERROR_VARIABLE _swig_help_err)
  string(FIND "${_swig_help}${_swig_help_err}" "-haskell" _has_haskell)
  if(_has_haskell EQUAL -1)
    message(FATAL_ERROR "SWIG at ${SWIG_EXECUTABLE} lacks -haskell. Use the casadi-patched SWIG (ghcr.io/casadi/ci-swig).")
  endif()
  if(SWIG_EXPORT)
    set(_out_dir ${_wrap_dir})
  else()
    set(_out_dir ${CMAKE_CURRENT_BINARY_DIR}/gen)
  endif()
  file(MAKE_DIRECTORY ${_out_dir})
endif()

set(_swig_cpp ${_out_dir}/casadiHASKELL_wrap.cxx)
set(_swig_mods ${_out_dir}/modules.txt)

if(NOT SWIG_IMPORT)
  configure_file(../swig_config.h.cmake "${CMAKE_CURRENT_BINARY_DIR}/swig_config.h" ESCAPE_QUOTES)
  add_custom_command(
    OUTPUT  ${_swig_cpp} ${_swig_mods}
    COMMAND ${SWIG_EXECUTABLE} -haskell -c++ ${CMAKE_SWIG_FLAGS} -w524,503 ${MAYBE_WERROR}
            -I${CMAKE_CURRENT_BINARY_DIR}
            -I${PROJECT_SOURCE_DIR}
            -I${PROJECT_SOURCE_DIR}/swig
            -outdir ${_out_dir}/
            -o ${_swig_cpp} ${_iface}
    DEPENDS ${_iface} ${CASADI_SWIG_TARGET_FILES}
    COMMENT "swig -haskell -> casadiHASKELL_wrap.cxx + Casadi.hs, Casadi/*.hs"
    VERBATIM
  )
  if(SWIG_EXPORT)
    add_custom_target(haskell_source DEPENDS ${_swig_cpp} ${_swig_mods})
    return()
  endif()
endif()

add_library(casadi_haskell SHARED ${_swig_cpp})
set_target_properties(casadi_haskell PROPERTIES
  PREFIX "lib" OUTPUT_NAME "casadi_haskell_wrap"
  LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  CXX_STANDARD 17)
target_include_directories(casadi_haskell PRIVATE ${PROJECT_SOURCE_DIR} ${PROJECT_BINARY_DIR})
target_compile_definitions(casadi_haskell PRIVATE WITH_DEPRECATED_FEATURES)
target_link_libraries(casadi_haskell casadi)

# The package: generated modules, the .cabal file with their names, tests and examples
install(TARGETS casadi_haskell DESTINATION ${LIB_PREFIX})
install(DIRECTORY ${_out_dir}/ DESTINATION ${LIB_PREFIX}/haskell/src FILES_MATCHING PATTERN "*.hs")
# Cabal versions are numbers only: 3.8.2+ is 3.8.2
string(REGEX MATCH "^[0-9]+(\\.[0-9]+)*" _hs_version "${CASADI_VERSION}")
install(CODE "
  file(STRINGS \"${_swig_mods}\" _mods)
  string(REPLACE \";\" \"\\n      \" CASADI_HASKELL_MODULES \"\${_mods}\")
  set(CASADI_VERSION \"${_hs_version}\")
  set(_dest \"${LIB_PREFIX}/haskell\")
  if(NOT IS_ABSOLUTE \"\${_dest}\")
    set(_dest \"\${CMAKE_INSTALL_PREFIX}/\${_dest}\")
  endif()
  configure_file(\"${CMAKE_CURRENT_SOURCE_DIR}/casadi.cabal.in\" \"\$ENV{DESTDIR}\${_dest}/casadi.cabal\" @ONLY)
")
install(DIRECTORY ${PROJECT_SOURCE_DIR}/test/haskell/ DESTINATION ${LIB_PREFIX}/haskell/test FILES_MATCHING PATTERN "*.hs")
install(DIRECTORY ${PROJECT_SOURCE_DIR}/docs/examples/haskell/ DESTINATION ${LIB_PREFIX}/haskell/examples FILES_MATCHING PATTERN "*.hs")
