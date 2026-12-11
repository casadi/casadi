cmake_minimum_required(VERSION 3.10.2)

if (NOT SWIG_IMPORT)
  # casadi requires SWIG >= 3.0 (relies on Swig::DirectorException deriving
  # from std::exception; see the exception handling in swig/casadi.i).
  find_package(SWIG 3.0 REQUIRED)
endif()

if (WITH_EXTENDING_CASADI)
   add_subdirectory(extending_casadi)
endif()

# NOTE: you are not allowed to generate header files with configure_file in this module.
# See https://github.com/casadi/casadi/issues/646

# cmake_policy propagation rules
if(POLICY CMP0011)
cmake_policy(SET CMP0011 NEW)
endif()

set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../cmake)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/..)

if(WITH_WERROR)
  # This will make the swig command return an error so that "make" will fail,
  # but swig will emit the output files anyways so subsequent calls to "make"
  # will succeed. At least buildbot will report failures.
  set(USE_SWIG_FLAGS ${USE_SWIG_FLAGS} "-Werror")
  set(MAYBE_WERROR "-Werror")
else()
  set(MAYBE_WERROR "")
endif()

# Include the use SWIG file
#include(UseSWIG)
include(${CMAKE_MODULE_PATH}/UseSWIGMOD.cmake)

# Isolate CasADi wrappers from unrelated SWIG modules (issues #1477 and #4403).
# SWIG_TYPE_TABLE is consumed when compiling the generated C/C++ wrapper,
# not when running SWIG. Apply it to all wrappers, including extending_casadi.
add_definitions(-DSWIG_TYPE_TABLE=casadi)

# Set SWIG flags
set(CMAKE_SWIG_FLAGS $ENV{EXTRA_SWIG_FLAGS})
set(CMAKE_SWIG_FLAGS ${CMAKE_SWIG_FLAGS} "-fvirtual")
#set(CMAKE_SWIG_FLAGS ${CMAKE_SWIG_FLAGS} "-fcompact")
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../doc/doc.i)
  set(CMAKE_SWIG_FLAGS ${CMAKE_SWIG_FLAGS} "-DWITH_DOXDOC")
endif()

if(WITH_DEPRECATED_FEATURES)
  set(CMAKE_SWIG_FLAGS ${CMAKE_SWIG_FLAGS} "-DWITH_DEPRECATED_FEATURES")
endif()

# Per-target parts of casadi.i
file(GLOB CASADI_SWIG_TARGET_FILES ${CMAKE_CURRENT_SOURCE_DIR}/*/casadi_*_*.i)

if(WITH_PYTHON)
   add_subdirectory(python)
endif()

if(WITH_MATLAB OR WITH_OCTAVE)
   add_subdirectory(matlab)
endif()

if(WITH_JSON)
   add_subdirectory(json)
endif()

if(WITH_JULIA)
   add_subdirectory(julia)
endif()

if(WITH_RUST)
   add_subdirectory(rust)
endif()

if(WITH_HASKELL)
   add_subdirectory(haskell)
endif()

if(WITH_WASM_JS)
   add_subdirectory(wasm-js)
endif()

if(WITH_DOTNET)
   add_subdirectory(dotnet)
endif()

if(WITH_JAVA)
   add_subdirectory(java)
endif()

install(FILES casadi.i DESTINATION ${INCLUDE_PREFIX}/casadi)
foreach(f ${CASADI_SWIG_TARGET_FILES})
  get_filename_component(d ${f} DIRECTORY)
  get_filename_component(d ${d} NAME)
  install(FILES ${f} DESTINATION ${INCLUDE_PREFIX}/casadi/${d})
endforeach()
install(FILES doc.i DESTINATION ${INCLUDE_PREFIX}/casadi)
install(FILES doc_merged.i DESTINATION ${INCLUDE_PREFIX}/casadi)
install(FILES python/casadi_numpy.hpp DESTINATION ${INCLUDE_PREFIX}/casadi)
install(FILES ../test/internal/valgrind-casadi.supp DESTINATION ${INCLUDE_PREFIX}/casadi)
install(FILES ../test/internal/valgrind-python.supp DESTINATION ${INCLUDE_PREFIX}/casadi)
