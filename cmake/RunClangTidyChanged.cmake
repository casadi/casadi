if(NOT DEFINED CLANG_TIDY_EXECUTABLE)
  message(FATAL_ERROR "CLANG_TIDY_EXECUTABLE is required")
endif()
if(NOT DEFINED GIT_EXECUTABLE)
  message(FATAL_ERROR "GIT_EXECUTABLE is required")
endif()
if(NOT DEFINED SOURCE_DIR)
  message(FATAL_ERROR "SOURCE_DIR is required")
endif()
if(NOT DEFINED BINARY_DIR)
  message(FATAL_ERROR "BINARY_DIR is required")
endif()
if(NOT BASE)
  set(BASE HEAD)
endif()

execute_process(
  COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" merge-base "${BASE}" HEAD
  RESULT_VARIABLE GIT_BASE_RESULT
  OUTPUT_VARIABLE GIT_BASE_OUTPUT
  OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT GIT_BASE_RESULT EQUAL 0)
  message(FATAL_ERROR "Failed to find merge base with ${BASE}")
endif()

execute_process(
  COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" diff --name-only --diff-filter=ACMR "${GIT_BASE_OUTPUT}" --
          *.c *.cc *.cpp *.cxx
  RESULT_VARIABLE GIT_DIFF_RESULT
  OUTPUT_VARIABLE GIT_DIFF_OUTPUT
  OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT GIT_DIFF_RESULT EQUAL 0)
  message(FATAL_ERROR "Failed to inspect changed tracked files")
endif()

execute_process(
  COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" ls-files --others --exclude-standard --
          *.c *.cc *.cpp *.cxx
  RESULT_VARIABLE GIT_UNTRACKED_RESULT
  OUTPUT_VARIABLE GIT_UNTRACKED_OUTPUT
  OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT GIT_UNTRACKED_RESULT EQUAL 0)
  message(FATAL_ERROR "Failed to inspect changed untracked files")
endif()

set(ALL_CHANGED_FILES ${GIT_DIFF_OUTPUT} ${GIT_UNTRACKED_OUTPUT})
string(REPLACE "\n" ";" ALL_CHANGED_FILES "${ALL_CHANGED_FILES}")

set(CHANGED_SOURCES)
foreach(item ${ALL_CHANGED_FILES})
  if(item AND item MATCHES "^casadi/.*\\.(c|cc|cpp|cxx)$" AND
     NOT item MATCHES ".*meta\\.cpp$")
    list(APPEND CHANGED_SOURCES "${SOURCE_DIR}/${item}")
  endif()
endforeach()

if(CHANGED_SOURCES)
  list(REMOVE_DUPLICATES CHANGED_SOURCES)
  list(SORT CHANGED_SOURCES)
  message(STATUS "Running clang-tidy on changed sources")
  foreach(item ${CHANGED_SOURCES})
    message(STATUS "  ${item}")
  endforeach()
  execute_process(
    COMMAND "${CLANG_TIDY_EXECUTABLE}"
            -p "${BINARY_DIR}/compile_commands.json"
            -warnings-as-errors=*
            "-header-filter=${SOURCE_DIR}/casadi/.*"
            ${CHANGED_SOURCES}
    RESULT_VARIABLE CLANG_TIDY_RESULT)
  if(NOT CLANG_TIDY_RESULT EQUAL 0)
    message(FATAL_ERROR "clang-tidy failed for changed sources")
  endif()
else()
  message(STATUS "No changed C/C++ sources under casadi/")
endif()
