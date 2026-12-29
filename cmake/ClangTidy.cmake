function(add_clang_tidy_target TARGET_NAME SOURCES_LIST0)

  list(REMOVE_DUPLICATES SOURCES_LIST0)
  list(SORT SOURCES_LIST0)

  # filtering out unwanted files
  set(SOURCES_LIST)
  foreach(item ${SOURCES_LIST0})
    string(REGEX MATCH ".*\\.(h|hpp)" dummy ${item})
    if(NOT dummy)
      string(REGEX MATCH ".*meta\\.cpp" dummy ${item})
    endif()
    if(NOT dummy)
      list(APPEND SOURCES_LIST ${item})
    endif()
  endforeach()

  list(LENGTH SOURCES_LIST LISTCOUNT) 

  if(LISTCOUNT)
    add_custom_target(clang_tidy_${TARGET_NAME}
      COMMAND clang-tidy
              -p "${PROJECT_BINARY_DIR}/compile_commands.json"
              -warnings-as-errors=*
              "-header-filter=${PROJECT_SOURCE_DIR}/casadi/.*"
              ${SOURCES_LIST}
      DEPENDS ${SOURCES_LIST0}
      COMMENT "Clang_tidy ${TARGET_NAME}"
      WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
      VERBATIM)
  else()
    add_custom_target(clang_tidy_${TARGET_NAME}
    COMMAND echo "Nothing to do"
    COMMENT "Clang_tidy ${TARGET_NAME}"
    VERBATIM)
  endif()

  if(LISTCOUNT)
  add_custom_target(clang_tidy_fix_${TARGET_NAME}
    COMMAND clang-tidy
            -fix
            -checks=llvm-*,-llvm-header-guard
            -p "${PROJECT_BINARY_DIR}/compile_commands.json"
            "-header-filter=${PROJECT_SOURCE_DIR}/casadi/.*"
            ${SOURCES_LIST}
    DEPENDS ${SOURCES_LIST0}
    COMMENT "Clang_tidy ${TARGET_NAME}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    VERBATIM)
  else()
    add_custom_target(clang_tidy_fix_${TARGET_NAME}
    COMMAND echo "Nothing to do"
    COMMENT "Clang_tidy ${TARGET_NAME}"
    VERBATIM)
  endif()
endfunction()# portability-*,
