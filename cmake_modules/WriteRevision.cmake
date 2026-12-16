# Write the git revision of the source tree to a header.
#
# This is run at every build, not at configuration, because the revision changes
# without running cmake again. The file is touched only when the content changes.
#
#   cmake -DSOURCE_DIR=<source tree> -DOUTPUT=<header> -P WriteRevision.cmake

set(REVISION "unknown")
find_package(Git QUIET)
if(GIT_FOUND)
    # "--exclude *" ignores tags and gives the bare commit hash
    execute_process(
        COMMAND ${GIT_EXECUTABLE} describe --always --dirty --abbrev=12 --exclude "*"
        WORKING_DIRECTORY ${SOURCE_DIR}
        RESULT_VARIABLE STATUS
        OUTPUT_VARIABLE DESCRIPTION
        ERROR_QUIET
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(STATUS EQUAL 0)
        set(REVISION "${DESCRIPTION}")
    endif()
endif()

set(CONTENT "#define OPENCM_GIT_REVISION \"${REVISION}\"\n")
set(CURRENT "")
if(EXISTS ${OUTPUT})
    file(READ ${OUTPUT} CURRENT)
endif()
if(NOT CONTENT STREQUAL CURRENT)
    file(WRITE ${OUTPUT} "${CONTENT}")
endif()
