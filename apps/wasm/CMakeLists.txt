# The engine for the web client: an ES module (arise_engine.js + arise_engine.wasm) whose
# functions take plain JavaScript values and return JSON text (see bindings.cpp).
add_executable(arise_engine bindings.cpp)
target_link_libraries(arise_engine PRIVATE arise::pipeline)
arise_set_warnings(arise_engine)
target_link_options(arise_engine PRIVATE
    -lembind
    -sMODULARIZE=1
    -sEXPORT_ES6=1
    -sEXPORT_NAME=createAriseEngine
    -sENVIRONMENT=web,node
    -sALLOW_MEMORY_GROWTH=1)
set_target_properties(arise_engine PROPERTIES SUFFIX ".js")

# The shipped 13C shift table for the site (ARISE_SITE_TABLE, the web preset): every
# nmrshiftdb2 record, its gaps filled from the committed NMRexp labels, written by
# tools/self_train_shifts.cpp compiled to WebAssembly and run under Node. Golden rule 4 makes
# it the same bytes as the native build's (public/tests/engine_table.test.js checks).
if(ARISE_SITE_TABLE)
    set(ARISE_CARBON_EXTRACT "${PROJECT_SOURCE_DIR}/tests/data/reference/nmrshiftdb2_13c_all.tsv")
    set(ARISE_SITE_TABLE_FILE "${PROJECT_BINARY_DIR}/data/carbon_shifts.arst")
    add_custom_command(
        OUTPUT "${ARISE_SITE_TABLE_FILE}"
        COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} "$<TARGET_FILE:arise_self_train_shifts>"
                --write-table "${ARISE_CARBON_EXTRACT}" "${ARISE_NMREXP_LABELS_PATH}" all
                "${ARISE_SITE_TABLE_FILE}"
        DEPENDS arise_self_train_shifts "${ARISE_CARBON_EXTRACT}" "${ARISE_NMREXP_LABELS_PATH}"
        COMMENT "Writing the site's 13C shift table (a minute or two)"
        VERBATIM)
    # The shipped 1H table (P4, docs/methods/p4_hsqc.md part A): every nmrshiftdb2 1H record,
    # up to radius 4, for the HSQC score.
    set(ARISE_PROTON_EXTRACT "${PROJECT_SOURCE_DIR}/tests/data/reference/nmrshiftdb2_1h_all.tsv")
    set(ARISE_SITE_PROTON_TABLE_FILE "${PROJECT_BINARY_DIR}/data/proton_shifts.arst")
    add_custom_command(
        OUTPUT "${ARISE_SITE_PROTON_TABLE_FILE}"
        COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} "$<TARGET_FILE:arise_self_train_shifts>"
                --write-extract-table "${ARISE_PROTON_EXTRACT}" "${ARISE_SITE_PROTON_TABLE_FILE}"
        DEPENDS arise_self_train_shifts "${ARISE_PROTON_EXTRACT}"
        COMMENT "Writing the site's 1H shift table"
        VERBATIM)
    add_custom_target(arise_site_table
        DEPENDS "${ARISE_SITE_TABLE_FILE}" "${ARISE_SITE_PROTON_TABLE_FILE}")
endif()

# The web client as one folder to serve: the page (public/, without its tests) and the
# engine next to it, at build/<preset>/site. Serve that folder over HTTP (ES modules do not
# load from file://), e.g. python3 -m http.server --directory build/web/site 8000.
set(ARISE_SITE_DIR "${PROJECT_BINARY_DIR}/site")
add_custom_target(arise_site ALL
    COMMAND "${CMAKE_COMMAND}" -E rm -rf "${ARISE_SITE_DIR}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${ARISE_SITE_DIR}/engine"
    COMMAND "${CMAKE_COMMAND}" -E copy "${PROJECT_SOURCE_DIR}/public/index.html" "${ARISE_SITE_DIR}/"
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${PROJECT_SOURCE_DIR}/public/css" "${ARISE_SITE_DIR}/css"
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${PROJECT_SOURCE_DIR}/public/js" "${ARISE_SITE_DIR}/js"
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${PROJECT_SOURCE_DIR}/public/vendor" "${ARISE_SITE_DIR}/vendor"
    COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:arise_engine>"
            "$<TARGET_FILE_DIR:arise_engine>/arise_engine.wasm" "${ARISE_SITE_DIR}/engine/"
    DEPENDS arise_engine
    COMMENT "Assembling the web client in ${ARISE_SITE_DIR}"
    VERBATIM)
if(ARISE_SITE_TABLE)
    # The table, with its sources' licence and notice beside it.
    add_custom_command(TARGET arise_site POST_BUILD
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${ARISE_SITE_DIR}/data"
        COMMAND "${CMAKE_COMMAND}" -E copy "${ARISE_SITE_TABLE_FILE}"
                "${ARISE_SITE_PROTON_TABLE_FILE}"
                "${PROJECT_SOURCE_DIR}/tests/data/reference/NMRSHIFTDB2_LICENSE.txt"
                "${PROJECT_SOURCE_DIR}/data/NMREXP_NOTICE.md" "${ARISE_SITE_DIR}/data/"
        VERBATIM)
    add_dependencies(arise_site arise_site_table)
endif()
