include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${GZIP_INCLUDE_DIRS})
add_library(gzstream "")
target_link_libraries(gzstream ${ZLIB_LIBRARIES})
target_sources(gzstream
    PRIVATE
    gzstream.C
    )

target_include_directories(gzstream PUBLIC ${RESBOS_SOURCE_DIR}/include ${GZIP_INCLUDE_DIRS})

set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} gzstream)

install(TARGETS gzstream
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
