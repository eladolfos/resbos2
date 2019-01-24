include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${ROOT_INCLUDE_DIR})
include_directories(${YODA_INCLUDE_DIR})
#include_directories(${FFTW_INCLUDE_DIR})
add_library(ResbosUser "")
target_link_libraries(ResbosUser LINK_PUBLIC 
    ${RESBOS_USER_LIBRARIES}
    #    ${FFTW_LIBRARY}
    )
target_sources(ResbosUser
    PRIVATE
    UserCuts.cc
    UserHistograms.cc
    )

target_include_directories(ResbosUser PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS ResbosUser
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
