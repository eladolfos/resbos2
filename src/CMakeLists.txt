if(USE-GZIP)
    add_subdirectory(gzstream)
endif(USE-GZIP)

add_subdirectory(Utilities)
#add_subdirectory(fftwpp)
add_subdirectory(Beam)
add_subdirectory(Calculation)
add_subdirectory(Process)
add_subdirectory(User)

include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${LHAPDF_INCLUDE_DIR})
#include_directories(${FFTW_INCLUDE_DIR})
add_library(Resbos "")
target_link_libraries(Resbos ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY})
target_sources(Resbos
    PRIVATE
    ResBos.cc
    )

target_include_directories(Resbos PUBLIC ${Resbos_SOURCE_DIR}/include)

install(TARGETS Resbos
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

add_library(MCFMInterface "")
if(USE-GZIP)
target_link_libraries(MCFMInterface ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ${LHAPDF_LIBRARY} Threads::Threads gzstream dl)
else(USE-GZIP)
target_link_libraries(MCFMInterface ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ${LHAPDF_LIBRARY} Threads::Threads dl)
endif(USE-GZIP)
target_sources(MCFMInterface
    PRIVATE
    MCFMInterface.cc
    )

target_include_directories(MCFMInterface PUBLIC ${Resbos_SOURCE_DIR}/include)

install(TARGETS MCFMInterface
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

add_executable(resbos main.cc ResBos.cc)
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
#add_compile_definitions(DEBUG)
if(USE-GZIP)
    target_link_libraries(resbos ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ResbosUser gzstream Threads::Threads dl ${Backtrace_LIBRARIES} ${GPERFTOOLS_LIBRARIES})
else(USE-GZIP)
    target_link_libraries(resbos ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ResbosUser Threads::Threads dl ${Backtrace_LIBRARIES} ${GPERFTOOLS_LIBRARIES})
endif(USE-GZIP)


install(TARGETS resbos
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

if(FITTING)
    add_subdirectory(NonPertFit)
endif(FITTING)

#include_directories(${Resbos_SOURCE_DIR}/include)
#add_library(resbosfitlib "")
#set_target_properties(resbosfitlib PROPERTIES DEFINE_SYMBOL FITTING)
#include_directories(${LHAPDF_INCLUDE_DIR})
#include_directories(${Hoppet_INCLUDE_DIR})
#include_directories(${ROOT_INCLUDE_DIR})
#include_directories(${YODA_INCLUDE_DIR})
#target_link_libraries(resbosfitlib ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran)
#target_sources(resbosfitlib
#    PRIVATE
#    )
#target_include_directories(resbosfitlib PUBLIC ${Resbos_SOURCE_DIR}/include)
