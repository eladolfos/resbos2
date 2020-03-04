# Let CMake monitor git status to ease bug reporting
include(GetGitRevisionDescription)
if(GIT_REFSPEC STREQUAL "GITDIR-NOTFOUND")
    add_definitions(-DNO_GIT)
else(GIT_REFSPEC STREQUAL "GITDIR-NOTFOUND")
    get_git_head_revision(GIT_REFSPEC GIT_SHA1)
    git_local_changes_file(GIT_CHANGED_FILES)
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/GitSHA1.cc.in" "${CMAKE_CURRENT_SOURCE_DIR}/GitSHA1.cc" @ONLY)
endif(GIT_REFSPEC STREQUAL "GITDIR-NOTFOUND")

if(USE-GZIP)
    add_subdirectory(gzstream)
endif(USE-GZIP)

add_subdirectory(Utilities)
add_subdirectory(Beam)
add_subdirectory(Calculation)
add_subdirectory(Process)
add_subdirectory(User)
if(USE-FFTW)
    add_subdirectory(fftwpp)
    include_directories(${FFTW_INCLUDE_DIR})
endif(USE-FFTW)

include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${LHAPDF_INCLUDE_DIR})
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
target_link_libraries(MCFMInterface ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ${RESBOS_LIBRARIES} dl)
target_sources(MCFMInterface
    PRIVATE
    MCFMInterface.cc
    )

target_include_directories(MCFMInterface PUBLIC ${Resbos_SOURCE_DIR}/include)

install(TARGETS MCFMInterface
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

    add_executable(resbos main.cc ResBos.cc) #GitSHA1.cc)
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
#add_compile_definitions(DEBUG)
target_link_libraries(resbos ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ResbosUser ${RESBOS_LIBRARIES} dl)

install(TARGETS resbos
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

if(FITTING)
    add_subdirectory(NonPertFit)
endif(FITTING)

if(PYEXT)
    add_subdirectory(PythonExt)
endif(PYEXT)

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
