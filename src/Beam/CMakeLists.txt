include_directories(${RESBOS_SOURCE_DIR}/include)
add_library(ResbosBeam "")

include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
if(USE-FFTW)
    include_directories(${FFTW_INCLUDE_DIR})
endif(USE-FFTW)

target_link_libraries(ResbosBeam ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran gzstream)
target_sources(ResbosBeam
    PRIVATE
    Beam.cc
    Convolution.cc
    CT14Pdf.f
    HoppetInterface.cc
    Pdf.cc
    )
#add_compile_definitions(DEBUG)

target_include_directories(ResbosBeam PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS ResbosBeam
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
