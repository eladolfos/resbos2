include_directories(${RESBOS_SOURCE_DIR}/include)
add_library(ResbosCalculation "")
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
target_link_libraries(ResbosCalculation ${RESBOS_CALCULATION_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY})
target_sources(ResbosCalculation
    PRIVATE
    Asymptotic.cc
    DeltaSigma.cc
    Calculation.cc
    Resummation.cc
    Total.cc
    )

target_include_directories(ResbosCalculation PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS ResbosCalculation
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
