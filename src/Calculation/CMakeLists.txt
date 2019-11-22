include_directories(${RESBOS_SOURCE_DIR}/include)
add_library(ResbosCalculation "")
target_include_directories(ResbosCalculation
    PRIVATE
    ${Hoppet_INCLUDE_DIR}
    ${LHAPDF_INCLUDE_DIR}
    )
target_link_libraries(ResbosCalculation ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY})
target_sources(ResbosCalculation
    PRIVATE
    Calculation.cc
    CalculationFactory.cc
    Asymptotic.cc
    Crossing.cc
    DeltaSigma.cc
    Perturbative.cc
    Resummation.cc
    Total.cc
    WmA.cc
    YPiece.cc
    )

target_include_directories(ResbosCalculation PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS ResbosCalculation
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
