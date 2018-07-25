add_subdirectory(Utilities)
set(RESBOS_BEAM_LIBRARIES ResbosUtilities)

add_subdirectory(Beam)
#add_subdirectory(Calculation)
#add_subdirectory(Process)

#include_directories(${Resbos_SOURCE_DIR}/include)
#add_library(resboslib "")
#include_directories(${LHAPDF_INCLUDE_DIR})
#include_directories(${Hoppet_INCLUDE_DIR})
#include_directories(${ROOT_INCLUDE_DIR})
#include_directories(${YODA_INCLUDE_DIR})
#target_link_libraries(resboslib ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran)
#target_sources(resboslib
#    PRIVATE
#    main.cc
#    )
#
#
#target_include_directories(resboslib PUBLIC ${Resbos_SOURCE_DIR}/include)
#add_executable(resbos main.cc)
#include_directories(${LHAPDF_INCLUDE_DIR})
#include_directories(${Hoppet_INCLUDE_DIR})
#target_link_libraries(resbos ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities Threads::Threads)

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
