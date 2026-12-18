cmake_minimum_required(VERSION 3.12...4.4)
project( Feature_graph_Tests )

find_package(CGAL REQUIRED COMPONENTS ImageIO)

# Use Eigen
find_package(Eigen3 QUIET)
include(CGAL_Eigen3_support)

if (NOT TARGET CGAL::Eigen3_support)
  message("NOTICE: This project requires the Eigen library, and will not be compiled.")
  return()
endif()

# Use DGtal
find_package(DGtal QUIET)
if(DGtal_FOUND AND NOT TARGET CGAL::DGTAL_support)
  add_library(CGAL::DGTAL_support INTERFACE IMPORTED)
  set_target_properties(CGAL::DGTAL_support PROPERTIES
    INTERFACE_COMPILE_DEFINITIONS "CGAL_DGTAL_ENABLED"
    INTERFACE_INCLUDE_DIRECTORIES "${DGTAL_INCLUDE_DIRS}"
    INTERFACE_LINK_LIBRARIES "${DGTAL_LIBRARIES}")
  set(CGAL_Feature_graph_USE_DGTAL ON CACHE BOOL "CGAL_Feature_graph_USE_DGTAL uses DGtal")
endif()

# find_package(TBB QUIET)
# include(CGAL_TBB_support)

# find_package(ITT QUIET)

if(TARGET CGAL::CGAL_ImageIO)
  if(CGAL_ImageIO_USE_ZLIB)
    if(CGAL_Feature_graph_USE_DGTAL)
      create_single_source_cgal_program( "test_cube_random_rotation.cpp" )
      create_single_source_cgal_program( "benchmark_images_in_file.cpp" )
      target_link_libraries(test_cube_random_rotation PUBLIC CGAL::Eigen3_support CGAL::DGTAL_support)
      target_link_libraries(benchmark_images_in_file PUBLIC CGAL::Eigen3_support CGAL::DGTAL_support)
      target_compile_definitions(test_cube_random_rotation PRIVATE CGAL_DGTAL_ENABLED CGAL_DEBUG CGAL_CHECK_EXPENSIVE)
      target_compile_definitions(benchmark_images_in_file PRIVATE CGAL_DGTAL_ENABLED CGAL_DEBUG CGAL_CHECK_EXPENSIVE)
    else()
      message(STATUS "NOTICE: The test 'test_cube_random_rotation' requires the CGAL_Feature_graph to be configured with DGtal support, and will not be compiled.")
    endif()
  else()
    message(STATUS "NOTICE: The test 'test_cube_random_rotation' requires the ZLIB library, and will not be compiled.")
  endif()
else()
  message(STATUS "NOTICE: Some examples need the CGAL_ImageIO library, and will not be compiled.")
endif()