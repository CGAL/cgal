# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

cmake_minimum_required(VERSION 3.12...4.4)
project(Spatial_sorting_Tests)

find_package(CGAL REQUIRED)

create_single_source_cgal_program("test_hilbert.cpp")
create_single_source_cgal_program("test_multiscale.cpp")
create_single_source_cgal_program("test_hilbert_empty_ranges.cpp")
create_single_source_cgal_program("test_hilbert_sphere_boundaries.cpp")
create_single_source_cgal_program("test_hilbert_middle_traits.cpp")
create_single_source_cgal_program("test_block_partition.cpp")
create_single_source_cgal_program("test_hilbert_guarded_middle.cpp")

find_package(TBB QUIET)
include(CGAL_TBB_support)
if(TARGET CGAL::TBB_support)
  message(STATUS "Found TBB")
  target_link_libraries(test_hilbert PRIVATE CGAL::TBB_support)
endif()
