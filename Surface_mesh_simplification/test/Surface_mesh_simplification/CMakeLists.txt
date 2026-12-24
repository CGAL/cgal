# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

cmake_minimum_required(VERSION 3.12...4.4)
project(Surface_mesh_simplification_Tests)

find_package(CGAL REQUIRED)

create_single_source_cgal_program("issue_8213.cpp")
create_single_source_cgal_program("edge_collapse_topology.cpp")
create_single_source_cgal_program("test_edge_collapse_bounded_distance.cpp")
create_single_source_cgal_program("test_edge_collapse_Envelope.cpp")
create_single_source_cgal_program("test_edge_collapse_Polyhedron_3.cpp")
create_single_source_cgal_program("test_edge_profile_link.cpp")
create_single_source_cgal_program("test_edge_deprecated_stop_predicates.cpp")
create_single_source_cgal_program("test_edge_collapse_stability.cpp")
create_single_source_cgal_program("test_lindstrom_turk_params.cpp")

find_package(Eigen3 QUIET)
include(CGAL_Eigen3_support)

if(TARGET CGAL::Eigen3_support)
  add_executable(edge_collapse_garland_heckbert_variations_sm "edge_collapse_garland_heckbert_variations.cpp")
  target_link_libraries(edge_collapse_garland_heckbert_variations_sm PRIVATE CGAL::CGAL CGAL::Eigen3_support)

  add_executable(edge_collapse_garland_heckbert_variations_poly "edge_collapse_garland_heckbert_variations.cpp")
  target_compile_definitions(edge_collapse_garland_heckbert_variations_poly PRIVATE -DUSE_POLYHEDRON)
  target_link_libraries(edge_collapse_garland_heckbert_variations_poly PRIVATE CGAL::CGAL CGAL::Eigen3_support)

  cgal_add_test(edge_collapse_garland_heckbert_variations_poly)
  cgal_add_test(edge_collapse_garland_heckbert_variations_sm)
else()
  message(STATUS "NOTICE: Garland-Heckbert polices require the Eigen library, which has not been found; related examples will not be compiled.")
endif()
