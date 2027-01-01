# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

cmake_minimum_required(VERSION 3.12...4.4)
project(Boolean_set_operations_2_Examples)

find_package(CGAL REQUIRED OPTIONAL_COMPONENTS Qt6)

# create a target per cppfile
file(
  GLOB cppfiles
  RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
foreach(cppfile ${cppfiles})
  create_single_source_cgal_program("${cppfile}")
endforeach()

if(CGAL_Qt6_FOUND)
  target_link_libraries(draw_polygon_set PRIVATE CGAL::CGAL_Basic_viewer)
  target_link_libraries(relatively_simple PRIVATE CGAL::CGAL_Basic_viewer)
else()
  message(STATUS "NOTICE: The examples 'draw_polygon_set' and 'relatively_simple' require Qt and drawing will be disabled.")
endif()
