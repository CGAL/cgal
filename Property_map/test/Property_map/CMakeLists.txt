cmake_minimum_required(VERSION 3.12...4.4)
project(Property_map_Tests)

# CGAL and its components
find_package(CGAL REQUIRED)

create_single_source_cgal_program("test_property_map.cpp")
create_single_source_cgal_program("dynamic_property_map.cpp")
create_single_source_cgal_program("dynamic_properties_test.cpp")
create_single_source_cgal_program("kernel_converter_properties_test.cpp")
create_single_source_cgal_program("test_Property_container.cpp")
create_single_source_cgal_program("test_Index_base.cpp")
create_single_source_cgal_program("test_Property_array_pointer.cpp")

find_package(OpenMesh QUIET)
if(OpenMesh_FOUND)
  message(STATUS "Found OpenMesh")
  include(CGAL_OpenMesh_support)
  target_link_libraries(dynamic_properties_test PRIVATE CGAL::OpenMesh_support)
else()
  message(STATUS "NOTICE: Tests will not use OpenMesh.")
endif()
