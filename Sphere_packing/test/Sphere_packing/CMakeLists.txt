cmake_minimum_required(VERSION 3.12...3.31)
project(Sphere_packing_Tests)

find_package(CGAL REQUIRED)
find_package(ProtoSphere QUIET)
include(CGAL_ProtoSphere_support)

if (TARGET CGAL::ProtoSphere_support)
  create_single_source_cgal_program("sphere_packing_test.cpp")
  target_link_libraries(sphere_packing_test PRIVATE CGAL::ProtoSphere_support )

  # Windows: copy the ProtoSphere DLL (Debug or Release, matching the build) next to the executable
  if(WIN32)
    add_custom_command(TARGET sphere_packing_test POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
              $<TARGET_FILE:ProtoSphere::ProtoSphereExtended>
              $<TARGET_FILE_DIR:sphere_packing_test>)
  endif()
else()
  message(STATUS "NOTICE: The tests of the Sphere_packing package require the ProtoSphere library, and will not be compiled.")
endif()
