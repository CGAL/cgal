# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

cmake_minimum_required(VERSION 3.12...4.4)
project(Stream_support_Tests)
find_package(CGAL REQUIRED)
find_path(
  3MF_INCLUDE_DIR
  NAMES Model/COM/NMR_DLLInterfaces.h
  DOC "Path to lib3MF headers")
find_library(
  3MF_LIBRARIES
  NAMES 3MF
  DOC "Path to the lib3MF library")

if (NOT MSVC_VERSION OR MSVC_VERSION GREATER_EQUAL 1919 OR MSVC_VERSION LESS 1910)
  find_package(LASLIB QUIET)
  include(CGAL_LASLIB_support)
else()
  message(STATUS "NOTICE : the LAS reader does not work with your version of Visual Studio 2017.")
endif()


set(CMAKE_POLICY_DEFAULT_CMP0167 NEW)
find_package(VTK 9.0 QUIET COMPONENTS CommonCore IOCore IOLegacy IOXML FiltersCore FiltersSources)
if (VTK_FOUND AND VTK_LIBRARIES)
  message(STATUS "VTK ${VTK_VERSION} found ${VTK_LIBRARIES}")
else()
  message(STATUS "Tests that use VTK will not be compiled.")
endif() #VTK_FOUND

find_package(FastFloat QUIET)
include(CGAL_FastFloat_support)

# create a target per cppfile
file(
  GLOB cppfiles
  RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
foreach(cppfile ${cppfiles})
  if("${cppfile}" STREQUAL "test_3mf_to_sm.cpp")
    if(3MF_LIBRARIES
       AND 3MF_INCLUDE_DIR
       AND EXISTS "${3MF_INCLUDE_DIR}/Model/COM/NMR_DLLInterfaces.h")
      include_directories(${3MF_INCLUDE_DIR})
      create_single_source_cgal_program("${cppfile}")
      target_link_libraries(test_3mf_to_sm PRIVATE ${3MF_LIBRARIES})
    else()
      message(STATUS "NOTICE: Some tests require the lib3MF library, and will not be compiled.")
    endif()
  elseif("${cppfile}" STREQUAL "test_LAS.cpp")
    if(TARGET CGAL::LASLIB_support)
      create_single_source_cgal_program("test_LAS.cpp")
      target_link_libraries(test_LAS PRIVATE CGAL::LASLIB_support)
    else()
      message(STATUS "NOTICE: Some tests require the LASlib library, and will not be compiled.")
    endif()
  elseif("${cppfile}" STREQUAL "test_VTK.cpp")
    if (VTK_FOUND AND VTK_LIBRARIES)
      create_single_source_cgal_program("test_VTK.cpp")
      target_link_libraries(test_VTK PRIVATE ${VTK_LIBRARIES})
      target_compile_definitions(test_VTK PRIVATE -DCGAL_USE_VTK -DNOMINMAX)
    else()
      message(STATUS "Tests that use VTK will not be compiled.")
    endif() #VTK_FOUND
  else()
    create_single_source_cgal_program("${cppfile}")
  endif()
endforeach()

if(TARGET CGAL::FastFloat_support)
  message(STATUS "Found FastFloat: creating extra targets")
  add_executable(test_iformat_numbers_fastfloat test_iformat_numbers.cpp)
  target_link_libraries(test_iformat_numbers_fastfloat PRIVATE CGAL::CGAL CGAL::FastFloat_support)
  cgal_add_test(test_iformat_numbers_fastfloat)

  add_executable(test_OFF_fastfloat test_OFF.cpp)
  target_link_libraries(test_OFF_fastfloat PRIVATE CGAL::CGAL CGAL::FastFloat_support CGAL::Data)
  cgal_add_test(test_OFF_fastfloat)
endif()

add_executable(test_iformat_numbers_no_fromchars test_iformat_numbers.cpp)
target_compile_definitions(test_iformat_numbers_no_fromchars PUBLIC CGAL_DISABLE_FROM_CHARS=1)
target_link_libraries(test_iformat_numbers_no_fromchars PRIVATE CGAL::CGAL)
cgal_add_test(test_iformat_numbers_no_fromchars)

add_executable(test_OFF_no_fromchars test_OFF.cpp)
target_compile_definitions(test_OFF_no_fromchars PUBLIC CGAL_DISABLE_FROM_CHARS=1)
target_link_libraries(test_OFF_no_fromchars PRIVATE CGAL::CGAL CGAL::Data)
cgal_add_test(test_OFF_no_fromchars)

add_executable(test_oformat_numbers_no_tochars test_oformat_numbers.cpp)
target_compile_definitions(test_oformat_numbers_no_tochars PUBLIC CGAL_DISABLE_TO_CHARS=1)
target_link_libraries(test_oformat_numbers_no_tochars PRIVATE CGAL::CGAL)
cgal_add_test(test_oformat_numbers_no_tochars)
