cmake_minimum_required(VERSION 3.12...3.31)
project(CGAL_Lab_external_plugin_test)

find_package(CGAL REQUIRED COMPONENTS Qt6)
find_package(Qt6 REQUIRED COMPONENTS Widgets OpenGL OpenGLWidgets)
find_package(CGALlab REQUIRED)
include(${CGAL_LAB_DEMO_USE_FILE})

cgal_lab_plugin(external_test_plugin External_test_plugin)
target_link_libraries(external_test_plugin PUBLIC Lab_scene_surface_mesh_item)
