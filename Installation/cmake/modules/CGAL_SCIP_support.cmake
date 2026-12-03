if(SCIP_FOUND AND NOT TARGET CGAL::SCIP_support)
  add_library(CGAL::SCIP_support INTERFACE IMPORTED)
  if(TARGET SCIP::SCIP)
    target_compile_definitions(CGAL::SCIP_support INTERFACE CGAL_USE_SCIP)
    target_include_directories(CGAL::SCIP_support INTERFACE ${SCIP_INCLUDE_DIRS})
    target_link_libraries(CGAL::SCIP_support INTERFACE "$<LINK_ONLY:SCIP::SCIP>")
  else()
    set_target_properties(CGAL::SCIP_support PROPERTIES
      INTERFACE_COMPILE_DEFINITIONS "CGAL_USE_SCIP"
      INTERFACE_INCLUDE_DIRECTORIES "${SCIP_INCLUDE_DIRS}"
      INTERFACE_LINK_LIBRARIES "${SCIP_LIBRARIES}")
  endif()
endif()
