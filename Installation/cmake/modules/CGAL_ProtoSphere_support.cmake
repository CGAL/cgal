if(ProtoSphere_FOUND AND NOT TARGET CGAL::ProtoSphere_support)
  add_library(CGAL::ProtoSphere_support INTERFACE IMPORTED)
  set(_cgal_protosphere_defs "CGAL_LINKED_WITH_PROTOSPHERE")
  if(ProtoSphere_OPENCL_KERNEL_DIR)
    list(APPEND _cgal_protosphere_defs "CGAL_PROTOSPHERE_OPENCL_KERNEL_DIR=\"${ProtoSphere_OPENCL_KERNEL_DIR}/\"")
  endif()
  set_target_properties(CGAL::ProtoSphere_support PROPERTIES
    INTERFACE_COMPILE_DEFINITIONS "${_cgal_protosphere_defs}"
    INTERFACE_INCLUDE_DIRECTORIES "${ProtoSphere_INCLUDE_DIRS}"
    INTERFACE_LINK_LIBRARIES "ProtoSphere::ProtoSphereExtended")
  unset(_cgal_protosphere_defs)
endif()
