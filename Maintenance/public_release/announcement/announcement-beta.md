The CGAL Open Source Project is pleased to announce the release of CGAL 6.3 Beta 1, the Computational Geometry Algorithms Library.

CGAL 6.3 Beta 1 is a public testing release. We encourage users to try it and report bugs that should be addressed before the final release of CGAL 6.3.

Besides fixes and general enhancements to existing packages, the following has changed since CGAL 6.2:

### General Changes

- The new list of supported compilers is:
  - Visual C++ 15.9, 16.10, 17.14, 18.0 (from Visual Studio 2017, 2019, 2022, and 2026) or later
  - Gnu g++ 14.2.0 or later (on Linux)
  - LLVM Clang version 22.1.8 or later (on Linux)
  - Apple Clang compiler versions 14.0.0 or later (on macOS)
- The minimal supported version of Boost is version 1.79.0 or later.

### [3D Mesh Volume Smoothing](https://doc.cgal.org/6.3/Manual/packages.html#PkgMeshSmoothing3) (new package)

- Poorly shaped elements can affect the robustness and accuracy of numerical computations. This new package iteratively moves the vertices of 3D volumetric meshes so as to improve element quality while conforming to geometric targets such as surfaces, curves, and constrained points. Element quality is measured using a conformal distortion energy, designed to favor well-shaped tetrahedra and improve their dihedral angles. The geometric targets are defined through an oracle which returns for each “boundary” element the tangent space that elements should align with, ensuring genericity of the method. Given a valid input, the final result is guaranteed to remain free of inverted elements. Starting from an invalid mesh, the algorithm will attempt to untangle it and recover a valid mesh. The API is compatible with the [`CGAL::Mesh_complex_3_in_triangulation_3`](https://doc.cgal.org/6.3/SMDS_3/classCGAL_1_1Mesh__complex__3__in__triangulation__3.html) data structure, and can be applied on the output of the [3D Mesh Generation Package](https://doc.cgal.org/6.3/Manual/packages.html#PkgMesh3).

  See also the associated [news entry](https://www.cgal.org/2026/10/01/mesh_smoothing_3/).

### [Polygon Mesh Processing - Boolean Operations on Meshes](https://doc.cgal.org/6.3/Manual/packages.html#PkgPMPBooleanOperations) (major changes)

- Added parallel versions for all corefinement-based operations (including Boolean operations):
  - [`CGAL::Polygon_mesh_processing::corefine()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__grp.html#ga54baccf4fbd1b1ada67465ec1d4bddc1)
  - [`CGAL::Polygon_mesh_processing::corefine_and_compute_union()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__grp.html#ga95f618914f8d54d840065204b029492f)
  - [`CGAL::Polygon_mesh_processing::corefine_and_compute_difference()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__grp.html#ga02fa6ed9116a759ecfb87063392f5455)
  - [`CGAL::Polygon_mesh_processing::corefine_and_compute_intersection()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__grp.html#ga3ff96d36cad8f37efcdada916c46fbbe)
  - [`CGAL::Polygon_mesh_processing::corefine_and_compute_boolean_operations()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__grp.html#ga7c9ebe739f9b4eb2961ff4a9733258d0)

  A named parameter `concurrency_tag` is used to control whether the task should be performed using a single or multiple threads.
- All functions above have had their runtime significantly improved.
- Corefinement-based operations (including Boolean operations) have been optimized to better handle configurations where some identical faces are shared between the input meshes, leading to a significant speed-up in those cases.
- Added new functions operating directly on triangle soups, enabling the handling of non-manifold input and output volumes. These functions are compatible with multithreading:
  - [`CGAL::Polygon_mesh_processing::compute_union_of_triangle_soups()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__soup__grp.html#gaba4ca69504579964c53b11222416a91b)
  - [`CGAL::Polygon_mesh_processing::compute_intersection_of_triangle_soups()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__soup__grp.html#ga1cd9f060faac08f2b5b9528444b1532c)
  - [`CGAL::Polygon_mesh_processing::compute_difference_of_triangle_soups()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__boolop__soup__grp.html#ga570e1882afe964725f62a8809ca6b6b3)
- Added a new named parameter `edge_is_constrained_map` to the [`CGAL::Polygon_mesh_processing::clip()`](https://doc.cgal.org/6.3/PMP_Boolean_operations/group__PMP__clip__grp.html) functions, which can be used to preserve constrained edges when clipping a mesh.
- **Breaking change**: Added a new named parameter `edge_is_marked_map` to the corefinement-based functions, which specifically collects new intersection edges. Previously, `edge_is_constrained_map` was storing both input constrained edges (updated when split) as well as new intersection edges. The previous behavior can be reproduced by passing the same property map to both named parameters.

### [2D Snap Rounding](https://doc.cgal.org/6.3/Manual/packages.html#PkgSnapRounding2) (major changes)

- Added the function [`CGAL::vertical_slab_snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__vertical__slab__grp.html), a new snap rounding algorithm that offers better performance and supports a wider range of rounding schemes, including floating-point coordinate representations. Users should use the new traits classes [`CGAL::Double_grid_snap_rounding_traits_2`](https://doc.cgal.org/6.3/Snap_rounding_2/structCGAL_1_1Double__grid__snap__rounding__traits__2.html), [`CGAL::Float_grid_snap_rounding_traits_2`](https://doc.cgal.org/6.3/Snap_rounding_2/structCGAL_1_1Float__grid__snap__rounding__traits__2.html), or [`CGAL::Integer_grid_snap_rounding_traits_2`](https://doc.cgal.org/6.3/Snap_rounding_2/structCGAL_1_1Integer__grid__snap__rounding__traits__2.html) to operate on double-precision floating-point, single-precision floating-point, and integer coordinates, respectively.
- Added the function [`CGAL::hot_pixel_snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__hot__pixel__grp.html), a new API exposing the original snap rounding algorithm based on hot pixels.
- The existing function [`CGAL::snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__common.html#ga60458d146635cba09559cbc342a6e25d) has been deprecated, and replaced by a new overload, [`CGAL::snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__common.html), that automatically dispatches to either [`CGAL::vertical_slab_snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__vertical__slab__grp.html) or [`CGAL::hot_pixel_snap_rounding_2()`](https://doc.cgal.org/6.3/Snap_rounding_2/group__Snap__rounding__hot__pixel__grp.html), depending on the provided traits class.
- The traits class `CGAL::Snap_rounding_traits_2` has been deprecated and renamed [`CGAL::Hot_pixel_snap_rounding_traits_2`](https://doc.cgal.org/6.3/Snap_rounding_2/classCGAL_1_1Hot__pixel__snap__rounding__traits__2.html). Similarly, the concept `SnapRoundingTraits_2` has been renamed [`HotPixelSnapRoundingTraits_2`](https://doc.cgal.org/6.3/Snap_rounding_2/classHotPixelSnapRoundingTraits__2.html).

### [Kinetic Space Partition](https://doc.cgal.org/6.3/Manual/packages.html#PkgKineticSpacePartition) (major changes)

- **Breaking change**: The concept `KineticLCCFaceAttribute` requires a new member `input_plane_index`.
- **Breaking change**: `CGAL::Kinetic_space_partition_3::input_planes()` now contains each plane only once; use the new function `input_plane_indices()` to map each input polygon to its plane.
- Reimplemented the kinetic propagation as a vertex-based propagation, which improves robustness, handles singular configurations and creates lower complexity partitions in concave areas. The parameter `k` now limits the number of intersections per polygon vertex.
- Added support for coplanar input polygons: polygons that are coplanar up to a small tolerance share a common support plane and expand separately. Degenerate input polygons are dropped.
- Added the function `insert_exact()` to provide exact support planes.
- Added the function `init_and_partition()`, which needs much less memory than `initialize()` followed by `partition()`.
- `initialize()`, `partition()` and `init_and_partition()` have a template parameter `ConcurrencyTag`, which defaults to `CGAL::Parallel_if_available_tag`, to compute the partitions of the octree nodes in parallel.

### [Kinetic Surface Reconstruction](https://doc.cgal.org/6.3/Manual/packages.html#PkgKineticSurfaceReconstruction) (major changes)

- **Breaking change**: `detect_planar_shapes()` no longer regularizes. Use the new function `regularize_planar_shapes()` for that.
- **Breaking change**: `detected_planar_shapes()` and `detected_planar_shape_indices()` have been replaced by `planar_shapes()`, which provides the support plane and the inlier indices of each shape.
- **Breaking change**: `initialize_partition()` has been removed. `partition()` now takes the partition named parameters.
- Added the functions `insert_planar_shapes()` and `insert_planar_shapes_and_linear_cell_complex()` to skip shape detection or partitioning.
- Added the function `get_linear_cell_complex()` to access the kinetic partition as a linear cell complex.
- `CGAL::Kinetic_surface_reconstruction_3::partition()` has a template parameter `ConcurrencyTag`, which defaults to `CGAL::Parallel_if_available_tag`. It also applies to the mapping of the inlier points onto the partition faces during the reconstruction.

### [2D and 3D Linear Geometry Kernel](https://doc.cgal.org/6.3/Manual/packages.html#PkgKernel23)

- The concept [`Kernel`](https://doc.cgal.org/6.3/Kernel_23/classKernel.html) now requires an additional overload for the functor [`Orientation_3`](https://doc.cgal.org/6.3/Kernel_23/classKernel_1_1Orientation__3.html) that takes 5 points as arguments, with the last two points getting tested against the first three points.
- Added the function `pad(double offset)` to the classes [`CGAL::Bbox_2`](https://doc.cgal.org/6.3/Kernel_23/classCGAL_1_1Bbox__2.html) and [`CGAL::Bbox_3`](https://doc.cgal.org/6.3/Kernel_23/classCGAL_1_1Bbox__3.html).

### [dD Geometry Kernel](https://doc.cgal.org/6.3/Manual/packages.html#PkgKernelD)

- Added the function `pad(double offset)` to the class [`CGAL::Bbox_d`](https://doc.cgal.org/6.3/Kernel_d/classCGAL_1_1Bbox__d.html).

### [2D and 3D Fast Intersection and Distance Computation (AABB Tree)](https://doc.cgal.org/6.3/Manual/packages.html#PkgAABBTree)

- [`CGAL::AABB_tree::build()`](https://doc.cgal.org/6.3/AABB_tree/classCGAL_1_1AABB__tree.html#a845a63ea276d53beb3d0b178fb7907ac) now accepts an optional `ConcurrencyTag` template parameter ([`CGAL::Sequential_tag`](https://doc.cgal.org/6.3/STL_Extension/structCGAL_1_1Sequential__tag.html) by default). When [`CGAL::Parallel_tag`](https://doc.cgal.org/6.3/STL_Extension/structCGAL_1_1Parallel__tag.html) is specified, the tree construction is performed in parallel.
- Added the functions [`CGAL::AABB_trees::do_intersect()`](https://doc.cgal.org/6.3/AABB_tree/group__PkgAABBTreeRef.html#ga7434a520645c7a8cc2be71cf33d14a85) and [`CGAL::AABB_trees::all_pairs_of_intersecting_primitives()`](https://doc.cgal.org/6.3/AABB_tree/group__PkgAABBTreeRef.html#gac1f3e1538c56bcb0fe80dc20d2ced376). These functions respectively determine whether two AABB trees intersect and compute all pairs of intersecting primitives between two AABB trees.
- Added a new primitive type, [`CGAL::AABB_indexed_triangle_primitive_3`](https://doc.cgal.org/6.3/AABB_tree/classCGAL_1_1AABB__indexed__triangle__primitive__3.html), which uses as identifier an index into a range of triplets of indices.

### [Linear Cell Complex](https://doc.cgal.org/6.3/Manual/packages.html#PkgLinearCellComplex)

- Added the function [`CGAL::generate_hexahedral_mesh_using_two_refinement()`](https://doc.cgal.org/6.3/Linear_cell_complex/group__PkgLinearCellComplexConstructions.html#ga4d5630211084f44718cee09b989b5377), which can be used to generate a pure hexahedral mesh from a surface triangle mesh using the two-refinement algorithm described in the paper “A template-based approach for parallel hexahedral two-refinement” by Steven J. Owen, Ryan M. Shih, and Corey D. Ernst.
- Added [`CGAL::tetrahedron_soup_to_lcc()`](https://doc.cgal.org/6.3/Linear_cell_complex/group__PkgLinearCellComplexConstructions.html#gab3809ed3822b039266a9a3605648e640) to import a tetrahedron soup into a linear cell complex.
- Added the function [`CGAL::import_face_graph_to_lcc()`](https://doc.cgal.org/6.3/Linear_cell_complex/group__PkgLinearCellComplexConstructions.html#gaa730fcb44abae9d4492355e1cdff9eee) (header `CGAL/import_face_graph_to_lcc.h`), which imports any model of `FaceListGraph` into a linear cell complex.
- The following function and header have been deprecated for better naming clarity and consistency:
  - `CGAL::polyhedron_3_to_lcc()` → [`CGAL::import_face_graph_to_lcc()`](https://doc.cgal.org/6.3/Linear_cell_complex/group__PkgLinearCellComplexConstructions.html#gaa730fcb44abae9d4492355e1cdff9eee)
  - `CGAL/Polyhedron_3_to_lcc.h` → `CGAL/import_face_graph_to_lcc.h`

### [2D Arrangements](https://doc.cgal.org/6.3/Manual/packages.html#PkgArrangementOnSurface2)

- **Breaking change**: Enhanced the metadata traits-class decorators [`CGAL::Arr_counting_traits_2`](https://doc.cgal.org/6.3/Arrangement_on_surface_2/classCGAL_1_1Arr__counting__traits__2.html) and [`CGAL::Arr_tracing_traits_2`](https://doc.cgal.org/6.3/Arrangement_on_surface_2/classCGAL_1_1Arr__tracing__traits__2.html). Each is (still) parameterized with another traits class being decorated, but it does not inherit from it. In addition, one can get and set a smart pointer to the class being decorated.

### [3D Triangulations](https://doc.cgal.org/6.3/Manual/packages.html#PkgTriangulation3)

- **Breaking change**: Removed the class template `Regular_triangulation_euclidean_traits_3`, which was deprecated since CGAL-4.10.
- **Breaking change**: Removed the concept `WeightedPoint`, which was deprecated since CGAL-4.9.
- **Breaking change**: Removed the member function `vertices_in_conflict()` of the classes `CGAL::Delaunay_triangulation_3` and `CGAL::Regular_triangulation_3`, which was deprecated since CGAL-3.8. The function `vertices_on_conflict_zone_boundary()` should be used instead.

### [3D Simplicial Mesh Data Structure](https://doc.cgal.org/6.3/Manual/packages.html#PkgSMDS3)

- Added the function [`CGAL::is_tetrahedron_soup_a_triangulation()`](https://doc.cgal.org/6.3/SMDS_3/group__PkgSMDS3Functions.html#ga51228a9e912aaa5160355f1c74201eb2), which can be used to check if a soup of tetrahedra defines a valid 3D triangulation that can be handled by [`CGAL::tetrahedron_soup_to_triangulation_3()`](https://doc.cgal.org/6.3/SMDS_3/group__PkgSMDS3Functions.html#gad2f0b256c958cea9aff7fb4f855b53eb).
- Added an overload of the function [`CGAL::IO::read_MEDIT()`](https://doc.cgal.org/6.3/SMDS_3/group__PkgSMDS3IOFunctions.html#ga1596bc2182c49fa941313bf69f60d64c), which enables reading [CGAL 3D mesh complexes](https://doc.cgal.org/6.3/SMDS_3/classCGAL_1_1Mesh__complex__3__in__triangulation__3.html).

### [3D Mesh Generation](https://doc.cgal.org/6.3/Manual/packages.html#PkgMesh3)

- **Breaking change**: The `operator()` of the concepts [`MeshCellCriteria_3`](https://doc.cgal.org/6.3/Mesh_3/classMeshCellCriteria__3.html) and [`MeshFacetCriteria_3`](https://doc.cgal.org/6.3/Mesh_3/classMeshFacetCriteria__3.html) now takes the mesh complex `c3t3` as first argument, instead of its triangulation.
- **Breaking change**: The template parameter of `CGAL::Mesh_cell_criteria_3`, `CGAL::Mesh_edge_criteria_3`, and `CGAL::Mesh_facet_criteria_3` is now the mesh complex type `C3T3`, rather than its triangulation type. Code that explicitly instantiates these criteria classes must be updated accordingly. `CGAL::Mesh_criteria_3` also uses `C3T3` as its template parameter, but continues to accept the triangulation type for backward compatibility.

### [Polygon Mesh Processing](https://doc.cgal.org/6.3/Manual/packages.html#PkgPolygonMeshProcessing)

- The [intersection functions](https://doc.cgal.org/6.3/Polygon_mesh_processing/group__PMP__intersection__grp.html) `CGAL::Polygon_mesh_processing::do_intersect()`, `CGAL::Polygon_mesh_processing::intersections()`, and `CGAL::Polygon_mesh_processing::intersecting_meshes()` now have a named parameter `concurrency_tag`, specifying whether the task should be performed using a single or multiple threads.
- The running times of the functions above have been improved.

### [Polygon Mesh Processing - Meshing and Remeshing of Polygon Meshes](https://doc.cgal.org/6.3/Manual/packages.html#PkgPMPRemeshing)

- Added a new named parameter `edge_is_protected_map` to [`CGAL::Polygon_mesh_processing::isotropic_remeshing()`](https://doc.cgal.org/6.3/PMP_Remeshing/group__PMP__local__remeshing__grp.html#ga412f696ec3009074bf957f1bba638248), to distinguish between “constrained” edges that can be resampled while the constrained edges polyline graph remains topologically unchanged, and “protected” edges that may not be modified at all by remeshing.
- The function [`CGAL::Polygon_mesh_processing::remesh_planar_patches()`](https://doc.cgal.org/6.3/PMP_Remeshing/group__PMP__planar__remeshing__grp.html#ga64ac0f94b930b207c02ca486f32f5a45) now returns a Boolean to indicate if all patches could be triangulated (same behavior as the function [`CGAL::Polygon_mesh_processing::remesh_almost_planar_patches()`](https://doc.cgal.org/6.3/PMP_Remeshing/group__PMP__planar__remeshing__grp.html#ga0e6da479548199a5d82c3cf0ed36e8a0)). Failure to triangulate can happen when coplanarity/collinearity criteria are too relaxed.
- The functions [`CGAL::Polygon_mesh_processing::remesh_planar_patches()`](https://doc.cgal.org/6.3/PMP_Remeshing/group__PMP__planar__remeshing__grp.html#ga64ac0f94b930b207c02ca486f32f5a45) and [`CGAL::Polygon_mesh_processing::remesh_almost_planar_patches()`](https://doc.cgal.org/6.3/PMP_Remeshing/group__PMP__planar__remeshing__grp.html#ga0e6da479548199a5d82c3cf0ed36e8a0) now produce a (self-intersecting) mesh in case the output is non-manifold, rather than returning an empty result. Non-manifold occurrences are internally handled using the function [`CGAL::Polygon_mesh_processing::orient_polygon_soup()`](https://doc.cgal.org/6.3/PMP_Mesh_repair/group__PMP__orientation__grp.html#gad380465ee62d858d27fab4cfda6c1764), which duplicates elements so as to achieve a combinatorially manifold structure. The new named parameter `number_of_corners` can be used to check if duplication happened by comparing its value to the number of vertices of the output mesh.

### [Polygon Mesh Processing - Mesh Repair](https://doc.cgal.org/6.3/Manual/packages.html#PkgPMPMeshRepair)

- **Breaking change**: Removed the function `CGAL::Polygon_mesh_processing::smooth_mesh()`, which was deprecated since CGAL-5.5.
- **Breaking change**: Removed the overload of the functions `CGAL::Polygon_mesh_processing::triangulate_hole()`, `CGAL::Polygon_mesh_processing::triangulate_and_refine_hole()`, and `CGAL::Polygon_mesh_processing::triangulate_refine_and_fair_hole()` using output iterators for vertices and faces as parameters, which were deprecated since CGAL-6.0.

### [Surface Mesh Simplification](https://doc.cgal.org/6.3/Manual/packages.html#PkgSurfaceMeshSimplification)

- Two examples have been added to illustrate how to perform parallel mesh simplification using [METIS](https://github.com/KarypisLab/METIS) for mesh partitioning:
  - [collapse_small_edges_in_parallel.cpp](https://doc.cgal.org/6.3/Surface_mesh_simplification/Surface_mesh_simplification_2collapse_small_edges_in_parallel_8cpp-example.html)
  - [edge_collapse_gh_edge_count_parallel.cpp](https://doc.cgal.org/6.3/Surface_mesh_simplification/Surface_mesh_simplification_2edge_collapse_gh_edge_count_parallel_8cpp-example.html)
- The constructors of the classes [`CGAL::Surface_mesh_simplification::GarlandHeckbert_probabilistic_plane_policies`](https://doc.cgal.org/6.3/Surface_mesh_simplification/classCGAL_1_1Surface__mesh__simplification_1_1GarlandHeckbert__probabilistic__plane__policies.html) and [`CGAL::Surface_mesh_simplification::GarlandHeckbert_probabilistic_triangle_policies`](https://doc.cgal.org/6.3/Surface_mesh_simplification/classCGAL_1_1Surface__mesh__simplification_1_1GarlandHeckbert__probabilistic__triangle__policies.html) now accept an optional vertex point map.

### [2D Polygon Partitioning](https://doc.cgal.org/6.3/Manual/packages.html#PkgPartition2)

- Added a template parameter to the class [`CGAL::Partition_traits_2`](https://doc.cgal.org/6.3/Partition_2/classCGAL_1_1Partition__traits__2.html) to specify the container type used to store the vertices of output polygons (`std::list` by default).

### [Basic Viewer](https://doc.cgal.org/6.3/Manual/packages.html#PkgBasicViewer)

- Added the possibility to color the faces by a value mapped to a color palette: the distance to the clipping plane, the cell size, or a scalar value provided by the drawer. A drawer can attach a value to each face through the new members [`is_face_valued`](https://doc.cgal.org/6.3/Basic_viewer/classGraphicsSceneOptions.html#ab94a58b95253b03c5324cf0af157efed) and [`face_value`](https://doc.cgal.org/6.3/Basic_viewer/classGraphicsSceneOptions.html#ac6e4b96a9771ac42a8e81f479498cc9e) (with [`face_value_name`](https://doc.cgal.org/6.3/Basic_viewer/classGraphicsSceneOptions.html#ae820ecec5a8508f091a25676ed80b407) for the legend) of the concept [`GraphicsSceneOptions`](https://doc.cgal.org/6.3/Basic_viewer/classGraphicsSceneOptions.html), which are provided by the class [`CGAL::Graphics_scene_options`](https://doc.cgal.org/6.3/Basic_viewer/structCGAL_1_1Graphics__scene__options.html). As an example, the surface mesh drawer exposes the aspect ratio of each face.

### [Stream Support](https://doc.cgal.org/6.3/Manual/packages.html#PkgStreamSupport)

- Added the functions [`CGAL::IO::read_MEDIT()`](https://doc.cgal.org/6.3/Stream_support/group__PkgStreamSupportIoFuncsMEDIT.html#ga8199d9d204c43965ed843603d0ea301b) and [`CGAL::IO::write_MEDIT()`](https://doc.cgal.org/6.3/Stream_support/group__PkgStreamSupportIoFuncsMEDIT.html#gacd14cb4e6edf8d92f2e52c7d678e4be1), which enable reading and writing soups of indexed elements (edges, triangles, quadrilaterals, tetrahedra, and hexahedra) from and to the MEDIT file format.
- The functions [`CGAL::IO::read_GOCAD()`](https://doc.cgal.org/6.3/Stream_support/group__PkgStreamSupportIoFuncsGOCAD.html) (and their [BGL counterparts](https://doc.cgal.org/6.3/BGL/group__PkgBGLIoFuncsGOCAD.html)) can now read files containing several GOCAD objects. The new named parameter `read_only_one_object` can be used to read a single object and leave the stream ready for reading the next one.
- Reading numbers in most I/O functions is now significantly faster, using `std::from_chars()`, or `fast_float::from_chars()` if the [fast_float](https://doc.cgal.org/6.3/Manual/thirdparty.html#thirdpartyFastFloat) library is available. This can be disabled by defining the macro `CGAL_DISABLE_FROM_CHARS`.
- **Breaking change**: The type of the file name parameter of I/O functions, as well as the return type of `CGAL::data_file_path()`, has been changed from `std::string` to `std::filesystem::path`, which enables the use of non-Latin characters (e.g., Chinese) in directory and file names.
- **Breaking change**: The deprecated `CGAL::IO::Color` and the predefined colors (`CGAL::IO::black()`, `CGAL::IO::red()`, etc.) are no longer imported into `namespace CGAL`.
- **Breaking change**: The deprecated stream mode functions (`CGAL::IO::oformat()`, `CGAL::IO::iformat()`, `CGAL::IO::get_mode()`, `CGAL::IO::set_ascii_mode()`, `CGAL::IO::set_binary_mode()`, `CGAL::IO::set_pretty_mode()`, `CGAL::IO::is_ascii()`, etc.) are no longer imported into `namespace CGAL`.

### [STL Extension](https://doc.cgal.org/6.3/Manual/packages.html#PkgSTLExtension)

- **Breaking change**: Removed the class templates `Twotuple`, `Threetuple`, `Fourtuple`, and `Sixtuple`, which were deprecated since CGAL-3.4.
