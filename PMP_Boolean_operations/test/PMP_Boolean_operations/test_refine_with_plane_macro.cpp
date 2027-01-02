#define CGAL_PLANE_CLIP_DO_NOT_USE_AABB_TREE

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/refine_with_plane.h>
#include <CGAL/Surface_mesh.h>

#include <fstream>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Surface_mesh<K::Point_3> Surface_mesh;

int main()
{
  Surface_mesh mesh;
  std::ifstream(CGAL::data_file_path("meshes/elephant.off")) >> mesh;
  PMP::refine_with_plane(mesh, K::Plane_3(1,0,0,0));

#ifdef CGAL_AABB_TREE_H
  static_assert(!"CGAL/AABB_tree.h shall not be included");
#endif
}
