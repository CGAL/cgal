#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/Nef_polyhedron_3.h>
#include <CGAL/Nef_3/SNC_indexed_items.h>
#include <CGAL/Nef_nary_union_3.h>
#include <CGAL/convex_decomposition_3.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <cassert>
#include <cstddef>
#include <list>
#include <string>

typedef CGAL::Exact_predicates_exact_constructions_kernel Kernel;
typedef CGAL::Polyhedron_3<Kernel> Polyhedron_3;
typedef CGAL::Nef_polyhedron_3<Kernel, CGAL::SNC_indexed_items> Nef_polyhedron_3;
typedef Nef_polyhedron_3::Volume_const_iterator Volume_const_iterator;

void check_file(const std::string& path, std::size_t expected_parts)
{
  Polyhedron_3 mesh;
  bool ok = CGAL::IO::read_polygon_mesh(path, mesh);
  assert(ok);
  CGAL_USE(ok);

  Nef_polyhedron_3 nef(mesh);
  Nef_polyhedron_3 orig(nef);
  CGAL::convex_decomposition_3(nef);
  assert(nef.is_valid());

  std::list<Nef_polyhedron_3> convex_parts;
  for(Volume_const_iterator ci = ++nef.volumes_begin(); ci != nef.volumes_end(); ++ci) {
    if(ci->mark()) {
      Polyhedron_3 part;
      nef.convert_inner_shell_to_polyhedron(ci->shells_begin(), part);
      assert(part.size_of_vertices() > 0);
      assert(part.is_closed());
      assert(part.is_valid());
      convex_parts.emplace_back(part);
    }
  }
  assert(convex_parts.size() == expected_parts);
  CGAL_USE(expected_parts);

  CGAL::Nef_nary_union_3<Nef_polyhedron_3> nu;
  for(const Nef_polyhedron_3& part : convex_parts)
    nu.add_polyhedron(part);
  assert(nu.get_union().symmetric_difference(orig).is_empty());
}

int main()
{
  check_file("data/cd_bug7.off", 12);
  check_file("data/cd_bug1.off", 52);
  return 0;
}
