// Check that `internal::In_domain`, the default "in domain" property map of
// `mark_domain_in_triangulation()` and `IO::write_VTU()`, detects the member
// function `is_in_domain()` when the face class only inherits it.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Delaunay_mesh_face_base_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/mark_domain_in_triangulation.h>

#include <cassert>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_2                                          Point;

template <typename Fb>
void test()
{
  typedef CGAL::Triangulation_vertex_base_2<K>                Vb;
  typedef CGAL::Triangulation_data_structure_2<Vb, Fb>        Tds;
  typedef CGAL::Constrained_Delaunay_triangulation_2<K, Tds>  CDT;

  static_assert(CGAL::internal::Has_member_is_in_domain<typename CDT::Face>::value);

  CDT cdt;
  const Point square[] = { Point(0,0), Point(1,0), Point(1,1), Point(0,1) };
  for(int i = 0; i < 4; ++i)
    cdt.insert_constraint(square[i], square[(i+1)%4]);
  cdt.insert(Point(3,3)); // creates faces outside the domain

  CGAL::mark_domain_in_triangulation(cdt);

  CGAL::internal::In_domain<CDT> in_domain;
  int nb_in_domain = 0;
  for(typename CDT::Face_handle f : cdt.finite_face_handles()) {
    assert(get(in_domain, f) == f->is_in_domain());
    if(get(in_domain, f))
      ++nb_in_domain;
  }
  assert(nb_in_domain == 2);
}

int main()
{
  typedef CGAL::Delaunay_mesh_face_base_2<K>                         Mesh_fb;
  typedef CGAL::Triangulation_face_base_with_info_2<int, K, Mesh_fb> Mesh_fb_with_info;

  static_assert(!CGAL::internal::Has_member_is_in_domain<
                  CGAL::Constrained_triangulation_face_base_2<K> >::value);

  test<Mesh_fb>();
  test<Mesh_fb_with_info>();

  return 0;
}
