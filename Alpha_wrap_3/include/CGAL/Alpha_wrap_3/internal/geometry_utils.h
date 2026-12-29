// Copyright (c) 2019-2022 Google LLC (USA).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Pierre Alliez
//                 Cedric Portaneri,
//                 Mael Rouxel-Labbé
//                 Andreas Fabri
//                 Michael Hemmer
//
#ifndef CGAL_ALPHA_WRAP_3_INTERNAL_GEOMETRY_UTILS_H
#define CGAL_ALPHA_WRAP_3_INTERNAL_GEOMETRY_UTILS_H

#include <CGAL/license/Alpha_wrap_3.h>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Simple_cartesian.h>

namespace CGAL {
namespace Alpha_wraps_3 {
namespace internal {

template <typename K>
struct Orientation_of_circumcenter
{
  typedef typename K::Point_3 Point_3;

  typedef Orientation result_type;

  Orientation operator()(const Point_3& p, const Point_3& q, const Point_3& r,
                         const Point_3& ccp, const Point_3& ccq, const Point_3& ccr, const Point_3& ccs) const
  {
    Point_3 cc = circumcenter(ccp, ccq, ccr, ccs);
    return orientation(p, q, r, cc);
  }
};

// The smallest empty sphere of a facet is its diametral sphere if the dual Voronoi edge crosses the facet,
// and the circumsphere of an incident cell otherwise.
//
// Let `v` be the fourth vertex of a cell, opposite to the facet. The circumcenter of the cell
// is on the side of `v` if and only if `v` is outside the diametral sphere of the facet:
// the side of a circumcenter is given by `Side_of_bounded_sphere_3`, without constructing it.
template <typename Tr>
bool
less_squared_radius_of_min_empty_sphere(typename Tr::Geom_traits::FT sq_alpha,
                                        const typename Tr::Facet& fh,
                                        const Tr& tr)
{
  using Cell_handle = typename Tr::Cell_handle;
  using Point = typename Tr::Point;

#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
  std::cout << "Checking for traversability of facet" << std::endl;
#endif

  const Cell_handle c = fh.first;
  const int ic = fh.second;
  const Cell_handle n = c->neighbor(ic);

  const Point& p1 = tr.point(c, Tr::vertex_triple_index(ic,0));
  const Point& p2 = tr.point(c, Tr::vertex_triple_index(ic,1));
  const Point& p3 = tr.point(c, Tr::vertex_triple_index(ic,2));

  auto compare_squared_radius = tr.geom_traits().compare_squared_radius_3_object();
  auto side_of_bounded_sphere = tr.geom_traits().side_of_bounded_sphere_3_object();

  // The smallest empty sphere is at least as large as the diametral sphere of the facet:
  // if the latter is larger than alpha, the smallest empty sphere is as well.
  if(compare_squared_radius(p1, p2, p3, sq_alpha) == LARGER)
    return true;

  auto is_cell_radius_larger = [&](const Cell_handle ch) -> bool
  {
    return compare_squared_radius(tr.point(ch, 0), tr.point(ch, 1), tr.point(ch, 2), tr.point(ch, 3),
                                  sq_alpha) == LARGER;
  };

  // Side of the circumcenter of the cell 'ch' with respect to the facet: POSITIVE if it is on the side
  // of 'ch', that is, on the side of the vertex of 'ch' opposite to the facet (of index 'i' in 'ch')
  auto cc_orientation = [&](const Cell_handle ch, const int i) -> Orientation
  {
    const Bounded_side bs = side_of_bounded_sphere(p1, p2, p3, tr.point(ch, i));
    return (bs == ON_UNBOUNDED_SIDE) ? POSITIVE : (bs == ON_BOUNDARY) ? ZERO : NEGATIVE;
  };

  if(tr.is_infinite(n))
  {
#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
    std::cerr << "Warning: computing less_squared_radius_of_min_empty_sphere() with an infinite neighbor?" << std::endl;
#endif
    CGAL_assertion(!tr.is_infinite(c));

    if(!is_cell_radius_larger(c))
    {
      // Here, both the circumradius of 'c' and 'f' are smaller than alpha, so whether
      // the dual crosses the facet or not, the smallest empty sphere is smaller than alpha.
      return false;
    }

    // If the dual crosses the facet, the smallest empty sphere is the diametral sphere of the facet,
    // which we already know is smaller than alpha. Otherwise, the smallest empty sphere is the
    // circumradius of 'c', which we already know is larger than alpha.
    // We cross if the circumcenter of 'c' is on the side of the vertex opposite to the facet.
    return (cc_orientation(c, ic) != POSITIVE);
  }

  if(tr.is_infinite(c))
  {
    if(!is_cell_radius_larger(n))
      return false;

    return (cc_orientation(n, n->index(c)) != POSITIVE);
  }

  // We know the facet's diametral sphere is smaller than alpha, so if one of the cells
  // has a circumradius smaller than alpha, the smallest empty sphere is smaller than alpha.
  if(!is_cell_radius_larger(c) || !is_cell_radius_larger(n))
    return false;


  // Thus, we need to check whether the dual Voronoi edge crosses the facet or not: it does not if
  // exactly one of the two circumcenters is on the side of its own cell (none is on the facet here,
  // as the circumradii differ from the radius of the diametral sphere).
  return (cc_orientation(c, ic) != cc_orientation(n, n->index(c)));
}

template <typename Tr>
typename Tr::Geom_traits::FT
smallest_squared_radius_3(const typename Tr::Facet& fh,
                          const Tr& tr)
{
  using Cell_handle = typename Tr::Cell_handle;
  using Point = typename Tr::Point;
  using FT = typename Tr::Geom_traits::FT;

  using CK = typename Tr::Geom_traits;
  using Exact_kernel = typename Exact_kernel_selector<CK>::Exact_kernel;
  using Approximate_kernel = Simple_cartesian<Interval_nt_advanced>;
  using C2A = Cartesian_converter<CK, Approximate_kernel>;
  using C2E = typename Exact_kernel_selector<CK>::C2E;

  using Orientation_of_circumcenter = Filtered_predicate<Orientation_of_circumcenter<Exact_kernel>,
                                                         Orientation_of_circumcenter<Approximate_kernel>,
                                                         C2E, C2A>;

  Orientation_of_circumcenter orientation_of_circumcenter;

  auto squared_radius = tr.geom_traits().compute_squared_radius_3_object();

#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
  std::cout << "Computing circumradius of facet" << std::endl;
#endif

  CGAL_precondition(!tr.is_infinite(fh));

  const Cell_handle c = fh.first;
  const int ic = fh.second;
  const Cell_handle n = c->neighbor(ic);

  const Point& p1 = tr.point(c, Tr::vertex_triple_index(ic,0));
  const Point& p2 = tr.point(c, Tr::vertex_triple_index(ic,1));
  const Point& p3 = tr.point(c, Tr::vertex_triple_index(ic,2));

  // This is not actually possible in the context of alpha wrapping, but keeping it for genericity
  // and because it does not cost anything.
  if(tr.is_infinite(n))
  {
    CGAL_assertion(!tr.is_infinite(c));

    Orientation ori = orientation_of_circumcenter(p1, p2, p3,
                                                  tr.point(c, 0), tr.point(c, 1),
                                                  tr.point(c, 2), tr.point(c, 3));
    if(ori == POSITIVE)
      return squared_radius(p1, p2, p3);
    else
      return squared_radius(tr.point(c, 0), tr.point(c, 1), tr.point(c, 2), tr.point(c, 3));
  }

  if(tr.is_infinite(c))
  {
    Orientation ori = orientation_of_circumcenter(p1, p2, p3,
                                                  tr.point(n, 0), tr.point(n, 1),
                                                  tr.point(n, 2), tr.point(n, 3));

#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
    std::cout << "Cell 'c' is infinite; Orientation: " << ori << std::endl;
#endif

    if(ori == NEGATIVE)
      return squared_radius(p1, p2, p3);
    else
      return squared_radius(tr.point(n, 0), tr.point(n, 1), tr.point(n, 2), tr.point(n, 3));
  }

  // both c and n are finite
  if(orientation_of_circumcenter(p1, p2, p3,
                                 tr.point(c, 0), tr.point(c, 1), tr.point(c, 2), tr.point(c, 3)) !=
     orientation_of_circumcenter(p1, p2, p3,
                                 tr.point(n, 0), tr.point(n, 1), tr.point(n, 2), tr.point(n, 3)))
  {
#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
    std::cout << "dual crosses the face; CR: " << squared_radius(p1, p2, p3) << std::endl;
#endif

    return squared_radius(p1, p2, p3);
  }
  else
  {
    const FT cr = squared_radius(tr.point(c, 0), tr.point(c, 1), tr.point(c, 2), tr.point(c, 3));
    const FT cnr = squared_radius(tr.point(n, 0), tr.point(n, 1), tr.point(n, 2), tr.point(n, 3));

#ifdef CGAL_AW3_DEBUG_TRAVERSABILITY
    std::cout << "dual does not cross the face; CR(c): " << cr << " CRn: " << cnr << std::endl;
#endif

    return (CGAL::min)(cr, cnr);
  }
}


} // namespace internal
} // namespace Alpha_wraps_3
} // namespace CGAL

#endif // CGAL_ALPHA_WRAP_3_INTERNAL_GEOMETRY_UTILS_H
