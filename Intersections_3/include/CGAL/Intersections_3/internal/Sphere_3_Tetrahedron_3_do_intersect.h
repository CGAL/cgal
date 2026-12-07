// Copyright (c) 2001 GeometryFactory(France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Nico Kruithof

#ifndef CGAL_INTERNAL_INTERSECTIONS_3_SPHERE_3_TETRAHEDRON_3_DO_INTERSECT_H
#define CGAL_INTERNAL_INTERSECTIONS_3_SPHERE_3_TETRAHEDRON_3_DO_INTERSECT_H

#include <CGAL/Intersections_3/internal/Tetrahedron_3_Bounded_3_do_intersect.h>

namespace CGAL {
namespace Intersections {
namespace internal {

template <class K>
inline
typename K::Boolean
do_intersect(const typename K::Tetrahedron_3& tet,
             const typename K::Sphere_3& sp,
             const K& k)
{
  // First check if the tetrahedron is entirely inside the sphere
  typename K::Bounded_side_3 bside = k.bounded_side_3_object();

  auto bs0=bside(sp, tet[0]);
  if (bs0==ON_BOUNDARY) return true;
  auto bs1=bside(sp, tet[1]);
  if (bs1==ON_BOUNDARY) return true;
  auto bs2=bside(sp, tet[2]);
  if (bs2==ON_BOUNDARY) return true;
  auto bs3=bside(sp, tet[3]);
  if (bs3==ON_BOUNDARY) return true;

  //check if an edge of tet intersects sp
  if (bs0!=bs1 || bs0!=bs2 || bs0!=bs3 ||
      bs1!=bs2 || bs1!=bs3 ||
      bs2!=bs3) return true;

  // all tetra vertices are inside the sphere
  if (bs0==ON_BOUNDED_SIDE) return false;

  // remaining cases are sphere vs triangle interior
  return do_intersect_tetrahedron_bounded(sp, tet, sp.center(), k);
}

template <class K>
inline
typename K::Boolean
do_intersect(const typename K::Sphere_3& sp,
             const typename K::Tetrahedron_3& tet,
             const K& k)
{
  return do_intersect(tet, sp, k);
}

} // namespace internal
} // namespace Intersections
} // namespace CGAL

#endif // CGAL_INTERNAL_INTERSECTIONS_3_SPHERE_3_TETRAHEDRON_3_DO_INTERSECT_H
