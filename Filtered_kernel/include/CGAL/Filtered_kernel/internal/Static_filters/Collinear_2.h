// Copyright (c) 2026 GeometryFactory (France)
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri, Laurent Rineau


#ifndef CGAL_INTERNAL_STATIC_FILTERS_COLLINEAR_2_H
#define CGAL_INTERNAL_STATIC_FILTERS_COLLINEAR_2_H

namespace CGAL {

namespace internal {

namespace Static_filters_predicates {


template < typename K_base, typename SFK >
class Collinear_2
  : public K_base::Collinear_2
{
  typedef typename K_base::Boolean    Boolean;
  typedef typename K_base::Point_2    Point_2;

  typedef typename K_base::Collinear_2 Base;
  typedef typename SFK::Orientation_2 Orientation_2;

public:
  Boolean
  operator()(const Point_2& p,const Point_2& q, const Point_2& r) const
  {
    return Orientation_2()(p,q,r) == COLLINEAR;
  }



}; // end class Collinear_2

} // end namespace Static_filters_predicates

} // end namespace internal

} // end namespace CGAL

#endif  // CGAL_INTERNAL_STATIC_FILTERS_COLLINEAR_2_H
