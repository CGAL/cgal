// Copyright (c) 2005  Tel-Aviv University (Israel).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Baruch Zukerman  <baruchzu@post.tau.ac.il>
//             Ophir Setter     <ophir.setter@cs.tau.ac.il>
//             Guy Zucker       <guyzucke@post.tau.ac.il>
//             Efi Fogel        <efifogel@gmail.com>

#ifndef CGAL_GPS_ON_SURFACE_BASE_2_H
#define CGAL_GPS_ON_SURFACE_BASE_2_H

#include <algorithm>
#include <memory>
#include <utility>

#include <CGAL/license/Boolean_set_operations_2.h>

#include <CGAL/disable_warnings.h>

#include <CGAL/basic.h>
#include <CGAL/Object.h>
#include <CGAL/enum.h>
#include <CGAL/iterator.h>
#include <CGAL/Arrangement_on_surface_2.h>

#include <CGAL/Arr_overlay_2.h>
#include <CGAL/Arr_do_intersect_overlay_2.h>
#include <CGAL/Boolean_set_operations_2/Gps_do_intersect_functor.h>
#include <CGAL/Boolean_set_operations_2/Gps_intersection_functor.h>
#include <CGAL/Boolean_set_operations_2/Gps_join_functor.h>
#include <CGAL/Boolean_set_operations_2/Gps_difference_functor.h>
#include <CGAL/Boolean_set_operations_2/Gps_sym_diff_functor.h>
#include <CGAL/Boolean_set_operations_2/Gps_merge.h>
#include <CGAL/Boolean_set_operations_2/Gps_polygon_simplifier.h>
#include <CGAL/Boolean_set_operations_2/Ccb_curve_iterator.h>
#include <CGAL/Union_find.h>

/*! \file Gps_on_surface_base_2.h
 * \brief  A class that allows Boolean set operations.
 * This class is the base class for General_polygon_set_on_surface_2 and
 * receives extra template parameter which allows different validation
 * policies. If you do not want validation then use the default validation
 * policy. A different validation policy example can be found in
 * General_polygon_set_on_surface_2.
 */

namespace CGAL {

namespace Boolean_set_operation_2_internal {

struct NoValidationPolicy {
  /*! is_valid - Checks if a Traits::Polygon_2 OR
   * Traits::Polygon_with_holes_2 are valid.
   * In this validation policy we do NOT do anything.
   */
  template <typename Polygon, typename Traits>
  inline static void is_valid(const Polygon&, const Traits&) {}
};

}

/*! `General_polygon_set_on_surface_2` class is the base class for
 * `General_polygon_set_on_surface_2` and receives extra template parameter
 * which allows different validation policies. If you do not want validation
 * then use the default validation policy. A different validation policy example
 * can be found in General_polygon_set_on_surface_2.
 */
template <typename Traits_, typename TopTraits_,
          typename ValidationPolicy = Boolean_set_operation_2_internal::NoValidationPolicy>
class Gps_on_surface_base_2 {
public:
  using Traits_2 = Traits_;
  using Topology_traits = TopTraits_;
  using Polygon_2 = typename Traits_2::Polygon_2;
  using Polygon_with_holes_2 = typename Traits_2::Polygon_with_holes_2;
  using Arrangement_on_surface_2 = CGAL::Arrangement_on_surface_2<Traits_2, Topology_traits>;
  using Size = typename Arrangement_on_surface_2::Size;

private:
  using Aos_2 = Arrangement_on_surface_2;

  using Self = Gps_on_surface_base_2<    Traits_2, Topology_traits, ValidationPolicy>;
  using Point_2 = typename Traits_2::Point_2;
  using X_monotone_curve_2 = typename Traits_2::X_monotone_curve_2;

  using GP_Holes_const_iterator = typename Polygon_with_holes_2::Hole_const_iterator;
  using Curve_const_iterator = typename Traits_2::Curve_const_iterator;
  using Compare_endpoints_xy_2 = typename Traits_2::Compare_endpoints_xy_2;
  using Construct_opposite_2 = typename Traits_2::Construct_opposite_2;

  using Face_const_iterator = typename Aos_2::Face_const_iterator;
  using Halfedge_const_iterator = typename Aos_2::Halfedge_const_iterator;
  using Vertex_const_iterator = typename Aos_2::Vertex_const_iterator;
  using Edge_const_iterator = typename Aos_2::Edge_const_iterator;
  using Outer_ccb_const_iterator = typename Aos_2::Outer_ccb_const_iterator;
  using Inner_ccb_const_iterator = typename Aos_2::Inner_ccb_const_iterator;
  using Ccb_halfedge_const_circulator = typename Aos_2::Ccb_halfedge_const_circulator;
  using Face_iterator = typename Aos_2::Face_iterator;
  using Halfedge_iterator = typename Aos_2::Halfedge_iterator;
  using Vertex_iterator = typename Aos_2::Vertex_iterator;
  using Edge_iterator = typename Aos_2::Edge_iterator;
  using Outer_ccb_iterator = typename Aos_2::Outer_ccb_iterator;
  using Inner_ccb_iterator = typename Aos_2::Inner_ccb_iterator;
  using Ccb_halfedge_circulator = typename Aos_2::Ccb_halfedge_circulator;
  using Face_handle = typename Aos_2::Face_handle;
  using Halfedge_handle = typename Aos_2::Halfedge_handle;
  using Vertex_handle = typename Aos_2::Vertex_handle;

  using Face_const_handle = typename Aos_2::Face_const_handle;
  using Halfedge_const_handle = typename Aos_2::Halfedge_const_handle;
  using Vertex_const_handle = typename Aos_2::Vertex_const_handle;

  using Halfedge_around_vertex_const_circulator = typename Aos_2::Halfedge_around_vertex_const_circulator;
  using Vertices = std::vector<Vertex_handle>;
  using Arr_entry = std::pair<Aos_2*, Vertices*>;

  using Point_location = typename Arrangement_on_surface_2::Topology_traits::Default_point_location_strategy;

public:
  /*! a shared pointer to the (immutable) geometry traits. */
  using Shared_geometry_traits = std::shared_ptr<const Traits_2>;

protected:
  // The traits, shared with the arrangements of the set and of its copies. Traits given by reference are copied.
  Shared_geometry_traits m_traits;


  Aos_2* m_arr;         // the underlying arrangement
  Vertices* m_vertices; // sorted vertices

public:
  // constructs default
  Gps_on_surface_base_2() :
    m_traits(std::make_shared<Traits_2>()),
    m_arr(new Aos_2(m_traits))
  {}


  // constructs with a shared traits object; the set (co-)owns the traits
  explicit Gps_on_surface_base_2(Shared_geometry_traits tr) :
    m_traits(std::move(tr)),
    m_arr(new Aos_2(m_traits))
  {}

  // constructs with traits object; the set keeps a copy of the traits;
  // deprecated, pass a shared pointer to the traits instead
  CGAL_DEPRECATED_MSG("pass a shared pointer to the geometry traits instead")
  Gps_on_surface_base_2(const Traits_2& tr) :
    m_traits(std::make_shared<Traits_2>(tr)),
    m_arr(new Aos_2(m_traits))
  {}

  // copy constructs; the copy shares the traits (with its arrangement, a copy of the arrangement of the other set)
  Gps_on_surface_base_2(const Self& ps) :
    m_traits(ps.m_traits),
    m_arr(new Aos_2(*(ps.m_arr)))
  {}

  // assigns
  Gps_on_surface_base_2& operator=(const Self& ps) {
    if (this == &ps) return (*this);

    delete m_arr;
    m_traits = ps.m_traits;
    m_arr = new Aos_2(*(ps.m_arr));
    return (*this);
  }

  // constructs
  explicit Gps_on_surface_base_2(const Polygon_2& pgn) :
    m_traits(std::make_shared<Traits_2>()),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _insert(pgn, *m_arr);
  }

  // constructs from a polygon and a shared traits object
  Gps_on_surface_base_2(const Polygon_2& pgn, Shared_geometry_traits tr) :
    m_traits(std::move(tr)),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _insert(pgn, *m_arr);
  }

  // constructs from a polygon and a traits object; deprecated, pass a shared pointer to the traits instead
  CGAL_DEPRECATED_MSG("pass a shared pointer to the geometry traits instead")
  explicit Gps_on_surface_base_2(const Polygon_2& pgn, const Traits_2& tr) :
    m_traits(std::make_shared<Traits_2>(tr)),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _insert(pgn, *m_arr);
  }

  // constructs
  explicit Gps_on_surface_base_2(const Polygon_with_holes_2& pgn_with_holes) :
    m_traits(std::make_shared<Traits_2>()),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn_with_holes,*m_traits);
    _insert(pgn_with_holes, *m_arr);
  }

  // constructs from a polygon with holes and a shared traits object
  Gps_on_surface_base_2(const Polygon_with_holes_2& pgn_with_holes, Shared_geometry_traits tr) :
    m_traits(std::move(tr)),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn_with_holes, *m_traits);
    _insert(pgn_with_holes, *m_arr);
  }

  // constructs from a polygon with holes and a traits object; deprecated, pass a shared pointer to the traits instead
  CGAL_DEPRECATED_MSG("pass a shared pointer to the geometry traits instead")
  explicit Gps_on_surface_base_2(const Polygon_with_holes_2& pgn_with_holes,
                                 const Traits_2& tr) :
    m_traits(std::make_shared<Traits_2>(tr)),
    m_arr(new Aos_2(m_traits)) {
    ValidationPolicy::is_valid(pgn_with_holes,*m_traits);
    _insert(pgn_with_holes, *m_arr);
  }

protected:
  // constructs given an arrangement, which the set adopts; the set shares the traits of the arrangement
  Gps_on_surface_base_2(Aos_2* arr) :
    m_traits(arr->shared_geometry_traits()),
    m_arr(arr)
   {}

public:
  // destructs
  virtual ~Gps_on_surface_base_2() { delete m_arr; }

  void simplify(const Polygon_2& pgn, Polygon_with_holes_2& res) {
    using Simplifier = Gps_polygon_simplifier<Aos_2>;

    Aos_2* arr = new Aos_2();

    Simplifier simp(*arr, m_traits);
    simp.simplify(pgn);
    _remove_redundant_edges(arr);
    Self gps(arr);
    gps._reset_faces();

    using OutputItr = Oneset_iterator<Polygon_with_holes_2>;
    OutputItr oi (res);
    gps.polygons_with_holes(oi);
  }

  // inserts a simple polygon
  void insert(const Polygon_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _insert(pgn, *m_arr);
  }

  // inserts a polygon with holes
  void insert(const Polygon_with_holes_2& pgn_with_holes) {
    ValidationPolicy::is_valid(pgn_with_holes, *m_traits);
    _insert(pgn_with_holes, *m_arr);
  }

  // inserts a range of polygons that can be either simple polygons
  // or polygons with holes
  // precondition: the polygons are disjoint and simple
  template <typename PolygonIterator>
  void insert(PolygonIterator pgn_begin, PolygonIterator pgn_end);

  // inserts two ranges of : the first one for simple polygons,
  // the second one for polygons with holes
  // precondition: the first range is disjoint simple polygons
  //               the second range is disjoint polygons with holes
  template <typename PolygonIterator, typename PolygonWithHolesIterator>
  void insert(PolygonIterator pgn_begin, PolygonIterator pgn_end,
              PolygonWithHolesIterator pgn_with_holes_begin,
              PolygonWithHolesIterator pgn_with_holes_end);

  // tests for intersection with a simple polygon
  bool do_intersect(const Polygon_2& pgn) const {
    ValidationPolicy::is_valid(pgn, *m_traits);
    Self other(pgn, m_traits);
    return do_intersect(other);
  }

  // tests for intersection with a polygon with holes
  bool do_intersect(const Polygon_with_holes_2& pgn_with_holes) const {
    ValidationPolicy::is_valid(pgn_with_holes, *m_traits);
    Self other(pgn_with_holes, m_traits);
    return do_intersect(other);
  }

  // tests for intersection with another Gps_on_surface_base_2 object
  bool do_intersect(const Self& other) const {
    if (this->is_empty() || other.is_empty()) return false;
    if (this->is_plane() || other.is_plane()) return true;
    Aos_2 res_arr;
    Gps_do_intersect_functor<Aos_2> func;
    if (do_intersect_overlay(*m_arr, *(other.m_arr), res_arr, func)) return true;
    return func.found_reg_intersection();
  }

  // intersects with a simple polygon
  void intersection(const Polygon_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _intersection(pgn);
  }

  // intersects with a polygon with holes
  void intersection(const Polygon_with_holes_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _intersection(pgn);
  }

  // intersects with another Gps_on_surface_base_2 object
  void intersection(const Self& other) { _intersection(other); }

  void intersection(const Self& gps1, const Self& gps2) {
    this->clear();
    _intersection(*(gps1.m_arr), *(gps2.m_arr), *(this->m_arr));
  }

  // joins with a simple polygon
  void join(const Polygon_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _join(pgn);
  }

  // joins with a polygon with holes
  void join(const Polygon_with_holes_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _join(pgn);
  }

  // joins with another Gps_on_surface_base_2 object
  void join(const Self& other) { _join(other); }

  void join(const Self& gps1, const Self& gps2) {
    this->clear();
    _join(*(gps1.m_arr), *(gps2.m_arr), *(this->m_arr));
  }

  // computes the difference with a simple polygon
  void difference(const Polygon_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _difference(pgn);
  }

  // computes the difference with a polygon with holes
  void difference(const Polygon_with_holes_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _difference(pgn);
  }

  // computes the difference with another Gps_on_surface_base_2 object
  void difference(const Self& other) { _difference(other); }

  void difference(const Self& gps1, const Self& gps2) {
    this->clear();
    _difference(*(gps1.m_arr), *(gps2.m_arr), *(this->m_arr));
  }

  // computes the symmetric_difference with a simple polygon
  void symmetric_difference(const Polygon_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _symmetric_difference(pgn);
  }

  // computes the symmetric_difference with a polygon with holes
  void symmetric_difference(const Polygon_with_holes_2& pgn) {
    ValidationPolicy::is_valid(pgn, *m_traits);
    _symmetric_difference(pgn);
  }

  // computes the symmetric_difference with another Gps_on_surface_base_2 object
  void symmetric_difference(const Self& other) { _symmetric_difference(other); }

  void symmetric_difference(const Self& gps1, const Self& gps2) {
    this->clear();
    _symmetric_difference(*(gps1.m_arr), *(gps2.m_arr), *(this->m_arr));
  }

  void complement() { this->_complement(m_arr); }

  void complement(const Self& other) {
    *(this->m_arr) = *(other.m_arr);
    this->complement();
  }

  void fix_curves_direction() { _fix_curves_direction(*m_arr); }

  Size number_of_polygons_with_holes() const;

  // Traits_2& traits() { return *m_traits; }

  const Traits_2& traits() const { return *m_traits; }

  // We have to check that all the faces of an empty arrangement are not
  // contained in the polygon set (there can be several faces in an empty
  // arrangement, dependent on the topology traits.
  // The point is that if the arrangement is "empty" (meaning that no curve
  // or point were inserted and that it is in its original state) then
  // all the faces (created by the topology traits) should have the same
  // result for contained() --- from Boolean operations point of view there
  // can not be an empty arrangement which has several faces with different
  // attributes.
  bool is_empty() const { return this->_is_empty(m_arr); }

  bool _is_empty(Aos_2* arr) const
  { return (arr->is_empty() && ! arr->faces_begin()->contained()); }

  bool is_plane() const {
    // Same comment as in "is_empty" above, just with adjustments.
    return (m_arr->is_empty() &&  m_arr->faces_begin()->contained());
  }

  void clear() { m_arr->clear(); }

  Oriented_side oriented_side(const Point_2& q) const {
    Point_location pl(*m_arr);

    Object obj = pl.locate(q);
    Face_const_iterator f;
    if (CGAL::assign(f, obj)) {
      if (f->contained()) return ON_POSITIVE_SIDE;
      return ON_NEGATIVE_SIDE ;
    }
    return ON_ORIENTED_BOUNDARY ;
  }

  Oriented_side oriented_side(const Polygon_2& pgn) const {
    ValidationPolicy::is_valid(pgn, *m_traits);
    Self other(pgn);
    return (oriented_side(other));
  }

  Oriented_side oriented_side(const Polygon_with_holes_2& pgn) const {
    ValidationPolicy::is_valid(pgn, *m_traits);
    Self other(pgn);
    return (oriented_side(other));
  }

  Oriented_side oriented_side(const Self& other) const {
    if (this->is_empty() || other.is_empty()) return ON_NEGATIVE_SIDE;
    if (this->is_plane() || other.is_plane()) return ON_POSITIVE_SIDE;

    Aos_2 res_arr;
    Gps_do_intersect_functor<Aos_2> func;
    overlay(*m_arr, *(other.m_arr), res_arr, func);
    if (func.found_reg_intersection()) return ON_POSITIVE_SIDE;
    if (func.found_boundary_intersection()) return ON_ORIENTED_BOUNDARY;
    return ON_NEGATIVE_SIDE;
  }

  // obtains the location of the query point
  bool locate(const Point_2& q, Polygon_with_holes_2& pgn) const;

  /*! obtains a const reference to the underlying arrangement
   * \return the underlying arrangement.
   */
  const Aos_2& arrangement() const { return *m_arr; }

  /*! obtains a reference to the underlying arrangement
   * \return the underlying arrangement.
   */
  Aos_2& arrangement() { return *m_arr; }

protected:
  bool _is_valid(Aos_2& arr) {
    if (! CGAL::is_valid(arr)) return false;

    Compare_endpoints_xy_2 cmp_endpoints =
      m_traits->compare_endpoints_xy_2_object();

    for (auto eci = arr.edges_begin(); eci != arr.edges_end(); ++eci) {
      Halfedge_const_handle he = eci;
      if (he->face() == he->twin()->face()) return false;
      if (he->face()->contained() == he->twin()->face()->contained()) return false;

      const X_monotone_curve_2& cv = he->curve();
      const bool is_cont = he->face()->contained();
      const Comparison_result he_res =
        ((Arr_halfedge_direction)he->direction() == ARR_LEFT_TO_RIGHT) ?
        SMALLER : LARGER;
      const bool has_same_dir = (cmp_endpoints(cv) == he_res);

      if ((is_cont && !has_same_dir) || (!is_cont && has_same_dir)) return false;
    }
    return true;
  }

public:
  //
  bool is_valid() { return _is_valid(*this->m_arr); }

  // obtains the simple polygons, takes O(n)
  template <typename OutputIterator>
  OutputIterator polygons_with_holes(OutputIterator out) const;

  // tests for intersection of a range of polygons
  template <typename InputIterator>
  bool do_intersect(InputIterator begin, InputIterator end, std::size_t k = 5) {
    Self other(*this);
    return other._do_intersect(begin, end, k);
  }

  // intersects a range of polygons
  template <typename InputIterator>
  inline bool _do_intersect(InputIterator begin, InputIterator end, std::size_t k) {
    // m_vertices = new Vertices;
    // sort_vertices(*m_arr, *m_vertices);
    // Do_intersect_merge<Aos_2> do_intersect_merge;
    // auto res = do_intersect_divide_and_conquer2(begin, end, k, do_intersect_merge);
    // delete m_vertices;
    // if (res) return res;
    // remove_redundant_edges();
    // _reset_faces();
    // return is_empty();

    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (auto it = begin; it != end; ++it, ++i) {
      ValidationPolicy::is_valid((*it), *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*it, *(arr_vec[i].first));
    }

    Do_intersect_merge<Aos_2> do_intersect_merge;
    auto res = do_intersect_divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, do_intersect_merge);

    // The resulting arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
    if (res) {
      for (std::size_t i = 1; i < arr_vec.size(); ++i) {
        if (arr_vec[i].first) delete arr_vec[i].first;
        if (arr_vec[i].second) delete arr_vec[i].second;
      }
      return res;
    }

    _remove_redundant_edges(arr_vec[0].first);
    _reset_faces(arr_vec[0].first);
    return ! _is_empty(arr_vec[0].first);
  }

  //!
  template <typename InputIterator1, typename InputIterator2>
  bool do_intersect(InputIterator1 begin1, InputIterator1 end1,
                    InputIterator2 begin2, InputIterator2 end2,
                    std::size_t k = 5) {
    Self other(*this);
    return other._do_intersect(begin1, end1, begin2, end2, k);
  }

  //!
  template <typename InputIterator1, typename InputIterator2>
  bool _do_intersect(InputIterator1 begin1, InputIterator1 end1,
                     InputIterator2 begin2, InputIterator2 end2,
                     std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin1, end1) + std::distance(begin2, end2) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (auto itr1 = begin1; itr1 != end1; ++itr1, ++i) {
      ValidationPolicy::is_valid(*itr1, *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr1, *(arr_vec[i].first));
    }

    for (auto itr2 = begin2; itr2 != end2; ++itr2, ++i) {
      ValidationPolicy::is_valid(*itr2,*m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr2, *(arr_vec[i].first));
    }

    Do_intersect_merge<Aos_2> do_intersect_merge;
    auto res = do_intersect_divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, do_intersect_merge);

    // The resulting arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
    if (res) {
      for (std::size_t i = 1; i < arr_vec.size(); ++i) {
        if (arr_vec[i].first) delete arr_vec[i].first;
        if (arr_vec[i].second) delete arr_vec[i].second;
      }
      return res;
    }

    _remove_redundant_edges(arr_vec[0].first);
    _reset_faces(arr_vec[0].first);
    return ! _is_empty(arr_vec[0].first);
  }

  // joins a range of polygons
  template <typename InputIterator>
  void join(InputIterator begin, InputIterator end, std::size_t k = 5) {
    typename std::iterator_traits<InputIterator>::value_type pgn;
    this->join(begin, end, pgn, k);
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  // joins a range of simple polygons
  // 5 is the magic number in which we switch to a sweep-based algorithm
  // instead of a D&C algorithm. This point should be further studies, as
  // it is hard to believe that this is the best value for all applications.
  template <typename InputIterator>
  inline void join(InputIterator begin, InputIterator end, Polygon_2&,
                   std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);

    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;
    for (InputIterator itr = begin; itr != end; ++itr, ++i) {
      ValidationPolicy::is_valid((*itr), *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Join_merge<Aos_2> join_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, join_merge);

    //the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  // joins a range of polygons with holes (see previous comment about k=5).
  template <typename InputIterator>
  inline void join(InputIterator begin, InputIterator end,
                   Polygon_with_holes_2&, std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;

    std::size_t i = 1;
    for (InputIterator itr = begin; itr!=end; ++itr, ++i) {
      ValidationPolicy::is_valid((*itr), *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Join_merge<Aos_2> join_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, join_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  // (see previous comment about k=5).
  template <typename InputIterator1, typename InputIterator2>
  inline void join(InputIterator1 begin1, InputIterator1 end1,
                   InputIterator2 begin2, InputIterator2 end2,
                   std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin1, end1) + std::distance(begin2, end2) + 1);

    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator1 itr1 = begin1; itr1 != end1; ++itr1, ++i) {
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr1, *(arr_vec[i].first));
    }

    for (InputIterator2 itr2 = begin2; itr2 != end2; ++itr2, ++i) {
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr2, *(arr_vec[i].first));
    }

    Join_merge<Aos_2> join_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, join_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  // intersects a range of polygins (see previous comment about k=5).
  template <typename InputIterator>
  inline void intersection(InputIterator begin, InputIterator end,
                           std::size_t k = 5) {
    typename std::iterator_traits<InputIterator>::value_type pgn;
    this->intersection(begin, end, pgn, k);
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  // intersects a range of simple polygons
  template <typename InputIterator>
  inline void intersection(InputIterator begin, InputIterator end,
                           Polygon_2&, std::size_t k) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator itr = begin; itr != end; ++itr, ++i) {
      ValidationPolicy::is_valid((*itr), *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Intersection_merge<Aos_2> intersection_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, intersection_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  // intersects a range of polygons with holes
  template <typename InputIterator>
  inline void intersection(InputIterator begin, InputIterator end,
                           Polygon_with_holes_2&, std::size_t k) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator itr = begin; itr != end; ++itr, ++i) {
      ValidationPolicy::is_valid((*itr), *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Intersection_merge<Aos_2> intersection_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, intersection_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  template <typename InputIterator1, typename InputIterator2>
  inline void intersection(InputIterator1 begin1, InputIterator1 end1,
                           InputIterator2 begin2, InputIterator2 end2,
                           std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin1, end1) + std::distance(begin2, end2) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator1 itr1 = begin1; itr1 != end1; ++itr1, ++i) {
      ValidationPolicy::is_valid(*itr1, *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr1, *(arr_vec[i].first));
    }

    for (InputIterator2 itr2 = begin2; itr2 != end2; ++itr2, ++i) {
      ValidationPolicy::is_valid(*itr2,*m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr2, *(arr_vec[i].first));
    }

    Intersection_merge<Aos_2> intersection_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, intersection_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  // computes the symmetric_difference of a range of polygons (similar to xor)
  // (see previous comment about k=5).
  template <typename InputIterator>
    inline void symmetric_difference(InputIterator begin, InputIterator end,
                                     std::size_t k = 5) {
    typename std::iterator_traits<InputIterator>::value_type pgn;
    this->symmetric_difference(begin, end, pgn, k);
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  // intersect a range of simple polygons (see previous comment about k=5).
  template <typename InputIterator>
  inline void symmetric_difference(InputIterator begin, InputIterator end,
                                   Polygon_2&, std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator itr = begin; itr!=end; ++itr, ++i) {
      ValidationPolicy::is_valid(*itr,*m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Xor_merge<Aos_2> xor_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, xor_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  // intersects a range of polygons with holes (see previous comment about k=5).
  template <typename InputIterator>
  inline void symmetric_difference(InputIterator begin, InputIterator end,
                                   Polygon_with_holes_2&, std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin, end) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator itr = begin; itr != end; ++itr, ++i) {
      ValidationPolicy::is_valid(*itr,*m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr, *(arr_vec[i].first));
    }

    Xor_merge<Aos_2> xor_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, xor_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
  }

  // (see previous comment about k=5).
  template <typename InputIterator1, typename InputIterator2>
  inline void symmetric_difference(InputIterator1 begin1, InputIterator1 end1,
                                   InputIterator2 begin2, InputIterator2 end2,
                                   std::size_t k = 5) {
    std::vector<Arr_entry> arr_vec(std::distance(begin1, end1) + std::distance(begin2, end2) + 1);
    arr_vec[0].first = this->m_arr;
    std::size_t i = 1;

    for (InputIterator1 itr1 = begin1; itr1 != end1; ++itr1, ++i) {
      ValidationPolicy::is_valid(*itr1, *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr1, *(arr_vec[i].first));
    }

    for (InputIterator2 itr2 = begin2; itr2 != end2; ++itr2, ++i) {
      ValidationPolicy::is_valid(*itr2, *m_traits);
      arr_vec[i].first = new Aos_2(m_traits);
      _insert(*itr2, *(arr_vec[i].first));
    }

    Xor_merge<Aos_2> xor_merge;
    _divide_and_conquer(0, arr_vec.size() - 1, arr_vec, k, xor_merge);

    // the result arrangement is at index 0
    this->m_arr = arr_vec[0].first;
    delete arr_vec[0].second;
    this->remove_redundant_edges();
    this->_reset_faces();
  }

  static void construct_polygon(Ccb_halfedge_const_circulator ccb,
                                Polygon_2& pgn, const Traits_2* tr);

  bool is_hole_of_face(Face_const_handle f, Halfedge_const_handle he) const;

  Ccb_halfedge_const_circulator
  get_boundary_of_polygon(Face_const_iterator f) const;

  void remove_redundant_edges() { this->_remove_redundant_edges(m_arr); }

protected:
  bool is_redundant(Halfedge_handle he)
  { return he->face()->contained() == he->twin()->face()->contained(); }

  typename Aos_2::Dcel::Halfedge*
  _halfedge(Halfedge_handle h) { return &(*h); }

  void set_flag_of_halfedges_of_final_argt(Halfedge_handle h, int flag) {
    Halfedge_handle start = h;
    do {
      h->set_flag(flag);
      h = h->next();
      while (is_redundant(h)) h = h->twin()->next();
    } while (start != h);
  }

  void _remove_redundant_edges(Aos_2* arr) {
    using Dcel = typename Aos_2::Dcel;
    using Vertex = typename Dcel::Vertex;
    using Halfedge = typename Dcel::Halfedge;
    using Face = typename Dcel::Face;

    // const integer for handling the status of halfedges
    // during the flooding algorithm to tag halfedges as
    // on an inner or outer ccb in the final arrangement
    static const int ON_INNER_CCB = 0;
    static const int ON_OUTER_CCB = 1;
    static const int NOT_VISITED = -1;
    static const int NEW_CCB_ASSIGNED = 2;

    // Consider the faces incident to a redundant edge and use a union-find
    // algorithm to group faces in set that will be merged by the removal
    // of redundant edges. Then only the master of the set will be kept.
    // Here we also collect edges that needs to be removed.
    using UF_faces = Union_find<Face*>;
    std::vector<typename UF_faces::handle> face_handles;
    UF_faces uf_faces;
    std::vector<Halfedge*> edges_to_remove;
    bool all_edges_are_redundant = true;

    for (auto itr = arr->edges_begin(); itr != arr->edges_end(); ++itr) {
      Halfedge_handle he = itr;
      he->set_flag(NOT_VISITED);
      he->twin()->set_flag(NOT_VISITED);

      // put in the same set faces that will be merged when removing redundant edges
      if (is_redundant(he)) {
        Face* f1 = &(*he->face());
        Face* f2 = &(*he->twin()->face());
        if (f1->id_not_set()){
          f1->set_id(face_handles.size());
          face_handles.push_back(uf_faces.make_set(f1));
        }
        if (f2->id_not_set()){
          f2->set_id(face_handles.size());
          face_handles.push_back(uf_faces.make_set(f2));
        }

        uf_faces.unify_sets(face_handles[f1->id()], face_handles[f2->id()]);
        edges_to_remove.push_back(_halfedge(he));
      }
      else
        all_edges_are_redundant = false;
    }
    // the code in this function assumes there is only one unbounded face
    // (in the if below and in the part to keep the unbounded face even if
    //  not the master of its set)
    CGAL_assertion(std::distance(arr->unbounded_faces_begin(), arr->unbounded_faces_end()) == 1);
    if (all_edges_are_redundant) {
      bool is_contained = arr->unbounded_faces_begin()->contained();
      arr->clear();
      arr->unbounded_faces_begin()->set_contained(is_contained);
      return;
    }

    // nothing needs to be done
    if (edges_to_remove.empty() ) return;

    // Start tagging ccbs
    // For all halfedge that is part of a face that will be subject to a merge
    // due to the removal of redundant edges, we now flag whether the halfedge
    // will be part of an outer ccb or an inner ccb in the final arrangement
    // (i.e. the arrangement after the removal of redundant edges).
    // We use the following invariant:
    //  - a halfedge on an inner ccb will be on an inner ccb in the final argt
    //  - the twin of a halfedge on an inner ccb will be on an outer ccb in the final argt
    //  - there is only one outer ccb per bounded face
    //  - the unbounded face has no ccb

    // first collect all non-redundant halfedges
    std::vector<Halfedge_handle> halfedges_that_was_on_an_outer_ccb;

    // bitset indicating if the outer_ccb of a face was already set
    std::vector<bool> face_outer_ccb_set(face_handles.size(), false);
    for (auto itr = arr->halfedges_begin(); itr != arr->halfedges_end(); ++itr) {
      Halfedge_handle h = itr;
      if (is_redundant(h)) {
        // mark redundant edges as we will reuse ccb, thus breaking the function is_redundant()
        // needed for "update halfedge ccb pointers"
        h->set_flag(NEW_CCB_ASSIGNED);
        h->twin()->set_flag(NEW_CCB_ASSIGNED);
      }
      else {
        // tag halfedges of modified faces that are on an inner ccb
        // or twin of a halfedge on an inner ccb.
        if (h->flag() != NOT_VISITED) continue;
        if(h->is_on_inner_ccb()) {
          //visit inner ccb of h in the final arrangement
          if (! h->face()->id_not_set())
            set_flag_of_halfedges_of_final_argt(h,ON_INNER_CCB);
          CGAL_assertion(h->twin()->is_on_outer_ccb());
          if (h->twin()->flag() != NOT_VISITED || h->twin()->face()->id_not_set()) continue;
          //visit outer ccb of h in the final arrangement
          set_flag_of_halfedges_of_final_argt(h->twin(), ON_OUTER_CCB);
          std::size_t master_id = (*uf_faces.find(face_handles[h->twin()->face()->id()]))->id();
          face_outer_ccb_set[master_id] = true;
        }
        else {
          if (! h->face()->id_not_set())
            halfedges_that_was_on_an_outer_ccb.push_back(h);
        }
      }
    }

    bool something_was_updated;
    // iterative step to propagate changes layer by layer
    do {
      something_was_updated = false;
      // update the bitset using the bit value of the master set
      // and also set the bit of the unbounded cc to 1 (as it has no unbounded ccb)
      for (auto it = uf_faces.begin(), it_end = uf_faces.end(); it != it_end; ++it) {
        if (face_outer_ccb_set[(*it)->id()]) continue;
        typename UF_faces::handle master = uf_faces.find(it);
        //remove faces that are not the master of their set (but the unbounded face)
        if ((*it)->is_unbounded())
          face_outer_ccb_set[(*master)->id()] = true;
        if (master != it)
          face_outer_ccb_set[(*it)->id()] = face_outer_ccb_set[(*master)->id()];
      }

      // update halfedge flag according to the flag of the twin halfedge
      // or if the outer ccb of the cc was set
      for (Halfedge_handle h : halfedges_that_was_on_an_outer_ccb) {
        if (h->flag() != NOT_VISITED) continue;
        std::size_t face_master_id = (*uf_faces.find(face_handles[h->face()->id()]))->id();
        if (h->twin()->flag() == ON_INNER_CCB){
          set_flag_of_halfedges_of_final_argt(h, ON_OUTER_CCB);
          face_outer_ccb_set[face_master_id] = true;
          something_was_updated = true;
        }
        else {
          if (face_outer_ccb_set[face_master_id]) {
            set_flag_of_halfedges_of_final_argt(h, ON_INNER_CCB);
            something_was_updated = true;
          }
        }
      }
    }
    while (something_was_updated);
    // last loop, if some tags are not set it means that they are the only ccb
    // of the face and that they have to be the outer ccb
    for (Halfedge_handle h : halfedges_that_was_on_an_outer_ccb) {
      if (h->flag() != NOT_VISITED) continue;
      std::size_t face_master_id = (*uf_faces.find(face_handles[h->face()->id()]))->id();
      set_flag_of_halfedges_of_final_argt(h, ON_OUTER_CCB);
      face_outer_ccb_set[face_master_id] = true;
    }
    // at this position there might be some bits in face_outer_ccb_set not set
    // but they are corresponding to the unbounded face
    // End tagging ccbs

    // update the next/prev relationship around vertices kept incident
    // to at least one edge to remove. We link non redundant halfedges together.
    //We also collect vertices to remove at the same time.
    std::vector<Vertex*> vertices_to_remove;
    for (auto vi = arr->vertices_begin(), vi_end = arr->vertices_end(); vi != vi_end; ++vi) {
      Vertex* v_ptr = &(*vi);
      Halfedge_handle h_start = vi->incident_halfedges();
      Halfedge_handle h = h_start;

      std::vector<Halfedge_handle> non_redundant_edges;
      bool found_no_redundant = true;
      do {
        if (! is_redundant(h)) non_redundant_edges.push_back(h);
        else found_no_redundant = false;
        h = h->next()->twin();
      } while (h != h_start);

      // if only redundant edges are incident to the vertex, then the
      // vertex will be removed and nothing needs to be done.
      if (non_redundant_edges.empty()) {
        vertices_to_remove.push_back(v_ptr);
        continue;
      }
      //if the vertex neighbor is already correct, then continue
      if (found_no_redundant) continue;

      std::size_t nb_edges=non_redundant_edges.size();
      CGAL_assertion(nb_edges >= 2);

      non_redundant_edges.push_back(non_redundant_edges.front());

      //update vertex halfedge
      v_ptr->set_halfedge(_halfedge(non_redundant_edges.back()));
      for (std::size_t i = 0; i < nb_edges; ++i) {
        Halfedge_handle h1 = non_redundant_edges[i];
        Halfedge_handle h2 = non_redundant_edges[i+1];
        if ( h1->next()->twin() != h2)
          _halfedge(h1)->set_next(_halfedge(h2->twin()));
      }
    }

    //collect faces to remove and update unbounded face flag
    std::vector<Face*> faces_to_remove;
    std::vector<typename Dcel::Outer_ccb*> outer_ccbs_to_remove;
    std::vector<typename Dcel::Inner_ccb*> inner_ccbs_to_remove;
    for (typename UF_faces::iterator it = uf_faces.begin(), it_end = uf_faces.end(); it != it_end; ++it) {
      typename UF_faces::handle master = uf_faces.find(it);
      //remove faces that are not the master of their set (but the unbounded face)
      if (master != it) {
        // force to keep the unbounded face
        if ((*it)->is_unbounded()) {
          face_handles[(*master)->id()] = it;
          faces_to_remove.push_back(*master);
        }
        else
          faces_to_remove.push_back(*it);
      }

      //collect for reuse/removal all inner and outer ccbs
      for (void* ptr : (*it)->_outer_ccbs())
        outer_ccbs_to_remove.push_back(static_cast<Halfedge*>(ptr)->outer_ccb());
      for (void* ptr : (*it)->_inner_ccbs())
        inner_ccbs_to_remove.push_back(static_cast<Halfedge*>(ptr)->inner_ccb());
      (*it)->_outer_ccbs().clear();
      (*it)->_inner_ccbs().clear();
    }

    // accessor for  low-level arrangement functionalities
    CGAL::Arr_accessor<Aos_2> accessor(*arr);
    // the face field of outer and inner ccb are used in the loop to access the old face a halfedge
    // used to contribute to. These two vectors are used to delay the association to the new face to
    // avoid overwriting a field that is still needed
    using Outer_ccb_and_face = std::pair<typename Dcel::Outer_ccb*, Face*>;
    using Inner_ccb_and_face = std::pair<typename Dcel::Inner_ccb*, Face*>;
    std::vector<Outer_ccb_and_face> outer_ccb_and_new_face_pairs;
    std::vector<Inner_ccb_and_face> inner_ccb_and_new_face_pairs;
    // update halfedge ccb pointers
    for (auto itr = arr->halfedges_begin(); itr != arr->halfedges_end(); ++itr) {
      Halfedge_handle h = itr;
      CGAL_assertion(h->face() != Face_handle());
      if (h->face()->id_not_set()) continue;
      CGAL_assertion(h->flag() != NOT_VISITED);

      // either a redundant edge or an edge of an already handled ccb
      if (h->flag() == NEW_CCB_ASSIGNED) continue;

      CGAL_assertion(h->flag() == ON_INNER_CCB || h->flag() == ON_OUTER_CCB);

      Face* f = &(*h->face());

      if (! f->id_not_set()) {
        // we use the master of the set as face, but we force to keep the unbounded face,
        // thus this hack
        f = *(face_handles[(*uf_faces.find(face_handles[f->id()]))->id()]);
        if (h->flag() == ON_INNER_CCB) {
          bool reuse_inner_ccb = ! inner_ccbs_to_remove.empty();
          typename Dcel::Inner_ccb* inner_ccb = ! reuse_inner_ccb ?
            accessor.new_inner_ccb() : inner_ccbs_to_remove.back();
          if ( reuse_inner_ccb ) inner_ccbs_to_remove.pop_back();

          Halfedge_handle hstart = h;
          do {
            _halfedge(h)->set_inner_ccb(inner_ccb);
            h->set_flag(NEW_CCB_ASSIGNED);
            h = h->next();
          } while (hstart != h);
          f->add_inner_ccb(inner_ccb,_halfedge(h));
          inner_ccb->set_halfedge(_halfedge(h));
          if (! reuse_inner_ccb) inner_ccb->set_face(f);
          else
            inner_ccb_and_new_face_pairs.push_back( std::make_pair(inner_ccb, f));
        }
        else {
          // create a new outer ccb if none is available
          typename Dcel::Outer_ccb* outer_ccb;
          if (!outer_ccbs_to_remove.empty()) {
            outer_ccb = outer_ccbs_to_remove.back();
            outer_ccbs_to_remove.pop_back();
          }
          else {
            outer_ccb = accessor.new_outer_ccb();
            outer_ccb->set_face(f);
          }
          Halfedge_handle hstart = h;
          do {
            _halfedge(h)->set_outer_ccb(outer_ccb);
            h->set_flag(NEW_CCB_ASSIGNED);
            h = h->next();
          } while (hstart != h);
          f->add_outer_ccb(outer_ccb,_halfedge(h));
          outer_ccb->set_halfedge(_halfedge(h));
          outer_ccb_and_new_face_pairs.push_back( std::make_pair(outer_ccb, f) );
        }
      }
    }

    // now set the new face for all ccbs
    for (Outer_ccb_and_face& ccb_and_face : outer_ccb_and_new_face_pairs)
      ccb_and_face.first->set_face(ccb_and_face.second);
    for (Inner_ccb_and_face& ccb_and_face : inner_ccb_and_new_face_pairs)
      ccb_and_face.first->set_face(ccb_and_face.second);

    //remove no longer used edges, vertices and faces
    accessor.delete_vertices(vertices_to_remove);
    accessor.delete_edges(edges_to_remove);
    accessor.delete_faces(faces_to_remove);
    accessor.delete_outer_ccbs(outer_ccbs_to_remove);
    accessor.delete_inner_ccbs(inner_ccbs_to_remove);

    for (auto fit = arr->faces_begin(), end = arr->faces_end(); fit != end; ++fit) {
      fit->reset_id(); // reset the id that will no longer be used for this face
    }
  }

  //!
  class Less_vertex_handle {
    typename Traits_2::Compare_xy_2 comp_xy;

  public:
    Less_vertex_handle(const typename Traits_2::Compare_xy_2& cmp) :
    comp_xy(cmp)
    {}

    bool operator()(Vertex_handle v1, Vertex_handle v2) const
    { return (comp_xy (v1->point(), v2->point()) == SMALLER); }
  };


  void _complement(Aos_2* arr) {
    for (Face_iterator fit = arr->faces_begin(); fit != arr->faces_end(); ++fit)
      fit->set_contained(!fit->contained());

    Construct_opposite_2 ctr_opp = m_traits->construct_opposite_2_object();
    for (Edge_iterator eit = arr->edges_begin(); eit != arr->edges_end(); ++eit) {
      Halfedge_handle he = eit;
      const X_monotone_curve_2& cv = he->curve();
      arr->modify_edge(he, ctr_opp(cv));
    }
  }

  // fixes the directions of the curves (given correct marked face)
  // it should be called mostly after  symmetric_difference.
  void _fix_curves_direction(Aos_2& arr) {
    Compare_endpoints_xy_2 cmp_endpoints =
      arr.geometry_traits()->compare_endpoints_xy_2_object();
    Construct_opposite_2 ctr_opp =
      arr.geometry_traits()->construct_opposite_2_object();

    for (Edge_iterator eit = arr.edges_begin(); eit != arr.edges_end(); ++eit) {
      Halfedge_handle he = eit;
      const X_monotone_curve_2& cv = he->curve();
      const bool is_cont = he->face()->contained();
      const Comparison_result he_res =
        ((Arr_halfedge_direction)he->direction() == ARR_LEFT_TO_RIGHT) ?
        SMALLER : LARGER;
      const bool has_same_dir = (cmp_endpoints(cv) == he_res);

      if ((is_cont && !has_same_dir) || (!is_cont && has_same_dir)) {
        arr.modify_edge(he, ctr_opp(cv));
      }
    }
  }

  //! Allocate, collect , and sort the vertex handles of the arrangements in the given interval
  void _build_sorted_vertices_vectors(std::size_t lower, std::size_t upper, std::vector<Arr_entry>& arr_vec) {
    Less_vertex_handle comp(m_traits->compare_xy_2_object());
    for (std::size_t i = lower; i < upper + 1; i++) {
      // Allocate a vector of handles to all vertices in the current arrangement.
      Aos_2* p_arr = arr_vec[i].first;
      arr_vec[i].second = new std::vector<Vertex_handle>;
      arr_vec[i].second->resize(p_arr->number_of_vertices());

      std::size_t j = 0;
      for (auto vit = p_arr->vertices_begin(); vit != p_arr->vertices_end(); ++vit) {
        (*(arr_vec[i].second))[j++] = vit;
      }

      // Sort the vector.
      std::sort(arr_vec[i].second->begin(), arr_vec[i].second->end(), comp);
    }
  }

  //! extracts and sorts the vertices
  void sort_vertices(Aos_2& arr, Vertices& vertices) {
    std::size_t j = 0;
    vertices.resize(arr.number_of_vertices());
    for (auto vit = arr.vertices_begin(); vit != arr.vertices_end(); ++vit) vertices[j++] = vit;

    // Sort the vector.
    Less_vertex_handle comp(m_traits->compare_xy_2_object());
    std::sort(vertices.begin(), vertices.end(), comp);
  }

  //! Divide & conquer
  template <typename Merge>
  void _divide_and_conquer(std::size_t lower, std::size_t upper,
                           std::vector<Arr_entry>& arr_vec,
                           std::size_t k, Merge merge_func) {
    // static int indent = 0;
    // std::cout << std::setw(indent) << "" << "D&C [" << lower << "," << upper << "," << k << "]\n";
    if ((upper - lower) < k) {
      // std::cout << std::setw(indent) << "" << "Merging [" << lower << "," << upper << "," << 1 << "]\n";
      _build_sorted_vertices_vectors(lower, upper, arr_vec);
      merge_func(lower, upper, 1, arr_vec);
      return;
    }

    auto sub_size = ((upper - lower + 1) / k);
    auto curr_lower = lower;

    for (std::size_t i = 0; i < k - 1; ++i, curr_lower += sub_size) {
      // indent += 2;
      _divide_and_conquer(curr_lower, curr_lower + sub_size-1, arr_vec, k, merge_func);
      // indent -= 2;
    }
    // indent += 2;
    _divide_and_conquer(curr_lower, upper, arr_vec, k, merge_func);
    // indent -= 2;
    // std::cout << std::setw(indent) << "" << "Merging [" << lower << "," <<  curr_lower << "," << sub_size << "]\n";
    merge_func(lower, curr_lower, sub_size, arr_vec);
  }

  /*! Divide & conquer tailored for the do_intersect() function.
   * It returns a Boolean value indicating whether an intersection in the
   * interiors of the curves have been detected. Also, it terminates
   * as a sson as such an intersection has been detected.
   */
  template <typename Merge>
  bool do_intersect_divide_and_conquer(std::size_t lower, std::size_t upper,
                                       std::vector<Arr_entry>& arr_vec,
                                       std::size_t k, Merge merge_func) {
    // static int indent = 0;
    // std::cout << std::setw(indent) << "" << "D&C [" << lower << "," << upper << "," << k << "]\n";
    if ((upper - lower) < k) {
      // std::cout << std::setw(indent) << "" << "Merging [" << lower << "," << upper << "," << 1 << "]\n";
      _build_sorted_vertices_vectors(lower, upper, arr_vec);
      return merge_func(lower, upper, 1, arr_vec);
    }

    auto sub_size = ((upper - lower + 1) / k);
    auto curr_lower = lower;

    for (std::size_t i = 0; i < k - 1; ++i, curr_lower += sub_size) {
      // indent += 2;
      auto res = do_intersect_divide_and_conquer(curr_lower, curr_lower + sub_size-1, arr_vec, k, merge_func);
      // indent -= 2;
      if (res) return res;
    }

    // indent += 2;
    auto res = do_intersect_divide_and_conquer(curr_lower, upper, arr_vec, k, merge_func);
    // indent -= 2;
    if (res) return res;

    // std::cout << std::setw(indent) << "" << "Merging [" << lower << "," <<  curr_lower << "," << sub_size << "]\n";
    return merge_func(lower, curr_lower, sub_size, arr_vec);
  }

  template <typename InputIterator, typename Merge>
  bool do_intersect_divide_and_conquer2(InputIterator begin, InputIterator end, std::size_t k, Merge merge) {
    std::vector<Arr_entry> arr_entries;
    arr_entries.reserve(k);
    arr_entries.resize(1);
    arr_entries[0].first = m_arr;
    arr_entries[0].second = m_vertices;
    std::size_t size = std::distance(begin, end);
    auto it = begin;
    while (it != end) {
      std::size_t num = (std::min)(size+1, k);
      arr_entries.resize(num);
      for (std::size_t i = 1; i < num; ++i) {
        // process pgn
        auto* p_arr = new Aos_2(m_traits);
        auto* p_vertices = new Vertices;
        ValidationPolicy::is_valid(*it, *m_traits);
        arr_entries[i].first = p_arr;
        arr_entries[i].second = p_vertices;
        _insert(*it++, *p_arr);
        sort_vertices(*p_arr, *p_vertices);
      }
      auto res = merge(arr_entries.begin(), arr_entries.end());
      for (std::size_t i = 1; i < num; ++i) {
        delete arr_entries[i].first;
        delete arr_entries[i].second;
      }
      if (res) {
        arr_entries.clear();
        return res;
      }
      arr_entries.resize(1);
      size -= (num-1);
    }
    m_arr = arr_entries[0].first;
    m_vertices = arr_entries[0].second;
    arr_entries.clear();
    return false;
  }

  // marks all faces as non-visited
  void _reset_faces() const { _reset_faces(m_arr); }

  void _reset_faces(Aos_2* arr) const {
    for (auto fit = arr->faces_begin(); fit != arr->faces_end(); ++fit)
      fit->set_visited(false);
  }

  void _insert(const Polygon_2& pgn, Aos_2& arr);

  // The function below is public because
  // are_holes_and_boundary_pairwise_disjoint of Gps_polygon_validation is
  // using it.
  // I have tried to define it as friend function, but with no success
  // (probably did something wrong with templates and friend.) Besides,
  // it was like this before I touched it, so I did not have the energy.
public:
  void _insert(const Polygon_with_holes_2& pgn, Aos_2& arr);

protected:
  template<typename PolygonIter>
  void _insert(PolygonIter p_begin, PolygonIter p_end, Polygon_2& pgn);

  template<typename PolygonIter>
  void _insert(PolygonIter p_begin, PolygonIter p_end, Polygon_with_holes_2& pgn);

  template <typename OutputIterator>
  void _construct_curves(const Polygon_2& pgn, OutputIterator oi);

  template <typename OutputIterator>
  void _construct_curves(const Polygon_with_holes_2& pgn, OutputIterator oi);

  bool _is_empty(const Polygon_2& pgn) const {
    const std::pair<Curve_const_iterator, Curve_const_iterator>& itr_pair =
      m_traits->construct_curves_2_object()(pgn);
    return (itr_pair.first == itr_pair.second);
  }

  bool _is_empty(const Polygon_with_holes_2& ) const { return (false); }

  bool _is_plane(const Polygon_2& ) const { return (false); }

  bool _is_plane(const Polygon_with_holes_2& pgn) const {
    // using Is_unbounded = typename Traits_2::Is_unbounded;
    bool unbounded = m_traits->is_unbounded_object()(pgn);
    std::pair<GP_Holes_const_iterator,
      GP_Holes_const_iterator> pair =
      m_traits->construct_holes_object()(pgn);
    return (unbounded && (pair.first == pair.second));
    // used to return
    //  (pgn.is_unbounded() && (pgn.holes_begin() == pgn.holes_end()))
  }

  void _intersection(const Aos_2& arr) {
    Aos_2* res_arr = new Aos_2(m_traits);
    Gps_intersection_functor<Aos_2> func;
    overlay(*m_arr, arr, *res_arr, func);
    delete m_arr; // delete the previous arrangement

    m_arr = res_arr;
    remove_redundant_edges();
    // fix_curves_direction(); // not needed for intersection
    CGAL_assertion(is_valid());
  }

  void _intersection(const Aos_2& arr1, const Aos_2& arr2, Aos_2& res) {
    Gps_intersection_functor<Aos_2> func;
    overlay(arr1, arr2, res, func);
    _remove_redundant_edges(&res);
    //_fix_curves_direction(res); // not needed for intersection
    CGAL_assertion(_is_valid(res));
  }

  template <typename Polygon_>
  void _intersection(const Polygon_& pgn) {
    if (_is_empty(pgn)) this->clear();
    if (_is_plane(pgn)) return;
    if (this->is_empty()) return;
    if (this->is_plane()) {
      Aos_2* arr = new Aos_2(m_traits);
      _insert(pgn, *arr);
      delete (this->m_arr);
      this->m_arr = arr;
      return;
    }

    Aos_2 second_arr;
    _insert(pgn, second_arr);
    _intersection(second_arr);
  }

  void _intersection(const Self& other) {
    if (other.is_empty()) {
      m_arr->clear();
      return;
    }
    if (other.is_plane()) return;
    if (this->is_empty()) return;
    if (this->is_plane()) {
      *(this->m_arr) = *(other.m_arr);
      return;
    }

    _intersection(*(other.m_arr));
  }

  void _join(const Aos_2& arr) {
    Aos_2* res_arr = new Aos_2(m_traits);
    Gps_join_functor<Aos_2> func;
    overlay(*m_arr, arr, *res_arr, func);
    delete m_arr; // delete the previous arrangement

    m_arr = res_arr;
    remove_redundant_edges();
    // fix_curves_direction(); // not needed for join
    CGAL_assertion(is_valid());
  }

  void _join(const Aos_2& arr1, const Aos_2& arr2, Aos_2& res) {
    Gps_join_functor<Aos_2> func;
    overlay(arr1, arr2, res, func);
    _remove_redundant_edges(&res);
    // _fix_curves_direction(res); // not needed for join
    CGAL_assertion(_is_valid(res));
  }

  template <typename Polygon_>
  void _join(const Polygon_& pgn) {
    if (_is_empty(pgn)) return;
    if (_is_plane(pgn)) {
      this->clear();

      // Even in an empty arrangement there can be several faces
      // (because of the topology traits).
      for (auto fit = this->m_arr->faces_begin(); fit != this->m_arr->faces_end(); ++fit)
        fit->set_contained(true);
      return;
    }
    if (this->is_empty()) {
      Aos_2* arr = new Aos_2(m_traits);
      _insert(pgn, *arr);
      delete (this->m_arr);
      this->m_arr = arr;
      return;
    }
    if (this->is_plane()) return;

    Aos_2 second_arr;
    _insert(pgn, second_arr);
    _join(second_arr);
  }

  void _join(const Self& other) {
    if (other.is_empty()) return;
    if (other.is_plane()) {
      this->clear();

      // Even in an empty arrangement there can be several faces
      // (because of the topology traits).
      for (Face_iterator fit = this->m_arr->faces_begin(); fit != this->m_arr->faces_end(); ++fit)
        fit->set_contained(true);
      return;
    }
    if (this->is_empty()) {
      *(this->m_arr) = *(other.m_arr);
      return;
    }
    if (this->is_plane()) return;
    _join(*(other.m_arr));
  }

  void _difference(const Aos_2& arr) {
    Aos_2* res_arr = new Aos_2(m_traits);
    Gps_difference_functor<Aos_2> func;
    overlay(*m_arr, arr, *res_arr, func);
    delete m_arr; // delete the previous arrangement

    m_arr = res_arr;
    remove_redundant_edges();
    fix_curves_direction();
    CGAL_assertion(is_valid());
  }

  void _difference(const Aos_2& arr1, const Aos_2& arr2, Aos_2& res) {
    Gps_difference_functor<Aos_2> func;
    overlay(arr1, arr2, res, func);
    _remove_redundant_edges(&res);
    _fix_curves_direction(res);
    CGAL_assertion(_is_valid(res));
  }

  template <typename Polygon_>
  void _difference(const Polygon_& pgn) {
    if (_is_empty(pgn)) return;
    if (_is_plane(pgn)) {
      this->clear();
      return;
    }
    if (this->is_empty()) return;
    if (this->is_plane()) {
      Aos_2* arr = new Aos_2(m_traits);
      _insert(pgn, *arr);
      delete (this->m_arr);
      this->m_arr = arr;
      this->complement();
      return;
    }

    Aos_2 second_arr;
    _insert(pgn, second_arr);
    _difference(second_arr);
  }

  void _difference(const Self& other) {
    if (other.is_empty()) return;
    if (other.is_plane()) {
      this->clear();
      return;
    }
    if (this->is_empty()) return;
    if (this->is_plane()) {
      *(this->m_arr) = *(other.m_arr);
      this->complement();
      return;
    }

    _difference(*(other.m_arr));
  }

  void _symmetric_difference(const Aos_2& arr) {
    Aos_2* res_arr = new Aos_2(m_traits);
    Gps_sym_diff_functor<Aos_2> func;
    overlay(*m_arr, arr, *res_arr, func);
    delete m_arr; // delete the previous arrangement

    m_arr = res_arr;
    remove_redundant_edges();
    fix_curves_direction();
    CGAL_assertion(is_valid());
  }

  void _symmetric_difference(const Aos_2& arr1, const Aos_2& arr2, Aos_2& res) {
    Gps_sym_diff_functor<Aos_2> func;
    overlay(arr1, arr2, res, func);
    _remove_redundant_edges(&res);
    _fix_curves_direction(res);
    CGAL_assertion(_is_valid(res));
  }

  template <typename Polygon_>
  void _symmetric_difference(const Polygon_& pgn) {
    if (_is_empty(pgn)) return;
    if (_is_plane(pgn)) {
      this->complement();
      return;
    }
    if (this->is_empty()) {
      Aos_2* arr = new Aos_2(m_traits);
      _insert(pgn, *arr);
      delete (this->m_arr);
      this->m_arr = arr;
      return;
    }

    if (this->is_plane()) {
      Aos_2* arr = new Aos_2(m_traits);
      _insert(pgn, *arr);
      delete (this->m_arr);
      this->m_arr = arr;
      this->complement();
      return;
    }

    Aos_2 second_arr;
    _insert(pgn, second_arr);
    _symmetric_difference(second_arr);
  }


  void _symmetric_difference(const Self& other) {
    if (other.is_empty()) return;

    if (other.is_plane()) {
      this->complement();
      return;
    }
    if (this->is_empty()) {
      *(this->m_arr) = *(other.m_arr);
      return;
    }

    if (this->is_plane()) {
      *(this->m_arr) = *(other.m_arr);
      this->complement();
      return;
    }

    _symmetric_difference(*(other.m_arr));
  }
};

} //namespace CGAL

#include <CGAL/Boolean_set_operations_2/Gps_on_surface_base_2_impl.h>

#include <CGAL/enable_warnings.h>

#endif
