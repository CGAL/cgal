// Copyright (c) 2009 INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s) : Stéphane Tayeb, Pierre Alliez, Camille Wormser
//

#ifndef CGAL_AABB_TRAITS_3_H_
#define CGAL_AABB_TRAITS_3_H_

#include <CGAL/license/AABB_tree.h>

#include <CGAL/disable_warnings.h>

#include <CGAL/Random.h>
#include <CGAL/Bbox_3.h>
#include <CGAL/Default.h>
#include <CGAL/intersections.h>
#include <CGAL/AABB_tree/internal/AABB_traits_base.h>
#include <CGAL/AABB_tree/internal/Has_nested_type_Shared_data.h>
#include <CGAL/AABB_tree/internal/Is_ray_intersection_geomtraits.h>
#include <CGAL/AABB_tree/internal/Primitive_helper.h>
#include <CGAL/AABB_tree/internal/Remove_optional.h>
#include <CGAL/Filtered_predicate.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/Kernel_23/internal/Has_boolean_tags.h>
#include <CGAL/Search_traits_3.h>

#include <optional>

/// \file AABB_traits_3.h

namespace CGAL {

namespace internal {

namespace AABB_tree {

// AABB_traits_intersection_base_3 brings in the Intersection_distance predicate,
// if GeomTraits is a model RayIntersectionGeomTraits.
template <typename GeomTraits, bool ray_intersection_geom_traits=Is_ray_intersection_geomtraits<GeomTraits>::value>
struct AABB_traits_intersection_base_3;

template <typename GeomTraits>
struct AABB_traits_intersection_base_3<GeomTraits,false>{};

template <typename GeomTraits>
struct AABB_traits_intersection_base_3<GeomTraits, true> {
  template<class, class>
  friend class AABB_ray_intersection;

private:
  typedef typename GeomTraits::Point_3 Point;
  typedef typename GeomTraits::FT    FT;

  // Defining Bounding_box and other types from the full AABB_traits_3
  // here might seem strange, but otherwise we would need to use
  // CRTP to get access to the derived class, which would bloat the
  // code more.
  typedef typename CGAL::Bbox_3      Bounding_box;

  typedef typename GeomTraits::Cartesian_const_iterator_3 Cartesian_const_iterator;
  typedef typename GeomTraits::Construct_cartesian_const_iterator_3 Construct_cartesian_const_iterator;

  Construct_cartesian_const_iterator construct_cartesian_const_iterator_object() {
    return GeomTraits().construct_cartesian_const_iterator_3_object();
  }

public:
  typedef typename GeomTraits::Ray_3 Ray;
  typedef typename GeomTraits::Vector_3 Vector;
  typedef typename GeomTraits::Construct_source_3 Construct_source;
  typedef typename GeomTraits::Construct_vector_3 Construct_vector;

  Construct_source construct_source_object() {
    return GeomTraits().construct_source_3_object();
  }

  Construct_vector construct_vector_object() {
    return GeomTraits().construct_vector_3_object();
  }

  struct Intersection_distance {
    std::optional<FT> operator()(const Ray& ray, const Bounding_box& bbox) const {
      FT t_near = -DBL_MAX; // std::numeric_limits<FT>::lowest(); C++1903
      FT t_far = DBL_MAX;

      const Construct_cartesian_const_iterator construct_cartesian_const_iterator
        = GeomTraits().construct_cartesian_const_iterator_3_object();
      const Construct_source construct_source = GeomTraits().construct_source_3_object();
      const Construct_vector construct_vector = GeomTraits().construct_vector_3_object();
      const Point source = construct_source(ray);
      const Vector direction = construct_vector(ray);
      Cartesian_const_iterator source_iter = construct_cartesian_const_iterator(source);
      Cartesian_const_iterator direction_iter = construct_cartesian_const_iterator(direction);

      for(int i = 0; i < 3; ++i, ++source_iter, ++direction_iter) {
        if(*direction_iter == 0) {
          if((*source_iter < (bbox.min)(i)) || (*source_iter > (bbox.max)(i))) {
            return std::nullopt;
          }
        } else {
          FT t1 = ((bbox.min)(i) - *source_iter) / *direction_iter;
          FT t2 = ((bbox.max)(i) - *source_iter) / *direction_iter;

          t_near = (std::max)(t_near, (std::min)(t1, t2));
          t_far = (std::min)(t_far, (std::max)(t1, t2));

          if(t_near > t_far || t_far < FT(0.))
            return std::nullopt;
        }
      }

      if(t_near < FT(0.))
        return FT(0.);
      else
        return t_near;
    }
  };

  Intersection_distance intersection_distance_object() const { return Intersection_distance(); }
};

template<typename GeomTraits>
class Compare_distance_3 {
  typedef typename GeomTraits::Point_3 Point;
  typedef typename GeomTraits::FT FT;

  /// Bounding box type.
  typedef typename CGAL::Bbox_3 Bounding_box;
public:
  CGAL::Comparison_result operator()(const Point& p, const Bounding_box& bb, const Point& bound) const
  {
    return do_intersect_sphere_iso_cuboid_3
    (GeomTraits().construct_sphere_3_object()
      (p, GeomTraits().compute_squared_distance_3_object()(p, bound)), bb) ?
      CGAL::SMALLER : CGAL::LARGER;
  }

  template <class Solid>
  CGAL::Comparison_result operator()(const Point& p, const Solid& pr, const Point& bound) const
  {
    return GeomTraits().do_intersect_3_object()
      (GeomTraits().construct_sphere_3_object()
        (p, GeomTraits().compute_squared_distance_3_object()(p, bound)), pr) ?
      CGAL::SMALLER : CGAL::LARGER;
  }

  template <class Solid>
  CGAL::Comparison_result operator()(const Point& p, const Solid& pr, const FT& sq_distance) const
  {
    return GeomTraits().do_intersect_3_object()
      (GeomTraits().construct_sphere_3_object()(p, sq_distance),
        pr) ?
      CGAL::SMALLER :
      CGAL::LARGER;
  }

  auto do_intersect_sphere_iso_cuboid_3(const typename GeomTraits::Sphere_3& sphere,
    const Bounding_box& box) const -> decltype(std::declval<typename GeomTraits::FT>()<=std::declval<typename GeomTraits::FT>())
  {
    typedef typename GeomTraits::FT       FT;
    typedef typename GeomTraits::Point_3  Point;

    const FT bxmin = box.xmin();
    const FT bymin = box.ymin();
    const FT bzmin = box.zmin();
    const FT bxmax = box.xmax();
    const FT bymax = box.ymax();
    const FT bzmax = box.zmax();

    // Check that the minimum distance to the box is smaller than the radius, otherwise there is
    // no intersection. `distance` stays at 0 if the center is inside or on `rec`.

    FT d = FT(0);
    FT distance = FT(0);
    const FT sr = typename GeomTraits::Compute_squared_radius_3()(sphere);

    const Point center = typename GeomTraits::Construct_center_3()(sphere);
    typename GeomTraits::Cartesian_const_iterator_3 cci = typename GeomTraits::Construct_cartesian_const_iterator_3()(center);

    if (*cci < bxmin)
    {
      d = bxmin - *cci;
      d = square(d);
      if (d > sr)
        return false;

      distance = d;
    }
    else if (*cci > bxmax)
    {
      d = *cci - bxmax;
      d = square(d);
      if (d > sr)
        return false;

      distance = d;
    }

    cci++;
    if (*cci < bymin)
    {
      d = bymin - *cci;
      d = square(d);
      if (d > sr)
        return false;

      distance += d;
    }
    else if (*cci > bymax)
    {
      d = *cci - bymax;
      d = square(d);
      if (d > sr)
        return false;

      distance += d;
    }

    cci++;
    if (*cci < bzmin)
    {
      d = bzmin - *cci;
      d = square(d);
      if (d > sr)
        return false;

      distance += d;
    }
    else if (*cci > bzmax)
    {
      d = *cci - bzmax;
      d = square(d);
      if (d > sr)
        return false;

      distance += d;
    }
    // Note that with the way the distance above is computed, the distance is '0' if the box strictly
    // contains the sphere. But since we use '>', we don't exit
    return (distance <= sr);
  }
};

template <typename GeomTraits, bool Has_filtered_predicates = internal::Has_filtered_predicates<GeomTraits>::value, bool Has_static_filters = internal::Has_static_filters<GeomTraits>::value>
class Compare_distance_getter_3 {};

template <typename GeomTraits>
class Compare_distance_getter_3<GeomTraits, false, false> {
  // this class is in charge of checking what K provides (i.e., can we use filtered predicates, can we use statically filtered predicates, etc.)
  // depending on that it defines
public:
  typedef Compare_distance_3<GeomTraits> type;
  static Compare_distance_3<GeomTraits> compare_distance_object() {
    return Compare_distance_3<GeomTraits>();
  }
};

template <typename GeomTraits>
class Compare_distance_getter_3<GeomTraits, true, false> {
  // this class is in charge of checking what K provides (i.e., can we use filtered predicates, can we use statically filtered predicates, etc.)
  // depending on that it defines

  typedef GeomTraits                                              Kernel;

  typedef typename Kernel::Exact_kernel                           EKernel;
  typedef typename Kernel::Approximate_kernel                     AKernel;
  typedef typename Kernel::C2E                                    C2E;
  typedef typename Kernel::C2F                                    C2F;

  typedef Compare_distance_3<EKernel> Exact_functor;
  typedef Compare_distance_3<AKernel> Filtered_functor;

public:
  typedef Filtered_predicate<Exact_functor, Filtered_functor,
    C2E, C2F> Compare_distance_pred;
  typedef Compare_distance_pred type;

  static Compare_distance_pred compare_distance_object() {
    return Compare_distance_pred(Exact_functor(), Filtered_functor());
  }
};

template <typename GeomTraits>
class Compare_distance_getter_3<GeomTraits, true, true> {
  // this class is in charge of checking what K provides (i.e., can we use filtered predicates, can we use statically filtered predicates, etc.)
  // depending on that it defines
  class Statically_filtered_compare_distance {
  public:
    typedef typename GeomTraits::Point_3 Point;
    typedef typename GeomTraits::FT FT;
    typedef typename GeomTraits::Boolean Boolean;

    /// Bounding box type.
    typedef CGAL::Bbox_3 Bounding_box;

    template <class Solid>
    CGAL::Comparison_result operator()(const Point& p, const Solid& pr, const Point& bound) const {
      return Compare_distance_getter_3<GeomTraits, true, false>::compare_distance_object()(p, pr, bound);
    }

    template <class Solid>
    CGAL::Comparison_result operator()(const Point& p, const Solid& pr, const FT& sq_distance) const {
      return Compare_distance_getter_3<GeomTraits, true, false>::compare_distance_object()(p, pr, sq_distance);
    }

    // This static filter was introduced by https://github.com/CGAL/cgal/pull/5507 .
    // In case of uncertainty, it avoids exact arithmetic and indicates an intersection.
    // This is acceptable for search data structures like AABB trees as the actual elements
    // will be tested later.
    Comparison_result operator()(const Point& p, const Bounding_box& b, const Point& bound) const {
      Sphere_3 s = GeomTraits().construct_sphere_3_object()(p, GeomTraits().compute_squared_distance_3_object()(p, bound));
      CGAL_BRANCH_PROFILER_3(std::string("semi-static failures/attempts/calls to   : ") +
        std::string(CGAL_PRETTY_FUNCTION), tmp);

      internal::Static_filters_predicates::Get_approx<Point> get_approx; // Identity functor for all points
      const Point& c = s.center();

      double scx, scy, scz, ssr;
      double bxmin = b.xmin(), bymin = b.ymin(), bzmin = b.zmin(),
        bxmax = b.xmax(), bymax = b.ymax(), bzmax = b.zmax();

      if (internal::fit_in_double(get_approx(c).x(), scx) &&
        internal::fit_in_double(get_approx(c).y(), scy) &&
        internal::fit_in_double(get_approx(c).z(), scz) &&
        internal::fit_in_double(s.squared_radius(), ssr))
      {
        CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

        if ((ssr < 1.11261183279326254436e-293) || (ssr > 2.80889552322236673473e+306)) {
          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
          return Compare_distance_getter_3<GeomTraits, true, false>::compare_distance_object()(p, b, bound);
        }
        double distance = 0;
        double max1 = 0;
        double double_tmp_result = 0;
        double eps = 0;
        if (scx < bxmin)
        {
          double bxmin_scx = bxmin - scx;
          max1 = bxmin_scx;

          distance = square(bxmin_scx);
          double_tmp_result = (distance - ssr);

          if ((max1 < 3.33558365626356687717e-147) || (max1 > 1.67597599124282407923e+153))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }
        else if (scx > bxmax)
        {
          double scx_bxmax = scx - bxmax;
          max1 = scx_bxmax;

          distance = square(scx_bxmax);
          double_tmp_result = (distance - ssr);

          if ((max1 < 3.33558365626356687717e-147) || (max1 > 1.67597599124282407923e+153))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }


        if (scy < bymin)
        {
          double bymin_scy = bymin - scy;
          if (max1 < bymin_scy) {
            max1 = bymin_scy;
          }

          distance += square(bymin_scy);
          double_tmp_result = (distance - ssr);

          if ((max1 < 3.33558365626356687717e-147) || ((max1 > 1.67597599124282407923e+153)))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }
        else if (scy > bymax)
        {
          double scy_bymax = scy - bymax;
          if (max1 < scy_bymax) {
            max1 = scy_bymax;
          }
          distance += square(scy_bymax);
          double_tmp_result = (distance - ssr);

          if (((max1 < 3.33558365626356687717e-147)) || ((max1 > 1.67597599124282407923e+153)))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }


        if (scz < bzmin)
        {
          double bzmin_scz = bzmin - scz;
          if (max1 < bzmin_scz) {
            max1 = bzmin_scz;
          }
          distance += square(bzmin_scz);
          double_tmp_result = (distance - ssr);

          if (((max1 < 3.33558365626356687717e-147)) || ((max1 > 1.67597599124282407923e+153)))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }
        else if (scz > bzmax)
        {
          double scz_bzmax = scz - bzmax;
          if (max1 < scz_bzmax) {
            max1 = scz_bzmax;
          }

          distance += square(scz_bzmax);
          double_tmp_result = (distance - ssr);

          if (((max1 < 3.33558365626356687717e-147)) || ((max1 > 1.67597599124282407923e+153)))
            return CGAL::SMALLER;

          eps = 1.99986535548615598560e-15 * (std::max)(ssr, square(max1));

          if (double_tmp_result > eps)
            return CGAL::LARGER;
        }

        // double_tmp_result and eps were growing all the time
        // no need to test for > eps as done earlier in at least one case
        return CGAL::SMALLER;

        CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
      }
      return Compare_distance_getter_3<GeomTraits, true, false>::compare_distance_object()(p, b, bound);
    }
  };
public:
  typedef Statically_filtered_compare_distance type;

  static Statically_filtered_compare_distance compare_distance_object() {
    return Statically_filtered_compare_distance();
  }
};

} } //end of namespace internal::AABB_tree

/// \addtogroup PkgAABBTreeRef
/// @{

// forward declaration
template< typename AABBTraits>
class AABB_tree;


/// This traits class handles any type of 3D geometric
/// primitives provided that the proper intersection tests and
/// constructions are implemented. It handles points, rays, lines and
/// segments as query types for intersection detection and
/// computations, and it handles points as query type for distance
/// queries.
///
/// \cgalModels{AABBTraits,AABBRayIntersectionTraits}
///
/// \tparam GeomTraits must  be a model of the concept \ref AABBGeomTraits_3,
/// and provide the geometric types as well as the intersection tests and computations.
/// \tparam AABBPrimitive provide the type of primitives stored in the AABB_tree.
///   It is a model of the concept `AABBPrimitive` or `AABBPrimitiveWithSharedData`.
///
/// \tparam BboxMap must be a model of `ReadablePropertyMap` that has as key type a primitive id,
///                 and as value type a `Bounding_box`.
///                 If the type is `Default` the `Datum` must have the
///                 member function `bbox()` that returns the bounding box of the primitive.
///
/// If the argument `GeomTraits` is a model of the concept \ref
/// AABBRayIntersectionGeomTraits_3, this class is also a model of \ref
/// AABBRayIntersectionTraits.
///
/// \sa `AABBTraits`
/// \sa `AABB_tree`
/// \sa `AABBPrimitive`
/// \sa `AABBPrimitiveWithSharedData`

template<typename GeomTraits, typename AABBPrimitive, typename BboxMap = Default>
class AABB_traits_3
#ifndef DOXYGEN_RUNNING
: public internal::AABB_tree::AABB_traits_base<AABBPrimitive>,
  public internal::AABB_tree::AABB_traits_intersection_base_3<GeomTraits>,
  public Search_traits_3<GeomTraits>
#endif
{
  typedef typename CGAL::Object Object;
public:
  typedef GeomTraits Geom_traits;

  typedef AABB_traits_3<GeomTraits, AABBPrimitive, BboxMap> AT;
  // AABBTraits concept types
  typedef typename GeomTraits::FT FT;
  typedef AABBPrimitive Primitive;

  typedef typename std::pair<Object,typename Primitive::Id> Object_and_primitive_id;

  typedef typename std::pair<typename GeomTraits::Point_3, typename Primitive::Id> Point_and_primitive_id;

  /// `Intersection_and_primitive_id<Query>::%Type::first_type` is found according to
  /// the result type of `GeomTraits::Intersect_3::operator()`. If it is
  /// `std::optional<T>` then it is `T`, and the result type otherwise.
  template<typename Query>
  struct Intersection_and_primitive_id {
    typedef decltype(
      std::declval<typename GeomTraits::Intersect_3>()(
        std::declval<Query>(),
        std::declval<typename Primitive::Datum>())) Intersection_type;

    typedef std::pair<
      typename internal::Remove_optional<Intersection_type>::type,
      typename Primitive::Id > Type;
  };

  // types for search tree
  /// \name Types
  /// @{

  /// Point type
  typedef typename GeomTraits::Point_3 Point; // because the AABB_tree is dimension agnostic
  /// Deprecated point type
  typedef typename GeomTraits::Point_3 Point_3; // kept for backward compatibility

  /// additional types for the search tree, required by the RangeSearchTraits concept
  /// \bug This is not documented for now in the AABBTraits concept.
  typedef typename GeomTraits::Iso_cuboid_3 Iso_cuboid_3;

  /// Bounding box type.
  typedef typename CGAL::Bbox_3 Bounding_box;

  /// @}

  typedef typename GeomTraits::Sphere_3 Sphere_3;
  typedef typename GeomTraits::Cartesian_const_iterator_3 Cartesian_const_iterator_3;
  typedef typename GeomTraits::Construct_cartesian_const_iterator_3 Construct_cartesian_const_iterator_3;
  typedef typename GeomTraits::Construct_center_3 Construct_center_3;
  typedef typename GeomTraits::Compute_squared_radius_3 Compute_squared_radius_3;
  typedef typename GeomTraits::Construct_min_vertex_3 Construct_min_vertex_3;
  typedef typename GeomTraits::Construct_max_vertex_3 Construct_max_vertex_3;
  typedef typename GeomTraits::Construct_iso_cuboid_3 Construct_iso_cuboid_3;

  BboxMap bbm;

  /// Default constructor.
  AABB_traits_3() { }

  AABB_traits_3(BboxMap bbm)
    : bbm(bbm)
  {}


  typedef typename GeomTraits::Compute_squared_distance_3 Squared_distance;
  Squared_distance squared_distance_object() const { return GeomTraits().compute_squared_distance_3_object(); }

  typedef typename GeomTraits::Equal_3 Equal;
  Equal equal_object() const { return GeomTraits().equal_3_object(); }

  /**
   * @internal
   * @brief Sorts [first,beyond[
   * @param first iterator on first element
   * @param beyond iterator on beyond element
   * @param bbox the bounding box of [first,beyond[
   *
   * Sorts the range defined by [first,beyond[. Sort is achieved on bbox longest
   * axis, using the comparison function `<dim>_less_than` (dim in {x,y,z})
   */
  class Split_primitives
  {
    typedef AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap> Traits;
    const Traits& m_traits;
  public:
    Split_primitives(const AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap>& traits)
      : m_traits(traits) {}

    typedef void result_type;
    template<typename PrimitiveIterator>
    void operator()(PrimitiveIterator first,
                    PrimitiveIterator beyond,
                    const typename AT::Bounding_box& bbox) const
      {
        PrimitiveIterator middle = first + (beyond - first)/2;
        switch(Traits::longest_axis(bbox))
        {
        case AT::CGAL_AXIS_X: // sort along x
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_x(p1, p2, this->m_traits); });
          break;
        case AT::CGAL_AXIS_Y: // sort along y
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_y(p1, p2, this->m_traits); });
          break;
        case AT::CGAL_AXIS_Z: // sort along z
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_z(p1, p2, this->m_traits); });
          break;
        default:
          CGAL_error();
        }
      }
  };

  Split_primitives split_primitives_object() const {return Split_primitives(*this);}

  /**
   * Split the range [first,beyond[ using a fast median estimation strategy for large ranges
   */
  class Fast_split_primitives
  {
    typedef AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap> Traits;
    const Traits& m_traits;
    const unsigned int seed;

    template <typename PrimitiveIterator>
    PrimitiveIterator median_split(PrimitiveIterator first,
                                   PrimitiveIterator beyond,
                                   const int crd) const
    {
      PrimitiveIterator middle = first + (beyond - first)/2;
      switch(crd)
      {
        case 0:
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_x(p1, p2, this->m_traits); });
          break;
        case 1:
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_y(p1, p2, this->m_traits); });
          break;
        default: // case 2
          std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_z(p1, p2, this->m_traits); });
          break;
      }
      return middle;
    }

  public:
    Fast_split_primitives(const AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap>& traits, unsigned int s)
      : m_traits(traits), seed(s) {}

    template <typename PrimitiveIterator>
    PrimitiveIterator operator()(PrimitiveIterator first,
                                 PrimitiveIterator beyond,
                                 const CGAL::Bbox_3& bbox) const
    {
      // TODO provides option to define these constants externally or via template parameters
      constexpr std::size_t cutoff = 64;
      constexpr std::size_t sample_size = 21;

      const int crd = bbox.largest_span_index();
      const std::size_t n = beyond - first;
      if(n <= cutoff)
        return median_split(first, beyond, crd);

      std::array<double, sample_size> samples;
      // TODO do only one initialization of the random generator per thread instead at each call
      Random random(seed);

      for(std::size_t i = 0; i < samples.size(); ++i)
      {
        const std::size_t index = random.get_int(0, static_cast<int>(n));
        samples[i] = to_double(internal::Primitive_helper<Traits>::get_reference_point(*(first + index), m_traits)[crd]);
      }
      std::nth_element(samples.begin(), samples.begin() + sample_size/2, samples.end());
      const double pivot = samples[sample_size/2];

      PrimitiveIterator middle = std::partition(first, beyond, [this, crd, pivot](const Primitive& p){ return to_double(internal::Primitive_helper<Traits>::get_reference_point(p, m_traits)[crd]) < pivot; });

      // Degenerate partition (e.g. many primitives sharing the same reference coordinate):
      if(middle - first < 2 || beyond - middle < 2)
         middle = median_split(first, beyond, crd);
      return middle;
    }
  };

  Fast_split_primitives fast_split_primitives_object(unsigned int s = 0) const {return Fast_split_primitives(*this, s);}

  /**
   * Split the primitives using the Surface Area Heuristic (SAH).
   *
   * For each of the three coordinate axes, we evaluate candidate splits into
   * two sets A and B, minimizing the cost:
   *
   *   surface_area(A) * |A| + surface_area(B) * |B|
   *
   * Candidate splits are evaluated using a fixed number of bins along each
   * axis, avoiding the need to evaluate every possible partition.
   *
   * This heuristic, commonly used in Bounding Volume Hierarchies (BVHs),
   * aims to improve query performance by reducing the expected traversal cost.
   */
  struct Efficient_split_primitives
  {
    typedef AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap> Traits;
    const Traits& m_traits;
    public:
      Efficient_split_primitives(const AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap>& traits)
        : m_traits(traits) {}

    template <typename PrimitiveIterator>
    PrimitiveIterator operator()(PrimitiveIterator first,
                                PrimitiveIterator beyond,
                                const CGAL::Bbox_3& bbox) const
    {
      auto half_surface_area = [](const Bbox_3& b)
      {
        const double dx = b.x_span();
        const double dy = b.y_span();
        const double dz = b.z_span();
        return dx * dy + dx * dz + dy * dz;
      };
      // The number of bins used for evaluating potential splits.
      constexpr int NBINS = 16;

      const std::size_t n = beyond - first;
      double best_cost = (std::numeric_limits<double>::max)();
      int best_axis = -1;
      double best_pivot = 0.;

      // Iterate over each axis (X, Y, Z)
      for(int axis = 0; axis < 3; ++axis)
      {
        const double extent = bbox.max(axis) - bbox.min(axis);
        if(extent == 0) continue;

        // Cut the bbox into NBINS along the current axis and compute the bounding boxes and the number of primitives in each bin.
        std::array<Bbox_3, NBINS> bin_boxes;
        std::array<std::size_t, NBINS> bin_count;
        bin_count.fill(0);
        for(auto it = first; it != beyond; ++it)
        {
          const double x = to_double(internal::Primitive_helper<Traits>::get_reference_point(*it, m_traits)[axis]);
          int index = static_cast<int>(NBINS * (x - bbox.min(axis)) / extent);
          index = (std::max)(0, (std::min)(NBINS - 1, index));

          bin_boxes[index] += m_traits.compute_bbox(*it, m_traits.bbm);
          ++bin_count[index];
        }

        // Suffix bounding boxes, so that the right box of each candidate is O(1)
        std::array<Bbox_3, NBINS> right_boxes;
        right_boxes[NBINS-1] = bin_boxes[NBINS-1];
        for(int i = NBINS-2; i >= 0; --i)
          right_boxes[i] = bin_boxes[i] + right_boxes[i+1];

        // Evaluate the cost of splitting at each bin boundary along the current axis.
        Bbox_3 left_bbox;
        std::size_t left_count = 0, right_count = n;
        for(int i = 0; i < NBINS-1; ++i){
          left_bbox += bin_boxes[i];
          left_count += bin_count[i];
          right_count -= bin_count[i];

          // The tree requires at least two primitives per child
          if(left_count < 2 || right_count < 2)
            continue;

          const double cost = half_surface_area(left_bbox) * left_count +
                              half_surface_area(right_boxes[i+1]) * right_count;

          if(cost < best_cost) {
            best_cost = cost;
            best_axis = axis;
            best_pivot = bbox.min(axis) + extent * (i + 1) / NBINS;
          }
        }
      }

      if(best_axis == -1)
      {
        // Do not find good splitting, did classic median split instead.
        PrimitiveIterator middle = first + n / 2;
        std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_x(p1, p2, this->m_traits); });
        return middle;
      }

      // Perform the best splitting found
      PrimitiveIterator middle = std::partition(first, beyond, [this, best_axis, best_pivot](const Primitive& p)
                {
                  return to_double(internal::Primitive_helper<Traits>::get_reference_point(p, m_traits)[best_axis]) < best_pivot;
                });

      // Rounding in the bin index computation may make the partition disagree with the bins:
      // make sure each child still gets at least two primitives.
      if(middle - first < 2 || beyond - middle < 2)
      {
        middle = first + n / 2;
        std::nth_element(first, middle, beyond, [this](const Primitive& p1, const Primitive& p2){ return Traits::less_x(p1, p2, this->m_traits); });
      }
      return middle;
    }
  };

  Efficient_split_primitives efficient_split_primitives_object() const {return Efficient_split_primitives(*this);}


  /*
   * Computes the bounding box of a set of primitives
   * @param first an iterator on the first primitive
   * @param beyond an iterator on the past-the-end primitive
   * @return the bounding box of the primitives of the iterator range
   */
  class Compute_bbox {
    const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& m_traits;
  public:
    Compute_bbox(const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& traits)
      :m_traits (traits) {}

    template<typename ConstPrimitiveIterator>
    typename AT::Bounding_box approx(ConstPrimitiveIterator first,
                                     ConstPrimitiveIterator beyond) const
    {
      constexpr std::size_t nb_samples = 8; // Number of samples for approximation
      Random random;

      AT::Bounding_box bbox;
      const std::size_t n = beyond - first;
      for(std::size_t i = 0; i < nb_samples; ++i)
      {
        const std::size_t index = random.get_int(0, static_cast<int>(n));
        bbox += m_traits.compute_bbox(*(first + index), m_traits.bbm);
      }
      return bbox;
    }

    template<typename ConstPrimitiveIterator>
    typename AT::Bounding_box operator()(ConstPrimitiveIterator first,
                                         ConstPrimitiveIterator beyond) const
    {
      return std::accumulate(first, beyond,
        typename AT::Bounding_box{} /* empty bbox */,
        [this](const typename AT::Bounding_box& bbox, const Primitive& pr) {
          return bbox + m_traits.compute_bbox(pr, m_traits.bbm);
        });
    }
  };

  Compute_bbox compute_bbox_object() const {return Compute_bbox(*this);}

  /// \brief Function object using `GeomTraits::Do_intersect`.
  /// In the case the query is a `CGAL::AABB_tree`, the `do_intersect()`
  /// function of this tree is used.
  class Do_intersect {
    const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& m_traits;
  public:
    Do_intersect(const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& traits)
      :m_traits(traits) {}

    template<typename Query>
    bool operator()(const Query& q, const Bounding_box& bbox) const
    {
      return GeomTraits().do_intersect_3_object()(q, bbox);
    }

    template<typename Query>
    bool operator()(const Query& q, const Primitive& pr) const
    {
      return GeomTraits().do_intersect_3_object()(q, internal::Primitive_helper<AT>::get_datum(pr,m_traits));
    }

    // intersection with AABB-tree
    template<typename AABBTraits>
    bool operator()(const CGAL::AABB_tree<AABBTraits>& other_tree, const Primitive& pr) const
    {
      return other_tree.do_intersect( internal::Primitive_helper<AT>::get_datum(pr,m_traits) );
    }

    template<typename AABBTraits>
    bool operator()(const CGAL::AABB_tree<AABBTraits>& other_tree, const Bounding_box& bbox) const
    {
      return other_tree.do_intersect(bbox);
    }
  };

  Do_intersect do_intersect_object() const {return Do_intersect(*this);}


  class Intersection {
    const AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap>& m_traits;
  public:
    Intersection(const AABB_traits_3<GeomTraits,AABBPrimitive,BboxMap>& traits)
      :m_traits(traits) {}
    template<typename Query>
    std::optional< typename Intersection_and_primitive_id<Query>::Type >
    operator()(const Query& query, const typename AT::Primitive& primitive) const {
      auto inter_res = GeomTraits().intersect_3_object()(query, internal::Primitive_helper<AT>::get_datum(primitive,m_traits));
      if (!inter_res)
        return std::nullopt;
      return std::make_optional( std::make_pair(*inter_res, primitive.id()) );
    }
  };

  Intersection intersection_object() const {return Intersection(*this);}


  // This should go down to the GeomTraits, i.e. the kernel
  class Closest_point {
      typedef typename AT::Point Point;
      typedef typename AT::Primitive Primitive;
    const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& m_traits;
  public:
    Closest_point(const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& traits)
      : m_traits(traits) {}


    Point operator()(const Point& p, const Primitive& pr, const Point& bound) const
    {
      GeomTraits geom_traits;
      Point closest_point = geom_traits.construct_projected_point_3_object()(
        internal::Primitive_helper<AT>::get_datum(pr,m_traits), p);

      return (geom_traits.compare_distance_3_object()(p, closest_point, bound) == LARGER) ?
               bound : closest_point;
    }
  };

  typedef typename internal::AABB_tree::Compare_distance_getter_3<GeomTraits>::type Compare_distance;

  Closest_point closest_point_object() const {return Closest_point(*this);}
  Compare_distance compare_distance_object() const {return internal::AABB_tree::Compare_distance_getter_3<GeomTraits>::compare_distance_object();}

  typedef enum { CGAL_AXIS_X = 0,
                 CGAL_AXIS_Y = 1,
                 CGAL_AXIS_Z = 2} Axis;

  static Axis longest_axis(const Bounding_box& bbox);

private:
  /**
   * @brief Computes bounding box of one primitive
   * @param pr the primitive
   * @return the bounding box of the primitive \c pr
   */
  template <typename PM>
  Bounding_box compute_bbox(const Primitive& pr, const PM&)const
  {
    return get(bbm, pr.id());
  }

  Bounding_box compute_bbox(const Primitive& pr, const Default&)const
  {
    return internal::Primitive_helper<AT>::get_datum(pr,*this).bbox();
  }

  /// Comparison functions
  static bool less_x(const Primitive& pr1, const Primitive& pr2,const AABB_traits_3<GeomTraits, AABBPrimitive, BboxMap>& traits)
  {
    return GeomTraits().less_x_3_object()( internal::Primitive_helper<AT>::get_reference_point(pr1,traits),
                                           internal::Primitive_helper<AT>::get_reference_point(pr2,traits) );
  }
  static bool less_y(const Primitive& pr1, const Primitive& pr2,const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& traits)
  {
    return GeomTraits().less_y_3_object()( internal::Primitive_helper<AT>::get_reference_point(pr1,traits),
                                           internal::Primitive_helper<AT>::get_reference_point(pr2,traits) );
  }
  static bool less_z(const Primitive& pr1, const Primitive& pr2,const AABB_traits_3<GeomTraits,AABBPrimitive, BboxMap>& traits)
  {
    return GeomTraits().less_z_3_object()( internal::Primitive_helper<AT>::get_reference_point(pr1,traits),
                                           internal::Primitive_helper<AT>::get_reference_point(pr2,traits) );
  }

};  // end class AABB_traits_3


//-------------------------------------------------------
// Private methods
//-------------------------------------------------------
  template<typename GT, typename P, typename B>
  typename AABB_traits_3<GT,P,B>::Axis
    AABB_traits_3<GT,P,B>::longest_axis(const Bounding_box& bbox)
{
  const double dx = bbox.xmax() - bbox.xmin();
  const double dy = bbox.ymax() - bbox.ymin();
  const double dz = bbox.zmax() - bbox.zmin();

  if(dx>=dy)
  {
    if(dx>=dz)
    {
      return CGAL_AXIS_X;
    }
    else // dz>dx and dx>=dy
    {
      return CGAL_AXIS_Z;
    }
  }
  else // dy>dx
  {
    if(dy>=dz)
    {
      return CGAL_AXIS_Y;
    }
    else  // dz>dy and dy>dx
    {
      return CGAL_AXIS_Z;
    }
  }
}

}  // end namespace CGAL

#include <CGAL/enable_warnings.h>

#endif // CGAL_AABB_TRAITS_3_H_
