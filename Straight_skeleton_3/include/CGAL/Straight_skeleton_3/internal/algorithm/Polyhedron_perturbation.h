// Copyright (c) 2024-2026 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_POLYHEDRON_PERTURBATION_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_POLYHEDRON_PERTURBATION_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/kernel/Kernel_wrapper.h>
#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/HDS_utils.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_transformation.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_self_intersection.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/vertex_splitters.h>

#include <CGAL/Surface_mesh.h>
#include <CGAL/Modifiable_priority_queue.h>

#include <CGAL/enum.h>
#include <CGAL/Random.h>
#include <CGAL/Real_timer.h>

#include <algorithm>
#ifdef CGAL_SS3_DUMP_FILES
# include <fstream>
#endif
#include <iterator>
#include <limits>
#include <list>
#include <memory>
#include <random>
#include <string>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

template <typename GeomTraits>
class Polyhedron_perturbation
{
  using FT = typename GeomTraits::FT;
  using Point_3 = typename GeomTraits::Point_3;
  using Segment_3 = typename GeomTraits::Segment_3;
  using Vector_3 = typename GeomTraits::Vector_3;
  using Ray_3 = typename GeomTraits::Ray_3;
  using Line_3 = typename GeomTraits::Line_3;
  using Triangle_3 = typename GeomTraits::Triangle_3;
  using Plane_3 = typename GeomTraits::Plane_3;
  using Iso_cuboid_3 = typename GeomTraits::Iso_cuboid_3;

private:
  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;

  using Vertex = typename Polyhedron::Vertex;
  using VertexSPtr = typename Polyhedron::VertexSPtr;
  using EdgeWPtr = typename Polyhedron::EdgeWPtr;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;
  using Facet = typename Polyhedron::Facet;
  using FacetWPtr = typename Polyhedron::FacetWPtr;
  using FacetSPtr = typename Polyhedron::FacetSPtr;

  using Skeleton_facet_data = typename Polyhedron::Skeleton_facet_data;

private:
  using Kernel_wrapper = kernel::Kernel_wrapper<GeomTraits>;
  using Hds_utils = algorithm::Hds_utils<GeomTraits>;
  using Transformation = algorithm::Polyhedron_transformation<GeomTraits>;
  using Self_intersection = algorithm::Self_intersection<GeomTraits>;

  using Abstract_vertex_splitter = algorithm::Abstract_vertex_splitter<GeomTraits>;
  using Abstract_vertex_splitter_sptr = std::shared_ptr<Abstract_vertex_splitter>;
  using Combi_vertex_splitter = algorithm::Combi_vertex_splitter<GeomTraits>;
  using Convex_vertex_splitter = algorithm::Convex_vertex_splitter<GeomTraits>;
  using Search_vertex_splitter = algorithm::Search_vertex_splitter<GeomTraits>;

private:
  using Mesh = CGAL::Surface_mesh<Point_3>;

private:
  static std::mt19937_64& gen()
  {
    // static std::random_device rd;
    constexpr auto s = 0x9E3779B97F4A7C15ull; // rd()
    static thread_local std::mt19937_64 gen(s);
    return gen;
  }

  struct Size_shenanigans
  {
    static std::size_t length(const FT& n)
    {
      std::stringstream ss;
      ss << CGAL::exact(n);
      std::string str = ss.str();
      return str.size();
    }

    static std::size_t length(const Point_3& p)
    {
      // returns the maximum number of digits between the x, y and z coordinates
      return (std::max)({length(p.x()), length(p.y()), length(p.z())});
    }

    static std::size_t length(const Plane_3& plane)
    {
      // returns the maximum number of digits between the a, b, c and d coefficients
      return (std::max)({length(plane.a()), length(plane.b()), length(plane.c()), length(plane.d())});
    }
  };

  struct Stability_failure
  {
    VertexSPtr v;
    FacetSPtr f0;
    FacetSPtr f1;
    FacetSPtr f2;
    FT sq_distance;
  };

private:
  static std::array<double, 3> rand_vec(double min, double max)
  {
    std::uniform_real_distribution<> rdist(min, max);
    return { rdist(gen()), rdist(gen()), rdist(gen()) };
  }

public:
  /**
    * checks for degeneracies: all pairs of planes should intersect in a non-degenerate line.
    */
  static bool do_all_plane_pairs_intersect(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_TRANSF_TRACE_V(4, "Check all 2-combinations of planes");
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    bool result = true;
    typename std::list<FacetSPtr>::iterator it_f1 = polyhedron->facets().begin();
    while (it_f1 != polyhedron->facets().end()) {
      const FacetSPtr& facet1 = *it_f1++;
      typename std::list<FacetSPtr>::iterator it_f2 = it_f1;
      while (it_f2 != polyhedron->facets().end()) {
        const FacetSPtr& facet2 = *it_f2++;

        // Do not use CGAL::do_intersect: here we want to check that the result is a point
        if (!Kernel_wrapper::intersection(facet1->supporting_plane(), facet2->supporting_plane())) {
          CGAL_SS3_TRANSF_TRACE_V(1, "Degenerate facet pair:");
          CGAL_SS3_TRANSF_TRACE_V(1, "  " << facet1->to_string());
          CGAL_SS3_TRANSF_TRACE_V(1, "  " << facet2->to_string());
          result = false;
          break;
        }
      }
      if (!result) {
        break;
      }
    }
    return result;
  }

  /**
    * checks for degeneracies: all triplets of planes should intersect in a point.
    */
  static bool do_all_plane_triplets_intersect(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_TRANSF_TRACE_V(4, "Check all 2-, 3-combinations of planes");

    CGAL_SS3_DEBUG_SPTR(polyhedron);

    bool result = true;
    typename std::list<FacetSPtr>::iterator it_f1 = polyhedron->facets().begin();
    while (it_f1 != polyhedron->facets().end()) {
      const FacetSPtr& facet1 = *it_f1++;
      typename std::list<FacetSPtr>::iterator it_f2 = it_f1;
      while (it_f2 != polyhedron->facets().end()) {
        const FacetSPtr& facet2 = *it_f2++;
        typename std::list<FacetSPtr>::iterator it_f3 = it_f2;
        while (it_f3 != polyhedron->facets().end()) {
          const FacetSPtr& facet3 = *it_f3++;

          // Do not use CGAL::do_intersect: here we want to check that the result is a point
          if (!Kernel_wrapper::intersection(facet1->supporting_plane(), facet2->supporting_plane(), facet3->supporting_plane())) {
            CGAL_SS3_TRANSF_TRACE_V(1, "Degenerate facet triplet:");
            CGAL_SS3_TRANSF_TRACE_V(1, "  " << facet1->to_string());
            CGAL_SS3_TRANSF_TRACE_V(1, "  " << facet2->to_string());
            CGAL_SS3_TRANSF_TRACE_V(1, "  " << facet3->to_string());
            result = false;
            break;
          }
        }
        if (!result) {
          break;
        }
      }
      if (!result) {
        break;
      }
    }
    return result;
  }

  /**
    * checks for degeneracies:
    *  - all pairs of planes should intersect in a non-degenerate line.
    *  - all triplets of planes should intersect in a point.
    * avoiding the O(n^3) naive complexity
    */
  static bool are_planes_in_general_position(const PolyhedronSPtr& polyhedron,
                                             std::vector<Stability_failure>* failures = nullptr)
  {
    CGAL_SS3_TRANSF_TRACE_V(16, "Check if planes are in general position...");
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    CGAL_precondition(polyhedron->facets().size() >= 3);

    // Three planes meet in a single point iff their normals are linearly independent.
    // With c_ij = n_i x n_j, we have det(n_i, n_j, n_k) = 0 iff c_ij and c_ik are parallel,
    // and thus c_ij = 0 detects parallel normals directly.

    // Two canonicalized projective normals are the same direction iff proportional with a positive factor
    struct Projective_normal { FT x, y, z; };
    using Direction = std::pair<Projective_normal, std::size_t>;

    // canonical := first non-zero coordinate is positive
    auto canonicalize = [](const Vector_3& c) -> Projective_normal
    {
      const FT& cx = c.x();
      const FT& cy = c.y();
      const FT& cz = c.z();

      if (cx < 0 || (cx == 0 && cy < 0) || (cx == 0 && cy == 0 && cz < 0)) {
        return { -cx, -cy, -cz };
      } else {
        return { cx, cy, cz };
      }
    };

    // Strict weak ordering on sign-canonicalized non-zero triples.
    //
    // Precondition (what makes the cross-multiplications below valid): the
    // first non-zero coordinate of each input is > 0, so every denominator the
    // ratios are taken over is strictly positive and multiplying by it
    // preserves order.
    //
    // Category = position of the first non-zero coordinate. Categories are
    // disjoint and projectively separated, so ordering by category first is
    // consistent; within a category the order is lexicographic on the
    // coordinate ratios, compared without division.
    auto projective_compare = [](const Projective_normal& a,
                                 const Projective_normal& b) -> bool
    {
      auto get_category = [](const Projective_normal& v) -> int {
        if (v.x > 0) return 0;
        if (v.y > 0) return 1;
        return 2;
      };

      const int cat_a = get_category(a);
      const int cat_b = get_category(b);

      if (cat_a != cat_b) {
        return cat_a < cat_b;
      }

      if (cat_a == 0) {
        // Both x > 0, so compare y_a/x_a with y_b/x_b, then z_a/x_a with z_b/x_b.
        const FT ya_xb = a.y * b.x;
        const FT yb_xa = b.y * a.x;
        if (ya_xb != yb_xa) {
          return ya_xb < yb_xa;
        }
        return a.z * b.x < b.z * a.x;
      }

      if (cat_a == 1) {
        // Both x == 0, y > 0, so compare z_a/y_a with z_b/y_b.
        return a.z * b.y < b.z * a.y;
      }

      // both are (0, 0, z) with z > 0, hence identical directions.
      return false;
    };

    // the comparator refuses both orders <=> same projective direction
    auto projective_equal = [&projective_compare](const Projective_normal& a,
                                                  const Projective_normal& b) -> bool
    {
      return (!projective_compare(a, b) && !projective_compare(b, a));
    };

    std::vector<std::pair<FacetSPtr, Vector_3> > normals;
    const std::size_t nf = polyhedron->facets().size();
    normals.reserve(nf);

    for (const FacetSPtr& facet : polyhedron->facets()) {
      const Vector_3 n = facet->supporting_plane().orthogonal_vector();
      normals.emplace_back(facet, n);
    }

    std::vector<Direction> directions;
    directions.reserve(nf - 1);

    for (std::size_t i=0; i<nf; ++i) {
      directions.clear();
      const Vector_3& n1 = normals[i].second;
      for (std::size_t j=i+1; j<nf; ++j) {
        const Vector_3& n2 = normals[j].second;
        const Vector_3 c_ij = CGAL::cross_product(n1, n2);
        if (c_ij == CGAL::NULL_VECTOR) { // Parallel normals: *every* triplet containing both facets is degenerate
          std::size_t k = 0;
          while (k == i || k == j) {
            ++k;
          }
          CGAL_SS3_TRANSF_TRACE_V(1, "Degenerate facet pair: " << normals[i].first->id() << " " << normals[j].first->id() << " -1");
          if (failures) {
            failures->push_back({VertexSPtr(), normals[i].first, normals[j].first, normals[k].first, FT(-1)});
            continue;
          } else {
            return false;
          }
        }

        directions.push_back(std::make_pair(canonicalize(c_ij), j));
      }

      // Duplicate direction <=> c_ij || c_ik <=> det(n_i, n_j, n_k) == 0.
      std::sort(directions.begin(), directions.end(),
                [&projective_compare](const Direction& d1, const Direction& d2) -> bool {
                  return projective_compare(d1.first, d2.first);
                });

      const auto dup = std::adjacent_find(
          directions.begin(), directions.end(),
          [&projective_equal](const Direction& d1, const Direction& d2) -> bool {
            return projective_equal(d1.first, d2.first);
          });

      if (dup != directions.end()) {
        const std::size_t jidx = dup->second;
        const std::size_t kidx = (std::next(dup))->second;
        CGAL_SS3_TRANSF_TRACE_V(1, "Degenerate facet triplet: " << normals[i].first->id() << " " << normals[jidx].first->id() << " " << normals[kidx].first->id());
        if (failures) {
          failures->push_back({VertexSPtr(), normals[i].first, normals[jidx].first, normals[kidx].first, FT(-2)});
          continue;
        } else {
          return false;
        }
      }
    }

    if (failures) {
      return failures->empty();
    } else {
      return true;
    }
  }

  static bool is_triangle_polyhedron(const PolyhedronSPtr& polyhedron)
  {
    for (const FacetSPtr& facet : polyhedron->facets()) {
      if (facet->vertices().size() != 3) {
        return false;
      }
    }
    return true;
  }

  static double rand_offset(const double c, const double amplitude)
  {
    // smallest displacement that actually changes a coordinate of magnitude |c|: one ulp,
    // floored at ulp(1) such that a coordinate near zero still moves enough
    auto coordinate_ulp = [](const double c) {
      return (std::max)(std::abs(c), 1.0) * std::numeric_limits<double>::epsilon();
    };

    constexpr double min_ulps = 8.;
    if (amplitude < min_ulps * coordinate_ulp(c)) {
      return 0.;
    }

    std::uniform_real_distribution<> dist(-amplitude, amplitude);
    return dist(gen());
  }

  /**
   * randomly perturbs every vertex of 'polyhedron', by an amount relative to the coordinate magnitudes.
   *
   * \returns false if some vertex could not be moved at all, in which case it keeps whatever
   *          degeneracies the perturbation was meant to break.
   */
  static bool rand_move_points(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_TRANSF_TRACE_V(4, "Moving points randomly...");
    CGAL_SS3_DEBUG_SPTR(polyhedron);

    // If we are applying a random point perturbation, the mesh must be a triangle mesh.
    // Otherwise, points will no longer be on the supporting planes of their incident facets.
    CGAL_precondition(is_triangle_polyhedron(polyhedron));
    CGAL_precondition(!polyhedron->vertices().empty());

    ConfigurationSPtr config = Configuration::get_instance();

    const double epsilon = config->get_double("Preprocessing", "perturbation_epsilon");
    CGAL_precondition(epsilon > 0.);

    // Characteristic length: the bbox diagonal. Translation invariant, so it measures the size
    // of the object rather than its distance from the origin. 'magnitude' measures the latter,
    // and is only used to report that the two have diverged.
    std::array<double, 3> lo = { (std::numeric_limits<double>::max)(),
                                 (std::numeric_limits<double>::max)(),
                                 (std::numeric_limits<double>::max)() };
    std::array<double, 3> hi = { std::numeric_limits<double>::lowest(),
                                 std::numeric_limits<double>::lowest(),
                                 std::numeric_limits<double>::lowest() };

    for (const VertexSPtr& vertex : polyhedron->vertices()) {
      const Point_3& p = vertex->point();
      const std::array<double, 3> c = { CGAL::to_double(p.x()),
                                        CGAL::to_double(p.y()),
                                        CGAL::to_double(p.z()) };
      for (int i = 0; i < 3; ++i) {
        lo[i] = (std::min)(lo[i], c[i]);
        hi[i] = (std::max)(hi[i], c[i]);
      }
    }

    double sq_diag = 0., magnitude = 0.;
    for (int i = 0; i < 3; ++i) {
      const double span = hi[i] - lo[i];
      sq_diag += span * span;
      magnitude = (std::max)({ magnitude, std::abs(lo[i]), std::abs(hi[i]) });
    }

    double diag_length = std::sqrt(sq_diag);
    CGAL_assertion(diag_length > 0);

    CGAL_SS3_TRANSF_TRACE_V(8, "Points will be moved randomly...");
    CGAL_SS3_TRANSF_TRACE_V(8, "  perturbation_epsilon (relative) = " << epsilon);
    CGAL_SS3_TRANSF_TRACE_V(8, "  characteristic length = " << diag_length<< ", magnitude = " << magnitude);

    if (magnitude > 4. * diag_length) {
      // The perturbation is then driven by the distance from the origin rather than by the size
      // of the object, i.e. it is coarser, relative to the model, than the configured epsilon.
      CGAL_SS3_TRANSF_TRACE_V(1, "WARNING: the model sits far from the origin (magnitude "
          << magnitude << " vs extent " << diag_length << "); the perturbation is "
          "grid-limited. Recentring the model on its bbox would restore the full precision "
          "(the translation is exact, by Sterbenz's lemma).");
    }

    for (const VertexSPtr& vertex : polyhedron->vertices()) {
      const Point_3& p = vertex->point();
      const std::array<double, 3> c = { CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()) };

      // The offsets are applied in double and the result stored as a double, so that the new
      // coordinate is a single dyadic rational: no lazy DAG, and static filters apply. Nothing
      // is lost, since the value is random anyway.
      std::array<double, 3> nc;
      for (int i = 0; i < 3; ++i) {
        const double amplitude = epsilon * (std::max)(std::abs(c[i]), diag_length);
        nc[i] = c[i] + rand_offset(c[i], amplitude);
      }

      if (nc == c) {
        CGAL_SS3_TRANSF_TRACE_V(1, "Warning: V" << vertex->id() << "(" << p << ") did not move during perturbation");
      }

      const Point_3 new_pos{ FT(nc[0]), FT(nc[1]), FT(nc[2]) };
      CGAL_SS3_TRANSF_TRACE_V(32, "V" << vertex->id() << " moved from " << p << " to " << new_pos);
      vertex->set_point(new_pos);
    }

    // recompute planes with the new point coordinates
    polyhedron->init_planes();

    // @fixme with this normalization, planes no longer go exactly through points, which can be
    // an issue during high-degree splitting. A solution would be to have the whole algorithm
    // have predicates that are either point-based or plane-based.
    Transformation::normalize_facet_planes(polyhedron);

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/rand_moved.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

    CGAL_postcondition(polyhedron && polyhedron->is_consistent());

    return true;
  }

  /**
  * nudges the plane coefficients but ensure that the perturbed plane goes through 0, 1, or 2 fixed points.
  * If 0 points: nudge all coefficients independently.
  * If 1 point: nudge (a, b, c), recompute d so the plane passes through the point.
  * If 2 points: nudge (a, b, c) with the constraint that the new plane passes through both points.
  */
  template <typename VertexRange>
  static void perturbPlaneCoefficientsFixedPoints(const FacetSPtr& facet,
                                                  const double range,
                                                  const VertexRange& fixed_vertices)
  {
    CGAL_SS3_TRANSF_TRACE_V(32, "Perturb (Fixed) F" << facet->id() << " [size: " << facet->vertices().size() << "]");
    CGAL_SS3_TRANSF_TRACE_V(32, "  From coefficients [" << facet->supporting_plane().a() << " " << facet->supporting_plane().b() << " "
                                                        << facet->supporting_plane().c() << " " << facet->supporting_plane().d() << "]");
    CGAL_SS3_TRANSF_TRACE_V(32, "  with " << fixed_vertices.size() << " fixed vertices");
    CGAL_SS3_TRANSF_TRACE_CODE(for (const VertexSPtr& fixed_vertex : fixed_vertices))
    CGAL_SS3_TRANSF_TRACE_V(32, "    fixed V" << fixed_vertex->id() << " at " << fixed_vertex->point());

    CGAL_SS3_TRANSF_TRACE_V(32, "  Nudge range = " << range);

    CGAL_precondition(Transformation::has_normalized_plane(facet));
    CGAL_precondition(range > 0.);

    boost::container::small_vector<const Point_3*, 3> fixed_points;
    for (const VertexSPtr& fixed_vertex : fixed_vertices) {
      fixed_points.push_back(&(fixed_vertex->point()));
    }

    const std::size_t fixed_points_count = fixed_points.size();
    CGAL_assertion(fixed_points_count < 3);

    // In [r/2, r] to avoid near-zero nudges, and cancellations.
    // Note that planes have normalized coefficients.
    auto signed_magnitude = [&](const double r) -> double
    {
      CGAL_precondition(r > 0.);
      std::uniform_real_distribution<> mdist(0.5 * r, r);
      const double m = mdist(gen());
      return std::bernoulli_distribution(0.5)(gen()) ? m : -m;
    };

    auto nudge = [&](const FT& v)
    {
      // Since we are perturbing, we might as well collapse the DAG of 'v'.
      // The point is also that once 'nv' is a double, its interval will be a singleton,
      // and we will have access to static filters
      const double step = signed_magnitude(range);
      const double nv = CGAL::to_double(v) + step;
      CGAL_assertion(nv != CGAL::to_double(v)); // 'range' too small for this magnitude
      return nv;
    };

    // 0 fixed points: nudge (a, b, c), recompute d so the plane passes through the facet centroid
    if (fixed_points_count == 0) {
      double cx = 0.;
      double cy = 0.;
      double cz = 0.;
      unsigned int vertex_count = 0;
      for (const VertexSPtr& vertex : facet->vertices()) {
        const Point_3& p = vertex->point();
        cx += CGAL::to_double(p.x());
        cy += CGAL::to_double(p.y());
        cz += CGAL::to_double(p.z());
        ++vertex_count;
      }
      CGAL_assertion(vertex_count > 0);
      const double x0 = cx / double(vertex_count);
      const double y0 = cy / double(vertex_count);
      const double z0 = cz / double(vertex_count);

      const double na = nudge(facet->supporting_plane().a());
      const double nb = nudge(facet->supporting_plane().b());
      const double nc = nudge(facet->supporting_plane().c());
      const double nd = -(na * x0 + nb * y0 + nc * z0);

      facet->set_plane(Plane_3{na, nb, nc, nd});
    } else if (fixed_points_count == 1) {
      // 1 fixed point: nudge (a, b, c), recompute d so the plane passes through the point
      const Point_3& p0 = *(fixed_points[0]);

      const double na = nudge(facet->supporting_plane().a());
      const double nb = nudge(facet->supporting_plane().b());
      const double nc = nudge(facet->supporting_plane().c());

      const FT& x0 = p0.x();
      const FT& y0 = p0.y();
      const FT& z0 = p0.z();
      FT d = - (na * x0 + nb * y0 + nc * z0);
      facet->set_plane(Plane_3{na, nb, nc, d});
      CGAL_postcondition(facet->supporting_plane().has_on(p0));
    } else if (fixed_points_count == 2) {
#if 1
      // The planes containing p0 and p1 form a 2-dimensional linear subspace (a pencil)
      // of the 4-dimensional coefficient space (a,b,c,d).
      // We build an exact (division-free) basis {(N1,D1), (N2,D2)} of that pencil, and set
      //  (a1, b1, c1, d1) = alpha * (N1,D1) + beta * (N2,D2)
      // giving a constrained, nudged plane close to the current one.

      const Point_3& p0 = *(fixed_points[0]);
      const Point_3& p1 = *(fixed_points[1]);
      CGAL_assertion(p0 != p1);

      auto dot3 = [](const double a[3], const double b[3]) -> double {
        return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
      };
      auto norm3 = [&dot3](const double a[3]) -> double {
        return std::sqrt(dot3(a, a));
      };

      const FT ux = p1.x() - p0.x();
      const FT uy = p1.y() - p0.y();
      const FT uz = p1.z() - p0.z();

      const double u_d[3] = { CGAL::to_double(ux),
                              CGAL::to_double(uy),
                              CGAL::to_double(uz) };
      const double au[3] = { std::abs(u_d[0]), std::abs(u_d[1]), std::abs(u_d[2]) };
      const double ul = norm3(u_d);
      CGAL_assertion(ul > 0.);

      // Pivot on the largest component of u.
      // Then |N1 x N2| = |u_pivot| * |u|, and the angle between N1 and N2 is >= 60 degrees
      // Indeed, if a = |u_pivot| is the largest and b, c are the others,
      // |cos| = bc / (sqrt(b^2+a^2) * sqrt(c^2+a^2)) <= bc / (b*sqrt(2) * c*sqrt(2)) = 1/2).
      // The 2x2 solve below is therefore well-conditioned.
      int pivot = 0;
      if (au[1] >= au[0] && au[1] >= au[2]) {
        pivot = 1;
      } else if (au[2] >= au[0] && au[2] >= au[1]) {
        pivot = 2;
      }

      // Compute the basis of the pencil
      // D_i = -(N_i . p0) is written expanded such that every product has magnitude ~|p0|*|u|
      // (no |p0|^2 terms): this avoids the cancellation of the Pluecker form p0 x p1
      // and preserves interval-filter margin.
      FT N1x, N1y, N1z, D1;
      FT N2x, N2y, N2z, D2;

      switch (pivot) {
        case 0: // |ux| largest
          N1x = uy;
          N1y = - ux;
          N1z = FT(0);
          N2x = uz;
          N2y = FT(0);
          N2z = - ux;
          D1 = ux * p0.y() - uy * p0.x();
          D2 = ux * p0.z() - uz * p0.x();
          break;
        case 1: // |uy| largest
          N1x = - uy;
          N1y =  ux;
          N1z = FT(0);
          N2x = FT(0);
          N2y =  uz;
          N2z = - uy;
          D1 = uy * p0.x() - ux * p0.y();
          D2 = uy * p0.z() - uz * p0.y();
          break;
        default: // |uz| largest
          N1x = - uz;
          N1y = FT(0);
          N1z =  ux;
          N2x = FT(0);
          N2y = - uz;
          N2z =  uy;
          D1 = uz * p0.x() - ux * p0.z();
          D2 = uz * p0.y() - uy * p0.z();
          break;
      }

      // select a plane in the pencil

      const double n1[3] = { CGAL::to_double(N1x), CGAL::to_double(N1y), CGAL::to_double(N1z) };
      const double n2[3] = { CGAL::to_double(N2x), CGAL::to_double(N2y), CGAL::to_double(N2z) };
      const double l1 = norm3(n1);
      const double l2 = norm3(n2);
      CGAL_assertion(l1 > 0. && l2 > 0.);
      const double e1[3] = { n1[0]/l1, n1[1]/l1, n1[2]/l1 };
      const double e2[3] = { n2[0]/l2, n2[1]/l2, n2[2]/l2 };

      // Target direction: cast to double to drop the DAG of the previous plane
      double t[3] = { CGAL::to_double(facet->supporting_plane().a()),
                      CGAL::to_double(facet->supporting_plane().b()),
                      CGAL::to_double(facet->supporting_plane().c()) };
      const double tn = norm3(t);
      CGAL_assertion(tn > 0.);
      t[0] /= tn;
      t[1] /= tn;
      t[2] /= tn;

      // Only directions orthogonal to u are reachable.
      // |t.uhat| = sin(phi), phi = the angle by which the two anchors force the normal to swing.
      const double uh[3] = { u_d[0]/ul, u_d[1]/ul, u_d[2]/ul };
      const double tu = dot3(t, uh);
      double tp[3] = { t[0] - tu*uh[0], t[1] - tu*uh[1], t[2] - tu*uh[2] };
      const double tpn = norm3(tp); // == cos(phi)
      double phi = std::atan2(std::abs(tu), tpn);

      // if the new facet's normal is (nearly) parallel to the anchor edge direction,
      // then the resulting plane through p0,p1 is not close to the current one.
      const double threshold = 1e-8;
      const bool degenerate = (tpn <= threshold);
      if (degenerate) {
        // Return a valid plane, and let other mechanisms downstream deal with this bad perturbation...
        CGAL_SS3_TRANSF_TRACE_V(32, "  Warning: F" << facet->id() << ": normal nearly parallel to the anchor edge (|cos| = " << tpn << ")");
        tp[0] = e1[0];
        tp[1] = e1[1];
        tp[2] = e1[2];
        phi = 0.5 * CGAL_PI;
      } else {
        tp[0] /= tpn;
        tp[1] /= tpn;
        tp[2] /= tpn;
      }

      // NOTE: 'phi' is typically orders of magnitude larger than 'range' (the anchors force
      // the normal to swing much more than we perturb it). Two facets that share both anchors
      // are therefore projected onto nearly the same element of the pencil, and only 'theta'
      // (plus the jitter below) separates them.

      // Rotate around 'u' by a random angle
      const double theta = signed_magnitude(range);
      const double ct = std::cos(theta), st = std::sin(theta);

      const double w[3] = { uh[1]*tp[2] - uh[2]*tp[1],
                            uh[2]*tp[0] - uh[0]*tp[2],
                            uh[0]*tp[1] - uh[1]*tp[0] };

      const double tj[3] = { ct*tp[0] + st*w[0],
                             ct*tp[1] + st*w[1],
                             ct*tp[2] + st*w[2] };

      // Express 'tj' in the (unit) basis (e1,e2) of u^perp.
      // Caveat: when tj is close to e1 (the common case, since the pencil basis is built
      // from u and the normal is nearly orthogonal to u), 'r2 - g*r1' cancels almost
      // completely and 'beta' retains only a handful of significant bits.
      // That is one of the two reasons for the jitter below.
      const double g = dot3(e1, e2);
      const double r1 = dot3(e1, tj);
      const double r2 = dot3(e2, tj);
      const double det = 1.0 - g*g;
      CGAL_assertion(det > 0.5);
      const double alpha = (r1 - g*r2) / det / l1; // coefficient of N1
      const double beta  = (r2 - g*r1) / det / l2; // coefficient of N2

      // Round alpha,beta onto a common dyadic exponent: one shared power-of-two
      // denominator instead of two unrelated ones, both numerators <= 2^52.
      const double amax = (std::max)(std::abs(alpha), std::abs(beta));
      CGAL_assertion(amax > 0.);
      int aexp = 0;
      std::frexp(amax, &aexp); // amax in [2^(aexp-1), 2^aexp)
      const int shift = 52 - aexp;
      const double scl     = std::ldexp(1.0, shift);
      const double inv_scl = std::ldexp(1.0, -shift);
      CGAL_assertion(scl > 0. && std::isfinite(scl) && inv_scl > 0.);

      const double lam_d = std::round(alpha * scl); // integral, |.| <= 2^52
      const double mu_d  = std::round(beta  * scl);
      CGAL_assertion(lam_d != 0. || mu_d != 0.);

      const FT inv_scl_ft(inv_scl); // exact power of two

      // Exact sub-ulp jitter.
      //
      // The reachable set of 'beta' across the whole 'theta' range is only a few dozen
      // multiples of the 2^-shift quantum (and 'beta' itself carries only ~8 significant
      // bits because of the cancellation noted above), so two facets sharing the same two
      // anchors can round to the very same (lam_d, mu_d) and end up with planes.
      // Adding a random exact multiple of 2^-(shift + jitter) breaks that tie.
      constexpr int jitter = 24;
      CGAL_assertion(shift + jitter < 1000); // jitter step must stay normal
      const double jitter_step = std::ldexp(1.0, -(shift + jitter));
      std::uniform_int_distribution<int> jdist(-(1 << (jitter - 1)), (1 << (jitter - 1)));
      const int jitter_lam = jdist(gen());
      const int jitter_mu  = jdist(gen());

      const FT alpha_ft = FT(lam_d) * inv_scl_ft + FT(jitter_lam) * FT(jitter_step);
      const FT beta_ft  = FT(mu_d)  * inv_scl_ft + FT(jitter_mu)  * FT(jitter_step);

      CGAL_SS3_TRANSF_TRACE_V(64, "  pencil: phi = " << phi << ", theta = " << theta
                                  << ", lam = " << lam_d << " (+" << jitter_lam << "/2^" << jitter << ")"
                                  << ", mu = "  << mu_d  << " (+" << jitter_mu  << "/2^" << jitter << ")");
      CGAL_USE(phi);

      // Back to the exact world
      const FT a1 = alpha_ft * N1x + beta_ft * N2x;
      const FT b1 = alpha_ft * N1y + beta_ft * N2y;
      const FT c1 = alpha_ft * N1z + beta_ft * N2z;
      const FT d1 = alpha_ft * D1  + beta_ft * D2;

      facet->set_plane(Plane_3{a1, b1, c1, d1});

      // By construction, for any 'alpha' and 'beta':
      //   a1*p0 + d1 = alpha*(N1.p0 + D1) + beta*(N2.p0 + D2) = 0
      //   a1*p1 + d1 = alpha*(N1.u)       + beta*(N2.u)       = 0
      CGAL_postcondition(facet->supporting_plane().has_on(p0));
      CGAL_postcondition(facet->supporting_plane().has_on(p1));

      // (a1,b1,c1) reproduces the UNIT vector tj, so the plane is already
      // normalized to ~1 ulp: no rescaling (and no extra 53-bit factor) needed.
      // The new normal is within theta + phi of the old one.
      CGAL_assertion_code(double nd[3];)
      CGAL_assertion_code(nd[0] = CGAL::to_double(a1);)
      CGAL_assertion_code(nd[1] = CGAL::to_double(b1);)
      CGAL_assertion_code(nd[2] = CGAL::to_double(c1);)
      CGAL_assertion_code(const double ndn = norm3(nd);)
      CGAL_assertion_code(double nu[3];)
      CGAL_assertion_code(nu[0] = nd[0]/ndn;)
      CGAL_assertion_code(nu[1] = nd[1]/ndn;)
      CGAL_assertion_code(nu[2] = nd[2]/ndn;)
      CGAL_assertion_code(const double cosang = dot3(nu, t);)
      CGAL_assertion(ndn > 0.);
      CGAL_assertion(std::abs(ndn - 1.0) < 1e-9);
      CGAL_assertion(degenerate || cosang >= std::cos(std::abs(theta) + phi) - 1e-9);
#else
      // 2 fixed points: construct a plane through both points, nudge the normal within the allowed family
      const Point_3& p0 = *(fixed_points[0]);
      const Point_3& p1 = *(fixed_points[1]);
      CGAL_assertion(p0 != p1);

      const FT& p0x = p0.x();
      const FT& p0y = p0.y();
      const FT& p0z = p0.z();
      const FT& p1x = p1.x();
      const FT& p1y = p1.y();
      const FT& p1z = p1.z();

      // Direction vector between points
      const FT ux = p1x - p0x;
      const FT uy = p1y - p0y;
      const FT uz = p1z - p0z;
      const FT uu = ux*ux + uy*uy + uz*uz;

      // Original normal
      const FT& a0 = facet->supporting_plane().a();
      const FT& b0 = facet->supporting_plane().b();
      const FT& c0 = facet->supporting_plane().c();

      // Project original normal onto plane orthogonal to u
      const FT dot = a0*ux + b0*uy + c0*uz;
      const FT scale = dot / uu;
      const FT ab = a0 - scale * ux;
      const FT bb = b0 - scale * uy;
      const FT cb = c0 - scale * uz;

      // Find a direction to nudge (cross product)
      // v = u x B = u x (N - (dot / uu) u) = u x N - (dot / uu) u x u = u x N
      // const FT vx = uy * cb - uz * bb;
      // const FT vy = uz * ab - ux * cb;
      // const FT vz = ux * bb - uy * ab;
      const FT vx = uy * c0 - uz * b0;
      const FT vy = uz * a0 - ux * c0;
      const FT vz = ux * b0 - uy * a0;

      // Nudge the normal
      const double epsilon = signed_magnitude(range);
      const FT a1 = ab + epsilon * vx;
      const FT b1 = bb + epsilon * vy;
      const FT c1 = cb + epsilon * vz;
      const FT d1 = - (a1 * p0x + b1 * p0y + c1 * p0z);
      facet->set_plane(Plane_3{a1, b1, c1, d1});
      CGAL_postcondition(facet->supporting_plane().has_on(p0));
      CGAL_postcondition(facet->supporting_plane().has_on(p1));
#endif
    }

    CGAL_SS3_TRANSF_TRACE_V(32, "  To coefficients [" << facet->supporting_plane().a() << " " << facet->supporting_plane().b() << " "
                                                      << facet->supporting_plane().c() << " " << facet->supporting_plane().d() << "]");

    CGAL_postcondition(Transformation::has_normalized_plane(facet));
  }

  // Modify the polyhedron to enforce the following properties in the output:
  // - The polyhedron is in general position: no triplet of facets' supporting planes
  //   intersect in something else than a point.
  // - The polyhedron is stable: every triplet of facets' supporting planes incident to the same
  //   vertex is an intersection that is a fixed, bounded distance away from the original
  //   input position.
  // - The polyhedron is composed of degree 3 vertices
  //
  // The algorithm is composed of 2 parts:
  // - First part: ensure the first two conditions (general position, stability)
  // - Second part: split the high-degree vertices
  //
  // The first part is roughly:
  // - Perturb all planes randomly as to obtain the general position property
  // - Freeze as many large polygonal faces as possible
  // - Enforce stability by anchoring facets to a random position at unstable vertices
  //
  // The second part is roughly:
  // - Translate all facets a little bit to ensure that all triplets of plane intersect
  //   in unique points (since vertices are stable from part 1, we can always reduce
  //   the translation if we lose stability).
  // - Split high-degree vertices into degree-3 vertices such that the surface stays embedded,
  //   with the vertex splitter of the configuration.
  //
  static bool apply_plane_perturbation(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_TRANSF_TRACE_V(4, "Plane perturbation");

    CGAL_SS3_DEBUG_SPTR(polyhedron);

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/perturbation_input.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

    CGAL_precondition_code(for (const FacetSPtr& f : polyhedron->facets()))
    CGAL_precondition(Transformation::has_normalized_plane(f));

    ConfigurationSPtr config = Configuration::get_instance();
    double nudge_range = config->get_double("Preprocessing", "perturbation_epsilon");
    CGAL_SS3_TRANSF_TRACE_V(8, "Input nudge range: " << nudge_range);

    // -- PART 1 --
    // Compute *perturbed* planes such that at a given vertex, any 3-intersection of incident
    // planes intersect closely to the input vertex.

    CGAL_SS3_TRANSF_TRACE_V(8, "Part 1: preprocess planes");

    CGAL::unordered_flat_map<VertexSPtr, Point_3> original_points;
    for (const VertexSPtr& v : polyhedron->vertices()) {
      original_points[v] = v->point();
    }

    CGAL::unordered_flat_map<FacetSPtr, Plane_3> original_planes;
    for (const FacetSPtr& f : polyhedron->facets()) {
      CGAL_SS3_TRANSF_TRACE_V(32, "Original plane of F" << f->id() << " is " << f->supporting_plane());
      original_planes[f] = f->supporting_plane();
    }

    CGAL::unordered_flat_map<VertexSPtr, std::array<double, 3> > vertex_tolerances;

    // The tolerance is relative to the coordinate magnitude, with the bbox diagonal as lower bound
    // so that it scales with the input
    CGAL::Bbox_3 input_bbox;
    for (const VertexSPtr& v : polyhedron->vertices()) {
      input_bbox += v->point().bbox();
    }
    const double input_diagonal = std::sqrt(input_bbox.squared_diagonal_length());
    const double characteristic_length = (input_diagonal > 0) ? input_diagonal : 1.0;
    const double relative_tol = 1e-7; // @fixme hardcoded

    // @fixme the vertex tolerance must be bounded by the LFS, otherwise we can't guarantee
    // that the vertex's link can be recovered in the arrangement
    for (const VertexSPtr& v : polyhedron->vertices()) {
      auto axis_tol = [&](const FT& c) {
        const double s = (std::max)(std::abs(CGAL::to_double(c)), characteristic_length);
        return relative_tol * s;
      };
      vertex_tolerances[v] = { axis_tol(v->point().x()),
                               axis_tol(v->point().y()),
                               axis_tol(v->point().z()) };
    }

    auto is_stable = [&](const VertexSPtr& v) -> bool
    {
      const Point_3& orig = original_points[v];
      const std::array<double, 3>& tol = vertex_tolerances[v];

      auto within_tolerance_box = [&](const Point_3& p) -> bool {
        return CGAL::abs(p.x() - orig.x()) <= tol[0] &&
               CGAL::abs(p.y() - orig.y()) <= tol[1] &&
               CGAL::abs(p.z() - orig.z()) <= tol[2];
      };

      for (auto it_wf1 = v->facets().begin(); it_wf1 != v->facets().end(); ++it_wf1) {
        if (FacetSPtr f1 = it_wf1->lock()) {
          for (auto it_wf2 = std::next(it_wf1); it_wf2 != v->facets().end(); ++it_wf2) {
            if (FacetSPtr f2 = it_wf2->lock()) {
              for (auto it_wf3 = std::next(it_wf2); it_wf3 != v->facets().end(); ++it_wf3) {
                if (FacetSPtr f3 = it_wf3->lock()) {
                  std::optional<Point_3> p_new = Kernel_wrapper::intersection(f1->supporting_plane(), f2->supporting_plane(), f3->supporting_plane());
                  if (!p_new.has_value()) {
                    CGAL_SS3_TRANSF_TRACE_V(1, "Warning: triplet of planes does not define a point! (a)");
                    CGAL_SS3_TRANSF_TRACE_V(1, "  faces: " << f1->id() << " " << f2->id() << " " << f3->id());
                    continue;
                  }

                  if (!within_tolerance_box(*p_new)) {
                    CGAL_SS3_TRANSF_TRACE_V(32, "  TOO FAR: " << v->to_string());
                    CGAL_SS3_TRANSF_TRACE_V(32, "  from " << orig << " to " << p_new.value());
                    CGAL_SS3_TRANSF_TRACE_V(32, "  |dx|=" << CGAL::abs(p_new->x() - orig.x()) << " VS tol_x=" << tol[0]);
                    CGAL_SS3_TRANSF_TRACE_V(32, "  |dy|=" << CGAL::abs(p_new->y() - orig.y()) << " VS tol_y=" << tol[1]);
                    CGAL_SS3_TRANSF_TRACE_V(32, "  |dz|=" << CGAL::abs(p_new->z() - orig.z()) << " VS tol_z=" << tol[2]);
                    CGAL_SS3_TRANSF_TRACE_V(32, "  F" << f1->id() << " [" << f1->supporting_plane().a() << " " << f1->supporting_plane().b() << " "
                                                                          << f1->supporting_plane().c() << " " << f1->supporting_plane().d() << "] || from original: "
                                                                          << CGAL::squared_distance(f1->supporting_plane(), orig) << " || from new: "
                                                                          << CGAL::squared_distance(f1->supporting_plane(), p_new.value()));
                    CGAL_SS3_TRANSF_TRACE_V(32, "  F" << f2->id() << " [" << f2->supporting_plane().a() << " " << f2->supporting_plane().b() << " "
                                                                          << f2->supporting_plane().c() << " " << f2->supporting_plane().d() << "] || from original: "
                                                                          << CGAL::squared_distance(f2->supporting_plane(), orig) << " || from new: "
                                                                          << CGAL::squared_distance(f2->supporting_plane(), p_new.value()));
                    CGAL_SS3_TRANSF_TRACE_V(32, "  F" << f3->id() << " [" << f3->supporting_plane().a() << " " << f3->supporting_plane().b() << " "
                                                                          << f3->supporting_plane().c() << " " << f3->supporting_plane().d() << "] || from original: "
                                                                          << CGAL::squared_distance(f3->supporting_plane(), orig) << " || from new: "
                                                                          << CGAL::squared_distance(f3->supporting_plane(), p_new.value()));
                    return false;
                  }
                }
              }
            }
          }
        }
      }

      CGAL_SS3_TRANSF_TRACE_V(64, "  V" << v->id() << " is stable");
      return true;
    };

#ifndef CGAL_NDEBUG
    CGAL_SS3_TRANSF_TRACE_CODE(std::vector<Stability_failure> failures;)
    CGAL_SS3_TRANSF_TRACE_V(32, "Is input in general position?\n" << are_planes_in_general_position(polyhedron, &failures));
#endif

#ifdef CGAL_SS3_DUMP_FILES
    std::ofstream out_unstable_before("results/input_unstable_vertices.xyz");
    out_unstable_before.precision(17);
    for (const VertexSPtr& v : polyhedron->vertices()) {
      if (!is_stable(v)) {
        out_unstable_before << v->point() << "\n";
      }
    }
    out_unstable_before.close();
#endif

    {
      // Some preprocessing: identify edges of the polyhedron whose vertices have three or more
      // common incident facets, i.e. the set intersection of the set of facets incident
      // to each edge extremity has size > 3.
      //
      // In such a configuration, we want to identify the facet(s) which are not incident
      // to the edge, i.e. the facet touches the source 'sv' and target 'tv' vertices, but there is
      // no edge 'sv-tv'. We split that facet such that 'sv' and 'tv' are on different facets
      // after the split.
      //
      // This has to be performed otherwise we are not in general position if these vertices
      // were to become anchors because 3+ faces would be all passing through the same line.

      std::list<FacetSPtr> facets_to_preprocess;
      for (const FacetSPtr& f : polyhedron->facets()) {
        facets_to_preprocess.push_back(f);
      }

      for (;;) {
        bool did_something = false;
        std::list<FacetSPtr> facets_to_exclude;

        for (const FacetSPtr& f : facets_to_preprocess) {
          for (const EdgeSPtr& e : f->edges()) {
            const VertexSPtr& sv = e->src(f);
            const VertexSPtr& tv = e->tgt(f);

            // @fixme if we do not simplify exact coplanarity, we could create a problematic
            // configuration with degree 3 vertices...
            if (sv->degree() <= 3 || tv->degree() <= 3) {
              continue;
            }

            CGAL::unordered_flat_set<FacetSPtr> sv_facets;
            CGAL::unordered_flat_set<FacetSPtr> tv_facets;
            ID_set<FacetSPtr> common_facets;

            for (const FacetWPtr& wf : sv->facets()) {
              if (FacetSPtr fptr = wf.lock()) {
                sv_facets.insert(fptr);
              }
            }

            for (const FacetWPtr& wf : tv->facets()) {
              if (FacetSPtr fptr = wf.lock()) {
                tv_facets.insert(fptr);
              }
            }

            for (const FacetSPtr& candidate : sv_facets) {
              if (tv_facets.find(candidate) != tv_facets.end()) {
                common_facets.insert(candidate);
              }
            }

            for (const FacetSPtr& fprime : common_facets) {
              if (fprime == f) {
                continue;
              }

              if (tv->next(fprime) == sv || sv->next(fprime) == tv) { // there is an edge
                continue;
              }

              facets_to_exclude.push_back(fprime);
              CGAL_SS3_TRANSF_TRACE_V(32, "Facet F" << fprime->id() << " needs triangulating due to missing edge between V" << sv->id() << " and V" << tv->id());

              // @todo Transformation::split() with minimal split to create only two facets?
              const Plane_3 original_plane = original_planes.at(fprime); // intentional copy
              original_planes.erase(fprime);

              auto [_, new_facets] = Transformation::triangulate_facet(fprime, polyhedron);
              for (const FacetSPtr& nf : new_facets) {
                original_planes[nf] = original_plane;
              }

              did_something = true;
              break;
            }

            if (did_something) {
              break;
            }
          }

          if (did_something) {
            break;
          }
        }

        for (const FacetSPtr& f : facets_to_exclude) {
          facets_to_preprocess.remove(f);
        }

        if (!did_something) {
          break;
        }

        CGAL_postcondition(polyhedron->is_consistent());
      }

#ifdef CGAL_SS3_DUMP_FILES
        IO::write_OBJ("results/perturbation_preprocessed.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

      // Freezing and anchoring
      {
        // Phase 0: perturb every facet plane.
        // Phase 1: greedily freeze the large polygons, then move every vertex to its anchor position
        //          (a random point of the intersection of its incident frozen facets, inside
        //          its tolerance box). A facet is frozen only if that intersection fits the box
        //          for each of its vertices.
        //          A posteriori, we have:
        //            (i)  every vertex is inside its tolerance box, and
        //            (ii) every frozen facet's supporting plane passes exactly through all of its vertices.
        //
        // Phase 2: pop the most unstable vertex, anchor it in one of the facets responsible for
        //          the violation, recompute that facet's supporting plane through its anchors,
        //          and update the incident vertices. Repeat until every vertex is stable.
        CGAL::unordered_flat_map<FacetSPtr, boost::container::small_vector<VertexSPtr, 3> > anchors;
        CGAL::unordered_flat_set<FacetSPtr> frozen_facets;
        CGAL::unordered_flat_map<VertexSPtr, boost::container::small_vector<FacetSPtr, 3> > frozen_at;

        auto in_tolerance_box = [&](const VertexSPtr& v, const Point_3& q) -> bool
        {
          const Point_3& p = original_points.at(v);
          const std::array<double, 3>& t = vertex_tolerances.at(v);

          CGAL_SS3_TRANSF_TRACE_V(64, "  x diff " << CGAL::abs(q.x() - p.x()) << " vs " << FT(t[0]));
          CGAL_SS3_TRANSF_TRACE_V(64, "  y diff " << CGAL::abs(q.y() - p.y()) << " vs " << FT(t[1]));
          CGAL_SS3_TRANSF_TRACE_V(64, "  z diff " << CGAL::abs(q.z() - p.z()) << " vs " << FT(t[2]));

          return CGAL::abs(q.x() - p.x()) <= FT(t[0]) &&
                 CGAL::abs(q.y() - p.y()) <= FT(t[1]) &&
                 CGAL::abs(q.z() - p.z()) <= FT(t[2]);
        };

        // Projection of 't' onto the intersection of the frozen facets at 'v' (plus 'cand', if
        // given). Empty if that intersection is empty, or if there are more than 3 planes --
        // generically they then have no common point at all.
        auto project_on_frozen = [&](const VertexSPtr& v,
                                     const Point_3& t,
                                     // Default argument is explicit at call time as a workaround for AppleClang 14
                                     const FacetSPtr& cand) -> std::optional<Point_3>
        {
          boost::container::small_vector<const Plane_3*, 4> pl;
          for (const FacetSPtr& g : frozen_at[v]) {
            pl.push_back(&(g->supporting_plane()));
          }
          if (cand) {
            pl.push_back(&(cand->supporting_plane()));
          }

          if (pl.size() > 3) {
            return std::nullopt;
          }
          if (pl.empty()) {
            return t;
          }
          if (pl.size() == 1) {
            return pl[0]->projection(t);
          }
          if (pl.size() == 2) {
            std::optional<Line_3> l = Kernel_wrapper::intersection(*pl[0], *pl[1]);
            if (!l.has_value()) {
              return std::nullopt;
            }
            return l->projection(t);
          }
          return Kernel_wrapper::intersection(*pl[0], *pl[1], *pl[2]);
        };

        auto random_point_in_box = [&](const VertexSPtr& v, const double shrink) -> Point_3
        {
          auto random_offset = [&](const double c, const double amplitude) -> double
          {
            // Uniform offset in [-amplitude, amplitude], or exactly 0 when the amplitude is too
            // small for the addition to move the coordinate at all
            constexpr double min_ulps = 8.0; // a few representable values on each side of 0
            if (amplitude < min_ulps * (std::max)(std::abs(c), 1.0) * std::numeric_limits<double>::epsilon()) {
              return 0.;
            }

            std::uniform_real_distribution<> dist(-amplitude, amplitude);
            return dist(gen());
          };

          const Point_3& p = original_points.at(v);
          const std::array<double, 3>& tol = vertex_tolerances.at(v);

          const double dx = random_offset(CGAL::to_double(p.x()), shrink * tol[0]);
          const double dy = random_offset(CGAL::to_double(p.y()), shrink * tol[1]);
          const double dz = random_offset(CGAL::to_double(p.z()), shrink * tol[2]);

          if (dx == 0. && dy == 0. && dz == 0.) {
            CGAL_SS3_TRANSF_TRACE_V(32, "    V" << v->id() << ": tolerance box too small to randomize the anchor position");
          }

          return { p.x() + FT(dx), p.y() + FT(dy), p.z() + FT(dz) };
        };

        auto is_anchor_of = [&](const VertexSPtr& v, const FacetSPtr& f) -> bool
        {
          const auto it = anchors.find(f);
          return it != anchors.end() && std::find(it->second.begin(), it->second.end(), v) != it->second.end();
        };

        auto anchor_count = [&](const FacetSPtr& f) -> std::size_t
        {
          const auto it = anchors.find(f);
          return (it != anchors.end()) ? it->second.size() : 0;
        };

        struct Vertex_stability_info
        {
          bool is_stable = true;
          double max_violation = 0.; // worst (max_i |d_i| / tol_i) over incident triplets
          FacetSPtr worst_facet;
        };

        struct Vertex_stability_record
        {
          VertexSPtr vertex;
          FacetSPtr facet;
          double max_violation;
          bool is_active = true;
          std::size_t vertex_id = -1;
        };

        struct Vertex_stability_record_less
        {
          explicit Vertex_stability_record_less(const std::vector<Vertex_stability_record>* records = nullptr)
            : records(records)
          {}

          bool operator()(std::size_t lhs, std::size_t rhs) const
          {
            CGAL_precondition(records != nullptr);
            const Vertex_stability_record& l = (*records)[lhs];
            const Vertex_stability_record& r = (*records)[rhs];
            if (l.max_violation != r.max_violation)
              return l.max_violation > r.max_violation;
            return l.vertex_id < r.vertex_id;
          }

          const std::vector<Vertex_stability_record>* records;
        };

        auto evaluate_vertex_stability = [&](const VertexSPtr& v) -> Vertex_stability_info
        {
          CGAL_SS3_TRANSF_TRACE_V(32, "Check stability of V" << v->id() << " (deg: " << v->degree() << ")");

          const Point_3& p = original_points.at(v);
          const std::array<double, 3>& tol = vertex_tolerances.at(v);
          CGAL_precondition(tol[0] > 0. && tol[1] > 0. && tol[2] > 0.);
          const FT tol_ft[3] = { FT(tol[0]), FT(tol[1]), FT(tol[2]) }; // exact

          std::vector<FacetSPtr> facets;
          for (auto it = v->facets().begin(); it != v->facets().end(); ++it) {
            if (FacetSPtr f = it->lock()) {
              facets.push_back(f);
            }
          }

          Vertex_stability_info info;

          for (auto it1 = facets.begin(); it1 != facets.end(); ++it1) {
            const FacetSPtr& f1 = *it1;
            for (auto it2 = std::next(it1); it2 != facets.end(); ++it2) {
              const FacetSPtr& f2 = *it2;
              for (auto it3 = std::next(it2); it3 != facets.end(); ++it3) {
                const FacetSPtr& f3 = *it3;

                std::optional<Point_3> q = Kernel_wrapper::intersection(f1->supporting_plane(),
                                                                        f2->supporting_plane(),
                                                                        f3->supporting_plane());
                if (!q.has_value()) {
                  CGAL_SS3_TRANSF_TRACE_V(1, "Warning: triplet of planes does not define a point!");
                  CGAL_SS3_TRANSF_TRACE_V(1, "  faces: " << f1->id() << " " << f2->id() << " " << f3->id());
                  continue;
                }

                const FT dx = CGAL::abs(q->x() - p.x());
                const FT dy = CGAL::abs(q->y() - p.y());
                const FT dz = CGAL::abs(q->z() - p.z());

                if (dx <= tol_ft[0] && dy <= tol_ft[1] && dz <= tol_ft[2]) {
                  continue;
                }

                const double violation = (std::max)({ CGAL::to_double(dx) / tol[0],
                                                      CGAL::to_double(dy) / tol[1],
                                                      CGAL::to_double(dz) / tol[2] });

                if (info.worst_facet && violation <= info.max_violation) {
                  continue;
                }

                // candidates: facets of the triplet that are neither frozen nor already anchored at v
                boost::container::small_vector<FacetSPtr, 3> cands;
                for (const FacetSPtr& cf : { f1, f2, f3 }) {
                  if (frozen_facets.count(cf) != 0 || is_anchor_of(v, cf)) {
                    continue;
                  }
                  cands.push_back(cf);
                }

                if (cands.empty()) {
                  // being here means all three planes would pass through v->point(), so their common
                  // point would be v->point(), which is inside the box.
                  CGAL_SS3_TRANSF_TRACE_V(1, "Error: unstable triplet with no absorber at V" << v->id()
                      << " [F" << f1->id() << " F" << f2->id() << " F" << f3->id() << "]");
                  return {};
                }

                CGAL_SS3_TRANSF_TRACE_V(64, "  V" << v->id() << " too far by " << violation
                                            << " [F" << f1->id() << " F" << f2->id() << " F" << f3->id() << "]");
                CGAL_SS3_TRANSF_TRACE_V(64, "    from " << p << " to " << *q);
                CGAL_SS3_TRANSF_TRACE_V(64, "    |d| " << dx << " " << dy << " " << dz
                                            << " VS " << tol[0] << " " << tol[1] << " " << tol[2]);

                info.is_stable = false;
                info.max_violation = violation;
                info.worst_facet = *std::min_element(cands.begin(), cands.end(),
                  [&](const FacetSPtr& lf, const FacetSPtr& rf) -> bool
                  {
                    // a triangle is wiggle room / does not need triangulating
                    if (lf->is_triangle() != rf->is_triangle()) {
                      return lf->is_triangle();
                    }
                    // avoid facets that would give a 4th anchor
                    const std::size_t la = anchor_count(lf), ra = anchor_count(rf);
                    if ((la == 3) != (ra == 3)) {
                      return la < ra;
                    }
                    // prefer small faces
                    const std::size_t sl = lf->vertices().size(), sr = rf->vertices().size();
                    if (sl != sr) {
                      return sl < sr;
                    }
                    return lf->id() < rf->id();
                  });

                CGAL_SS3_TRANSF_TRACE_V(64, "    worst is F" << info.worst_facet->id());
              }
            }
          }

          CGAL_assertion(info.is_stable != bool(info.worst_facet));

          if (info.is_stable) {
            CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " is stable");
          } else {
            CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " is unstable, exceeding its box by factor " << info.max_violation);
          }

          return info;
        };

        auto recompute_facet_plane = [&](const FacetSPtr& f)
        {
          CGAL_SS3_TRANSF_TRACE_V(32, "Recompute F" << f->id());
          CGAL_SS3_TRANSF_TRACE_V(32, "  From coefficients [" << f->supporting_plane().a() << " " << f->supporting_plane().b() << " "
                                                              << f->supporting_plane().c() << " " << f->supporting_plane().d() << "]");

          CGAL_precondition(frozen_facets.count(f) == 0);
          CGAL_precondition(original_planes.count(f));

          const auto& anchor_vertices = anchors[f];
          CGAL_SS3_TRANSF_TRACE_CODE(for (const VertexSPtr& v : anchor_vertices))
          CGAL_SS3_TRANSF_TRACE_V(32, "    V" << v->id() << " is an anchor of F" << f->id() << " at " << v->point());

          if (anchor_vertices.size() < 3) {
            perturbPlaneCoefficientsFixedPoints(f, nudge_range, anchor_vertices);
          } else {
            // 3 anchors: the plane is fully determined, with no perturbation of its own.
            // Its randomness comes from the random position of anchors.
            const Point_3& p0 = anchor_vertices[0]->point();
            const Point_3& p1 = anchor_vertices[1]->point();
            const Point_3& p2 = anchor_vertices[2]->point();
            CGAL_assertion(!CGAL::collinear(p0, p1, p2));

            Plane_3 new_pl(p0, p1, p2);

            // The order of the anchors is arbitrary, so use the original normal for orientation
            const Plane_3& opl = original_planes.at(f);
            CGAL_assertion(new_pl.orthogonal_vector() * opl.orthogonal_vector() != 0);
            if (new_pl.orthogonal_vector() * opl.orthogonal_vector() < 0) {
              new_pl = new_pl.opposite();
            }

            f->set_plane(new_pl);
            Transformation::normalize_facet_plane(f);

            CGAL_postcondition(f->supporting_plane().has_on(p0));
            CGAL_postcondition(f->supporting_plane().has_on(p1));
            CGAL_postcondition(f->supporting_plane().has_on(p2));

            CGAL_SS3_TRANSF_TRACE_V(32, "  To coefficients [" << f->supporting_plane().a() << " " << f->supporting_plane().b() << " "
                                                              << f->supporting_plane().c() << " " << f->supporting_plane().d() << "] [3 anchors]");
          }
        };

        // -----------------------------------------------------------------------------------------
        // Phase 0: initial perturbation
        // -----------------------------------------------------------------------------------------

        CGAL_SS3_TRANSF_TRACE_V(16, "Initial plane perturbations");
        for (const FacetSPtr& f : polyhedron->facets()) {
          recompute_facet_plane(f);
        }

        CGAL_postcondition(are_planes_in_general_position(polyhedron));

        // -----------------------------------------------------------------------------------------
        // Phase 1: greedy freezing
        // -----------------------------------------------------------------------------------------
        //
        // Freeze a facet only if every one of its vertices still has an anchor position inside
        // its tolerance box.
        {
          std::vector<FacetSPtr> order(polyhedron->facets().begin(), polyhedron->facets().end());
          std::sort(order.begin(), order.end(), [](const FacetSPtr& a, const FacetSPtr& b) {
            if (a->vertices().size() != b->vertices().size()) {
              return a->vertices().size() > b->vertices().size();
            }
            return a->id() < b->id();
          });

          for (const FacetSPtr& f : order) {
            if (f->is_triangle()) {
              continue; // triangles are used for wiggle room
            }

            bool ok = true;
            for (const VertexSPtr& v : f->vertices()) {
              const std::optional<Point_3> q = project_on_frozen(v, original_points.at(v), f);
              if (!q.has_value() || !in_tolerance_box(v, *q)) {
                CGAL_SS3_TRANSF_TRACE_V(32, "cannot freeze F" << f->id()
                                            << " because of V" << v->id() << "(" << v->point() << ")");
                ok = false;
                break;
              }
            }
            if (!ok) {
              continue;
            }

            frozen_facets.insert(f);
            for (const VertexSPtr& v : f->vertices()) {
              frozen_at[v].push_back(f);
            }
            CGAL_SS3_TRANSF_TRACE_V(16, "freeze F" << f->id() << " (" << f->vertices().size() << " vertices)");
          }

          CGAL_SS3_TRANSF_TRACE_V(8, "frozen facets: " << frozen_facets.size() << " / " << polyhedron->facets().size());
        }

        // ---------------------------------------------------------------------
        // Phase 2a: anchor positions
        // ---------------------------------------------------------------------
        //
        // A random point of the tolerance box, projected onto the frozen structure. Projection is
        // not box-preserving, so the amplitude is halved until the result lands back inside
        {
          CGAL_SS3_TRANSF_TRACE_CODE(unsigned int n_fallback = 0;)

          for (const VertexSPtr& v : polyhedron->vertices()) {
            const Point_3& p = original_points.at(v);
            const std::optional<Point_3> closest = project_on_frozen(v, p, FacetSPtr());
            CGAL_assertion(closest.has_value());
            CGAL_assertion(in_tolerance_box(v, *closest));

            Point_3 q = *closest;
            bool randomized = false;

            double shrink = 1.0;
            for (int attempt = 0; attempt < 8; ++attempt, shrink *= 0.5) {
              const Point_3 t = random_point_in_box(v, shrink);
              const std::optional<Point_3> r = project_on_frozen(v, t, FacetSPtr());
              CGAL_assertion(r.has_value());
              if (in_tolerance_box(v, *r)) {
                q = *r;
                randomized = true;
                break;
              }
            }

            if (!randomized) {
              CGAL_SS3_TRANSF_TRACE_CODE(++n_fallback;)
              CGAL_SS3_TRANSF_TRACE_V(1, "Warning: V" << v->id() << ": no random anchor position available, "
                                          "falling back on the closest point");
            }

            v->set_point(q);

            CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " anchored at " << q
                << " [" << frozen_at[v].size() << " frozen], distance from original: "
                << CGAL::approximate_sqrt(CGAL::squared_distance(q, p)));
          }

          CGAL_SS3_TRANSF_TRACE_V(8, "vertices with no randomized anchor: " << n_fallback
              << " / " << polyhedron->vertices().size());

          // a frozen facet should pass exactly through all of its vertices.
          CGAL_assertion_code(
            for (const FacetSPtr& f : frozen_facets)
              for (const VertexSPtr& v : f->vertices())
                CGAL_assertion(f->supporting_plane().has_on(v->point()));
          )
        }

        // ---------------------------------------------------------------------
        // Phase 2b: anchoring
        // ---------------------------------------------------------------------

        CGAL_assertion(polyhedron->is_consistent());

        std::vector<Vertex_stability_record> unstable_vertices;
        CGAL::unordered_flat_map<VertexSPtr, std::size_t> unstable_record_indices;

  #ifdef CGAL_SS3_DUMP_FILES
        std::ofstream out_unstable_base("results/base_unstable_vertices.xyz");
        out_unstable_base.precision(17);
  #endif

        CGAL_SS3_TRANSF_TRACE_V(16, "Initial stable/unstable classification");
        for (const VertexSPtr& v : polyhedron->vertices()) {
          const Vertex_stability_info info = evaluate_vertex_stability(v);
          if (!info.is_stable) {
  #ifdef CGAL_SS3_DUMP_FILES
            out_unstable_base << v->point() << "\n";
  #endif
            unstable_record_indices[v] = unstable_vertices.size();
            unstable_vertices.push_back({v, info.worst_facet, info.max_violation, true,
                                        static_cast<std::size_t>(v->id())});
          }
        }

  #ifdef CGAL_SS3_DUMP_FILES
        out_unstable_base.close();
  #endif

        using Stability_queue = Modifiable_priority_queue<std::size_t,
                                                          Vertex_stability_record_less,
                                                          boost::identity_property_map,
                                                          CGAL_BOOST_PAIRING_HEAP>;
        Stability_queue pq(polyhedron->vertices().size(), Vertex_stability_record_less(&unstable_vertices));
        for (std::size_t i = 0; i < unstable_vertices.size(); ++i) {
          pq.push(i);
        }

        auto update_vertex_record = [&](const VertexSPtr& v)
        {
          CGAL_SS3_TRANSF_TRACE_V(32, "update record of V" << v->id());
          const Vertex_stability_info info = evaluate_vertex_stability(v);

          const auto it = unstable_record_indices.find(v);
          if (it != unstable_record_indices.end()) {
            Vertex_stability_record& record = unstable_vertices[it->second];
            record.vertex = v;
            record.vertex_id = static_cast<std::size_t>(v->id());
            if (info.is_stable) {
              CGAL_SS3_TRANSF_TRACE_V(64, "V" << v->id() << " is now stable");
              if (pq.contains(it->second)) {
                pq.erase(it->second);
              }
              record.is_active = false;
              record.facet = nullptr;
              record.max_violation = 0.;
            } else {
              record.is_active = true;
              record.facet = info.worst_facet;
              record.max_violation = info.max_violation;
              if (pq.contains(it->second)) {
                pq.update(it->second);
              } else {
                pq.push(it->second);
              }
            }
          } else if (!info.is_stable) {
            const std::size_t index = unstable_vertices.size();
            unstable_vertices.push_back({v, info.worst_facet, info.max_violation, true,
                                        static_cast<std::size_t>(v->id())});
            unstable_record_indices[v] = index;
            CGAL_SS3_TRANSF_TRACE_V(64, "new unstable vertex");
            pq.push(index);
          }
        };

        while (!pq.empty()) {
          CGAL_SS3_TRANSF_TRACE_V(16, "stable/unstable: main loop (" << pq.size() << ")");

          const std::size_t unstable_index = pq.top_and_pop();
          const Vertex_stability_record record = unstable_vertices[unstable_index];
          if (!record.is_active) {
            continue;
          }

          const VertexSPtr v = record.vertex;
          const FacetSPtr f = record.facet;
          CGAL_SS3_TRANSF_TRACE_V(16, "pop V" << v->id() << " / F" << f->id()
                                      << " (violation " << record.max_violation << ")");

          CGAL_assertion(frozen_facets.count(f) == 0);
          CGAL_assertion(!is_anchor_of(v, f));

          // The vertex is already at its anchor position (phase 1b); anchoring is only a matter
          // of pinning 'f' to it.
          auto& facet_anchors = anchors[f];
          facet_anchors.push_back(v);

          std::vector<FacetSPtr> facets_to_recompute;

          // only a polygon can reach 4 anchors
          if (facet_anchors.size() > 3) {
            CGAL_assertion(!f->is_triangle());
            CGAL_SS3_TRANSF_TRACE_V(8, "  Must triangulate F" << f->id());

            const boost::container::small_vector<VertexSPtr, 3> old_anchors(facet_anchors.begin(),
                                                                            facet_anchors.end());
            const Plane_3 original_plane = original_planes.at(f); // intentional copy

            auto [_, new_facets] = Transformation::triangulate_facet(f, polyhedron);
            original_planes.erase(f);
            anchors.erase(f);

            for (const FacetSPtr& nf : new_facets) {
              original_planes[nf] = original_plane;
              // a triangle inherits the anchors that are among its vertices
              for (const VertexSPtr& w : nf->vertices()) {
                if (std::find(old_anchors.begin(), old_anchors.end(), w) != old_anchors.end()) {
                  anchors[nf].push_back(w);
                }
              }
              CGAL_assertion(anchors[nf].size() <= 3);
              facets_to_recompute.push_back(nf);
            }
          } else {
            facets_to_recompute.push_back(f);
          }

          CGAL_SS3_TRANSF_TRACE_V(32, facets_to_recompute.size() << " facet(s) to recompute");
          for (const FacetSPtr& nf : facets_to_recompute) {
            recompute_facet_plane(nf);
            for (const VertexSPtr& iv : nf->vertices()) {
              update_vertex_record(iv);
            }
          }
        }

        CGAL_SS3_TRANSF_TRACE_CODE(for (const FacetSPtr& f : polyhedron->facets()))
        CGAL_SS3_TRANSF_TRACE_V(32, "  F" << f->id()
                                      << (frozen_facets.count(f) ? " [frozen]" : "")
                                      << " [" << anchor_count(f) << " anchors]"
                                      << " [" << f->supporting_plane() << "]");

#ifdef CGAL_SS3_DUMP_FILES
        IO::write_OBJ("results/perturbation_general_position.obj", polyhedron, parameters::do_not_triangulate_faces(true));
        IO::write_OBJ("results/perturbation_general_position-triangulated.obj", polyhedron, parameters::do_not_triangulate_faces(false));
#endif
        CGAL_postcondition(are_planes_in_general_position(polyhedron));

        CGAL_postcondition_code(for (const VertexSPtr& v : polyhedron->vertices()))
        CGAL_postcondition(is_stable(v));
      }

      CGAL_SS3_TRANSF_TRACE_V(8, "Shift facets incident to high-degree vertices");

      // Now, we have stability and some planes even go through anchors where needed.
      // Since we have stability and general position, we can split high-degree vertices
      // by slighlty shifting planes, thus creating an arrangement of planes within which
      // we select the new surface.

      // Only facets incident to a high-degree vertex need this random translation.
      CGAL_SS3_TRANSF_TRACE_CODE(std::size_t hdv = 0;)

      CGAL::unordered_flat_set<FacetSPtr> facets_to_translate;
      for (const VertexSPtr& v : polyhedron->vertices()) {
        if (v->degree() > 3) {
          CGAL_SS3_TRANSF_TRACE_CODE(++hdv;)
          for (const FacetWPtr& wf : v->facets()) {
            if (FacetSPtr f = wf.lock()) {
              facets_to_translate.insert(f);
            }
          }
        }
      }

      CGAL_SS3_TRANSF_TRACE_V(8, "Shift " << facets_to_translate.size() << " facets incident to " << hdv << " high-degree vertices");

      CGAL::unordered_flat_map<FacetSPtr, Plane_3> pre_nudge_planes;
      CGAL::unordered_flat_map<FacetSPtr, FT> nudge_ranges;

      for (const FacetSPtr& f : facets_to_translate) {
        nudge_ranges[f] = nudge_range;
        pre_nudge_planes[f] = f->supporting_plane();
      }

      ID_set<FacetSPtr> active_facets(facets_to_translate.begin(), facets_to_translate.end());
      for (;;) {
        if (active_facets.empty()) {
          CGAL_SS3_TRANSF_TRACE_V(16, "  No facet needs translation reduction; stopping");
          break;
        }

        // compute the local set of vertices affected by the active facets this iteration
        CGAL::unordered_flat_set<VertexSPtr> vertices_to_check;
        for (const FacetSPtr& f : active_facets) {
          for (const VertexSPtr& fv : f->vertices()) {
            vertices_to_check.insert(fv);
          }
        }

        CGAL_assertion_code(for (const VertexSPtr& v : polyhedron->vertices()) {)
        CGAL_assertion_code(if (vertices_to_check.count(v)) { continue; })
        CGAL_assertion(is_stable(v));
        CGAL_assertion_code(})

        for (const FacetSPtr& f : active_facets) {
          const Plane_3& base_plane = pre_nudge_planes[f];
          const FT& nudge_coeff = nudge_ranges[f];

          CGAL_SS3_TRANSF_TRACE_V(32, "Perturb (Translate) Facet " << f->id());
          CGAL_SS3_TRANSF_TRACE_V(32, "  Nudge coefficient: " << nudge_coeff);
          CGAL_SS3_TRANSF_TRACE_V(32, "  From coefficients [" << f->supporting_plane().a() << " " << f->supporting_plane().b() << " "
                                                              << f->supporting_plane().c() << " " << f->supporting_plane().d() << "]");

          // the plane is translated in the direction in which the facet moves
          const FT nudged_d = Hds_utils::moves_outward(f) ? base_plane.d() - nudge_coeff // @todo invert
                                                          : base_plane.d() + nudge_coeff;
          Plane_3 nudged_plane { base_plane.a(), base_plane.b(), base_plane.c(), nudged_d };
          f->set_plane(nudged_plane);

          CGAL_SS3_TRANSF_TRACE_V(32, "  To coefficients [" << f->supporting_plane().a() << " " << f->supporting_plane().b() << " "
                                                            << f->supporting_plane().c() << " " << f->supporting_plane().d() << "]");
        }

        // Now, facets have updated with nudged planes -> check stability of the vertices affected
        // by those facets to ensure the nudge was small enough.
        bool all_stable = true;
        ID_set<FacetSPtr> next_active_facets;
        for (const VertexSPtr& v : vertices_to_check) {
          if (is_stable(v)) {
            CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " is stable => no longer checked");
            continue;
          }

          // @todo we could reduce only the nudge of one facet at a time (one of the facets responsible
          // for stability failure).
          CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " is unstable => reduce nudging of incident facets");
          all_stable = false;

          for (const FacetWPtr& wf : v->facets()) {
            if (FacetSPtr f = wf.lock()) {
              if (!nudge_ranges.count(f)) {
                continue;
              }

              CGAL_SS3_TRANSF_TRACE_V(32, "  F" << f->id() << " selected for nudge reduction");
              next_active_facets.insert(f);
            }
          }
        }

        if (all_stable) {
          CGAL_SS3_TRANSF_TRACE_V(8, "All vertices stable");
          break;
        }

        // apply a single reduction per facet now that next_active_facets is complete
        for (const FacetSPtr& f : next_active_facets) {
          auto it = nudge_ranges.find(f);
          CGAL_assertion(it != nudge_ranges.end());
          it->second *= FT(0.01);
          CGAL_SS3_TRANSF_TRACE_V(32, "  Nudge range of F" << f->id() << " set to " << it->second);
        }

        // next iteration only needs to consider facets that were reduced/are still active
        active_facets = next_active_facets;
      }

#ifdef CGAL_SS3_DUMP_FILES
        IO::write_OBJ("results/perturbation_anchored.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

      CGAL_SS3_TRANSF_TRACE_CODE(for (const VertexSPtr& v : polyhedron->vertices()))
      CGAL_SS3_TRANSF_TRACE_V(32, "V" << v->id() << " has length " << Size_shenanigans::length(v->point()));

      CGAL_SS3_TRANSF_TRACE_CODE(for (const FacetSPtr& f : polyhedron->facets()) )
      CGAL_SS3_TRANSF_TRACE_V(32, "F" << f->id() << " has length " << Size_shenanigans::length(f->supporting_plane()));

      CGAL_SS3_TRANSF_TRACE_CODE(for (const FacetSPtr& f : polyhedron->facets()) )
      CGAL_SS3_TRANSF_TRACE_V(32, "F" << f->id() << " has final plane " << f->supporting_plane());

      CGAL_postcondition(polyhedron->is_consistent());

      CGAL_postcondition(are_planes_in_general_position(polyhedron));

      CGAL_postcondition_code(for (const VertexSPtr& v : polyhedron->vertices()))
      CGAL_postcondition(is_stable(v));
    }

    // -- PART 2 --
    // The perturbation planes are now set up, split high-degree vertices

    CGAL_SS3_TRANSF_TRACE_V(4, "Part 2: split high-degree vertices");

    const Abstract_vertex_splitter_sptr vertex_splitter = create_vertex_splitter();

    std::list<VertexSPtr> vertices_to_split;
    for (const VertexSPtr& v : polyhedron->vertices()) {
      if (v->degree() > 3) {
        vertices_to_split.push_back(v);
      }
    }

    CGAL_SS3_TRANSF_TRACE_V(4, vertices_to_split.size() << " vertices to split");
    CGAL_SS3_TRANSF_TRACE_V(4, "Using " << vertex_splitter->to_string() << " to split vertices.");
    CGAL_SS3_TRANSF_TRACE_CODE(unsigned int vtsc = 0;)

    for (const VertexSPtr& vertex : vertices_to_split) {
      CGAL_SS3_TRANSF_TRACE_V(8, ++vtsc << " / " << vertices_to_split.size() << " Splitting " << vertex->to_string());

      if (!vertex_splitter->split_vertex(vertex)) {
        CGAL_SS3_TRANSF_TRACE_V(1, "Warning: failed to split " << vertex->to_string());
        return false;
      }

      CGAL_postcondition(polyhedron->is_consistent());
    }

    CGAL_postcondition_code(for (const VertexSPtr& v : polyhedron->vertices()))
    CGAL_postcondition(v->degree() == 3);

    bool success = Transformation::reset_points(polyhedron);
    if (!success) {
      CGAL_SS3_TRANSF_TRACE_V(1, "Warning: failed to reset point positions after split");
      return false;
    }

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/perturbation_final.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

    CGAL_postcondition(success);
    CGAL_postcondition(polyhedron && polyhedron->is_consistent());

    return true;
  }

  // The vertex splitter of the configuration
  static Abstract_vertex_splitter_sptr create_vertex_splitter()
  {
    ConfigurationSPtr config = Configuration::get_instance();
    std::string s_vertex_splitter = config->get_string("Algorithm", "vertex_splitter");
    if (s_vertex_splitter.compare("Search_vertex_splitter") == 0) {
      CGAL_SS3_SPLITTER_TRACE_V(4, "Using 'Search_vertex_splitter'.");
      return Search_vertex_splitter::create();
    } else if (s_vertex_splitter.compare("Combi_vertex_splitter") == 0) {
      CGAL_SS3_SPLITTER_TRACE_V(4, "Using 'Combi_vertex_splitter'.");
      return Combi_vertex_splitter::create();
    } else if (s_vertex_splitter.compare("Convex_vertex_splitter") == 0) {
      CGAL_SS3_SPLITTER_TRACE_V(4, "Using 'Convex_vertex_splitter'.");
      return Convex_vertex_splitter::create();
    } else {
      CGAL_SS3_SPLITTER_TRACE_V(1, "Warning: option '" << s_vertex_splitter << "' not found.");
      CGAL_SS3_SPLITTER_TRACE_V(1, "Using 'Search_vertex_splitter'.");
      return Search_vertex_splitter::create();
    }
  }

  // Perturbation to ensure generic configuration.
  // We always need to ensure that points are exactly on the planes of their incident facets.
  static bool apply_rand_perturbation(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_TRANSF_TRACE_V(4, "Applying random perturbations to the polyhedron...");

    // Generic approach
    Transformation::normalize_facet_planes(polyhedron); // @todo hasn't this already been done before?

    ConfigurationSPtr config = Configuration::get_instance();
    const bool safe_mode = config->get_Boolean("Preprocessing", "check_degenerate_configuration");
    const auto seed = config->get_ull("Preprocessing", "seed");

    CGAL_SS3_TRANSF_TRACE_V(4, "Seed to: " << seed);
    gen().seed(seed);

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    const bool ok = apply_plane_perturbation(polyhedron);

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_TRANSF_TRACE_V(4, "Perturbation time: " << timer.time());
#endif

    if (!ok) {
      CGAL_SS3_TRANSF_TRACE_V(1, "Error: perturbation failed");
      return false;
    }

    if (safe_mode) {
      CGAL_SS3_TRANSF_TRACE_V(8, "Safe mode is enabled, checking validity of the perturbation...");

      // @todo do not use a Surface_mesh
      using G = CGAL::Surface_mesh<Point_3>;

      if (!are_planes_in_general_position(polyhedron) ||
          Self_intersection::template has_self_intersecting_triangulated_surface<G>(polyhedron)) {
        CGAL_SS3_TRANSF_TRACE_V(1, "Error: the perturbation created a degenerate configuration");
        return false;
      }
    } else {
      CGAL_postcondition(are_planes_in_general_position(polyhedron));
      CGAL_postcondition(!Self_intersection::has_self_intersecting_surface(polyhedron));
    }

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/perturbed.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

    return true;
  }
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_POLYHEDRON_PERTURBATION_H */
