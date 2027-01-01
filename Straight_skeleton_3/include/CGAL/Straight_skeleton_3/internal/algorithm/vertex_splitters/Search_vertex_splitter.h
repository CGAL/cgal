// Copyright (c) 2026 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_SEARCH_VERTEX_SPLITTER_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_SEARCH_VERTEX_SPLITTER_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/vertex_splitters/Abstract_vertex_splitter.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/vertex_splitters/Combinatorial_vertex_splitter.h>
#include <CGAL/Straight_skeleton_3/internal/kernel/Straight_skeleton_traits_3.h>

#include <CGAL/aff_transformation_tags.h>
#include <CGAL/assertions.h>
#include <CGAL/enum.h>
#include <CGAL/Origin.h>

#include <algorithm>
#include <array>
#include <cstdlib>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

// Splits of a vertex of degree d > 3 whose facets' planes are in general position (as after the perturbation).
//
// With the facets of the vertex in CCW order, a split is a triangulation of the d-gon of the facets:
// a diagonal (a, b) means an edge between facets a and b; a triangle (a, b, c) means a vertex.
// Facets i-1 and i are always connected since they're neighbor in the input, and the dual is a ray.
//
// A split is valid iff the surface it defines is embedded: no two edges of a facet cross,
// and no edge crosses a facet. This only depends on the orders of the points on the lines
// of the arrangement of the d planes (Split_arrangement), so the validity of a split
// is a combinatorial property, and a valid split is sought among the triangulations of the d-gon.

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

class Split_arrangement
{
public:
  int size() const
  {
    return d_;
  }

  int rank(const int a, const int b, const int c) const
  {
    CGAL_precondition(a != b && c != a && c != b);
    return ranks_[index(a, b, c)];
  }

private:
  int index(const int i, const int j, const int k) const
  {
    return (i * d_ + j) * d_ + k;
  }

public:
  CGAL::Orientation orientation(const int i, const int j, const int k) const
  {
    CGAL_precondition(i != j && j != k && i != k);
    return orientations_[index(i, j, k)];
  }

  CGAL::Sign ray_orientation(const int i) const
  {
    CGAL_precondition(0 <= i && i < d_);
    return rays_[i];
  }

public:
  // builds the information required by the triangulation algorithm:
  // - The *rank* of (a,b,c) is the position (from 0 to d-3) of the intersection point
  //   of planes {a,b,c} on the intersection line of planes {a, b}, along n_min(a,b) x n_max(a,b).
  // - The *ray orientation* of i is the sign of the direction of the edge of the vertex
  //   between facets i-1 and i, along n_min x n_max of these facets.
  template <typename NormalsOrientation, typename PlanesOrientation, typename RayOrientation>
  void build(const int d,
             const NormalsOrientation& normals_orientation,
             const PlanesOrientation& planes_orientation,
             const RayOrientation& ray_orientation)
  {
    CGAL_precondition(d > 3);

    d_ = d;
    orientations_.assign(d * d * d, CGAL::ZERO);
    ranks_.assign(d * d * d, 0);
    rays_.assign(d, CGAL::ZERO);

    for (int i=0; i<d; ++i) {
      for (int j=i+1; j<d; ++j) {
        for (int k=j+1; k<d; ++k) {
          const CGAL::Orientation o = normals_orientation(i, j, k);
          CGAL_assertion(o != CGAL::ZERO); // since we are in general position
          orientations_[index(i, j, k)] = orientations_[index(j, k, i)] = orientations_[index(k, i, j)] = o;
          orientations_[index(j, i, k)] = orientations_[index(i, k, j)] = orientations_[index(k, j, i)] = -o;
        }
      }
    }

    // The rank of c on an oriented line {a,b} is the position when counting from the source, starting at 0,
    // ending at d-3 (a and b have no position, so d-1-2 = d-3).
    //
    // Rank is done by comparing all points along the line, and giving the farther one +1 for each
    // comparison (so kind of a round robin): the one that wins most get max rank and is the farthest,
    // etc.
    //
    // If the normal of l points in the direction of the oriented line {a,b}, then det(a, b, l)
    // is *positive* and c is farther if c is on the *positive* side of the plane l (and inversely).
    // Thus, along the intersection line of planes {a,b} with a < b, the intersection point
    // of planes {a, b, c} is farther than the intersection point of planes {a, b, l}
    // iff it lies on the side 'orientation(a, b, l)' of plane l.
    auto count = [&](const int a, const int b, const int c, const int l, const bool is_c_larger)
    {
      CGAL_precondition(a < b && c < l);
      ++ranks_[is_c_larger ? index(a, b, c) : index(a, b, l)];
    };

    for (int i=0; i<d; ++i) {
      for (int j=i+1; j<d; ++j) {
        for (int k=j+1; k<d; ++k) {
          for (int l=k+1; l<d; ++l) {
            // The orientation (i.e. sign of the determinant) of the planes {i, j, k, l} is equal
            // to orientation(i, j, k) times the side of plane l on which the intersection point
            // of planes {i, j, k} lies (pivot on (3,3) after reducing the rest of the last column
            // to zeros).
            const CGAL::Orientation o = planes_orientation(i, j, k, l);
            CGAL_assertion(o != CGAL::ZERO);
            const CGAL::Orientation ijk = orientation(i, j, k), ijl = orientation(i, j, l),
                                    ikl = orientation(i, k, l), jkl = orientation(j, k, l);
            count(i, j, k, l, o * ijk == ijl);
            count(i, k, j, l, o * ijk == ikl);
            count(i, l, j, k, o * ijl == ikl);
            count(j, k, i, l, o * ijk == jkl);
            count(j, l, i, k, o * ijl == jkl);
            count(k, l, i, j, o * ikl == jkl);
          }
        }
      }
    }

    for (int a=0; a<d; ++a) {
      for (int b=a+1; b<d; ++b) {
        for (int c=0; c<d; ++c) {
          ranks_[index(b, a, c)] = ranks_[index(a, b, c)];
        }
      }
    }

    for (int i=0; i<d; ++i) {
      rays_[i] = ray_orientation(i);
      CGAL_assertion(rays_[i] != CGAL::ZERO);
    }
  }

private:
  int d_ = 0;
  std::vector<CGAL::Orientation> orientations_;
  std::vector<int> ranks_;
  std::vector<CGAL::Sign> rays_;
};

// The triangulation is built by locking a triangle and creating sub-polygons on its sides, starting
// from the side (d-1, 0). A sub-polygon (i, j, p) is the polygon of the facets i to j, whose side (i, j)
// is a diagonal whose other triangle has apex p (-1 for the side (d-1, 0)). An edge is complete when
// its two triangles are known (one for a ray), and a facet when its edges are complete: self-intersection
// checks are performed with complete edges and facets.
//
// The apexes are sorted by increasing number of points of the arrangement in the edges of
// the best triangulation of the sub-polygon with this apex (the edges of the valid split
// of a convex vertex contain none).
class Split_search
{
public:
  using Diagonals = std::vector<std::pair<int, int> >;

  explicit Split_search(const Split_arrangement& arrangement)
    : arrangement_(arrangement), d_(arrangement.size())
  { }

  // Returns 'false' if no valid split is found after trying 'max_candidates_n' triangles
  bool find(Diagonals& diagonals, const std::size_t max_candidates_n)
  {
    CGAL_precondition(d_ > 3);
    compute_costs();

    adjacencies_.assign(d_ * d_, false);
    for (int m=0; m<d_; ++m) {
      adjacencies_[m * d_ + (m+1) % d_] = adjacencies_[((m+1) % d_) * d_ + m] = true; // boundaries
    }
    apexes_.assign(d_ * d_, {{ -1, -1 }});
    complete_edges_.clear();

    // Arbitrarily take that ray as starting point. There is no difference from a cost point of view,
    // since the cost of a triangulation is independent of the order from which we read edge costs.
    sub_polygons_ = {{{ 0, d_-1, -1 }}};

    candidates_n_ = 0;
    max_candidates_n_ = max_candidates_n;

    if (!extend()) {
      return false;
    }

    diagonals.clear();
    for (int a=0; a<d_; ++a) {
      for (int b=a+2; b<d_; ++b) {
        if (are_adjacent(a, b) && !(a == 0 && b == d_-1)) {
          diagonals.emplace_back(a, b);
        }
      }
    }
    return true;
  }

  std::size_t number_of_tested_candidates() const { return candidates_n_; }

private:
  // ===============================================================================================
  // Costs
  // The cost of an edge / a ray is the number of points of the arrangement between the extremities.

  // the ray between facets i-1 and i, from the intersection point of planes {i-1, i, k}
  int ray_cost(const int i, const int k) const
  {
    const int r = arrangement_.rank((i-1+d_) % d_, i, k);
    return (arrangement_.ray_orientation(i) == CGAL::POSITIVE) ? (d_ - 3 - r) : r;
  }

  // the edge from {a, b, x} to {a, b, y}
  int edge_cost(const int a, const int b, const int x, const int y) const
  {
    return std::abs(arrangement_.rank(a, b, x) - arrangement_.rank(a, b, y)) - 1;
  }

  // cost(i, j, p): fewest points in the edges of a triangulation of the sub-polygon (i, j, p),
  // including the edge (i, j).
  // Complexity is O(d^4), but actual cost is small next to the computation of the arrangement.
  void compute_costs()
  {
    cost_.assign(d_ * d_ * d_, 0);
    for (int len=1; len<d_-1; ++len) {
      for (int i=0; i+len<d_; ++i) {
        const int j = i + len;
        for (int p=0; p<d_; ++p) {
          if (p >= i && p <= j) {
            continue;
          }
          if (len == 1) {
            cost(i, j, p) = ray_cost(j, p);
            continue;
          }
          int best = (std::numeric_limits<int>::max)();
          for (int k=i+1; k<j; ++k) {
            // cost(i,k,j) and cost(k,j,i) were computed when len was smaller
            best = (std::min)(best, edge_cost(i, j, k, p) + cost(i, k, j) + cost(k, j, i));
          }
          cost(i, j, p) = best;
        }
      }
    }
  }

  int& cost(const int i, const int j, const int p)
  {
    CGAL_precondition(i < j && (p < i || p > j));
    return cost_[(i * d_ + j) * d_ + p];
  }

private:
  bool are_adjacent(const int a, const int b) const { return adjacencies_[a * d_ + b]; }
  bool is_complete(const int a, const int b) const { return apexes_[a * d_ + b][0] >= 0; }

  // the facet m is complete iff its two sides are: the polygon is covered by the placed triangles
  // and the pending sub-polygons, and a pending sub-polygon that contains m contains one of its sides
  bool is_complete(const int m) const { return is_complete((m+d_-1) % d_, m) && is_complete(m, (m+1) % d_); }

  // checks if the intersection point of planes {a, b, m} is strictly inside the complete edge (a, b)
  bool in_edge(const int a, const int b, const int m) const
  {
    CGAL_precondition(is_complete(a, b));

    const int r = arrangement_.rank(a, b, m);
    const std::array<int, 2>& t = apexes_[a * d_ + b];
    if (t[1] < 0) { // ray
      const int i = ((a+1) % d_ == b) ? b : a;
      return (arrangement_.ray_orientation(i) == CGAL::POSITIVE) ? (r > arrangement_.rank(a, b, t[0]))
                                                                 : (r < arrangement_.rank(a, b, t[0]));
    } else { // edge
      const int r1 = arrangement_.rank(a, b, t[0]),
                r2 = arrangement_.rank(a, b, t[1]);
      return (r1 < r && r < r2) || (r2 < r && r < r1);
    }
  }

  // checks if the intersection point of {m, a, b} is strictly inside the facet m
  // This is done by counting the number of intersection with the boundary of the facet m:
  // the edges of facet m that the line of planes {m, x} (with x in {a, b}, not adjacent to m)
  // crosses after the point are counted.
  // The facet m (like all facets) is unbounded, and we need to count correctly if one end of {m,x}
  // does not intersect the facet. This fact is given by the directions A and B of the rays
  // between facets m-1 and m, and m and m+1 (the facet is counterclockwise from A to B around its normal).
  bool in_facet(const int m, const int a, const int b) const
  {
    CGAL_precondition(is_complete(m));
    CGAL_precondition(m != a && m != b);

    const int x = are_adjacent(m, a) ? b : a;
    const int y = (x == a) ? b : a;
    CGAL_precondition(!are_adjacent(m, x));

    const int ry = arrangement_.rank(m, x, y);
    int crossings = 0;
    for (int z=0; z<d_; ++z) {
      if (are_adjacent(m, z) && arrangement_.rank(m, x, z) > ry && in_edge(m, z, x)) {
        ++crossings;
      }
    }

    // directions as multiples of n_m x n_i
    auto sign = [](const int i, const int j) {
      return (i < j) ? CGAL::POSITIVE : CGAL::NEGATIVE;
    };

    const int mp = (m+d_-1) % d_, mn = (m+1) % d_;
    const CGAL::Sign alpha = arrangement_.ray_orientation(m) * sign(m, mp);
    const CGAL::Sign beta = arrangement_.ray_orientation(mn) * sign(m, mn);
    const CGAL::Sign gamma = sign(m, x);
    const CGAL::Orientation ab = alpha * beta * arrangement_.orientation(m, mp, mn);
    const CGAL::Orientation aw = alpha * gamma * arrangement_.orientation(m, mp, x);
    const CGAL::Orientation wb = gamma * beta * arrangement_.orientation(m, x, mn);
    const bool ends_inside = (ab == CGAL::POSITIVE) ? (aw == CGAL::POSITIVE && wb == CGAL::POSITIVE)
                                                    : (aw == CGAL::POSITIVE || wb == CGAL::POSITIVE);

    // If we end up inside, no crossing (or an even number of crossing) means we were already inside
    // Inversely, if it does not stay in the facet, then one crossing means we're leaving
    //
    return ends_inside != (crossings % 2 == 1);
  }

  // The edge (a, b) crosses no other complete edge of facets a and b, and no complete facet
  bool is_valid_edge(const int a, const int b) const
  {
    CGAL_precondition(is_complete(a, b));

    for (const int f : { a, b }) {
      const int o = (f == a) ? b : a;
      const std::array<int, 2>& t = apexes_[f * d_ + o];
      for (int z=0; z<d_; ++z) {
        if (z == o || z == t[0] || z == t[1]) {
          continue;
        }
        // edges (f, o) and (f, z) are not consecutive
        if (is_complete(f, z) && in_edge(f, o, z) && in_edge(f, z, o)) {
          return false;
        }
      }
    }
    for (int m=0; m<d_; ++m) {
      if (m == a || m == b) {
        continue;
      }
      // the intersection must be both strictly on the edge and within the facet
      if (is_complete(m) && in_edge(a, b, m) && in_facet(m, a, b)) {
        return false;
      }
    }
    return true;
  }

  // No complete edge crosses the facet m
  bool is_valid_facet(const int m) const
  {
    CGAL_precondition(is_complete(m));

    for (const std::pair<int, int>& e : complete_edges_) {
      if (e.first == m || e.second == m) {
        continue;
      }
      if (in_edge(e.first, e.second, m) && in_facet(m, e.first, e.second)) {
        return false;
      }
    }
    return true;
  }

  // ===============================================================================================
  // Depth-first search

  // Triangulates the last pending sub-polygon, and the next ones
  bool extend()
  {
    if (sub_polygons_.empty()) {
      return true;
    }

    const std::array<int, 3> top = sub_polygons_.back();
    sub_polygons_.pop_back();
    const int i = top[0], j = top[1], p = top[2];

    // the apexes by cost
    std::vector<std::pair<int, int> > candidates;
    for (int k=i+1; k<j; ++k) {
      candidates.emplace_back(((p < 0) ? ray_cost(0, k)
                                       : edge_cost(i, j, k, p)) + cost(i, k, j) + cost(k, j, i), k);
    }
    std::sort(candidates.begin(), candidates.end());

    for (const std::pair<int, int>& candidate : candidates) {
      if (++candidates_n_ > max_candidates_n_) {
        break;
      }
      if (try_triangle(i, j, p, candidate.second)) {
        return true;
      }
    }

    sub_polygons_.push_back(top);
    return false;
  }

  // Adds the triangle (i, k, j) to the pending sub-polygon (i, j, p) and, if no constraint is violated,
  // goes on with the next pending sub-polygons; restores the triangulation otherwise
  bool try_triangle(const int i, const int j, const int p, const int k)
  {
    CGAL_precondition(i < k && k < j);

    // mark (i, k) and (k, j)
    adjacencies_[i * d_ + k] = adjacencies_[k * d_ + i] = true;
    adjacencies_[j * d_ + k] = adjacencies_[k * d_ + j] = true;

    // the edges completed by the triangle
    const std::size_t first_new_edge = complete_edges_.size();
    auto complete = [&](const int a, const int b, const int x, const int y)
    {
      apexes_[a * d_ + b] = apexes_[b * d_ + a] = {{ x, y }};
      complete_edges_.emplace_back(a, b);
    };

    if (p < 0) {
      complete(0, d_-1, k, -1);
    } else {
      complete(i, j, p, k);
    }

    // fix the rays if k is boundary-adjacent to i or j
    if (k == i+1) {
      complete(i, k, j, -1);
    }
    if (j == k+1) {
      complete(k, j, i, -1);
    }

    const bool left = (k - i >= 2), right = (j - k >= 2);

    bool valid = true;
    for (std::size_t e=first_new_edge; e<complete_edges_.size() && valid; ++e) {
      valid = is_valid_edge(complete_edges_[e].first, complete_edges_[e].second);
    }
    for (const int m : { i, j, k }) {
      if (valid && is_complete(m)) {
        valid = is_valid_facet(m);
      }
    }

    if (valid) {
      if (right) {
        sub_polygons_.push_back({{ k, j, i }});
      }
      if (left) {
        sub_polygons_.push_back({{ i, k, j }});
      }
      if (extend()) {
        return true;
      }

      // everything below is a rollback
      if (left) {
        sub_polygons_.pop_back();
      }
      if (right) {
        sub_polygons_.pop_back();
      }
    }

    while (complete_edges_.size() > first_new_edge) {
      const std::pair<int, int>& e = complete_edges_.back();
      apexes_[e.first * d_ + e.second] = apexes_[e.second * d_ + e.first] = {{ -1, -1 }};
      complete_edges_.pop_back();
    }
    if (left) {
      adjacencies_[i * d_ + k] = adjacencies_[k * d_ + i] = false;
    }
    if (right) {
      adjacencies_[j * d_ + k] = adjacencies_[k * d_ + j] = false;
    }
    return false;
  }

private:
  const Split_arrangement& arrangement_;
  const int d_;

  std::vector<int> cost_;

  std::vector<bool> adjacencies_; // polygon sides and diagonals
  std::vector<std::array<int, 2> > apexes_; // apexes of the triangles of the complete edges (-1 for a side)
  std::vector<std::pair<int, int> > complete_edges_;
  std::vector<std::array<int, 3> > sub_polygons_; // pending sub-polygons
  std::size_t candidates_n_ = 0;
  std::size_t max_candidates_n_ = 0;
};

template <typename GeomTraits>
class Search_vertex_splitter
  : public Abstract_vertex_splitter<GeomTraits>
{
  using Base = Abstract_vertex_splitter<GeomTraits>;

  using Point_3 = typename GeomTraits::Point_3;
  using Vector_3 = typename GeomTraits::Vector_3;
  using Plane_3 = typename GeomTraits::Plane_3;
  using Aff_transformation_3 = typename GeomTraits::Aff_transformation_3;

  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;
  using VertexSPtr = typename Polyhedron::VertexSPtr;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;
  using FacetSPtr = typename Polyhedron::FacetSPtr;

  using Combi_vertex_splitter = algorithm::Combi_vertex_splitter<GeomTraits>;
  using Traits = Straight_skeleton_traits_3<GeomTraits>;

private:
  static void build_arrangement(const VertexSPtr& vertex,
                                const std::vector<FacetSPtr>& facets,
                                const std::vector<EdgeSPtr>& edges,
                                Split_arrangement& arrangement)
  {
    const Traits traits;
    const typename Traits::Orientation_3 orientation = traits.orientation_3_object();
    const typename Traits::Orientation_of_planes_3 orientation_of_planes = traits.orientation_of_planes_3_object();

    const int d = static_cast<int>(facets.size());
    CGAL_precondition(facets.size() == vertex->degree());
    CGAL_precondition(edges.size() == facets.size());

    const Point_3& p = vertex->point();

    // The planes nearly meet at the vertex. They are translated such that the vertex is the origin: in the
    // coordinates of the polyhedron, their offsets are much larger than the distances between their common
    // points, and the orientations of four planes could rarely be decided without exact arithmetic.
    const Aff_transformation_3 translation(CGAL::TRANSLATION, Vector_3(p, CGAL::ORIGIN));
    std::vector<Plane_3> planes;
    std::vector<Vector_3> normals;
    planes.reserve(d);
    normals.reserve(d);
    for (const FacetSPtr& facet : facets) {
      planes.push_back(facet->supporting_plane().transform(translation));
      normals.push_back(facet->supporting_plane().orthogonal_vector());
    }

    auto normals_orientation = [&](const int i, const int j, const int k)
    {
      return orientation(normals[i], normals[j], normals[k]);
    };

    auto planes_orientation = [&](const int i, const int j, const int k, const int l)
    {
      return orientation_of_planes(planes[i], planes[j], planes[k], planes[l]);
    };

    auto ray_orientation = [&](const int i)
    {
      const int h = (i+d-1) % d;
      return orientation(Vector_3(p, edges[i]->other(vertex)->point()),
                         normals[(std::min)(h, i)], normals[(std::max)(h, i)]);
    };

    arrangement.build(d, normals_orientation, planes_orientation, ray_orientation);
  }

public:
  // the search of a split gives up after trying this many triangles
  static constexpr std::size_t max_candidates_n = 1e6;

  Search_vertex_splitter()
    : Base(Base::SEARCH_VERTEX_SPLITTER)
  { }

  static std::shared_ptr<Search_vertex_splitter> create()
  {
    return std::make_shared<Search_vertex_splitter>();
  }

  // Splits the vertex into degree-3 vertices such that the surface stays embedded. The planes of
  // the facets of the vertex must be in general position. Returns 'false' if the search of a valid
  // split gives up.
  bool split_vertex(const VertexSPtr& vertex) override
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    if (vertex->degree() <= 3) {
      return true;
    }
    vertex->sort();

    PolyhedronSPtr poly_c = Combi_vertex_splitter::copy_vertex(vertex);
    const VertexSPtr vertex_c = poly_c->vertices().front();

    std::vector<FacetSPtr> facets;
    std::vector<EdgeSPtr> edges;
    Combi_vertex_splitter::facets_and_edges_around(vertex_c, facets, edges);
    CGAL_precondition(facets.size() > 3);

    Split_arrangement arrangement;
    build_arrangement(vertex_c, facets, edges, arrangement);

    Split_search::Diagonals diagonals;
    if (!Split_search(arrangement).find(diagonals, max_candidates_n)) {
      return false;
    }

    std::vector<boost::shared_array<int> > combination;
    for (const std::pair<int, int>& diagonal : diagonals) {
      combination.push_back(Combi_vertex_splitter::create_split(diagonal.first, diagonal.second));
    }
    Combi_vertex_splitter::split_vertex(vertex_c, combination);
    Combi_vertex_splitter::apply(poly_c, vertex);
    return true;
  }
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif // CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_SEARCH_VERTEX_SPLITTER_H