// Copyright (c) 2024-2025 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

/**
 * file   algo/3d/ConvexVertexSplitter.h
 * author Gernot Walzl
 * date   2013-02-01
 */

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_CONVEX_VERTEX_SPLITTER_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_CONVEX_VERTEX_SPLITTER_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/algorithm/vertex_splitters/Combinatorial_vertex_splitter.h>
#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_transformation.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_self_intersection.h>

#include <list>
#include <memory>
#include <string>
#include <vector>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

template <typename GeomTraits>
class Convex_vertex_splitter
  : public Combi_vertex_splitter<GeomTraits>
{
  using Base = Combi_vertex_splitter<GeomTraits>;
  using Convex_vertex_splitter_sptr = std::shared_ptr<Convex_vertex_splitter>;

private:
  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;

  using VertexSPtr = typename Polyhedron::VertexSPtr;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;

private:
  using Hds_utils = algorithm::Hds_utils<GeomTraits>;
  using Transformation = algorithm::Polyhedron_transformation<GeomTraits>;
  using Self_intersection = algorithm::Self_intersection<GeomTraits>;

private:
  using vec2i = boost::shared_array<int>;
  using combi = std::vector<vec2i>;

public:
  Convex_vertex_splitter()
  {
    this->type_ = Base::CONVEX_VERTEX_SPLITTER;
    ConfigurationSPtr config = Configuration::get_instance();
    std::string s_optimization = config->get_string("Algorithm", "convex_split_optimization");
    if (s_optimization.compare("max") == 0) {
      optimization_ = -1;
    } else if (s_optimization.compare("min") == 0) {
      optimization_ = 1;
    }
  }

  virtual ~Convex_vertex_splitter() { /*intentionally does nothing*/ }

  static Convex_vertex_splitter_sptr create()
  {
    return std::make_shared<Convex_vertex_splitter>();
  }

  static int count_convex_edges(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    int result = 0;
    for (const EdgeSPtr& edge : polyhedron->edges()) {
      // wavefront-convex edges, with 'Edge::is_reflex()' relative to the outward normals
      if (edge->is_reflex() == Hds_utils::moves_outward(edge->get_facet_L())) {
        result++;
      }
    }
    return result;
  }

  virtual bool split_vertex(const VertexSPtr& vertex)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    CGAL_SS3_SPLITTER_TRACE_V(16, "\n> Splitting " << vertex->to_string());
    PolyhedronSPtr polyhedron = vertex->get_polyhedron();
    if (vertex->degree() <= 3) {
      return true;
    }
    vertex->sort();
    std::list<combi> combinations = Base::generate_all_combinations(vertex->degree());
    CGAL_SS3_SPLITTER_TRACE_V(16, combinations.size() << " combinations");

    std::optional<combi> combi_opt = std::nullopt;
    PolyhedronSPtr poly_opt;
    PolyhedronSPtr poly_opt_offset;
    int num_convex_edges_opt = 0;

    std::list<combi>::iterator it_combi = combinations.begin();
    while (it_combi != combinations.end()) {
      combi combination = *it_combi++;
      CGAL_SS3_SPLITTER_TRACE_V(64, "-- Testing split-combination: " << Base::combi_to_string(combination));

      // don't take it out of the loop
      PolyhedronSPtr poly_c = Base::copy_vertex(vertex);
      CGAL_SS3_DEBUG_SPTR(poly_c);
      CGAL_assertion(poly_c->facets().size() == vertex->facets().size());
      poly_c->initialize_all_IDs();

      VertexSPtr vertex_c = poly_c->vertices().front();
      Base::split_vertex(vertex_c, combination);

      // the split star with its vertices at the intersections of their planes (see check_splitted())
      PolyhedronSPtr poly_c_offset = poly_c->clone();

      // '0' here because splitters are called after the random plane nudge,
      // which leaves the polyhedron in a state where planes are correct and embedded,
      // but we need to recovery the combinatorial structure (at T=0).
      bool okShift = Transformation::shift_facets_deg1(poly_c_offset, 0.);
      if (!okShift) {
        CGAL_SS3_SPLITTER_TRACE_V(16, "Warning: failed to create offset of corner");
        continue;
      }

      auto update_optimal_combination = [&](const combi& combination,
                                            const PolyhedronSPtr& poly_c,
                                            const PolyhedronSPtr& poly_c_offset,
                                            int num_convex_edges)
      {
        if (!Self_intersection::has_self_intersecting_surface(poly_c_offset)) {
          CGAL_SS3_SPLITTER_TRACE_V(16, "Valid split-combination found: " << Base::combi_to_string(combination));
          combi_opt = combination;
          poly_opt = poly_c;
          poly_opt_offset = poly_c_offset;
          num_convex_edges_opt = num_convex_edges;
        }
      };

      int num_convex_edges = count_convex_edges(poly_c_offset);

      if (!poly_opt) {
        update_optimal_combination(combination, poly_c, poly_c_offset, num_convex_edges);
        continue;
      }

      if (optimization_ < 0) {
        if (num_convex_edges > num_convex_edges_opt) {
          update_optimal_combination(combination, poly_c, poly_c_offset, num_convex_edges);
        }
      } else if (optimization_ > 0) {
        if (num_convex_edges < num_convex_edges_opt) {
          update_optimal_combination(combination, poly_c, poly_c_offset, num_convex_edges);
        }
      }
    }

    if (!combi_opt.has_value()) {
      CGAL_SS3_SPLITTER_TRACE_V(1, "Error: No valid split-combination found!");
      return false;
    }

    CGAL_SS3_SPLITTER_TRACE_V(16, "Selected split-combination: " << Base::combi_to_string(*combi_opt));
    Combi_vertex_splitter<GeomTraits>::apply(poly_opt, vertex);

    return true;
  }

  virtual std::string to_string() const
  {
    std::string result("Convex_vertex_splitter(");
    if (optimization_ == -1) {
      result += "max";
    } else if (optimization_ == 1) {
      result += "min";
    }
    result += ")";
    return result;
  }

protected:
  int optimization_;
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_CONVEX_VERTEX_SPLITTER_H */

