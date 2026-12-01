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
 * file   algo/3d/SimpleStraightSkel.h
 * author Gernot Walzl
 * date   2012-03-08
 */

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_STRAIGHT_SKELETON_BUILDER_3_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_STRAIGHT_SKELETON_BUILDER_3_H

#include <CGAL/license/Straight_skeleton_3.h>

// @next:

// @fixme now:

// @fixme later:
// - handle save time at an event time
// - re-using items in event handlers goes against detecting obsolete events with expired
//   pointers; erase counters would be better.

// @fixme latest:
// - Fix simultaneous events still happening sometimes (could also be the same event multiple times
//   since we don't check the queue before pushing)
// - Similar to above, event order still matters whereas it shouldn't really. This means we don't filter
//   some contact events that should be classified as vanish events, but since events are processed
//   first in the queue for similar time, it falls back on its feet.
// - EPECK -> EPICK embedding could create self-intersections

// @speed
// - If an edge is growing, there is no point computing its vanish event
// - Avoid recomputing the vanish time when the edge has not been modified
// - Don't actually shift at all intermediate steps: we can do everything with base planes,
//   including at places where we use shifted point positions
// - Use CGAL_SS3_NEWER_VV_VERTEX_2_DETECTION and CGAL_SS3_VV_VERTEX_2_WALK_FACES_FOR_DETECTION
//   in vertex-vertex events (check the graveyard)
// - For contact events: exit early if the 4 planes are clearly not intersecting (diametral spheres
//   around the edges of size, or something like that...?)
// - Avoid recomputing the denominator when the point is required; store event time as a quotient
// - In crash_time() for pierce events, we could tighten the future bound using the *farthest* vanish
//   event of any edge of the facet (probably not worth it, though)
// - get rid of the exact construction requirement? At least if we do not have to split high-degree
//   vertices, it should be possible, but that would require writing filtered predicates like SLS2's.
// - CT3 based contact event detection
// - lighter & faster polyhedron data structures

// @todo

// @todo later:
// - Do not duplicate time/point for both events and nodes? (node keeps only a shared ptr to the event?)
// - Check for overly shared objects, redundant function calls (plane normalization, for example)
// - Get rid of all the shared ptr stuff: we only need to zombie the elements and use IDs
// - Do not triangulate outputs, use the code from remesh_planar_faces() for not simply connected faces
// - clean up all the code related to local queue updates (horrible variable names, duplicates, etc.)

// @todo latest:
// - Use traits' functors everywhere
// - complete exterior skeletons

// ----

/*
  Define to not spend (negligible) time and memory building the skeleton when only interested in offsets.
*/
// #define CGAL_SS3_NO_SKELETON_DS

/*
  Some events can be detected from multiple elements. Reduce that to a single "canonical" element.
  Not used when adding local elements to the queue because we might encounter
  only *some* representatives in the subset, excluding the canonical one.
*/
#define CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS

/*
  Use CGAL::box_d to filter edge pairs
*/
#define CGAL_SS3_DETECT_EDGE_SPLIT_EVENTS_WITH_BOX_D

// use v2 (faster) is_inside
#define CGAL_SPS3_NEW_IS_INSIDE

// ----

// #define CGAL_SS3_DEBUG_PRINT_QUEUE

// ----

#define CGAL_SS3_USE_GENERIC_VERTEX_EVENT

// ----

#include <CGAL/Straight_skeleton_3/internal/debug.h>
#include <CGAL/Straight_skeleton_3/internal/helpers.h>
#include <CGAL/Straight_skeleton_3/internal/kernel/Kernel_wrapper.h>
#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Geom_utils.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/HDS_utils.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/vertex_splitters.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/events.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_transformation.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_perturbation.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_self_intersection.h>
#include <CGAL/Straight_skeleton_3.h>
#include <CGAL/Straight_skeleton_3/IO/OBJ.h>
#include <CGAL/Straight_skeleton_3/IO/Face_graph_IO.h>

#include <CGAL/assertions.h>
#ifdef CGAL_SS3_DETECT_EDGE_SPLIT_EVENTS_WITH_BOX_D
# include <CGAL/box_intersection_d.h>
#endif
#ifdef CGAL_SS3_RUN_TIMERS
# include <CGAL/Real_timer.h>
#endif

#include <array>
#include <filesystem>
#include <limits>
#include <list>
#include <optional>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

template <typename GeomTraits>
struct Base_mesh_offset_visitor
{
  using FT = typename GeomTraits::FT;
  using PolyhedronSPtr = std::shared_ptr<HDS::Polyhedron<GeomTraits> >;
  using Abstract_event_sptr = std::shared_ptr<Abstract_event<GeomTraits> >;

  virtual bool go_further(int, PolyhedronSPtr, FT) = 0;
  virtual void before_event(PolyhedronSPtr, FT, Abstract_event_sptr) = 0;
  virtual void on_save_event(PolyhedronSPtr, FT) = 0;
  virtual void after_event(PolyhedronSPtr, FT) = 0;
};

template <typename GeomTraits>
struct Default_mesh_offset_visitor
  : public Base_mesh_offset_visitor<GeomTraits>
{
  using FT = typename GeomTraits::FT;
  using PolyhedronSPtr = std::shared_ptr<HDS::Polyhedron<GeomTraits> >;
  using Abstract_event_sptr = std::shared_ptr<Abstract_event<GeomTraits> >;

  bool go_further(int, PolyhedronSPtr, FT) override { return true; }
  void before_event(PolyhedronSPtr, FT, Abstract_event_sptr) override { }
  void on_save_event(PolyhedronSPtr, FT) override { }
  void after_event(PolyhedronSPtr, FT) override { }
};

template <typename GeomTraits>
class Straight_skeleton_builder_3
{
  using Straight_skeleton_builder_sptr = std::shared_ptr<Straight_skeleton_builder_3<GeomTraits> >;

private:
  // Geometry
  using FT = typename GeomTraits::FT;
  using Point_3 = typename GeomTraits::Point_3;
  using Segment_3 = typename GeomTraits::Segment_3;
  using Vector_3 = typename GeomTraits::Vector_3;
  using Line_3 = typename GeomTraits::Line_3;
  using Plane_3 = typename GeomTraits::Plane_3;

private:
  // Polyhedron Data Structure
  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using PolyhedronWPtr = typename Polyhedron::PolyhedronWPtr;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;

  using Vertex = typename Polyhedron::Vertex;
  using VertexWPtr = typename Polyhedron::VertexWPtr;
  using VertexSPtr = typename Polyhedron::VertexSPtr;
  using Vertex_data = typename Polyhedron::Vertex_data;
  using VertexDataSPtr = typename Polyhedron::VertexDataSPtr;
  using Skeleton_vertex_data = typename Polyhedron::Skeleton_vertex_data;
  using SkelVertexDataSPtr = typename Polyhedron::SkelVertexDataSPtr;
  using Edge = typename Polyhedron::Edge;
  using EdgeWPtr = typename Polyhedron::EdgeWPtr;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;
  using Edge_data = typename Polyhedron::Edge_data;
  using EdgeDataSPtr = typename Polyhedron::EdgeDataSPtr;
  using Skeleton_edge_data = typename Polyhedron::Skeleton_edge_data;
  using SkelEdgeDataSPtr = typename Polyhedron::SkelEdgeDataSPtr;
  using Facet = typename Polyhedron::Facet;
  using FacetWPtr = typename Polyhedron::FacetWPtr;
  using FacetSPtr = typename Polyhedron::FacetSPtr;
  using Facet_data = typename Polyhedron::Facet_data;
  using FacetDataSPtr = typename Polyhedron::FacetDataSPtr;
  using Skeleton_facet_data = typename Polyhedron::Skeleton_facet_data;
  using SkelFacetDataSPtr = typename Polyhedron::SkelFacetDataSPtr;

private:
  // Straight Skeleton Data Structure
  using Straight_skeleton_3 = CGAL::Straight_skeleton_3<GeomTraits>;
  using StraightSkeletonWPtr = typename Straight_skeleton_3::StraightSkeletonWPtr;
  using StraightSkeletonSPtr = typename Straight_skeleton_3::StraightSkeletonSPtr;

  using Node = typename Straight_skeleton_3::Node;
  using NodeSPtr = typename Straight_skeleton_3::NodeSPtr;
  using Spoke = typename Straight_skeleton_3::Spoke;
  using SpokeWPtr = typename Straight_skeleton_3::SpokeWPtr;
  using SpokeSPtr = typename Straight_skeleton_3::SpokeSPtr;
  using Sheet = typename Straight_skeleton_3::Sheet;
  using SheetWPtr = typename Straight_skeleton_3::SheetWPtr;
  using SheetSPtr = typename Straight_skeleton_3::SheetSPtr;

private:
  // Vertex Splitters
  using Abstract_vertex_splitter = algorithm::Abstract_vertex_splitter<GeomTraits>;
  using Abstract_vertex_splitter_sptr = std::shared_ptr<Abstract_vertex_splitter>;
  using Combi_vertex_splitter = algorithm::Combi_vertex_splitter<GeomTraits>;
  using Convex_vertex_splitter = algorithm::Convex_vertex_splitter<GeomTraits>;

private:
  // Events
  using Abstract_event = algorithm::Abstract_event<GeomTraits>;
  using Abstract_event_sptr = std::shared_ptr<Abstract_event>;

  using Const_time_event = algorithm::Const_time_event<GeomTraits>;
  using Const_time_event_sptr = std::shared_ptr<Const_time_event>;

  using Vanish_event = algorithm::Vanish_event<GeomTraits>;
  using Vanish_event_sptr = std::shared_ptr<Vanish_event>;
  using Edge_event = algorithm::Edge_event<GeomTraits>;
  using Edge_event_sptr = std::shared_ptr<Edge_event>;
  using Edge_merge_event = algorithm::Edge_merge_event<GeomTraits>;
  using Edge_merge_event_sptr = std::shared_ptr<Edge_merge_event>;
  using Triangle_event = algorithm::Triangle_event<GeomTraits>;
  using Triangle_event_sptr = std::shared_ptr<Triangle_event>;
  using Dbl_edge_merge_event = algorithm::Dbl_edge_merge_event<GeomTraits>;
  using Dbl_edge_merge_event_sptr = std::shared_ptr<Dbl_edge_merge_event>;
  using Dbl_triangle_event = algorithm::Dbl_triangle_event<GeomTraits>;
  using Dbl_triangle_event_sptr = std::shared_ptr<Dbl_triangle_event>;
  using Tetrahedron_event = algorithm::Tetrahedron_event<GeomTraits>;
  using Tetrahedron_event_sptr = std::shared_ptr<Tetrahedron_event>;

  using Generic_vertex_event = algorithm::Generic_vertex_event<GeomTraits>;
  using Generic_vertex_event_sptr = std::shared_ptr<Generic_vertex_event>;
  using Vertex_event = algorithm::Vertex_event<GeomTraits>;
  using Vertex_event_sptr = std::shared_ptr<Vertex_event>;
  using Flip_vertex_event = algorithm::Flip_vertex_event<GeomTraits>;
  using Flip_vertex_event_sptr = std::shared_ptr<Flip_vertex_event>;
  using Surface_event = algorithm::Surface_event<GeomTraits>;
  using Surface_event_sptr = std::shared_ptr<Surface_event>;
  using Polyhedron_split_event = algorithm::Polyhedron_split_event<GeomTraits>;
  using Polyhedron_split_event_sptr = std::shared_ptr<Polyhedron_split_event>;
  using Split_merge_event = algorithm::Split_merge_event<GeomTraits>;
  using Split_merge_event_sptr = std::shared_ptr<Split_merge_event>;
  using Edge_split_event = algorithm::Edge_split_event<GeomTraits>;
  using Edge_split_event_sptr = std::shared_ptr<Edge_split_event>;
  using Pierce_event = algorithm::Pierce_event<GeomTraits>;
  using Pierce_event_sptr = std::shared_ptr<Pierce_event>;

  enum class Event_status {
    NON_EVENT = 0,
    EVENT_HANDLED,
    EVENT_NOT_HANDLED
  };

private:
  using Kernel_wrapper = kernel::Kernel_wrapper<GeomTraits>;
  using Geom_utils = algorithm::Geom_utils<GeomTraits>;
  using Hds_utils = algorithm::Hds_utils<GeomTraits>;
  using Transformation = algorithm::Polyhedron_transformation<GeomTraits>;
  using Perturbation = algorithm::Polyhedron_perturbation<GeomTraits>;
  using Self_intersection = algorithm::Self_intersection<GeomTraits>;

private:
  using PQ = std::priority_queue<Abstract_event_sptr,
                                 std::vector<Abstract_event_sptr>,
                                 Abstract_event_compare<GeomTraits> >;

public:
  Straight_skeleton_builder_3(const PolyhedronSPtr& polyhedron)
    : polyhedron_(polyhedron),
      save_path_(std::filesystem::current_path()),
      skeleton_(Straight_skeleton_3::create())
  {
    init_vertex_splitter();
    init_edge_event();
  }

  Straight_skeleton_builder_3(const PolyhedronSPtr& polyhedron,
                              const std::vector<FT>& save_times,
                              const std::filesystem::path& save_path)
    : polyhedron_(polyhedron),
      save_times_(save_times), // intentional copy
      save_path_(save_path),
      skeleton_(Straight_skeleton_3::create())
  {
    std::sort(save_times_.begin(), save_times_.end());

    init_vertex_splitter();
    init_edge_event();
  }

  ~Straight_skeleton_builder_3()
  {
    polyhedron_.reset();
    vertex_splitter_.reset();
    events_.clear();
    skeleton_.reset();
  }

  static Straight_skeleton_builder_sptr create(PolyhedronSPtr polyhedron)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    return std::make_shared<Straight_skeleton_builder_3>(polyhedron);
  }

  static Straight_skeleton_builder_sptr create(PolyhedronSPtr polyhedron,
                                               const std::vector<FT>& save_times)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    return std::make_shared<Straight_skeleton_builder_3>(polyhedron, save_times);
  }

  static Straight_skeleton_builder_sptr create(PolyhedronSPtr polyhedron,
                                               const std::vector<FT>& save_times,
                                               const std::filesystem::path& save_path)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    return std::make_shared<Straight_skeleton_builder_3>(polyhedron, save_times, save_path);
  }

  void set_visitor(Base_mesh_offset_visitor<GeomTraits>* visitor)
  {
    visitor_ = visitor;
  }

  void init_vertex_splitter()
  {
    ConfigurationSPtr config = Configuration::get_instance();
    std::string s_vertex_splitter = config->get_string("Algorithm", "vertex_splitter");
    if (s_vertex_splitter.compare("Combi_vertex_splitter") == 0) {
      vertex_splitter_ = Combi_vertex_splitter::create();
    } else if (s_vertex_splitter.compare("Convex_vertex_splitter") == 0) {
      vertex_splitter_ = Convex_vertex_splitter::create();
    } else {
      CGAL_SS3_SPLITTER_TRACE_V(1, "Warning: option '" << s_vertex_splitter << "' not found.");
      CGAL_SS3_SPLITTER_TRACE_V(1, "Using 'Combi_vertex_splitter'.");
      vertex_splitter_ = Combi_vertex_splitter::create();
    }
  }

  void init_edge_event()
  {
    std::string s_edge_event = Configuration::get_instance()->get_string("Algorithm", "edge_event");
    if (s_edge_event.compare("convex") == 0) {
      edge_event_ = 0;
    } else if (s_edge_event.compare("reflex") == 0) {
      edge_event_ = 1;
    } else if (s_edge_event.compare("flip") == 0) {
      edge_event_ = 2;
    } else {
      CGAL_SS3_CORE_TRACE_V(1, "Warning: option '" << s_edge_event << "' not found.");
      CGAL_SS3_CORE_TRACE_V(1, "Using option 'convex'.");
      edge_event_ = 0;
    }
  }

  bool run()
  {
    CGAL_SS3_CORE_TRACE_V(1, "== Straight Skeleton 3D started ==");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    CGAL_SS3_DEBUG_SPTR(polyhedron_);
    CGAL_assertion(polyhedron_->is_consistent());

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/input.obj", polyhedron_, parameters::do_not_triangulate_faces(true).stream_precision(17));
    IO::write_OBJ("results/input_triangulated.obj", polyhedron_, parameters::do_not_triangulate_faces(false).stream_precision(17));
#endif

    CGAL_SS3_CORE_TRACE_V(1, polyhedron_->vertices().size() << " NV " << polyhedron_->facets().size() << " NF");

    skeleton_->set_polyhedron(polyhedron_); // skeleton's polyhedron is fixed

// @tmp some hardcoded weights for specific inputs
// #define CGAL_SS3_ACUTE_WEIGHTS
// #define CGAL_SS3_MERGING_WEIGHTS
// #define CGAL_SS3_PERFORMANCE_WEIGHTS
// #define CGAL_SS3_TICKET_20_WEIGHTS
#if defined(CGAL_SS3_ACUTE_WEIGHTS) || \
    defined(CGAL_SS3_MERGING_WEIGHTS) || \
    defined(CGAL_SS3_PERFORMANCE_WEIGHTS) || \
    defined(CGAL_SS3_TICKET_20_WEIGHTS)
# ifdef CGAL_SS3_ACUTE_WEIGHTS
    const FT x_speed = 20;
    const FT y_speed = 20;
    const FT z_speed = 20;
    const FT other_speed = 18.7939;
# elif defined(CGAL_SS3_MERGING_WEIGHTS)
    const FT x_speed = 20;
    const FT y_speed = 20;
    const FT z_speed = 20;
    const FT other_speed = 19.8777;
# elif defined(CGAL_SS3_PERFORMANCE_WEIGHTS)
    const FT x_speed = 5;
    const FT y_speed = 5;
    const FT z_speed = 2;
    const FT other_speed = 5;
# elif defined (CGAL_SS3_TICKET_20_WEIGHTS)
    const FT x_speed = 5;
    const FT y_speed = 5;
    const FT z_speed = 1e-10;
    const FT other_speed = 5;
# else
#  error
# endif

    for (const FacetSPtr& facet : polyhedron_->facets()) {
      FT speed = other_speed;
      const auto pl = facet->supporting_plane();
      const auto normal = pl.orthogonal_vector();
      // CGAL_SS3_CORE_TRACE("SP X " << CGAL::scalar_product(normal, Vector_3(1,0,0)));
      // CGAL_SS3_CORE_TRACE("SP Y " << CGAL::scalar_product(normal, Vector_3(0,1,0)));
      // CGAL_SS3_CORE_TRACE("SP Z " << CGAL::scalar_product(normal, Vector_3(0,0,1)));
      if (CGAL::abs(CGAL::abs(CGAL::scalar_product(normal, Vector_3(1,0,0))) - 1) < 1e-3)
        speed = x_speed;
      if (CGAL::abs(CGAL::abs(CGAL::scalar_product(normal, Vector_3(0,1,0))) - 1) < 1e-3)
        speed = y_speed;
      if (CGAL::abs(CGAL::abs(CGAL::scalar_product(normal, Vector_3(0,0,1))) - 1) < 1e-3)
        speed = z_speed;

      Hds_utils::set_speed(facet, speed);
      CGAL_SS3_CORE_TRACE("speed to " << speed);
    }
#endif

    PolyhedronSPtr polyhedron = polyhedron_->clone();

    // store base plane coefficients
    cache_base_planes(polyhedron);

    if (!init(polyhedron, vertex_splitter_)) {
      CGAL_SS3_CORE_TRACE_V(1, "Error: failed to initialize polyhedron");
      return false;
    }

  ConfigurationSPtr config = Configuration::get_instance();
  const FT min_event_time_delta = config->get_FT<FT>("Algorithm", "save_at_stable_times");
  const bool save_at_stable_times = min_event_time_delta > FT(0);

    // If we stop immediately at the last save event, there is no point investigating events
    // that are farther away than the last save event's time
    std::optional<FT> time_future_bound;
    if (!save_times_.empty()) {
      if (config->get_Boolean("Algorithm", "stop_after_last_save_event")) {
        time_future_bound = save_times_.back();
        if (save_at_stable_times) {
          // 1% should be far enough in general: unstability has the amplitude of perturbation nudges
          // @todo this should then be based on perturbation value?...
          time_future_bound = 1.01 * time_future_bound.value();
        }
      }
    }

    // note that we can still have an empty result if the polyhedron collapses
    CGAL_assertion_code(const bool is_emptiness_expected = save_times_.empty();)

    step_id_ = -1;

    FT current_time = 0;
    FT upcoming_event_time;

    PQ queue;
    collect_events(polyhedron, current_time, time_future_bound, queue);

    for (;;) {
      ++step_id_;

      CGAL_SS3_CORE_TRACE_V(2, "\n=========== ITERATION #" << step_id_ << " AT TIME " << current_time);
      CGAL_SS3_CORE_TRACE_V(2, polyhedron->vertices().size() << " NV " << polyhedron->facets().size() << " NF");

      if (visitor_) {
        if (!visitor_->go_further(step_id_, polyhedron, current_time)) {
          CGAL_SS3_CORE_TRACE_V(2, "Visitor requested a stop -- stopping.");
          break;
        }
      }

      CGAL_assertion_code(for (const FacetSPtr& facet : polyhedron->facets()) {)
      CGAL_assertion(facet->supporting_plane().a() == Hds_utils::get_base_plane(facet).a());
      CGAL_assertion(facet->supporting_plane().b() == Hds_utils::get_base_plane(facet).b());
      CGAL_assertion(facet->supporting_plane().c() == Hds_utils::get_base_plane(facet).c());
      CGAL_assertion_code(const FT& speed = Hds_utils::get_speed(facet);)
      CGAL_assertion(facet->supporting_plane().d() == Hds_utils::get_base_plane(facet).d() - speed * current_time);
      CGAL_assertion_code(})

      Abstract_event_sptr event = next_event(queue, polyhedron, current_time, time_future_bound);

      if (event) {
        CGAL_SS3_CORE_TRACE_V(2, "Popped E" << event->id() << " Type [" << event->getType() << "]");
        CGAL_SS3_CORE_TRACE_V(2, event->to_string());
      } else {
        CGAL_SS3_CORE_TRACE_V(2, "No event");
      }

      auto save_at_time = [&](const FT& save_time) {
        CGAL_assertion(current_time < save_time);
        CGAL_assertion(!event || save_time <= event->time());
        Transformation::shift_facets_from_base(polyhedron, save_time);
        current_time = save_time;
        if (visitor_) {
          visitor_->on_save_event(polyhedron, save_time);
        }
      };

      if (!save_times_.empty()) {
        CGAL_SS3_CORE_TRACE_V(16, "Next save is @ " << save_times_.front());
      }

      bool did_save = false;
      if (!save_at_stable_times) {
        while (!save_times_.empty() &&
               (!event || save_times_.front() <= event->time())) {
          const FT& save_time = save_times_.front();
          save_at_time(save_time);
          save_times_.erase(save_times_.begin());
          did_save = true;
        }
      } else {
        // If the upcoming event is at more than delta, save and move on.
        // Otherwise, delay the save time till event + delta (i.e., further in the future)

        // do not C++11 this loop: there is an erase()
        auto save_time_it = std::begin(save_times_);
        while (save_time_it != std::end(save_times_)) {
          FT& save_time = *save_time_it;
          CGAL_assertion(current_time < save_time);
          if (!event || save_time < event->time() - min_event_time_delta) {
            save_at_time(save_time);
            did_save = true;
            save_time_it = save_times_.erase(save_time_it);
            continue;
          }

          // Here, we know there is an event, and we know the save is later than upcoming - delta.
          // We need to know if we need to nudge the save time, i.e. distinguish between
          // "before but close to the event" and "after the event (and close or not)"
          if (save_time < event->time()) {
            // before but close ==> kick the save down the road hoping to find a stable point
            CGAL_SS3_CORE_TRACE_V(1, "Save time at " << save_time << " is too close to event time at " << event->time());
            CGAL_SS3_CORE_TRACE_V(1, "Delay save from " << save_time << " to " << event->time() + min_event_time_delta);
            save_time = event->time() + min_event_time_delta;
            // we should never move farther in the future than the time_future_bound because
            // we do not know events taking place after that time
            if (time_future_bound.has_value() && save_time > time_future_bound.value()) {
              CGAL_SS3_CORE_TRACE_V(1, "Warning: save time at " << save_time << " was clamped by future bound at " << time_future_bound.value());
              save_time = time_future_bound.value();
            }
          }

          ++save_time_it;
        }
      }

      // If we are only interested in specific offset times, there is no point going further
      if (did_save && save_times_.empty()) {
        ConfigurationSPtr config = Configuration::get_instance();
        if (config->get_Boolean("Algorithm", "stop_after_last_save_event")) {
          CGAL_SS3_CORE_TRACE_V(2, "Last save -- stopping.");
          break;
        }
      }

      if (!event) {
        CGAL_SS3_CORE_TRACE_V(2, "No more events to treat -- stopping.");
        break;
      }

      upcoming_event_time = event->time();

      CGAL_assertion((did_save && current_time <= upcoming_event_time) ||
                      current_time < upcoming_event_time);

#ifdef CGAL_SS3_RUN_TIMERS
      CGAL_SS3_CORE_TRACE_V(2, "current elapsed time: " << timer.time());
#endif

      // <-- SI debug code comes here -->

      if (visitor_) {
        visitor_->before_event(polyhedron, current_time, event);
      }

      CGAL_assertion_code(const Point_3 p_box_min = Transformation::bounding_box_min(polyhedron);)
      CGAL_assertion_code(const Point_3 p_box_max = Transformation::bounding_box_max(polyhedron);)
      CGAL_assertion_code(const bool is_shrinking = !Hds_utils::moves_outward(polyhedron->facets().front());)

      // Event treatment
      Event_status es = handle_event(event, time_future_bound, polyhedron);
      CGAL_assertion(es != Event_status::EVENT_NOT_HANDLED);
      if (es == Event_status::NON_EVENT) {
        continue;
      }

#ifdef CGAL_SS3_DUMP_FILES
      IO::write_OBJ("results/event_" + std::to_string(step_id_) + ".obj", polyhedron,
                    parameters::do_not_triangulate_faces(true));
      IO::write_OBJ("results/event_" + std::to_string(step_id_) + "_triangulated.obj", polyhedron,
                    parameters::do_not_triangulate_faces(false));
#endif

      current_time = upcoming_event_time;

#ifndef CGAL_SS3_NO_SKELETON_DS
      CGAL_postcondition(skeleton_->is_consistent());
#endif
      CGAL_postcondition(polyhedron->is_consistent());

      if (visitor_) {
        visitor_->after_event(polyhedron, current_time);
      }

      // @todo if the polyhedron grows, cache the previous polyhedron; no point should be within.
      CGAL_assertion(!is_shrinking || Transformation::is_inside_bbox(polyhedron, p_box_min, p_box_max));

      // Update the event priority queue
      collect_local_events(polyhedron, current_time, time_future_bound, queue);

      post_op_vertices_.clear();
      post_op_edges_.clear();
      post_op_facets_.clear();

      post_op_vertices_VV_.clear();
      post_op_vertices_pierce_.clear();
      post_op_edges_edgesplit_.clear();

      if (save_at_stable_times) {
        // Move saves too close to the last processed event away from it.
        //
        // The point isn't that much to avoid being stuck in the middle of a complex chain of events,
        // because the check with the next upcoming event might delay the save, but it is
        // to move a little away from the last event (either a single event or a complex chain
        // of events) with the idea of making the embedding into floating point more likely
        // to not create any issues.
        for (FT& upcoming_save_time : save_times_) {
          CGAL_assertion(current_time < upcoming_save_time);
          if (upcoming_save_time - current_time < min_event_time_delta) {
            CGAL_SS3_CORE_TRACE_V(1, "Next save time at " << upcoming_save_time << " is too close to current time at " << event->time());
            CGAL_SS3_CORE_TRACE_V(1, "Delay save from " << upcoming_save_time << " to " << current_time + min_event_time_delta);
            upcoming_save_time = current_time + min_event_time_delta;
            // we should never move farther in the future than the time_future_bound because
            // we do not know events after that time
            if (time_future_bound.has_value() && upcoming_save_time > time_future_bound.value()) {
              CGAL_SS3_CORE_TRACE_V(1, "Warning: save time at " << upcoming_save_time << " was clamped by future bound at " << time_future_bound.value());
              upcoming_save_time = time_future_bound.value();
            }
          }
        }
      }
    }

    CGAL_SS3_CORE_TRACE_V(2, "== Straight Skeleton 3D finished ==");

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
#endif

    CGAL_SS3_CORE_TRACE_V(2, events_summary());

#ifndef CGAL_SS3_NO_SKELETON_DS
#ifdef CGAL_SS3_DUMP_FILES
    skeleton_->dump_nodes("final_nodes.xyz", current_time);
    skeleton_->dump_spokes("final_spokes.polylines.txt", current_time);
    IO::write_OBJ("final_skeleton.obj", skeleton_, current_time);
# endif
    CGAL_postcondition(skeleton_->is_consistent(is_emptiness_expected));
#endif

    CGAL_postcondition(!is_emptiness_expected || polyhedron->empty());

    return true;
  }

  /**
    * Creates a new node for the vertex data.
    * Used by init(...) only.
    */
  static NodeSPtr create_node(const VertexSPtr& vertex)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    NodeSPtr result = Node::create();
    result->set_time(0);
    result->set_point(vertex->point());
    Hds_utils::set_node(vertex, result);
    return result;
  }

  /**
    * Creates a new spoke for the vertex data.
    * The node of the vertex data has to be set before.
    */
  static SpokeSPtr create_spoke(const VertexSPtr& vertex)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    CGAL_precondition(vertex->degree() == 3);
    SpokeSPtr result = SpokeSPtr();
    CGAL_precondition(vertex->has_data());
    SkelVertexDataSPtr data = std::dynamic_pointer_cast<Skeleton_vertex_data>(vertex->get_data());

    std::array<FacetSPtr, 3> facets;
    unsigned int i = 0;
    typename std::list<FacetWPtr>::iterator it_f = vertex->facets().begin();
    while (i < 3 && it_f != vertex->facets().end()) {
      FacetWPtr facet_wptr = *it_f++;
      if (FacetSPtr facet = facet_wptr.lock()) {
        facets[i] = facet;
        ++i;
      }
    }
    CGAL_assertion(i == 3);

    const Plane_3& pl0 = facets[0]->supporting_plane();
    const Plane_3& pl1 = facets[1]->supporting_plane();
    const Plane_3& pl2 = facets[2]->supporting_plane();
    const FT& w0 = Hds_utils::get_speed(facets[0]);
    const FT& w1 = Hds_utils::get_speed(facets[1]);
    const FT& w2 = Hds_utils::get_speed(facets[2]);

    FT det = pl0.a() * (pl1.b() * pl2.c() - pl1.c() * pl2.b())
               - pl0.b() * (pl1.a() * pl2.c() - pl1.c() * pl2.a())
               + pl0.c() * (pl1.a() * pl2.b() - pl1.b() * pl2.a());
    FT dir_x = w0 * (pl1.b() * pl2.c() - pl1.c() * pl2.b())
                 - pl0.b() * (w1 * pl2.c() - pl1.c() * w2)
                 + pl0.c() * (w1 * pl2.b() - pl1.b() * w2);
    FT dir_y = pl0.a() * (w1 * pl2.c() - pl1.c() * w2)
                 - w0 * (pl1.a() * pl2.c() - pl1.c() * pl2.a())
                 + pl0.c() * (pl1.a() * w2 - w1 * pl2.a());
    FT dir_z = pl0.a() * (pl1.b() * w2 - w1 * pl2.b())
                 - pl0.b() * (pl1.a() * w2 - w1 * pl2.a())
                 + w0 * (pl1.a() * pl2.b() - pl1.b() * pl2.a());

    // above is the result of solving the system at t=0 and t=1, i.e., the velocity of the vertex
    Vector_3 direction { dir_x / det, dir_y / det, dir_z / det };

    // approximate square root, but it doesn't matter for robustness
    direction /= CGAL::approximate_sqrt(direction.squared_length());

    result = Spoke::create(data->get_node(), direction);
    data->set_spoke(result);
    CGAL_SS3_DEBUG_SPTR(result);

    return result;
  }

  /**
    * Creates a new sheet for the edge data.
    * The spokes of the vertices have to be set before.
    */
  static SheetSPtr create_sheet(const EdgeSPtr& edge)
  {
    CGAL_SS3_DEBUG_SPTR(edge);
    CGAL_precondition(edge->source() != edge->target());

    SheetSPtr result = SheetSPtr();

    FacetSPtr facet_l = edge->get_facet_L();
    FacetSPtr facet_r = edge->get_facet_R();
    CGAL_SS3_DEBUG_SPTR(facet_l);
    CGAL_SS3_DEBUG_SPTR(facet_r);

    const Plane_3& plane_l = facet_l->supporting_plane();
    const Plane_3& plane_r = facet_r->supporting_plane();
    FacetSPtr facet_b = Hds_utils::get_facet_origin(facet_l);
    FT speed_l = Hds_utils::get_speed(facet_l);
    FacetSPtr facet_f = Hds_utils::get_facet_origin(facet_r);
    FT speed_r = Hds_utils::get_speed(facet_r);

    Plane_3 plane_sheet;
    if (speed_l == speed_r) {
      if (Hds_utils::is_reflex(edge)) {
        plane_sheet = Kernel_wrapper::bisector(plane_l.opposite(), plane_r);
      } else {
        plane_sheet = Kernel_wrapper::bisector(plane_l, plane_r.opposite());
      }
    } else {
      std::optional<Line_3> line = Kernel_wrapper::intersection(plane_l, plane_r);
      Plane_3 offset_l = Geom_utils::offset_plane(plane_l, speed_l);
      Plane_3 offset_r = Geom_utils::offset_plane(plane_r, speed_r);
      std::optional<Line_3> line_offset = Kernel_wrapper::intersection(offset_l, offset_r);
      Point_3 point_1 = line->point();
      Vector_3 direction = line->to_vector();
      Point_3 point_2 = point_1 + direction;
      Point_3 point_3 = line_offset->point();
      // offset_plane() above already took the side into account
      if (Hds_utils::is_wavefront_reflex(edge)) {
        plane_sheet = Plane_3 { point_3, point_2, point_1 };
      } else {
        plane_sheet = Plane_3 { point_1, point_2, point_3 };
      }
    }

    result = Sheet::create();
    result->set_plane(plane_sheet);
    result->set_facet_B(facet_b);
    result->set_facet_F(facet_f);

    set_sheet(edge, result);

    NodeSPtr node_src = Hds_utils::get_node(edge->source());
    NodeSPtr node_tgt = Hds_utils::get_node(edge->target());
    result->add_node(node_src);
    if (node_src != node_tgt) {
      result->add_node(node_tgt);
    }
    result->add_spoke(Hds_utils::get_spoke(edge->source()));
    result->add_spoke(Hds_utils::get_spoke(edge->target()));

    return result;
  }

  static void set_sheet(EdgeSPtr edge,
                        SheetSPtr sheet)
  {
    // An edge sweeps a single sheet
    if (Hds_utils::has_sheet(edge)) {
      SheetSPtr old_sheet = Hds_utils::get_sheet(edge);
      if (old_sheet == sheet) {
        return;
      }
      old_sheet->remove_edge(edge);
    }
    Hds_utils::set_sheet(edge, sheet);
    sheet->add_edge(edge);
  }

  static void clear_sheet(const EdgeSPtr& edge)
  {
    if (Hds_utils::has_sheet(edge)) {
      Hds_utils::get_sheet(edge)->remove_edge(edge);
    }
    Hds_utils::clear_sheet(edge);
  }

  void merge_sheets(EdgeSPtr edge_into,
                    EdgeSPtr edge_from)
  {
    CGAL_precondition(edge_into && edge_from);
    CGAL_precondition(edge_into != edge_from);

    SheetSPtr sheet_into = Hds_utils::get_sheet(edge_into);
    SheetSPtr sheet_from = Hds_utils::get_sheet(edge_from);
    CGAL_precondition(sheet_into && sheet_from);

    if (sheet_into == sheet_from) {
      return;
    }

    std::list<EdgeWPtr> edges_from = sheet_from->edges(); // intentional copy
    CGAL_assertion(!edges_from.empty());

    skeleton_->merge_sheets(sheet_into, sheet_from);
    CGAL_SS3_DEBUG_SPTR(sheet_into);

    for (EdgeWPtr edge_wptr : edges_from) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        CGAL_assertion(Hds_utils::get_sheet(edge) == sheet_from);
        set_sheet(edge, sheet_into);
      }
    }

    CGAL_postcondition(Hds_utils::get_sheet(edge_from) == sheet_into);
  }

  /**
    * Store within each facet the coefficients of the plane at t=0
    */
  void cache_base_planes(const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(8, "Cache base planes...");
    CGAL_SS3_DEBUG_SPTR(polyhedron);
    for (const FacetSPtr& facet : polyhedron->facets()) {
      const Plane_3& plane = facet->supporting_plane();
      CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane));
      Hds_utils::set_base_plane(facet, plane);
      CGAL_postcondition(Hds_utils::get_base_plane(facet) == plane);
    }
  }

  /**
    * Split all vertices with degree > 3 and
    * initializes the data variables of all edges and vertices.
    */
  bool init(const PolyhedronSPtr& polyhedron,
            Abstract_vertex_splitter_sptr vertex_splitter)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);

    CGAL_SS3_CORE_TRACE_V(2, "Input: " << polyhedron->vertices().size() << " NV " << polyhedron->facets().size() << " NF");

    for (const VertexSPtr& vertex : polyhedron->vertices()) {
      CGAL_precondition(vertex->degree() >= 3);
      if (!vertex->has_data()) {
        Skeleton_vertex_data::create(vertex);
      }
    }

    // vertex splitting
    std::list<VertexSPtr> vertices_tosplit;

    for (const VertexSPtr& vertex : polyhedron->vertices()) {
#ifndef CGAL_SS3_NO_SKELETON_DS
      NodeSPtr node = create_node(vertex);
      CGAL_SS3_DEBUG_SPTR(node);
      skeleton_->add_node(node);
#endif

      if (vertex->degree() > 3) {
        vertices_tosplit.push_back(vertex);
      }
    }

    CGAL_SS3_CORE_TRACE_V(2, vertices_tosplit.size() << " vertices to split");
    CGAL_SS3_CORE_TRACE_V(2, "Using " << vertex_splitter->to_string() << " to split vertices.");

    for (const VertexSPtr& vertex : vertices_tosplit) {
      CGAL_SS3_SPLITTER_TRACE_V(4, "Generic split vertex:\n" << vertex->to_string());
      if (vertex->degree() > 15) {
        CGAL_SS3_SPLITTER_TRACE_V(1, "Warning: degree of vertex (" << vertex->degree() << ") at "
                                        << vertex->point() << " is extremely high!");
      }
      if (!vertex_splitter->split_vertex(vertex)) {
        CGAL_SS3_CORE_TRACE_V(1, "Error: failed to split vertex at " << vertex->point());
        return false;
      }
    }

#ifdef CGAL_SS3_DUMP_FILES
    IO::write_OBJ("results/post_split.obj", polyhedron, parameters::do_not_triangulate_faces(true));
#endif

    CGAL_postcondition_code(for (auto v : polyhedron->vertices()))
    CGAL_postcondition(v->id() != -1);
    CGAL_postcondition_code(for (auto e : polyhedron->edges()))
    CGAL_postcondition(e->id() != -1);
    CGAL_postcondition_code(for (auto f : polyhedron->facets()))
    CGAL_postcondition(f->id() != -1);

#ifndef CGAL_SS3_NO_SKELETON_DS
    for (const VertexSPtr& vertex : polyhedron->vertices()) {
      CGAL_assertion(vertex->degree() == 3);
      SpokeSPtr spoke = create_spoke(vertex);
      CGAL_SS3_DEBUG_SPTR(spoke);
      skeleton_->add_spoke(spoke);
    }
#endif

    for (const EdgeSPtr& edge : polyhedron->edges()) {
      if (!edge->has_data()) {
        Skeleton_edge_data::create(edge);
      }

#ifndef CGAL_SS3_NO_SKELETON_DS
      SheetSPtr sheet = create_sheet(edge);
      CGAL_SS3_DEBUG_SPTR(sheet);

      // Squatting the spoke type, this isn't really a spoke, but a contour edge.
      // Contours are useful to get a closed polygon (with holes) to draw sheets.
      SpokeSPtr contour = std::make_shared<Spoke>(Hds_utils::get_node(edge->source()),
                                              Hds_utils::get_node(edge->target()));
      skeleton_->index_contour(contour);
      sheet->add_contour(contour);

      skeleton_->add_sheet(sheet);
#endif
    }

    for (const FacetSPtr& facet : polyhedron->facets()) {
      if (!facet->has_data()) {
        Skeleton_facet_data::create(facet);
      }
    }

    return true;
  }

  static bool check_bisectors(const EdgeSPtr& edge,
                              const Point_3& point,
                              const FT& event_time)
  {
    std::optional<FT> vanish_time = Hds_utils::get_vanish_time(edge);
    Point_3 o_src = Transformation::offset_point_from_base(edge->source(), event_time);
    if (vanish_time.has_value() && event_time == *vanish_time) {
      return (point == o_src);
    }

    Point_3 o_tgt = Transformation::offset_point_from_base(edge->target(), event_time);
    CGAL_assertion(o_src != o_tgt);
    CGAL_assertion(CGAL::collinear(o_src, point, o_tgt));
    return CGAL::collinear_are_ordered_along_line(o_src, point, o_tgt);
  }

  /**
  * returns the intersection time of the 4 shifting planes.
  */
  static Point_3 intersection_point_offset_planes(const FacetSPtr& facet_0,
                                                  const FacetSPtr& facet_1,
                                                  const FacetSPtr& facet_2,
                                                  const FacetSPtr& facet_3)
  {
    CGAL_SS3_DEBUG_SPTR(facet_0);
    CGAL_SS3_DEBUG_SPTR(facet_1);
    CGAL_SS3_DEBUG_SPTR(facet_2);
    CGAL_SS3_DEBUG_SPTR(facet_3);

    const Plane_3& plane_0 = Hds_utils::get_base_plane(facet_0);
    const Plane_3& plane_1 = Hds_utils::get_base_plane(facet_1);
    const Plane_3& plane_2 = Hds_utils::get_base_plane(facet_2);
    const Plane_3& plane_3 = Hds_utils::get_base_plane(facet_3);
    const FT& speed_0 = Hds_utils::get_speed(facet_0);
    const FT& speed_1 = Hds_utils::get_speed(facet_1);
    const FT& speed_2 = Hds_utils::get_speed(facet_2);
    const FT& speed_3 = Hds_utils::get_speed(facet_3);

    return Geom_utils::intersection_point_offset_planes(plane_0, speed_0, plane_1, speed_1,
                                                        plane_2, speed_2, plane_3, speed_3);
  }

  /**
    * returns the intersection time of the 4 shifting planes.
    */
  static std::optional<FT> intersection_time_offset_planes(const FacetSPtr& facet_0,
                                                           const FacetSPtr& facet_1,
                                                           const FacetSPtr& facet_2,
                                                           const FacetSPtr& facet_3)
  {
    CGAL_SS3_DEBUG_SPTR(facet_0);
    CGAL_SS3_DEBUG_SPTR(facet_1);
    CGAL_SS3_DEBUG_SPTR(facet_2);
    CGAL_SS3_DEBUG_SPTR(facet_3);

    const Plane_3& plane_0 = Hds_utils::get_base_plane(facet_0);
    const Plane_3& plane_1 = Hds_utils::get_base_plane(facet_1);
    const Plane_3& plane_2 = Hds_utils::get_base_plane(facet_2);
    const Plane_3& plane_3 = Hds_utils::get_base_plane(facet_3);
    const FT& speed_0 = Hds_utils::get_speed(facet_0);
    const FT& speed_1 = Hds_utils::get_speed(facet_1);
    const FT& speed_2 = Hds_utils::get_speed(facet_2);
    const FT& speed_3 = Hds_utils::get_speed(facet_3);

    return Geom_utils::intersection_time_offset_planes(plane_0, speed_0, plane_1, speed_1,
                                                       plane_2, speed_2, plane_3, speed_3);
  }

  static Point_3 vanish_point(const EdgeSPtr& edge)
  {
    CGAL_SS3_CORE_TRACE_V(16, "Computing vanish point of " << edge->to_string());

    CGAL_SS3_DEBUG_SPTR(edge);

    FacetSPtr facetL = edge->get_facet_L();
    FacetSPtr facetR = edge->get_facet_R();
    CGAL_SS3_CORE_TRACE_V(16, "facetL: " << facetL->id());
    CGAL_SS3_CORE_TRACE_V(16, "facetR: " << facetR->id());
    CGAL_assertion(facetL && facetR && facetL != facetR);

    FacetSPtr facetP = edge->prev(facetL)->other(facetL);
    FacetSPtr facetN = edge->next(facetL)->other(facetL);
    CGAL_SS3_CORE_TRACE_V(16, "facetP: " << facetP->id());
    CGAL_SS3_CORE_TRACE_V(16, "facetN: " << facetN->id());
    CGAL_assertion(facetP && facetP != facetL && facetP != facetR);
    CGAL_assertion(facetN && facetN != facetL && facetN != facetR && facetN != facetP);

    return intersection_point_offset_planes(facetL, facetP, facetR, facetN);
  }

  /**
    * returns the time at which the edge will vanish.
    */
  static std::optional<FT> vanish_time(const EdgeSPtr& edge,
                                       const std::optional<FT>& time_past_bound = std::nullopt,
                                       const std::optional<FT>& time_future_bound = std::nullopt)
  {
    CGAL_SS3_CORE_TRACE_V(16, "Computing vanish time of " << edge->to_string());

    CGAL_SS3_DEBUG_SPTR(edge);

    FacetSPtr facetL = edge->get_facet_L();
    FacetSPtr facetR = edge->get_facet_R();
    CGAL_SS3_CORE_TRACE_V(16, "facetL: " << facetL->id());
    CGAL_SS3_CORE_TRACE_V(16, "facetR: " << facetR->id());
    CGAL_assertion(facetL && facetR && facetL != facetR);

    FacetSPtr facetP = edge->prev(facetL)->other(facetL);
    FacetSPtr facetN = edge->next(facetL)->other(facetL);
    CGAL_SS3_CORE_TRACE_V(16, "facetP: " << facetP->id());
    CGAL_SS3_CORE_TRACE_V(16, "facetN: " << facetN->id());
    CGAL_assertion(facetP && facetP != facetL && facetP != facetR);
    CGAL_assertion(facetN && facetN != facetL && facetN != facetR && facetN != facetP);

    const std::optional<FT> vanish_time = intersection_time_offset_planes(facetL, facetP, facetR, facetN);

    if (!vanish_time.has_value()) {
      CGAL_SS3_TRAITS_TRACE("No vanish time");
      Hds_utils::set_vanish_time(edge, std::nullopt);
      return { };
    }

    CGAL_SS3_TRAITS_TRACE("Vanish time: " << vanish_time.value());

    if (time_past_bound && *vanish_time <= *time_past_bound) {
      CGAL_SS3_TRAITS_TRACE("Vanish event is strictly in the past");
      Hds_utils::set_vanish_time(edge, std::nullopt);
      return { };
    }

    if (time_future_bound && *vanish_time > *time_future_bound) {
      CGAL_SS3_TRAITS_TRACE("Vanish event is too far in the future");
      Hds_utils::set_vanish_time(edge, std::nullopt);
      return { };
    }

    Hds_utils::set_vanish_time(edge, *vanish_time);
    return vanish_time;
  }

  // for pierce events only
  static std::optional<FT> crash_time(const VertexSPtr& vertex, const FacetSPtr& facet,
                                      const std::optional<FT>& time_past_bound = std::nullopt,
                                      const std::optional<FT>& time_future_bound = std::nullopt)
  {
    CGAL_SS3_CORE_TRACE_V(16, "-- Crash At Time (Pierce event)\n  " << vertex->to_string() << "\n  " << facet->to_string());

    CGAL_assertion(vertex->facets().size() >= 3);
    std::array<FacetSPtr, 3> fs;
    for (int i = 0; i < 3; ++i) {
      FacetWPtr wf = *(std::next(vertex->facets().begin(), i));
      CGAL_assertion(!wf.expired());
      fs[i] = wf.lock();
    }

    std::optional<FT> event_time = intersection_time_offset_planes(facet, fs[0], fs[1], fs[2]);
    if (!event_time.has_value()) {
      CGAL_SS3_TRAITS_TRACE("No contact event");
      return { };
    }

    if (time_past_bound && *event_time <= *time_past_bound) {
      CGAL_SS3_TRAITS_TRACE("Contact event is strictly in the past");
      return { };
    }

    if (time_future_bound && *event_time > *time_future_bound) {
      CGAL_SS3_TRAITS_TRACE("Contact event is too far in the future");
      return { };
    }

    CGAL_SS3_CORE_TRACE_V(16, "Tentative event @ " << *event_time);

    return event_time;
  }

  static std::optional<FT> crash_time(const EdgeSPtr& edge_1, const EdgeSPtr& edge_2,
                                      const std::optional<FT>& time_past_bound = std::nullopt,
                                      const std::optional<FT>& time_future_bound = std::nullopt)
  {
    CGAL_SS3_CORE_TRACE_V(16, "-- Crash At Time\n  " << edge_1->to_string() << "\n  " << edge_2->to_string());

    CGAL_SS3_DEBUG_SPTR(edge_1);
    CGAL_SS3_DEBUG_SPTR(edge_2);

    FacetSPtr facet_l1 = edge_1->get_facet_L();
    FacetSPtr facet_r1 = edge_1->get_facet_R();
    FacetSPtr facet_l2 = edge_2->get_facet_L();
    FacetSPtr facet_r2 = edge_2->get_facet_R();

    CGAL_SS3_CORE_TRACE_V(16, "Facet L1 = " << facet_l1->id());
    CGAL_SS3_CORE_TRACE_V(16, "Facet R1 = " << facet_r1->id());
    CGAL_SS3_CORE_TRACE_V(16, "Facet L2 = " << facet_l2->id());
    CGAL_SS3_CORE_TRACE_V(16, "Facet R2 = " << facet_r2->id());

    // It is pointless to check for contact events that are farther in time than any of the two
    // involved edges' vanish time as either they will be gone, or events will have happened
    // and new events will be computed with the modified edges
    std::optional<FT> tight_future_bound = time_future_bound;
    for (const EdgeSPtr& edge : {edge_1, edge_2}) {
      const std::optional<FT>& vanish_time = Hds_utils::get_vanish_time(edge);
      // In the current context, the future time bound is the last save event,
      // and vanish event times are only stored if they are earlier.
      CGAL_assertion(!vanish_time.has_value() || !time_future_bound.has_value() || *vanish_time < *time_future_bound);
      if (vanish_time.has_value()) {
        if (tight_future_bound.has_value()) {
          if (*vanish_time < *tight_future_bound) {
            tight_future_bound = vanish_time;
          }
        } else {
          tight_future_bound = vanish_time;
        }
      }
    }

    std::optional<FT> event_time = intersection_time_offset_planes(facet_l1, facet_r1, facet_l2, facet_r2);

    if (!event_time) {
      CGAL_SS3_TRAITS_TRACE("No contact event");
      return { };
    }

    if (time_past_bound && *event_time <= *time_past_bound) {
      CGAL_SS3_TRAITS_TRACE("Contact event is strictly in the past");
      return { };
    }

    if (tight_future_bound && *event_time > *tight_future_bound) {
      CGAL_SS3_TRAITS_TRACE("Contact event is too far in the future");
      return { };
    }

    CGAL_SS3_CORE_TRACE_V(16, "Tentative event @ " << *event_time);
    return event_time;
  }

  /**
    * returns `true` if the event is in the past
    */
  static bool is_event_in_the_past(const Abstract_event_sptr& event,
                                   const FT& current_time)
  {
    CGAL_SS3_DEBUG_SPTR(event);
    CGAL_precondition(event->is_valid());
    return event->time() <= current_time;
  }

  /**
    * returns `true` if the neighborhood of an event has changed.
    */
  static bool is_event_obsolete(const Abstract_event_sptr& event)
  {
    CGAL_SS3_DEBUG_SPTR(event);
    CGAL_precondition(event->is_valid());
    return event->is_obsolete();
  }

  /**
    * identifies the edges incident to 'vertex' (which must be incident to both 'facet_1' and
    * 'facet_2') into the edge shared by the two facets, the other edge on 'facet_1', and the
    * other edge on 'facet_2'.
    */
  static void identify_incident_edges(const VertexSPtr& vertex,
                                      const FacetSPtr& facet_1,
                                      const FacetSPtr& facet_2,
                                      EdgeSPtr& edge_merge,
                                      EdgeSPtr& edge_on_facet_1,
                                      EdgeSPtr& edge_on_facet_2)
  {
    edge_merge = edge_on_facet_1 = edge_on_facet_2 = EdgeSPtr();

    for (EdgeWPtr edge_wptr : vertex->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        const FacetSPtr facet_l = edge->get_facet_L();
        const FacetSPtr facet_r = edge->get_facet_R();
        if ((facet_l == facet_1 && facet_r == facet_2) ||
            (facet_l == facet_2 && facet_r == facet_1)) {
          edge_merge = edge;
        } else if (facet_l == facet_1 || facet_r == facet_1) {
          edge_on_facet_1 = edge;
        } else if (facet_l == facet_2 || facet_r == facet_2) {
          edge_on_facet_2 = edge;
        }
      }
    }

    CGAL_postcondition(edge_merge && edge_on_facet_1 && edge_on_facet_2);
  }

  static FacetSPtr get_third_facet(const VertexSPtr& vertex,
                                   const FacetSPtr& facet_1,
                                   const FacetSPtr& facet_2)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    CGAL_SS3_DEBUG_SPTR(facet_1);
    CGAL_SS3_DEBUG_SPTR(facet_2);
    CGAL_precondition(facet_1 != facet_2);
    CGAL_precondition(vertex->facets().size() == 3);

    FacetSPtr third_facet;
    for (const FacetWPtr& facet_wptr : vertex->facets()) {
      FacetSPtr facet = facet_wptr.lock();
      if (facet && facet != facet_1 && facet != facet_2) {
        CGAL_assertion(!third_facet);
        third_facet = facet;
      }
    }

    CGAL_SS3_DEBUG_SPTR(third_facet);
    return third_facet;
  }

  static Abstract_event_sptr is_actual_vanish_event(const Vanish_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "####### Tentative Vanish Event  ########");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);
    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    EdgeSPtr edge = event->get_edge();
    const FT& event_time = event->time();
    event->set_point(vanish_point(edge));
    const Point_3& point = event->point();

    // @todo would nice:
    // - to avoid redundant checks (e.g. is_triangle multiple times)
    // - to avoid code duplication with collectXYZEvents()
    //
    // To avoid redundant code, it could be re-ordered by descending amount of collapsing edges (6 --> 1)?
    // Might not speed things up if majority of events are a small number of edge collapses.
    // Anyway, vanish events are cheap to collect, and cheap to process.

    // The fake "for (;;)"" infinite loops are only there as to be able to keep the 'break's
    // such that the code is exactly identical to that of the respective collectXYZEvent() functions

    // Edge Event
    for (;;)
    {
      FacetSPtr facet_l = edge->get_facet_L();
      FacetSPtr facet_r = edge->get_facet_R();
      if (Hds_utils::is_triangle(facet_l, edge) ||
          Hds_utils::is_triangle(facet_r, edge)) {
        // triangle event
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (one incident facet is a triangle)");
        break;
      }

      FacetSPtr facet_src = edge->get_facet_src();
      FacetSPtr facet_tgt = edge->get_facet_tgt();

      // This does not work when there is more than one edge between both facets.
      // EdgeSPtr edge_2 = facet_src->find_edge(facet_tgt);
      // @fixme shouldn't this check also happen in other events?...
      std::list<EdgeSPtr> edges_2 = facet_src->find_edges(facet_tgt);

      bool split_event = false;
      for (const EdgeSPtr& edge_2 : edges_2) {
        FacetSPtr facet_l2 = edge_2->get_facet_L();
        FacetSPtr facet_r2 = edge_2->get_facet_R();
        FacetSPtr facet_2_src = edge_2->get_facet_src();
        FacetSPtr facet_2_tgt = edge_2->get_facet_tgt();

        CGAL_assertion_code(const Plane_3& plane_l2 = facet_l2->supporting_plane();)
        CGAL_assertion_code(const FT& l2a = plane_l2.a();)
        CGAL_assertion_code(const FT& l2b = plane_l2.b();)
        CGAL_assertion_code(const FT& l2c = plane_l2.c();)
        CGAL_assertion_code(const FT& l2d = plane_l2.d();)
        CGAL_assertion_code(const FT& speed_l2 = Hds_utils::get_speed(facet_l2);)
        CGAL_assertion_code(FT lt2 = (l2a * point.x() + l2b * point.y() + l2c * point.z() + l2d) / speed_l2);

        CGAL_assertion_code(const Plane_3& plane_r2 = facet_r2->supporting_plane();)
        CGAL_assertion_code(const FT& r2a = plane_r2.a();)
        CGAL_assertion_code(const FT& r2b = plane_r2.b();)
        CGAL_assertion_code(const FT& r2c = plane_r2.c();)
        CGAL_assertion_code(const FT& r2d = plane_r2.d();)
        CGAL_assertion_code(const FT& speed_r2 = Hds_utils::get_speed(facet_r2);)
        CGAL_assertion_code(FT rt2 = (r2a * point.x() + r2b * point.y() + r2c * point.z() + r2d) / speed_r2);

        CGAL_assertion(lt2 == rt2);
        CGAL_assertion(!is_negative(lt2));

        if (!check_bisectors(edge_2, point, event_time)) {
          continue;
        }

        split_event = true;
        break;
      }

      if (split_event) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (Split)");
        break;
      }

      // edge merge event
      EdgeSPtr edge_prev = edge->prev(facet_l);
      EdgeSPtr edge_next = edge->next(facet_l)->next(facet_l);
      if (edge_prev->has_same_facets(edge_next)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (Edge Merge #1)");
        break;
      }
      edge_prev = edge->prev(facet_l)->prev(facet_l);
      edge_next = edge->next(facet_l);
      if (edge_prev->has_same_facets(edge_next)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (Edge Merge #2)");
        break;
      }
      edge_prev = edge->prev(facet_r);
      edge_next = edge->next(facet_r)->next(facet_r);
      if (edge_prev->has_same_facets(edge_next)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (Edge Merge #3)");
        break;
      }
      edge_prev = edge->prev(facet_r)->prev(facet_r);
      edge_next = edge->next(facet_r);
      if (edge_prev->has_same_facets(edge_next)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an Edge Event (Edge Merge #4)");
        break;
      }

      // if here, it's an edge event
      Edge_event_sptr edge_event = Edge_event::create();
      edge_event->set_time(event_time);
      edge_event->set_point(point);
      edge_event->set_edge(edge);
      return edge_event;
    }

    // Edge_merge_event
    for (;;)
    {
      FacetSPtr facet_l = edge->get_facet_L();
      FacetSPtr facet_r = edge->get_facet_R();
      if (Hds_utils::is_triangle(facet_l, edge) ||
          Hds_utils::is_triangle(facet_r, edge)) {
        // triangle event
        CGAL_SS3_CORE_TRACE_V(8, "Not an EdgeMerge Event (one incident facet is a triangle)");
        break;
      }

      FacetSPtr facet_other = edge->get_facet_L();
      EdgeSPtr edge_next = edge->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      if (edge_next == edge) {
        // dbl edge merge event
        CGAL_SS3_CORE_TRACE_V(8, "Not an EdgeMerge Event (Dbl #1)");
        break;
      }

      facet_other = edge->get_facet_R();
      edge_next = edge->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      if (edge_next == edge) {
        // dbl edge merge event
        CGAL_SS3_CORE_TRACE_V(8, "Not an EdgeMerge Event (Dbl #2)");
        break;
      }

      FacetSPtr facet = FacetSPtr();
      EdgeSPtr edge_1 = EdgeSPtr();
      EdgeSPtr edge_2 = EdgeSPtr();

      // @todo do we still need to test other combinations if a previous one matched?
      EdgeSPtr edge_prev = edge->prev(facet_l);
      edge_next = edge->next(facet_l)->next(facet_l);
      if (edge_prev->has_same_facets(edge_next) && edge_prev != edge_next) {
        facet = facet_l;
        edge_1 = edge_prev;
        edge_2 = edge_next;
      }

      edge_prev = edge->prev(facet_l)->prev(facet_l);
      edge_next = edge->next(facet_l);
      if (edge_prev->has_same_facets(edge_next) && edge_prev != edge_next) {
        facet = facet_l;
        edge_1 = edge_prev;
        edge_2 = edge_next;
      }

      edge_prev = edge->prev(facet_r);
      edge_next = edge->next(facet_r)->next(facet_r);
      if (edge_prev->has_same_facets(edge_next) && edge_prev != edge_next) {
        facet = facet_r;
        edge_1 = edge_prev;
        edge_2 = edge_next;
      }

      edge_prev = edge->prev(facet_r)->prev(facet_r);
      edge_next = edge->next(facet_r);
      if (edge_prev->has_same_facets(edge_next) && edge_prev != edge_next) {
        facet = facet_r;
        edge_1 = edge_prev;
        edge_2 = edge_next;
      }

      if (!(facet && edge_1 && edge_2)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not an EdgeMerge Event (Neighborhood)");
        break;
      }

      // if here, it's an edge merge event
      Edge_merge_event_sptr edge_merge_event = Edge_merge_event::create();
      edge_merge_event->set_time(event_time);
      edge_merge_event->set_point(point);
      edge_merge_event->set_facet(facet);
      edge_merge_event->set_edge_1(edge_1);
      edge_merge_event->set_edge_2(edge_2);
      return edge_merge_event;
    }

    // Triangle_event
    for (;;)
    {
      if (Hds_utils::is_tetrahedron(edge)) {
        // tetrahedron event
        CGAL_SS3_CORE_TRACE_V(8, "Not a Triangle Event (Tetrahedron)");
        break;
      }

      FacetSPtr facet;
      if (Hds_utils::is_triangle(edge->get_facet_L(), edge)) {
        facet = edge->get_facet_L();
      } else if (Hds_utils::is_triangle(edge->get_facet_R(), edge)) {
        facet = edge->get_facet_R();
      } else {
        CGAL_SS3_CORE_TRACE_V(8, "Not a Triangle Event (not triangle)");
        break;
      }

      bool dbl_triangle_event = false;
      EdgeSPtr edge_tmp = edge;
      for (unsigned int i = 0; i < 3; ++i) {
        FacetSPtr facet_tmp_l = edge_tmp->get_facet_L();
        FacetSPtr facet_tmp_r = edge_tmp->get_facet_R();
        if (facet_tmp_l && facet_tmp_r) {
          if (Hds_utils::is_triangle(facet_tmp_l, edge_tmp) &&
              Hds_utils::is_triangle(facet_tmp_r, edge_tmp)) {
            dbl_triangle_event = true;
            break;
          }
        }
        edge_tmp = edge_tmp->next(facet);
      }
      if (dbl_triangle_event) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a Triangle Event (2 triangles)");
        break;
      }

      // if here, it's a triangle event
      Triangle_event_sptr triangle_event = Triangle_event::create();
      triangle_event->set_time(event_time);
      triangle_event->set_point(point);
      triangle_event->set_facet(facet);
      triangle_event->set_edge_begin(edge);
      return triangle_event;
    }

    // Dbl_edge_merge_event
    for (;;)
    {
      // At pop time, the edge is degenerate, but by default is_wavefront_reflex() does a symbolic
      // shift into the future. However, here we want to know if the edge *was* wavefront-reflex
      // **BEFORE** it became degenerate.
      // @todo we haven't shifted here, so the edge shouldn't be degenerate and it's pointless to
      // nudge in the past.
      if (!Hds_utils::is_wavefront_reflex(edge, false /*shift into the past*/)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblEdgeMerge Event (not reflex)");
        break;
      }

      bool is_dbl_edge_merge_event = false;
      FacetSPtr facet_1 = FacetSPtr();
      EdgeSPtr edge_11 = EdgeSPtr();
      EdgeSPtr edge_12 = EdgeSPtr();
      FacetSPtr facet_2 = FacetSPtr();
      EdgeSPtr edge_21 = EdgeSPtr();
      EdgeSPtr edge_22 = EdgeSPtr();
      FacetSPtr facet_other = edge->get_facet_L();
      EdgeSPtr edge_next = edge->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      if (edge_next == edge) {
        is_dbl_edge_merge_event = true;
        facet_1 = edge->get_facet_L();
        edge_11 = edge->prev(facet_1);
        edge_12 = edge->next(facet_1)->next(facet_1);
        facet_2 = edge->get_facet_R();
        edge_21 = edge->prev(facet_2);
        edge_22 = edge->next(facet_2)->next(facet_2);
      }

      facet_other = edge->get_facet_R();
      edge_next = edge->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->prev(facet_other);
      facet_other = edge_next->other(facet_other);
      edge_next = edge_next->next(facet_other);
      if (edge_next == edge) {
        is_dbl_edge_merge_event = true;
        facet_1 = edge->get_facet_R();
        edge_11 = edge->prev(facet_1)->prev(facet_1);
        edge_12 = edge->next(facet_1);
        facet_2 = edge->get_facet_L();
        edge_21 = edge->prev(facet_2)->prev(facet_2);
        edge_22 = edge->next(facet_2);
      }

      if (edge_11 == edge_12 || edge_21 == edge_22) {
        // double triangle event
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblEdgeMerge Event (DblTriangle)");
        break;
      }

      if (!is_dbl_edge_merge_event) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblEdgeMerge Event");
        break;
      }

      // if here, it's a double edge merge event
      Dbl_edge_merge_event_sptr dbl_edge_merge_event = Dbl_edge_merge_event::create();
      dbl_edge_merge_event->set_time(event_time);
      dbl_edge_merge_event->set_point(point);
      dbl_edge_merge_event->set_facet_1(facet_1);
      dbl_edge_merge_event->set_edge_11(edge_11);
      dbl_edge_merge_event->set_edge_12(edge_12);
      dbl_edge_merge_event->set_facet_2(facet_2);
      dbl_edge_merge_event->set_edge_21(edge_21);
      dbl_edge_merge_event->set_edge_22(edge_22);
      return dbl_edge_merge_event;
    }

    // Dbl_triangle_event
    for (;;)
    {
      if (Hds_utils::is_tetrahedron(edge)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblTriangleMerge Event (Tetrahedron)");
        break;
      }
      FacetSPtr facet_l = edge->get_facet_L();
      FacetSPtr facet_r = edge->get_facet_R();
      if (!facet_l || !facet_r) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblTriangleMerge Event (neighborhood)");
        break;
      }
      if (!(Hds_utils::is_triangle(facet_l, edge) && Hds_utils::is_triangle(facet_r, edge))) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a DblTriangleMerge Event (not triangles)");
        break;
      }

      // if here, it's a double triangle event
      Dbl_triangle_event_sptr dbl_triangle_event = Dbl_triangle_event::create();
      dbl_triangle_event->set_time(event_time);
      dbl_triangle_event->set_point(point);
      dbl_triangle_event->set_edge(edge);
      return dbl_triangle_event;
    }

    // Tetrahedron_event
    for (;;)
    {
      if (!Hds_utils::is_tetrahedron(edge)) {
        CGAL_SS3_CORE_TRACE_V(8, "Not a Tetrahedron Event");
        break;
      }

      // if here, it's a tetrahedron event
      Tetrahedron_event_sptr tetrahedron_event = Tetrahedron_event::create();
      tetrahedron_event->set_time(event_time);
      tetrahedron_event->set_point(point);
      tetrahedron_event->set_edge_begin(edge);
      return tetrahedron_event;
    }

    return Abstract_event_sptr();
  }

  static Abstract_event_sptr is_actual_generic_vertex_event(const Generic_vertex_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "###  Tentative Generic Vertex Event  ###");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();
    CGAL_precondition(facet_1->next(vertex_1) == facet_2);

    EdgeSPtr edge_merge_1, edge_11, edge_12;
    EdgeSPtr edge_merge_2, edge_21, edge_22;
    identify_incident_edges(vertex_1, facet_1, facet_2, edge_merge_1, edge_11, edge_12);
    identify_incident_edges(vertex_2, facet_1, facet_2, edge_merge_2, edge_21, edge_22);

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_11->get_facet_L(),
                                                     edge_11->get_facet_R(),
                                                     edge_22->get_facet_L(),
                                                     edge_22->get_facet_R());

    if (!check_bisectors(edge_11, point, event_time) ||
        !check_bisectors(edge_22, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Generic vertex event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Generic vertex event: accepted");
    return event;
  }

  // @todo avoid all this duplication between vertex event types...
  static Abstract_event_sptr is_actual_vertex_event(const Vertex_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "#######  Tentative Vertex Event  #######");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

    // convex split checks
    EdgeSPtr edge_11 = EdgeSPtr();
    for (EdgeWPtr edge_1_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
        FacetSPtr facet_1l = edge_1->get_facet_L();
        FacetSPtr facet_1r = edge_1->get_facet_R();
        if ((facet_1l == facet_1 && facet_1r != facet_2) ||
            (facet_1r == facet_1 && facet_1l != facet_2)) {
          edge_11 = edge_1;
        }
      }
    }

    EdgeSPtr edge_22 = EdgeSPtr();
    for (EdgeWPtr edge_2_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
        FacetSPtr facet_2l = edge_2->get_facet_L();
        FacetSPtr facet_2r = edge_2->get_facet_R();
        if ((facet_2l == facet_2 && facet_2r != facet_1) ||
            (facet_2r == facet_2 && facet_2l != facet_1)) {
          edge_22 = edge_2;
        }
      }
    }

    const FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    const FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);
    const std::list<EdgeSPtr> common_edges = facet_1b->find_edges(facet_2b);
    const bool conv_split_event = !common_edges.empty();

    if (conv_split_event) {
      CGAL_SS3_CORE_TRACE_V(8, "Vertex event: convex split detected");
      return Abstract_event_sptr();
    }

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_11->get_facet_L(),
                                                     edge_11->get_facet_R(),
                                                     edge_22->get_facet_L(),
                                                     edge_22->get_facet_R());

    if (!check_bisectors(edge_11, point, event_time) ||
        !check_bisectors(edge_22, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Vertex event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Vertex event: accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_flip_vertex_event(const Flip_vertex_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "#####  Tentative Flip Vertex Event  ####");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

    // convex split event checks
    EdgeSPtr edge_11 = EdgeSPtr();
    for (EdgeWPtr edge_1_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
        FacetSPtr facet_1l = edge_1->get_facet_L();
        FacetSPtr facet_1r = edge_1->get_facet_R();
        if ((facet_1l == facet_1 && facet_1r != facet_2) ||
            (facet_1r == facet_1 && facet_1l != facet_2)) {
          edge_11 = edge_1;
        }
      }
    }

    EdgeSPtr edge_22 = EdgeSPtr();
    for (EdgeWPtr edge_2_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
        FacetSPtr facet_2l = edge_2->get_facet_L();
        FacetSPtr facet_2r = edge_2->get_facet_R();
        if ((facet_2l == facet_2 && facet_2r != facet_1) ||
            (facet_2r == facet_2 && facet_2l != facet_1)) {
          edge_22 = edge_2;
        }
      }
    }

    const FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    const FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);
    const std::list<EdgeSPtr> common_edges = facet_1b->find_edges(facet_2b);
    const bool conv_split_event = !common_edges.empty();

    if (conv_split_event) {
      CGAL_SS3_CORE_TRACE_V(8, "Flip vertex event: convex split detected");
      return Abstract_event_sptr();
    }

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_11->get_facet_L(),
                                                     edge_11->get_facet_R(),
                                                     edge_22->get_facet_L(),
                                                     edge_22->get_facet_R());

    if (!check_bisectors(edge_11, point, event_time) ||
        !check_bisectors(edge_22, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Flip Vertex event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Flip vertex event: accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_surface_event(const Surface_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "######  Tentative Surface Event  #######");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();
    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    // convex split checks
    bool conv_split_event = false;
    std::list<EdgeSPtr> common_edges = edge_1->get_facet_L()->find_edges(edge_1->get_facet_R());
    for (const EdgeSPtr& edge : common_edges) {
      if (edge == edge_1) {
        continue;
      }
      FacetSPtr facet_src = edge->get_facet_src();
      FacetSPtr facet_tgt = edge->get_facet_tgt();
      if (facet_1_src == edge_2->get_facet_L() ||
          facet_1_tgt == edge_2->get_facet_L()) {
        if (facet_src == edge_2->get_facet_R() ||
            facet_tgt == edge_2->get_facet_R()) {
          conv_split_event = true;
          break;
        }
      } else if (facet_1_src == edge_2->get_facet_R() ||
                 facet_1_tgt == edge_2->get_facet_R()) {
        if (facet_src == edge_2->get_facet_L() ||
            facet_tgt == edge_2->get_facet_L()) {
          conv_split_event = true;
          break;
        }
      }
    }

    if (conv_split_event) {
      CGAL_SS3_CORE_TRACE_V(8, "Surface event: convex split detected");
      return Abstract_event_sptr();
    }

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_1->get_facet_L(),
                                                     edge_1->get_facet_R(),
                                                     edge_2->get_facet_L(),
                                                     edge_2->get_facet_R());

    if (!check_bisectors(edge_1, point, event_time) ||
        !check_bisectors(edge_2, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(16, "Surface event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Surface event: accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_polyhedron_split_event(const Polyhedron_split_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "##  Tentative Polyhedron Split Event  ##");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();

    // Bisector check
    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();

    Point_3 point = intersection_point_offset_planes(edge_1->get_facet_L(),
                                                     edge_1->get_facet_R(),
                                                     edge_2->get_facet_L(),
                                                     edge_2->get_facet_R());

    if (!check_bisectors(edge_1, point, event_time) ||
        !check_bisectors(edge_2, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Polyhedron split event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    // @speed is_degenerate(4 planes)? But it would be a sure filter failure, so, costly...
    Segment_3 e1o = Transformation::offset_edge_from_base(event->get_edge_1(), event_time);
    if (!e1o.is_degenerate()) {
      CGAL_SS3_CORE_TRACE_V(8, "Polyhedron split event: bisector check failure");
      return Abstract_event_sptr();
    }

    CGAL_SS3_CORE_TRACE_V(8, "Polyhedron split event accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_split_merge_event(const Split_merge_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "####  Tentative Split Merge Event  #####");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

    // convex split checks
    EdgeSPtr edge_11 = EdgeSPtr();
    for (EdgeWPtr edge_1_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
        FacetSPtr facet_1l = edge_1->get_facet_L();
        FacetSPtr facet_1r = edge_1->get_facet_R();
        if ((facet_1l == facet_1 && facet_1r != facet_2) ||
            (facet_1r == facet_1 && facet_1l != facet_2)) {
          edge_11 = edge_1;
        }
      }
    }

    EdgeSPtr edge_22 = EdgeSPtr();
    for (EdgeWPtr edge_2_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
        FacetSPtr facet_2l = edge_2->get_facet_L();
        FacetSPtr facet_2r = edge_2->get_facet_R();
        if ((facet_2l == facet_2 && facet_2r != facet_1) ||
            (facet_2r == facet_2 && facet_2l != facet_1)) {
          edge_22 = edge_2;
        }
      }
    }

    const FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    const FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);
    const std::list<EdgeSPtr> common_edges = facet_1b->find_edges(facet_2b);
    const bool conv_split_event = !common_edges.empty();

    if (!conv_split_event) {
      CGAL_SS3_CORE_TRACE_V(8, "Split merge event: non-convex split event detected");
      return Abstract_event_sptr();
    }

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_11->get_facet_L(),
                                                     edge_11->get_facet_R(),
                                                     edge_22->get_facet_L(),
                                                     edge_22->get_facet_R());

    if (!check_bisectors(edge_11, point, event_time) ||
        !check_bisectors(edge_22, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Split merge event: bisector check failure");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Split merge event accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_edge_split_event(const Edge_split_event_sptr& event)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "#####  Tentative Edge Split Event  #####");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    const FT& event_time = event->time();
    EdgeSPtr edge_1 = event->get_edge_1(); // @todo const& all of this
    EdgeSPtr edge_2 = event->get_edge_2();

    // Bisector check
    Point_3 point = intersection_point_offset_planes(edge_1->get_facet_L(),
                                                     edge_1->get_facet_R(),
                                                     edge_2->get_facet_L(),
                                                     edge_2->get_facet_R());

    if (!check_bisectors(edge_1, point, event_time) ||
        !check_bisectors(edge_2, point, event_time)) {
      CGAL_SS3_CORE_TRACE_V(8, "Edge split rejected at pop time");
      return Abstract_event_sptr();
    }

    event->set_point(point);

    CGAL_SS3_CORE_TRACE_V(8, "Edge split event accepted");
    return event;
  }

  static Abstract_event_sptr is_actual_pierce_event(const Pierce_event_sptr& event,
                                                    const std::optional<FT>& time_future_bound)
  {
    CGAL_SS3_CORE_TRACE_V(8, "########################################");
    CGAL_SS3_CORE_TRACE_V(8, "######  Tentative Pierce Event  ########");
    CGAL_SS3_CORE_TRACE_V(8, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    VertexSPtr pv = event->get_vertex();
    FacetSPtr pf = event->get_facet();

    // Filter #1
    //
    // This combinatorics filter is here because some events such as surface events
    // can increase the (combinatorial) separation between a vertex and a facet, so a pierce
    // event can be revealed without anything changing around the vertex.
    //
    // This is problematic if we are using local updates because we (currently) only check
    // modified vertices. We could increase the range of vertices being considered in local
    // updates, but it's simpler to delay the check until the event has become the next event
    // to treat.
    bool has_edge_to_facet = false;
    for (EdgeWPtr edge_wptr : pv->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        FacetSPtr facet_src = edge->get_facet_src();
        FacetSPtr facet_tgt = edge->get_facet_tgt();
        if (pf == facet_src || pf == facet_tgt) {
          has_edge_to_facet = true;
          break;
        }
      }
    }
    if (has_edge_to_facet) {
      CGAL_SS3_CORE_TRACE_V(8, "Pierce event rejected at pop time (a)");
      return Abstract_event_sptr();
    }

    // Filter #2
    //
    // Only done here because pierce events are asymetrical (vertex <-> facet)
    // and if it were done at collect time, we would have to seek pierce events
    // when facets get modified - and not only when wavefront-reflex vertices are modified -,
    // and that seems more costly (and complicated).
    if (time_future_bound.has_value()) {
      CGAL::Bbox_3 b1;
      b1 += pv->point().bbox();
      b1 += Hds_utils::get_final_point(pv, *time_future_bound).bbox();

      CGAL::Bbox_3 b2;
      for (const VertexSPtr& v : pf->vertices()) {
        b2 += v->point().bbox();
        b2 += Hds_utils::get_final_point(v, *time_future_bound).bbox();
      }

      if (!CGAL::do_overlap(b1, b2)) {
        CGAL_SS3_CORE_TRACE_V(8, "Pierce event rejected at pop time (b)");
        return Abstract_event_sptr();
      }
    }

    // Compute the event position
    CGAL_assertion(pv->facets().size() >= 3);
    std::array<FacetSPtr, 3> fs;
    for (int i = 0; i < 3; ++i) {
      FacetWPtr wf = *(std::next(pv->facets().begin(), i));
      CGAL_assertion(!wf.expired());
      fs[i] = wf.lock();
    }

    event->set_point(intersection_point_offset_planes(pf, fs[0], fs[1], fs[2]));

    // Filter #3
    //
    // Filter if the event point is on an edge (and a fortiori on a vertex)
    // as it will be a different kind of event
    const Point_3& point = event->point();
    const FT& event_time = event->time();
    const Plane_3 offset_plane = Transformation::offset_plane_from_base(pf, event_time);

    FacetSPtr facet_clone = pf->clone();
    facet_clone->set_plane(offset_plane);

    // abusing the fact that vertices will have the same order in both facets
    typename std::list<VertexSPtr>::iterator it_v = pf->vertices().begin();
    typename std::list<VertexSPtr>::iterator it_v_offset = facet_clone->vertices().begin();
    while (it_v != pf->vertices().end()) {
      VertexSPtr vertex = *it_v++;
      VertexSPtr offset_vertex = *it_v_offset++;
      Point_3 point_offset = Transformation::offset_point_from_base(vertex, event_time);
      offset_vertex->set_point(point_offset);
    }

#ifdef CGAL_SPS3_NEW_IS_INSIDE
    if (!Self_intersection::is_inside_using_ray_shooting_V2(point, facet_clone)) {
      CGAL_SS3_CORE_TRACE_V(8, "Pierce event rejected at pop time (c)");
      return Abstract_event_sptr();
    }
#else
    if (!Self_intersection::is_inside_using_ray_shooting(point, facet_clone)) {
      CGAL_SS3_CORE_TRACE_V(8, "Pierce event rejected at pop time (c)");
      return Abstract_event_sptr();
    }

    bool boundary_rejection = false;
    for (const EdgeSPtr& edge : facet_clone->edges()) {
      Segment_3 seg { edge->source()->point(),
                      edge->target()->point() };
      if (seg.is_degenerate()) {
        continue;
      }

      if (seg.has_on(point)) {
        boundary_rejection = true;
        break;
      }
    }

    if (boundary_rejection) {
      CGAL_SS3_CORE_TRACE_V(8, "Pierce event rejected at pop time (d)");
      return Abstract_event_sptr();
    }
#endif

    CGAL_SS3_CORE_TRACE_V(8, "Pierce event accepted");
    return event;
  }

  /**
    * Some combinatorial or geometric checks are very expensive to perform,
    * so delay them until the event is the best in the queue.
    * The gain is that the event can be invalidated combinatorially by the time
    * it gets popped.
    */
  static Abstract_event_sptr is_actual_event(const Abstract_event_sptr& event,
                                            const std::optional<FT>& time_future_bound)
  {
    CGAL_SS3_DEBUG_SPTR(event);
    CGAL_precondition(event->is_valid());

    if (event->getType() == Event_type::VANISH_EVENT) {
      return is_actual_vanish_event(std::dynamic_pointer_cast<Vanish_event>(event));
    } else if (event->getType() == Event_type::GENERIC_VERTEX_EVENT) {
      return is_actual_generic_vertex_event(std::dynamic_pointer_cast<Generic_vertex_event>(event));
    } else if (event->getType() == Event_type::VERTEX_EVENT) {
      return is_actual_vertex_event(std::dynamic_pointer_cast<Vertex_event>(event));
    } else if (event->getType() == Event_type::FLIP_VERTEX_EVENT) {
      return is_actual_flip_vertex_event(std::dynamic_pointer_cast<Flip_vertex_event>(event));
    } else if (event->getType() == Event_type::SURFACE_EVENT) {
      return is_actual_surface_event(std::dynamic_pointer_cast<Surface_event>(event));
    } else if (event->getType() == Event_type::POLYHEDRON_SPLIT_EVENT) {
      return is_actual_polyhedron_split_event(std::dynamic_pointer_cast<Polyhedron_split_event>(event));
    } else if (event->getType() == Event_type::SPLIT_MERGE_EVENT) {
      return is_actual_split_merge_event(std::dynamic_pointer_cast<Split_merge_event>(event));
    } else if (event->getType() == Event_type::EDGE_SPLIT_EVENT) {
      return is_actual_edge_split_event(std::dynamic_pointer_cast<Edge_split_event>(event));
    } else if (event->getType() == Event_type::PIERCE_EVENT) {
      return is_actual_pierce_event(std::dynamic_pointer_cast<Pierce_event>(event), time_future_bound);
    }

    // save event, const event, ...
    return event;
  }

  /**
    * Vanish events.
    */
  void collect_vanish_events(const std::list<EdgeSPtr>& edges,
                             const PolyhedronSPtr& /*polyhedron*/,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Vanish Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const EdgeSPtr& edge : edges) {
      CGAL_SS3_DEBUG_SPTR(edge);

      VertexSPtr vertex_src = edge->source();
      VertexSPtr vertex_tgt = edge->target();
      if (vertex_src->point() == vertex_tgt->point()) {
        Hds_utils::set_vanish_time(edge, std::nullopt);
        continue;
      }

      std::optional<FT> event_time = vanish_time(edge, current_time, time_future_bound);
      if (!event_time) {
        continue;
      }

      CGAL_assertion(*event_time > current_time);
      CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

      Vanish_event_sptr event = Vanish_event::create();
      event->set_time(*event_time);
      event->set_point(vanish_point(edge));
      event->set_edge(edge);

      push_event(event, queue);
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Vanish Events in: " << timer.time());
#endif
  }

  void collect_vanish_events(const PolyhedronSPtr& polyhedron,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    return collect_vanish_events(polyhedron->edges(), polyhedron, current_time, time_future_bound, queue);
  }

  /**
    * Two vertices crash into each other (vertex / flip vertex / split merge event).
    */
  void collect_generic_vertex_events(const std::list<VertexSPtr>& vertices,
                                     const PolyhedronSPtr& /*polyhedron*/,
                                     const bool use_canonical_event_reps,
                                     const FT& current_time,
                                     const std::optional<FT>& time_future_bound,
                                     PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Generic Vertex Events [" << current_time << "]");

#ifndef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
    CGAL_USE(use_canonical_event_reps);
#endif

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const VertexSPtr& vertex_1 : vertices) {
      CGAL_SS3_DEBUG_SPTR(vertex_1);

      if (Hds_utils::is_wavefront_convex(vertex_1)) {
        continue;
      }

      ID_set<VertexSPtr> vertices_2;
      for (FacetWPtr facet_wptr : vertex_1->facets()) {
        if (FacetSPtr facet = facet_wptr.lock()) {
          vertices_2.insert(facet->vertices().begin(), facet->vertices().end());
        }
      }

      for (const VertexSPtr& vertex_2 : vertices_2) {
        CGAL_SS3_DEBUG_SPTR(vertex_2);
        if (vertex_1 == vertex_2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          CGAL_assertion(vertex_1->id() != -1 && vertex_2->id() != -1);
          if (vertex_1->id() > vertex_2->id()) {
            continue;
          }
        }
#endif
        if (vertex_1->point() == vertex_2->point()) {
          continue;
        }
        if (vertex_1->find_edge(vertex_2)) {
          // edge event
          continue;
        }
        if (Hds_utils::is_wavefront_convex(vertex_2)) {
          continue;
        }

        // Subtlety here: this event is not symmetrical because the two chosen edges
        // incident to vertex_1 and vertex_2 depend on the respective order of the vertices.
        // Afterwards, we will check the validity of a potential intersection point
        // with respect to these edges, but not the other potential pair.
        // However, one pair could be valid while the other one is not.
        // Thus, whether we look at vertex_1-vertex_2 or vertex_2-vertex_1, we could
        // get told that the event exists, or that it does not.
        // But, this is not a real inconsistency: if the event exists for the current order
        // but does not for the other one, it's because there is another event (e.g. a simple
        // edge event) that prevents this event from actually existing.
        // As such, it does not really matter that we do not see that the event does not in fact
        // exist, because even if it gets put in the queue, it will be invalidated
        // by the nearer events.
        //
        // The point of the swap() below is to ensure consistency whether we are filling
        // a global queue or a local queue, because otherwise we can get an error due to the
        // asymmetry: for example, the event does not exist in the local queue (as "vertex_2 &
        // vertex_1"), but exists in the global queue (as "vertex_1 & vertex_2").
        // It is a false positive in the consistency check, but still, might as well ensure
        // consistency.
        VertexSPtr v1 = vertex_1;
        VertexSPtr v2 = vertex_2;
        if (v1->id() > v2->id()) {
          std::swap(v1, v2);
        }

        // The two facets shared by v1 and v2
        FacetSPtr facet_1;
        FacetSPtr facet_2;
        int num_equal_facets = 0;
        for (FacetWPtr facet_1_wptr : v1->facets()) {
          if (FacetSPtr f1 = facet_1_wptr.lock()) {
            for (FacetWPtr facet_2_wptr : v2->facets()) {
              if (FacetSPtr f2 = facet_2_wptr.lock()) {
                if (f1 == f2) {
                  if (num_equal_facets == 0) {
                    facet_1 = f1;
                  } else {
                    facet_2 = f2;
                  }
                  ++num_equal_facets;
                }
              }
            }
          }
        }
        if (num_equal_facets != 2) {
          continue;
        }

        // Canonical representation of the facet pair: since v1 and v2 share exactly two facets,
        // the (unordered) pair is unique, and the rotational order around v1 canonically orders
        // it. Note that all the specialized handlers rely on this normalization.
        if (facet_1->next(v1) != facet_2) {
          std::swap(facet_1, facet_2);
        }
        CGAL_assertion(facet_1->next(v1) == facet_2);

        if (v1->next(facet_1)->next(facet_1) == v2 ||
            v1->next(facet_2)->next(facet_2) == v2 ||
            v1->prev(facet_1)->prev(facet_1) == v2 ||
            v1->prev(facet_2)->prev(facet_2) == v2) {
          // edge merge event
          continue;
        }

        // The two edges whose crash defines the time of the event: the edge at v1 that is on
        // facet_1 (but not on facet_2), and the edge at v2 that is on facet_2 (but not facet_1).
        EdgeSPtr edge_merge_1, edge_11, edge_12;
        EdgeSPtr edge_merge_2, edge_21, edge_22;
        identify_incident_edges(v1, facet_1, facet_2, edge_merge_1, edge_11, edge_12);
        identify_incident_edges(v2, facet_1, facet_2, edge_merge_2, edge_21, edge_22);
        if (!edge_11 || !edge_22) {
          continue;
        }

        // Whether this is a vertex, a flip vertex, or a split merge event is determined
        // at pop time; see is_actual_generic_vertex_event() and handle_generic_vertex_event().

        std::optional<FT> event_time = crash_time(edge_11, edge_22, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

        CGAL_assertion(*event_time > current_time);
        CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

        Generic_vertex_event_sptr event = Generic_vertex_event::create();
        event->set_time(*event_time);
        event->set_vertex_1(v1);
        event->set_vertex_2(v2);
        event->set_facet_1(facet_1);
        event->set_facet_2(facet_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Generic Vertex Events in: " << timer.time());
#endif
  }

  void collect_generic_vertex_events(const PolyhedronSPtr& polyhedron,
                                     const FT& current_time,
                                     const std::optional<FT>& time_future_bound,
                                     PQ& queue)
  {
    return collect_generic_vertex_events(polyhedron->vertices(), polyhedron, true /*use canonical reps*/,
                                         current_time, time_future_bound, queue);
  }

  /**
    * Two vertices crash into each other.
    */
  void collect_vertex_events(const std::list<VertexSPtr>& vertices,
                             const PolyhedronSPtr& /*polyhedron*/,
                             const bool use_canonical_event_reps,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Vertex Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const VertexSPtr& vertex_1 : vertices) {
      CGAL_SS3_DEBUG_SPTR(vertex_1);

      if (Hds_utils::is_wavefront_convex(vertex_1)) {
        continue;
      }

      ID_set<VertexSPtr> vertices_2;
      for (FacetWPtr facet_wptr : vertex_1->facets()) {
        if (FacetSPtr facet = facet_wptr.lock()) {
          vertices_2.insert(facet->vertices().begin(), facet->vertices().end());
        }
      }

      for (const VertexSPtr& vertex_2 : vertices_2) {
        CGAL_SS3_DEBUG_SPTR(vertex_2);
        if (vertex_1 == vertex_2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          CGAL_assertion(vertex_1->id() != -1 && vertex_2->id() != -1);
          if (vertex_1->id() > vertex_2->id()) {
            continue;
          }
        }
#endif
        if (vertex_1->point() == vertex_2->point()) {
          continue;
        }
        if (vertex_1->find_edge(vertex_2)) {
          // edge event
          continue;
        }
        if (Hds_utils::is_wavefront_convex(vertex_2)) {
          continue;
        }

        // Subtlety here: this event is not symmetrical because the two chosen edges
        // incident to vertex_1 and vertex_2 depend on the respective order of the vertices.
        // Afterwards, we will check the validity of a potential intersection point
        // with respect to these edges, but not the other potential pair.
        // However, one pair could be valid while the other one is not.
        // Thus, whether we look at vertex_1-vertex_2 or vertex_2-vertex_1, we could
        // get told that the event exists, or that it does not.
        // But, this is not a real inconsistency: if the event exists for the current order
        // but does not for the other one, it's because there is another event (e.g. a simple
        // edge event) that prevents this event from actually existing.
        // As such, it does not really matter that we do not see that the event does not in fact
        // exist, because even if it gets put in the queue, it will be invalidated
        // by the nearer events.
        //
        // The point of the swap() below is to ensure consistency whether we are filling
        // a global queue or a local queue, because otherwise we can get an error due to the
        // asymmetry: for example, the event does not exist in the local queue (as "vertex_2 &
        // vertex_1"), but exists in the global queue (as "vertex_1 & vertex_2").
        // It is a false positive in the consistency check, but still, might as well ensure
        // consistency.
        VertexSPtr v1 = vertex_1;
        VertexSPtr v2 = vertex_2;
        if (v1->id() > v2->id()) {
          std::swap(v1, v2);
        }

        FacetSPtr facet_1;
        FacetSPtr facet_2;
        int num_equal_facets = 0;
        for (FacetWPtr facet_1_wptr : v1->facets()) {
          if (FacetSPtr f1 = facet_1_wptr.lock()) {
            for (FacetWPtr facet_2_wptr : v2->facets()) {
              if (FacetSPtr f2 = facet_2_wptr.lock()) {
                if (f1 == f2) {
                  if (num_equal_facets == 0) {
                    facet_1 = f1;
                  } else {
                    facet_2 = f2;
                  }
                  ++num_equal_facets;
                }
              }
            }
          }
        }
        if (num_equal_facets != 2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          if (facet_1->id() > facet_2->id()) {
            continue;
          }
        }
#endif
        if (facet_1->next(v1) != facet_2) {
          FacetSPtr facet_tmp = facet_1;
          facet_1 = facet_2;
          facet_2 = facet_tmp;
        }
        if (v1->next(facet_1)->next(facet_1) == v2 ||
            v1->next(facet_2)->next(facet_2) == v2 ||
            v1->prev(facet_1)->prev(facet_1) == v2 ||
            v1->prev(facet_2)->prev(facet_2) == v2) {
          // edge merge event
          continue;
        }

        EdgeSPtr edge_11 = EdgeSPtr();
        EdgeSPtr edge_12 = EdgeSPtr();
        for (EdgeWPtr edge_1_wptr : v1->edges()) {
          if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
            FacetSPtr facet_1l = edge_1->get_facet_L();
            FacetSPtr facet_1r = edge_1->get_facet_R();
            if ((facet_1l == facet_1 && facet_1r != facet_2) ||
                (facet_1r == facet_1 && facet_1l != facet_2)) {
              edge_11 = edge_1;
            } else if ((facet_1l == facet_2 && facet_1r != facet_1) ||
                       (facet_1r == facet_2 && facet_1l != facet_1)) {
              edge_12 = edge_1;
            }
          }
        }
        EdgeSPtr edge_21 = EdgeSPtr();
        EdgeSPtr edge_22 = EdgeSPtr();
        for (EdgeWPtr edge_2_wptr : v2->edges()) {
          if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
            FacetSPtr facet_2l = edge_2->get_facet_L();
            FacetSPtr facet_2r = edge_2->get_facet_R();
            if ((facet_2l == facet_1 && facet_2r != facet_2) ||
                (facet_2r == facet_1 && facet_2l != facet_2)) {
              edge_21 = edge_2;
            } else if ((facet_2l == facet_2 && facet_2r != facet_1) ||
                       (facet_2r == facet_2 && facet_2l != facet_1)) {
              edge_22 = edge_2;
            }
          }
        }
        if (!((edge_11->next(v1) == edge_12 && edge_22->next(v2) == edge_21) ||
              (edge_12->next(v1) == edge_11 && edge_21->next(v2) == edge_22))) {
          // flip vertex event
          continue;
        }

        // convex vertex event checks are performed at pop time - see is_actual_vertex_event()

        std::optional<FT> event_time = crash_time(edge_11, edge_22, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

        CGAL_assertion(*event_time > current_time);
        CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

        Vertex_event_sptr event = Vertex_event::create();
        event->set_time(*event_time);
        event->set_vertex_1(v1);
        event->set_vertex_2(v2);
        event->set_facet_1(facet_1);
        event->set_facet_2(facet_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Vertex Events in: " << timer.time());
#endif
  }

  void collect_vertex_events(const PolyhedronSPtr& polyhedron,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    return collect_vertex_events(polyhedron->vertices(), polyhedron, true /*use canonical reps*/,
                                 current_time, time_future_bound, queue);
  }

  /**
    * Flip vertex event
    */
  void collect_flip_vertex_events(const std::list<VertexSPtr>& vertices,
                                  const PolyhedronSPtr& /*polyhedron*/,
                                  const bool use_canonical_event_reps,
                                  const FT& current_time,
                                  const std::optional<FT>& time_future_bound,
                                  PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Flip Vertex Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const VertexSPtr& vertex_1 : vertices) {
      CGAL_SS3_DEBUG_SPTR(vertex_1);

      if (Hds_utils::is_wavefront_convex(vertex_1)) {
        continue;
      }

      ID_set<VertexSPtr> vertices_2;
      for (FacetWPtr facet_wptr : vertex_1->facets()) {
        if (FacetSPtr facet = facet_wptr.lock()) {
          vertices_2.insert(facet->vertices().begin(), facet->vertices().end());
        }
      }

      for (const VertexSPtr& vertex_2 : vertices_2) {
        CGAL_SS3_DEBUG_SPTR(vertex_2);
        if (vertex_1 == vertex_2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          CGAL_assertion(vertex_1->id() != -1 && vertex_2->id() != -1);
          if (vertex_1->id() > vertex_2->id()) {
            continue;
          }
        }
#endif
        if (vertex_1->point() == vertex_2->point()) {
          continue;
        }
        if (vertex_1->find_edge(vertex_2)) {
          // edge event
          continue;
        }
        if (Hds_utils::is_wavefront_convex(vertex_2)) {
          continue;
        }

        // See comment in the first occurrence of this swap
        VertexSPtr v1 = vertex_1;
        VertexSPtr v2 = vertex_2;
        if (v1->id() > v2->id()) {
          std::swap(v1, v2);
        }

        FacetSPtr facet_1;
        FacetSPtr facet_2;
        int num_equal_facets = 0;
        for (FacetWPtr facet_1_wptr : v1->facets()) {
          if (FacetSPtr f1 = facet_1_wptr.lock()) {
            for (FacetWPtr facet_2_wptr : v2->facets()) {
              if (FacetSPtr f2 = facet_2_wptr.lock()) {
                if (f1 == f2) {
                  if (num_equal_facets == 0) {
                    facet_1 = f1;
                  } else {
                    facet_2 = f2;
                  }
                  ++num_equal_facets;
                }
              }
            }
          }
        }
        if (num_equal_facets != 2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          if (facet_1->id() > facet_2->id()) {
            continue;
          }
        }
#endif
        if (facet_1->next(v1) != facet_2) {
          FacetSPtr facet_tmp = facet_1;
          facet_1 = facet_2;
          facet_2 = facet_tmp;
        }
        if (v1->next(facet_1)->next(facet_1) == v2 ||
            v1->next(facet_2)->next(facet_2) == v2 ||
            v1->prev(facet_1)->prev(facet_1) == v2 ||
            v1->prev(facet_2)->prev(facet_2) == v2) {
          // edge merge event
          continue;
        }

        EdgeSPtr edge_11 = EdgeSPtr();
        EdgeSPtr edge_12 = EdgeSPtr();
        for (EdgeWPtr edge_1_wptr : v1->edges()) {
          if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
            FacetSPtr facet_1l = edge_1->get_facet_L();
            FacetSPtr facet_1r = edge_1->get_facet_R();
            if ((facet_1l == facet_1 && facet_1r != facet_2) ||
                (facet_1r == facet_1 && facet_1l != facet_2)) {
              edge_11 = edge_1;
            } else if ((facet_1l == facet_2 && facet_1r != facet_1) ||
                       (facet_1r == facet_2 && facet_1l != facet_1)) {
              edge_12 = edge_1;
            }
          }
        }
        EdgeSPtr edge_21 = EdgeSPtr();
        EdgeSPtr edge_22 = EdgeSPtr();
        for (EdgeWPtr edge_2_wptr : v2->edges()) {
          if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
            FacetSPtr facet_2l = edge_2->get_facet_L();
            FacetSPtr facet_2r = edge_2->get_facet_R();
            if ((facet_2l == facet_1 && facet_2r != facet_2) ||
                (facet_2r == facet_1 && facet_2l != facet_2)) {
              edge_21 = edge_2;
            } else if ((facet_2l == facet_2 && facet_2r != facet_1) ||
                       (facet_2r == facet_2 && facet_2l != facet_1)) {
              edge_22 = edge_2;
            }
          }
        }
        if (!(edge_12->next(v1) == edge_11 && edge_22->next(v2) == edge_21)) {
          // vertex event
          continue;
        }

        // convex flip vertex event checks are performed at pop time - see is_actual_flip_vertex_event()

        std::optional<FT> event_time = crash_time(edge_11, edge_22, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

        CGAL_assertion(*event_time > current_time);
        CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

        Flip_vertex_event_sptr event = Flip_vertex_event::create();
        event->set_time(*event_time);
        event->set_vertex_1(v1);
        event->set_vertex_2(v2);
        event->set_facet_1(facet_1);
        event->set_facet_2(facet_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Flip Vertex Events in: " << timer.time());
#endif
  }

  void collect_flip_vertex_events(const PolyhedronSPtr& polyhedron,
                                  const FT& current_time,
                                  const std::optional<FT>& time_future_bound,
                                  PQ& queue)
  {
    return collect_flip_vertex_events(polyhedron->vertices(), polyhedron, true /*use canonical reps*/,
                                      current_time, time_future_bound, queue);
  }

  /**
    * Split event on the surface.
    * Edges do not need to be reflex.
    */
  void collect_surface_event(const EdgeSPtr& edge_1,
                             const EdgeSPtr& edge_2,
                             const PolyhedronSPtr& /*polyhedron*/,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(16, ">>> Collect Surface Event [\n  " << edge_1->to_string() << "\n  " << edge_2->to_string() << "]");

    CGAL_SS3_DEBUG_SPTR(edge_1);
    CGAL_SS3_DEBUG_SPTR(edge_2);

    if (edge_1 == edge_2) {
      return;
    }

    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    if (edge_1->get_facet_L() == edge_2->get_facet_L() ||
        edge_1->get_facet_L() == edge_2->get_facet_R() ||
        edge_1->get_facet_R() == edge_2->get_facet_L() ||
        edge_1->get_facet_R() == edge_2->get_facet_R()) {
      // on same facet
      return;
    }

    if (edge_1->source()->point() == edge_2->source()->point() ||
        edge_1->source()->point() == edge_2->target()->point() ||
        edge_1->target()->point() == edge_2->source()->point() ||
        edge_1->target()->point() == edge_2->target()->point()) {
      // share a vertex
      return;
    }

    // vertex of edge_1 splits edge_2
    if (!((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() != facet_1_tgt) ||
          (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() != facet_1_src) ||
          (edge_2->get_facet_R() == facet_1_src && edge_2->get_facet_L() != facet_1_tgt) ||
          (edge_2->get_facet_R() == facet_1_tgt && edge_2->get_facet_L() != facet_1_src))) {
      // no surface event
      return;
    }

    FacetSPtr facet_2_src = edge_2->get_facet_src();
    FacetSPtr facet_2_tgt = edge_2->get_facet_tgt();
    if ((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() != facet_2_tgt) ||
        (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() != facet_2_src) ||
        (edge_1->get_facet_R() == facet_2_src && edge_1->get_facet_L() != facet_2_tgt) ||
        (edge_1->get_facet_R() == facet_2_tgt && edge_1->get_facet_L() != facet_2_src)) {
      // flip vertex event
      return;
    }

    if ((edge_1->get_facet_L() == facet_2_src && facet_1_src == edge_2->get_facet_L()) ||
        (edge_1->get_facet_L() == facet_2_tgt && facet_1_src == edge_2->get_facet_R()) ||
        (edge_1->get_facet_R() == facet_2_src && facet_1_tgt == edge_2->get_facet_L()) ||
        (edge_1->get_facet_R() == facet_2_tgt && facet_1_tgt == edge_2->get_facet_R()) ||
        (edge_1->get_facet_R() == facet_2_src && facet_1_src == edge_2->get_facet_R()) ||
        (edge_1->get_facet_R() == facet_2_tgt && facet_1_src == edge_2->get_facet_L()) ||
        (edge_1->get_facet_L() == facet_2_src && facet_1_tgt == edge_2->get_facet_R()) ||
        (edge_1->get_facet_L() == facet_2_tgt && facet_1_tgt == edge_2->get_facet_L())) {
      // vertex event
      return;
    }

    if (edge_1->source()->find_edge(edge_2->source()) ||
        edge_1->source()->find_edge(edge_2->target()) ||
        edge_1->target()->find_edge(edge_2->source()) ||
        edge_1->target()->find_edge(edge_2->target()) ) {
      // edge event (when a pyramid grows outwards)
      // a surface split is not possible with only one edge in between
      return;
    }

    // convex split event are performed at pop time - see is_actual_surface_event()

    // let's just check if bboxes overlap first
    if (time_future_bound.has_value()) {
      CGAL::Bbox_3 b1;
      b1 += edge_1->source()->point().bbox();
      b1 += edge_1->target()->point().bbox();
      b1 += Hds_utils::get_final_point(edge_1->source(), *time_future_bound).bbox();
      b1 += Hds_utils::get_final_point(edge_1->target(), *time_future_bound).bbox();

      CGAL::Bbox_3 b2;
      b2 += edge_2->source()->point().bbox();
      b2 += edge_2->target()->point().bbox();
      b2 += Hds_utils::get_final_point(edge_2->source(), *time_future_bound).bbox();
      b2 += Hds_utils::get_final_point(edge_2->target(), *time_future_bound).bbox();

      if (!CGAL::do_overlap(b1, b2)) {
        CGAL_SS3_CORE_TRACE_V(32, "Filtered possible surface event candidates\n\t" << edge_1->to_string() << "\n\t"
                                                                                   << edge_2->to_string());
        return;
      } else {
        CGAL_SS3_CORE_TRACE_V(32, "Checking possible surface event event\n\t" << edge_1->to_string() << "\n\t"
                                                                              << edge_2->to_string());
      }
    }

    std::optional<FT> event_time = crash_time(edge_1, edge_2, current_time, time_future_bound);
    if (!event_time) {
      return;
    }

    CGAL_assertion(*event_time > current_time);
    CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

    Surface_event_sptr event = Surface_event::create();
    event->set_time(*event_time);
    event->set_edge_1(edge_1);
    event->set_edge_2(edge_2);
    push_event(event, queue);
  }

  void collect_surface_events(const std::list<EdgeSPtr>& edges,
                              const PolyhedronSPtr& /*polyhedron*/,
                              const FT& current_time,
                              const std::optional<FT>& time_future_bound,
                              PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Surface Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    unsigned int tested_candidates = 0;
    unsigned int total_candidates = 0;
#endif

    for (const EdgeSPtr& edge_1 : edges) {
      CGAL_SS3_DEBUG_SPTR(edge_1);

      FacetSPtr facet_1_src = edge_1->get_facet_src();
      FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();
      std::list<EdgeSPtr> edges_2;
      edges_2.insert(edges_2.end(), facet_1_src->edges().begin(), facet_1_src->edges().end());
      edges_2.insert(edges_2.end(), facet_1_tgt->edges().begin(), facet_1_tgt->edges().end());

      // not outside of the loop just because maybe one day this will be called
      // as the first collect function with an initial bound that gets updated...
      CGAL::Bbox_3 b1;
      if (time_future_bound.has_value()) {
        b1 += edge_1->source()->point().bbox();
        b1 += edge_1->target()->point().bbox();
        b1 += Hds_utils::get_final_point(edge_1->source(), *time_future_bound).bbox();
        b1 += Hds_utils::get_final_point(edge_1->target(), *time_future_bound).bbox();
      }

      for (const EdgeSPtr& edge_2 : edges_2) {
        CGAL_SS3_DEBUG_SPTR(edge_2);

        if (edge_1 == edge_2) {
          continue;
        }

        CGAL_SS3_CORE_TRACE_V(64, "Possible surface event:\n\t" << edge_1->to_string() << "\n\t"
                                                                << edge_2->to_string());

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
        ++total_candidates;
#endif

        if (edge_1->get_facet_L() == edge_2->get_facet_L() ||
            edge_1->get_facet_L() == edge_2->get_facet_R() ||
            edge_1->get_facet_R() == edge_2->get_facet_L() ||
            edge_1->get_facet_R() == edge_2->get_facet_R()) {
          // on same facet
          continue;
        }

        if (edge_1->source()->point() == edge_2->source()->point() ||
            edge_1->source()->point() == edge_2->target()->point() ||
            edge_1->target()->point() == edge_2->source()->point() ||
            edge_1->target()->point() == edge_2->target()->point()) {
          // share a vertex
          continue;
        }

        // vertex of edge_1 splits edge_2
        if (!((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() != facet_1_tgt) ||
              (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() != facet_1_src) ||
              (edge_2->get_facet_R() == facet_1_src && edge_2->get_facet_L() != facet_1_tgt) ||
              (edge_2->get_facet_R() == facet_1_tgt && edge_2->get_facet_L() != facet_1_src))) {
          // no surface event
          continue;
        }

        FacetSPtr facet_2_src = edge_2->get_facet_src();
        FacetSPtr facet_2_tgt = edge_2->get_facet_tgt();
        if ((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() != facet_2_tgt) ||
            (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() != facet_2_src) ||
            (edge_1->get_facet_R() == facet_2_src && edge_1->get_facet_L() != facet_2_tgt) ||
            (edge_1->get_facet_R() == facet_2_tgt && edge_1->get_facet_L() != facet_2_src)) {
          // flip vertex event
          continue;
        }

        if ((edge_1->get_facet_L() == facet_2_src && facet_1_src == edge_2->get_facet_L()) ||
            (edge_1->get_facet_L() == facet_2_tgt && facet_1_src == edge_2->get_facet_R()) ||
            (edge_1->get_facet_R() == facet_2_src && facet_1_tgt == edge_2->get_facet_L()) ||
            (edge_1->get_facet_R() == facet_2_tgt && facet_1_tgt == edge_2->get_facet_R()) ||
            (edge_1->get_facet_R() == facet_2_src && facet_1_src == edge_2->get_facet_R()) ||
            (edge_1->get_facet_R() == facet_2_tgt && facet_1_src == edge_2->get_facet_L()) ||
            (edge_1->get_facet_L() == facet_2_src && facet_1_tgt == edge_2->get_facet_R()) ||
            (edge_1->get_facet_L() == facet_2_tgt && facet_1_tgt == edge_2->get_facet_L())) {
          // vertex event
          continue;
        }

        if (edge_1->source()->find_edge(edge_2->source()) ||
            edge_1->source()->find_edge(edge_2->target()) ||
            edge_1->target()->find_edge(edge_2->source()) ||
            edge_1->target()->find_edge(edge_2->target()) ) {
          // edge event (when a pyramid grows outwards)
          // a surface split is not possible with only one edge in between
          continue;
        }

        // convex split event checks are performed at pop time - see is_actual_surface_event()

        // let's just check if bboxes overlap first
        if (time_future_bound.has_value()) {
          CGAL::Bbox_3 b2;
          b2 += edge_2->source()->point().bbox();
          b2 += edge_2->target()->point().bbox();
          b2 += Hds_utils::get_final_point(edge_2->source(), *time_future_bound).bbox();
          b2 += Hds_utils::get_final_point(edge_2->target(), *time_future_bound).bbox();

          if (!CGAL::do_overlap(b1, b2)) {
            CGAL_SS3_CORE_TRACE_V(64, "Filtered possible surface event candidates\n\t" << edge_1->to_string() << "\n\t"
                                                                                        << edge_2->to_string());
            continue;
          }
        }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
        ++tested_candidates;
#endif

        std::optional<FT> event_time = crash_time(edge_1, edge_2, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

        CGAL_assertion(*event_time > current_time);
        CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

        Surface_event_sptr event = Surface_event::create();
        event->set_time(*event_time);
        event->set_edge_1(edge_1);
        event->set_edge_2(edge_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    CGAL_SS3_CORE_TRACE_V(16, "  Tested: " << tested_candidates << " / " << total_candidates << " candidates");
#endif

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Surface Events in: " << timer.time());
#endif
  }

  void collect_surface_events(const PolyhedronSPtr& polyhedron,
                              const FT& current_time,
                              const std::optional<FT>& time_future_bound,
                              PQ& queue)
  {
    return collect_surface_events(polyhedron->edges(), polyhedron,
                                  current_time, time_future_bound, queue);
  }

  /**
    * This event occurs when 'edge_1' vanishes onto 'edge_2', which lies between the source and target
    * facets of 'edge_1'.
    *
    * Without weights, 'edge_1' is always wavefront-reflex, but with weights, it can be wavefront-convex:
    * when the target facet (say) moves fast enough, the tetrahedron formed by the four planes is ahead
    * of the target facet only, and the event splits the source facet while merging the two pieces
    * of the target facet. Thus, there is no convexity requirement: the event is real if and only if
    * the four planes meet in the future, at a point of 'edge_2' (checked at pop time).
    */
  void collect_polyhedron_split_event(const EdgeSPtr& edge_1,
                                      const EdgeSPtr& edge_2,
                                      const PolyhedronSPtr& /*polyhedron*/,
                                      const FT& current_time,
                                      const std::optional<FT>& time_future_bound,
                                      PQ& queue)
  {
    CGAL_SS3_DEBUG_SPTR(edge_1);
    CGAL_SS3_DEBUG_SPTR(edge_2);

    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    if (edge_1->source()->point() == edge_2->source()->point() ||
        edge_1->source()->point() == edge_2->target()->point() ||
        edge_1->target()->point() == edge_2->source()->point() ||
        edge_1->target()->point() == edge_2->target()->point()) {
      // share a vertex
      return;
    }
    if (!((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() == facet_1_tgt) ||
          (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() == facet_1_src))) {
      // no polyhedron split event
      return;
    }
    if (edge_1->source()->find_edge(edge_2->source()) ||
        edge_1->source()->find_edge(edge_2->target()) ||
        edge_1->target()->find_edge(edge_2->source()) ||
        edge_1->target()->find_edge(edge_2->target())) {
      // does not work when there is only one edge in between
      return;
    }

    std::optional<FT> event_time = crash_time(edge_1, edge_2, current_time, time_future_bound);
    if (!event_time) {
      return;
    }

    CGAL_assertion(*event_time > current_time);
    CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

    // degeneracy check is performed at pop time - see is_actual_polyhedron_split_event()

    Polyhedron_split_event_sptr event = Polyhedron_split_event::create();
    event->set_time(*event_time);
    event->set_edge_1(edge_1);
    event->set_edge_2(edge_2);
    push_event(event, queue);
  }

  void collect_polyhedron_split_events(const std::list<EdgeSPtr>& edges,
                                       const PolyhedronSPtr& polyhedron,
                                       const FT& current_time,
                                       const std::optional<FT>& time_future_bound,
                                       PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Polyhedron Split Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const EdgeSPtr& edge_1 : edges) {
      CGAL_SS3_DEBUG_SPTR(edge_1);

      // 'edge_1' is not necessarily wavefront-reflex: with weights, a wavefront-convex edge can also
      // vanish onto an edge between its source and target facets (see collect_polyhedron_split_event()).
      FacetSPtr facet_1_src = edge_1->get_facet_src();
      CGAL_SS3_DEBUG_SPTR(facet_1_src);
      for (const EdgeSPtr& edge_2 : facet_1_src->edges()) {
        collect_polyhedron_split_event(edge_1, edge_2, polyhedron,
                                       current_time, time_future_bound,
                                       queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Polyhedron Split Events in: " << timer.time());
#endif
  }

  void collect_polyhedron_split_events(const PolyhedronSPtr& polyhedron,
                                       const FT& current_time,
                                       const std::optional<FT>& time_future_bound,
                                       PQ& queue)
  {
    return collect_polyhedron_split_events(polyhedron->edges(), polyhedron,
                                           current_time, time_future_bound, queue);
  }

  /**
    * Split Merge event
    */
  void collect_split_merge_events(const std::list<VertexSPtr>& vertices,
                                  const PolyhedronSPtr& /*polyhedron*/,
                                  const bool use_canonical_event_reps,
                                  const FT& current_time,
                                  const std::optional<FT>& time_future_bound,
                                  PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Split Merge Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    for (const VertexSPtr& vertex_1 : vertices) {
      CGAL_SS3_DEBUG_SPTR(vertex_1);

      if (Hds_utils::is_wavefront_convex(vertex_1)) {
        continue;
      }

      ID_set<VertexSPtr> vertices_2;
      for (FacetWPtr facet_wptr : vertex_1->facets()) {
        if (FacetSPtr facet = facet_wptr.lock()) {
          vertices_2.insert(facet->vertices().begin(), facet->vertices().end());
        }
      }

      for (const VertexSPtr& vertex_2 : vertices_2) {
        CGAL_SS3_DEBUG_SPTR(vertex_2);
        if (vertex_1 == vertex_2) {
          continue;
        }
#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          CGAL_assertion(vertex_1->id() != -1 && vertex_2->id() != -1);
          if (vertex_1->id() > vertex_2->id()) {
            continue;
          }
        }
#endif
        if (vertex_1->point() == vertex_2->point()) {
          continue;
        }
        if (vertex_1->find_edge(vertex_2)) {
          // edge event
          continue;
        }
        if (Hds_utils::is_wavefront_convex(vertex_2)) {
          continue;
        }

        // See comment in the first occurrence of this swap
        VertexSPtr v1 = vertex_1;
        VertexSPtr v2 = vertex_2;
        if (v1->id() > v2->id()) {
          std::swap(v1, v2);
        }

        FacetSPtr facet_1;
        FacetSPtr facet_2;
        int num_equal_facets = 0;
        for (FacetWPtr facet_1_wptr : v1->facets()) {
          if (FacetSPtr f1 = facet_1_wptr.lock()) {
            for (FacetWPtr facet_2_wptr : v2->facets()) {
              if (FacetSPtr f2 = facet_2_wptr.lock()) {
                if (f1 == f2) {
                  if (num_equal_facets == 0) {
                    facet_1 = f1;
                  } else {
                    facet_2 = f2;
                  }
                  ++num_equal_facets;
                }
              }
            }
          }
        }
        if (num_equal_facets != 2) {
          continue;
        }
        if (facet_1->next(v1) != facet_2) {
          FacetSPtr facet_tmp = facet_1;
          facet_1 = facet_2;
          facet_2 = facet_tmp;
        }
        CGAL_assertion(facet_1->next(v1) == facet_2);
        if (v1->next(facet_1)->next(facet_1) == v2 ||
            v1->next(facet_2)->next(facet_2) == v2 ||
            v1->prev(facet_1)->prev(facet_1) == v2 ||
            v1->prev(facet_2)->prev(facet_2) == v2) {
          // edge merge event
          continue;
        }

        EdgeSPtr edge_11 = EdgeSPtr();
        EdgeSPtr edge_12 = EdgeSPtr();
        for (EdgeWPtr edge_1_wptr : v1->edges()) {
          if (EdgeSPtr edge_1 = edge_1_wptr.lock()) {
            FacetSPtr facet_1l = edge_1->get_facet_L();
            FacetSPtr facet_1r = edge_1->get_facet_R();
            if ((facet_1l == facet_1 && facet_1r != facet_2) ||
                (facet_1r == facet_1 && facet_1l != facet_2)) {
              edge_11 = edge_1;
            } else if ((facet_1l == facet_2 && facet_1r != facet_1) ||
                       (facet_1r == facet_2 && facet_1l != facet_1)) {
              edge_12 = edge_1;
            }
          }
        }
        EdgeSPtr edge_21 = EdgeSPtr();
        EdgeSPtr edge_22 = EdgeSPtr();
        for (EdgeWPtr edge_2_wptr : v2->edges()) {
          if (EdgeSPtr edge_2 = edge_2_wptr.lock()) {
            FacetSPtr facet_2l = edge_2->get_facet_L();
            FacetSPtr facet_2r = edge_2->get_facet_R();
            if ((facet_2l == facet_1 && facet_2r != facet_2) ||
                (facet_2r == facet_1 && facet_2l != facet_2)) {
              edge_21 = edge_2;
            } else if ((facet_2l == facet_2 && facet_2r != facet_1) ||
                       (facet_2r == facet_2 && facet_2l != facet_1)) {
              edge_22 = edge_2;
            }
          }
        }

        // convex split event checks are performed at pop time - see is_actual_split_merge_event()

        std::optional<FT> event_time = crash_time(edge_11, edge_22, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

        CGAL_assertion(*event_time > current_time);
        CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

        Split_merge_event_sptr event = Split_merge_event::create();
        event->set_time(*event_time);
        event->set_vertex_1(v1);
        event->set_vertex_2(v2);
        event->set_facet_1(facet_1);
        event->set_facet_2(facet_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Split Merge Events in: " << timer.time());
#endif
  }

  void collect_split_merge_events(const PolyhedronSPtr& polyhedron,
                                  const FT& current_time,
                                  const std::optional<FT>& time_future_bound,
                                  PQ& queue)
  {
    return collect_split_merge_events(polyhedron->vertices(), polyhedron, true /*use canonical reps*/,
                                      current_time, time_future_bound, queue);
  }

  /**
    * This event occurs when two edges collide.
    * The first edge is always reflex.
    */
  void collect_edge_split_events(const std::list<EdgeSPtr>& edges_1,
                                 const std::list<EdgeSPtr>& edges_2,
                                 const PolyhedronSPtr& /*polyhedron*/,
                                 const bool use_canonical_event_reps,
                                 const FT& current_time,
                                 const std::optional<FT>& time_future_bound,
                                 PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Edge Split Events [" << current_time << "]");

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    unsigned int tested_candidates = 0;
    unsigned int total_candidates = 0;
#endif

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    std::list<EdgeSPtr> edges_reflex_1, edges_reflex_2;
    auto fill_reflex_edges = [&](const std::list<EdgeSPtr>& edges,
                                 std::list<EdgeSPtr>& edges_reflex) {
      for (const EdgeSPtr& edge : edges) {
        if (Hds_utils::is_wavefront_reflex(edge)) {
          edges_reflex.push_back(edge);
        }
      }
    };

    fill_reflex_edges(edges_1, edges_reflex_1);

    if (edges_reflex_1.empty()) {
#ifdef CGAL_SS3_RUN_TIMERS
      timer.stop();
      CGAL_SS3_CORE_TRACE_V(4, "  Sought Edge Split Events in: " << timer.time());
#endif
      return;
    }

    fill_reflex_edges(edges_2, edges_reflex_2);

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL_SS3_CORE_TRACE_V(16, "  Collect reflex edges: " << timer.time());
#endif

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    CGAL_SS3_CORE_TRACE_V(16, "  " << edges_reflex_1.size() << " reflex edges [1]");
    CGAL_SS3_CORE_TRACE_V(16, "  " << edges_reflex_2.size() << " reflex edges [2]");
#endif

    // maybe we will use canonical reps with non symmetrical ranges one day, but not for now
    CGAL_warning(!use_canonical_event_reps || edges_reflex_1 == edges_reflex_2);

    for (const EdgeSPtr& edge_1 : edges_reflex_1) {
      CGAL_SS3_DEBUG_SPTR(edge_1);

      CGAL::Bbox_3 b1;
      if (time_future_bound.has_value()) {
        b1 += edge_1->source()->point().bbox();
        b1 += edge_1->target()->point().bbox();
        b1 += Hds_utils::get_final_point(edge_1->source(), *time_future_bound).bbox();
        b1 += Hds_utils::get_final_point(edge_1->target(), *time_future_bound).bbox();
      }

      for (const EdgeSPtr& edge_2 : edges_reflex_2) {
        CGAL_SS3_DEBUG_SPTR(edge_2);

        CGAL_SS3_CORE_TRACE_V(64, "Possible edge split event\n\t" << edge_1->to_string() << "\n\t"
                                                                  << edge_2->to_string());

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
        ++total_candidates;
#endif

#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        if (use_canonical_event_reps) {
          if (edge_1->id() > edge_2->id()) {
            continue;
          }
        }
#else
        if (edge_1 == edge_2) {
          continue;
        }
#endif

        if (edge_1->get_facet_L() == edge_2->get_facet_L() ||
            edge_1->get_facet_L() == edge_2->get_facet_R() ||
            edge_1->get_facet_R() == edge_2->get_facet_L() ||
            edge_1->get_facet_R() == edge_2->get_facet_R()) {
          // on same facet
          continue;
        }
        if (edge_1->source()->point() == edge_2->source()->point() ||
            edge_1->source()->point() == edge_2->target()->point() ||
            edge_1->target()->point() == edge_2->source()->point() ||
            edge_1->target()->point() == edge_2->target()->point()) {
          // share a vertex
          continue;
        }

      FacetSPtr facet_1_src = edge_1->get_facet_src();
      FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();
        if (((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() == facet_1_tgt) ||
             (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() == facet_1_src))) {
          // polyhedron split event (with 'edge_1' vanishing)
          continue;
        }
        FacetSPtr facet_2_src = edge_2->get_facet_src();
        FacetSPtr facet_2_tgt = edge_2->get_facet_tgt();
        if (((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() == facet_2_tgt) ||
             (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() == facet_2_src))) {
          // polyhedron split event (with 'edge_2' vanishing)
          continue;
        }
        if ((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() != facet_1_tgt) ||
            (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() != facet_1_src) ||
            (edge_2->get_facet_R() == facet_1_src && edge_2->get_facet_L() != facet_1_tgt) ||
            (edge_2->get_facet_R() == facet_1_tgt && edge_2->get_facet_L() != facet_1_src)) {
          // surface event
          continue;
        }
        if ((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() != facet_2_tgt) ||
            (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() != facet_2_src) ||
            (edge_1->get_facet_R() == facet_2_src && edge_1->get_facet_L() != facet_2_tgt) ||
            (edge_1->get_facet_R() == facet_2_tgt && edge_1->get_facet_L() != facet_2_src)) {
          // surface event
          continue;
        }

        // Build 2 pairs of quads from each edge + shifted edge and check intersections.
        // - The quad is planar because a shifting edge moves on a plane
        // - The shifted edge could be different due to other events... but then this other event
        //   will be treated first and the event will be invalid

        // let's just check if bboxes overlap first
        if (time_future_bound.has_value()) {
          CGAL::Bbox_3 b2;
          b2 += edge_2->source()->point().bbox();
          b2 += edge_2->target()->point().bbox();
          b2 += Hds_utils::get_final_point(edge_2->source(), *time_future_bound).bbox();
          b2 += Hds_utils::get_final_point(edge_2->target(), *time_future_bound).bbox();

          if (!CGAL::do_overlap(b1, b2)) {
            CGAL_SS3_CORE_TRACE_V(64, "Filtered edge split candidates\n\t" << edge_1->to_string() << "\n\t"
                                                                           << edge_2->to_string() << "\n\t"
                                                                           << b1 << "\n\t" << b2);
            continue;
          }
        }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
        ++tested_candidates;
#endif

        std::optional<FT> event_time = crash_time(edge_1, edge_2, current_time, time_future_bound);
        if (!event_time) {
          continue;
        }

#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
        // @fixme below needs to be double checked
        if (use_canonical_event_reps) {
          const FT shift = *event_time - current_time;
          const Segment_3 e1o = Transformation::shift_edge(edge_1, shift);
          if (e1o.is_degenerate()) {
            // polyhedron split
            continue;
          }
          const Segment_3 e2o = Transformation::shift_edge(edge_2, shift);
          if (e2o.is_degenerate()) {
            // polyhedron split
            continue;
          }
        }
#endif

        Edge_split_event_sptr event = Edge_split_event::create();
        event->set_time(*event_time);
        event->set_edge_1(edge_1);
        event->set_edge_2(edge_2);
        push_event(event, queue);
      }
    }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    CGAL_SS3_CORE_TRACE_V(16, "  Tested: " << tested_candidates << " / " << total_candidates << " candidates");
#endif

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Edge Split Events in: " << timer.time());
#endif
  }

  void collect_edge_split_events(const PolyhedronSPtr& polyhedron,
                                 const FT& current_time,
                                 const std::optional<FT>& time_future_bound,
                                 PQ& queue)
  {
    return collect_edge_split_events(polyhedron->edges(), polyhedron->edges(), polyhedron, true /*use canonical reps*/,
                                     current_time, time_future_bound, queue);
  }

  // The function below is meant to be used as the callback of the box_d spatial searching:
  // it does not perform any box-box filtering
  void collect_edge_split_event(const EdgeSPtr& edge_1,
                                const EdgeSPtr& edge_2,
                                const PolyhedronSPtr& /*polyhedron*/,
                                const bool use_canonical_event_reps,
                                const FT& current_time,
                                const std::optional<FT>& time_future_bound,
                                PQ& queue)
  {
    CGAL::Real_timer timer;
    timer.start();

    CGAL_SS3_DEBUG_SPTR(edge_1);
    CGAL_SS3_DEBUG_SPTR(edge_2);

#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
    if (use_canonical_event_reps) {
      if (edge_1->id() > edge_2->id()) {
        return;
      }
    }
#else
    if (edge_1 == edge_2) {
      return;
    }
#endif

    if (edge_1->get_facet_L() == edge_2->get_facet_L() ||
        edge_1->get_facet_L() == edge_2->get_facet_R() ||
        edge_1->get_facet_R() == edge_2->get_facet_L() ||
        edge_1->get_facet_R() == edge_2->get_facet_R()) {
      // on same facet
      return;
    }
    if (edge_1->source()->point() == edge_2->source()->point() ||
        edge_1->source()->point() == edge_2->target()->point() ||
        edge_1->target()->point() == edge_2->source()->point() ||
        edge_1->target()->point() == edge_2->target()->point()) {
      // share a vertex
      return;
    }

    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();
    if (((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() == facet_1_tgt) ||
         (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() == facet_1_src))) {
        // polyhedron split event (with 'edge_1' vanishing)
        return;
    }
    FacetSPtr facet_2_src = edge_2->get_facet_src();
    FacetSPtr facet_2_tgt = edge_2->get_facet_tgt();
    if (((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() == facet_2_tgt) ||
         (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() == facet_2_src))) {
      // polyhedron split event (with 'edge_2' vanishing)
      return;
    }
    if ((edge_2->get_facet_L() == facet_1_src && edge_2->get_facet_R() != facet_1_tgt) ||
        (edge_2->get_facet_L() == facet_1_tgt && edge_2->get_facet_R() != facet_1_src) ||
        (edge_2->get_facet_R() == facet_1_src && edge_2->get_facet_L() != facet_1_tgt) ||
        (edge_2->get_facet_R() == facet_1_tgt && edge_2->get_facet_L() != facet_1_src)) {
      // surface event
      return;
    }
    if ((edge_1->get_facet_L() == facet_2_src && edge_1->get_facet_R() != facet_2_tgt) ||
        (edge_1->get_facet_L() == facet_2_tgt && edge_1->get_facet_R() != facet_2_src) ||
        (edge_1->get_facet_R() == facet_2_src && edge_1->get_facet_L() != facet_2_tgt) ||
        (edge_1->get_facet_R() == facet_2_tgt && edge_1->get_facet_L() != facet_2_src)) {
      // surface event
        return;
    }

    std::optional<FT> event_time = crash_time(edge_1, edge_2, current_time, time_future_bound);
    if (!event_time) {
      return;
    }

#ifdef CGAL_SS3_ENFORCE_UNIQUE_EVENT_REPRESENTATIONS
    // @fixme below needs to be double checked
    if (use_canonical_event_reps) {
      FT shift = *event_time - current_time;
      const Segment_3 e1o = Transformation::shift_edge(edge_1, shift);
      if (e1o.is_degenerate()) {
        // polyhedron split
        return;
      }
      const Segment_3 e2o = Transformation::shift_edge(edge_2, shift);
      if (e2o.is_degenerate()) {
        // polyhedron split
        return;
      }
    }
#endif

    Edge_split_event_sptr event = Edge_split_event::create();
    event->set_time(*event_time);
    event->set_edge_1(edge_1);
    event->set_edge_2(edge_2);
    push_event(event, queue);
  }

  void collect_edge_split_events_with_boxd(const std::list<EdgeSPtr>& edges_1,
                                           const std::list<EdgeSPtr>& edges_2,
                                           const PolyhedronSPtr& polyhedron,
                                           const bool use_canonical_event_reps,
                                           const FT& current_time,
                                           const std::optional<FT>& time_future_bound,
                                           PQ& queue)
  {
    CGAL_precondition(time_future_bound.has_value());

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    using Box = CGAL::Box_intersection_d::Box_with_handle_d<double, 3, EdgeSPtr>;

    auto fill_boxes = [&](const std::list<EdgeSPtr>& edges, std::vector<Box>& boxes)
    {
      for (const EdgeSPtr& edge : edges) {
        if (!Hds_utils::is_wavefront_reflex(edge)) {
          continue;
        }

        CGAL::Bbox_3 b = edge->source()->point().bbox();
        b += edge->target()->point().bbox();
        b += Hds_utils::get_final_point(edge->source(), *time_future_bound).bbox();
        b += Hds_utils::get_final_point(edge->target(), *time_future_bound).bbox();

        boxes.emplace_back(b, edge);
      }
    };

    std::vector<Box> boxes_1, boxes_2;
    fill_boxes(edges_1, boxes_1);
    fill_boxes(edges_2, boxes_2);

    // std::cout << boxes_1.size() << " boxes (1)" << std::endl;
    // std::cout << boxes_2.size() << " boxes (2)" << std::endl;

    // int callback_count = 0;

    auto callback = [&](const Box& box_a, const Box& box_b)
    {
      // ++callback_count;
      EdgeSPtr edge_1 = box_a.handle();
      EdgeSPtr edge_2 = box_b.handle();
      return collect_edge_split_event(edge_1, edge_2, polyhedron, use_canonical_event_reps,
                                      current_time, time_future_bound, queue);
    };

    // std::cout << "Queue before: " << queue.size() << std::endl;
    CGAL::box_intersection_d(boxes_1.begin(), boxes_1.end(), boxes_2.begin(), boxes_2.end(), callback);
    // std::cout << "Callbacks: " << callback_count << std::endl;
    // std::cout << "Queue after: " << queue.size() << std::endl;

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Edge Split Events (BoxD) in: " << timer.time());
#endif
  }

  void collect_edge_split_events_with_boxd(const PolyhedronSPtr& polyhedron,
                                           const FT& current_time,
                                           const std::optional<FT>& time_future_bound,
                                           PQ& queue)
  {
    CGAL_precondition(time_future_bound.has_value());

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    using Box = CGAL::Box_intersection_d::Box_with_handle_d<double, 3, EdgeSPtr>;

    std::vector<Box> boxes;

    for (const EdgeSPtr& edge : polyhedron->edges()) {
      if (!Hds_utils::is_wavefront_reflex(edge)) {
        continue;
      }

      CGAL::Bbox_3 b = edge->source()->point().bbox();
      b += edge->target()->point().bbox();
      b += Hds_utils::get_final_point(edge->source(), *time_future_bound).bbox();
      b += Hds_utils::get_final_point(edge->target(), *time_future_bound).bbox();

      boxes.emplace_back(b, edge);
    }

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL_SS3_CORE_TRACE_V(16, "  Built boxes: " << timer.time());
#endif

    auto callback = [&](const Box& box_a, const Box& box_b)
    {
      EdgeSPtr edge_1 = box_a.handle();
      EdgeSPtr edge_2 = box_b.handle();

      // no canonical reps because box_d already returns a single instance for each pair
      return collect_edge_split_event(edge_1, edge_2, polyhedron, false /*use_canonical_event_reps*/,
                                      current_time, time_future_bound, queue);
    };

    CGAL::box_self_intersection_d(boxes.begin(), boxes.end(), callback);

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Edge Split Events in: " << timer.time());
#endif
  }

  /**
    * A reflex vertex reaches a facet.
    */
  // @speed should keep a (sorted) list of vertex ---> facet of known contact events
  // to filter how far we need to look and also avoid checking again multiple times
  // something like SLS2
  void collect_pierce_events(const std::list<VertexSPtr>& vertices,
                             const std::list<FacetSPtr>& facets,
                             const PolyhedronSPtr& /*polyhedron*/,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(4, ">>> Collect Pierce Events [" << current_time << "]");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    unsigned int pierce_vertex_counter = 0;
    unsigned int total_candidates = 0;
    unsigned int tested_candidates = 0;
#endif

    for (const VertexSPtr& vertex : vertices) {
      CGAL_assertion(vertex->id() != -1);

      if (Hds_utils::is_wavefront_reflex(vertex)) {
#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
        ++pierce_vertex_counter;
#endif

        for (const FacetSPtr& facet : facets) {
          // @todo contains_vertex is redundant with has_edge_to_facet?
          bool contains_vertex = false;
          for (const VertexSPtr& vertex_2 : facet->vertices()) {
            if (vertex_2->point() == vertex->point()) {
              contains_vertex = true;
              break;
            }
          }
          if (contains_vertex) {
            continue;
          }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
          ++total_candidates;
#endif
          // # `has_edge_to_facet` check is done at pop time - see is_actual_pierce_event()

          // # The vertex must be in front of the facet, i.e., on the side that the facet moves into
          const int propagation_side = Hds_utils::moves_outward(facet) ? 1 : -1;
          if (Kernel_wrapper::side(facet->supporting_plane(), vertex->point()) == - propagation_side) {
            continue; // behind the facet
          }

          // # If the facet is so far that even when shifting point and plane by the maximal
          // time, the vertex would not cross it, then we are done
          if (time_future_bound.has_value()) {
            Point_3 shifted_pt = Hds_utils::get_final_point(vertex, *time_future_bound);
            Plane_3 shifted_plane = Hds_utils::get_final_plane(facet, *time_future_bound);

            if (Kernel_wrapper::side(shifted_plane, shifted_pt) == propagation_side) {
              continue; // still in front of the facet at the time bound
            }

            // # It would be tempting here to use a bbox around the vertex and facet's trajectories,
            // but if we did, then we would have to detect potential piercing events involving
            // a facet after each modification of the facet, and that seems costly
            // (even if potential piercing vertices were cached...)

            // # If both move in the same direction, we cannot pierce
            const Vector_3 d (vertex->point(), shifted_pt);
            const Vector_3 n = facet->supporting_plane().orthogonal_vector();
            if (CGAL::sign(n * d) == propagation_side) {
              continue; // the vertex moves in the same direction as the facet
            }
          }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
          ++tested_candidates;
#endif

          std::optional<FT> event_time = crash_time(vertex, facet, current_time, time_future_bound);
          if (!event_time) {
            continue;
          }

          CGAL_assertion(*event_time > current_time);
          CGAL_assertion(!time_future_bound.has_value() || *event_time <= *time_future_bound);

          // actual intersection checks are performed at pop time - see is_actual_pierce_event()

          Pierce_event_sptr event = Pierce_event::create();
          event->set_time(*event_time);
          event->set_facet(facet);
          event->set_vertex(vertex);
          push_event(event, queue);
        }
      }
    }

#ifdef CGAL_SS3_PROFILE_FILTERING_MECHANISMS
    CGAL_SS3_CORE_TRACE_V(16, "  " << pierce_vertex_counter << " reflex vertices");
    CGAL_SS3_CORE_TRACE_V(16, "  Tested: " << tested_candidates << " / " << total_candidates << " candidates");
#endif

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(4, "  Sought Pierce Events in: " << timer.time());
#endif
  }

  void collect_pierce_events(const PolyhedronSPtr& polyhedron,
                             const FT& current_time,
                             const std::optional<FT>& time_future_bound,
                             PQ& queue)
  {
    return collect_pierce_events(polyhedron->vertices(), polyhedron->facets(), polyhedron,
                                 current_time, time_future_bound, queue);
  }

  /**
    * collects all events for a subset of the polyhedron
    */
  void collect_local_events(const PolyhedronSPtr& polyhedron,
                            const FT& current_time,
                            const std::optional<FT>& time_future_bound,
                            PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(2, "collect_local_events(" << current_time << ")");

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    CGAL_SS3_CORE_TRACE_V(16, "Past bound = " << current_time);
    CGAL_SS3_CORE_TRACE_IF(time_future_bound, 4, "Initial future bound = " << *time_future_bound);

    // == VANISH EVENTS ==
    {
      std::list<EdgeSPtr> local_edges(post_op_edges_.begin(), post_op_edges_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Edges for Vanish Events (" << local_edges.size() << ")");
      CGAL_SS3_CORE_TRACE_CODE(for (const EdgeSPtr& e : local_edges))
      CGAL_SS3_CORE_TRACE_V(16, "\t" << e->to_string());

      collect_vanish_events(local_edges, polyhedron, current_time, time_future_bound, queue);
    }

    // == VERTEX-VERTEX EVENTS ==
    {
#if 1
      // for these three events, we need to look farther than the vertices that were involved
      // in the event because an event might add new edges to an edge cycle and so what was
      // before maybe a simple edge merge event now becomes a vertex event...
      std::list<VertexSPtr> local_vertices_VV(post_op_vertices_VV_.begin(),
                                              post_op_vertices_VV_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Vertices for Vertex-Vertex Events (" << local_vertices_VV.size() << "):")
      CGAL_SS3_CORE_TRACE_CODE(std::stringstream ss;)
      CGAL_SS3_CORE_TRACE_CODE(for (const VertexSPtr& v : local_vertices_VV))
      CGAL_SS3_CORE_TRACE_CODE(ss << " " << v->id();)
      CGAL_SS3_CORE_TRACE_V(16, ss.str());

      const bool use_canonical_reps = false;
#else
      const std::list<VertexSPtr>& local_vertices_VV = polyhedron->vertices();
      const bool use_canonical_reps = true;
#endif

#ifdef CGAL_SS3_USE_GENERIC_VERTEX_EVENT
      collect_generic_vertex_events(local_vertices_VV, polyhedron, use_canonical_reps,
                                    current_time, time_future_bound, queue);
#else
      collect_vertex_events(local_vertices_VV, polyhedron, use_canonical_reps,
                            current_time, time_future_bound, queue);
      collect_flip_vertex_events(local_vertices_VV, polyhedron, use_canonical_reps,
                                current_time, time_future_bound, queue);
      collect_split_merge_events(local_vertices_VV, polyhedron, use_canonical_reps,
                                current_time, time_future_bound, queue);
#endif
    }

    // == POLYHEDRON SPLIT EVENTS ==
    {
#if 1
      // Polyhedron Split Events are not symmetrical, so we need to check both modified edges
      // as the first edge parameter, but also grab all the cases where a modified
      // edge is the second edge.

      std::list<EdgeSPtr> local_edges_EE(post_op_edges_.begin(), post_op_edges_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Edges for Polyhedron Events (" << local_edges_EE.size() << ")");
      CGAL_SS3_CORE_TRACE_CODE(for (const EdgeSPtr& e : local_edges_EE))
      CGAL_SS3_CORE_TRACE_V(16, "\t" << e->to_string());

      // this is the modified edges as 'edge_1'
      collect_polyhedron_split_events(local_edges_EE, polyhedron,
                                      current_time, time_future_bound, queue);

      // this is the modified edges as 'edge_2'
      // since we know that for a polyhedron split event, edge_2's LR facets
      // are the src and tgt of edge_1, we can build a subset of all edges for edge_1s
      for (const EdgeSPtr& edge_2 : local_edges_EE) {
        ID_set<EdgeSPtr> edges_1;
        for (const FacetSPtr& facet_2 : {edge_2->get_facet_L(), edge_2->get_facet_R()}) {
          for (const VertexSPtr& vertex_1 : facet_2->vertices()) {
            // keep the edge incident to 'vertex_1' which is not incident to 'facet_2'
            EdgeSPtr edge_1;
            for (EdgeWPtr edge_wptr : vertex_1->edges()) {
              if (EdgeSPtr edge = edge_wptr.lock()) {
                if (edge->get_facet_L() != facet_2 && edge->get_facet_R() != facet_2) {
                  edge_1 = edge;
                  break;
                }
              }
            }

            CGAL_SS3_DEBUG_SPTR(edge_1);
            edges_1.insert(edge_1);
          }
        }

        for (const EdgeSPtr& edge_1 : edges_1) {
          collect_polyhedron_split_event(edge_1, edge_2, polyhedron,
                                         current_time, time_future_bound, queue);
        }
      }


#else
      collect_polyhedron_split_events(polyhedron->edges(), polyhedron,
                                      current_time, time_future_bound, queue);
#endif
    }

    // == PIERCE EVENTS ==
    {
#if 1
      // For Pierce events, we add new concave corners but we must also add the other endpoints
      // of modified edges because a Pierce event might be created at an unmodified vertex
      // after an incident edge got disconnected from a facet by an event
      //
      // However, this does not need to be done after all events (e.g. a triangle event
      // cannot disconnect an edge from another facet so this is a pointless addition,
      // but surface events can disconnect)
      //
      // @speed also, for these vertices, we should not check ALL the extremities and ALL the faces,
      // but just the vertex and the facet which got disconnected?
      // something like extra_combinations_for_pierce_events...
      std::list<VertexSPtr> local_vertices_VF(post_op_vertices_pierce_.begin(), post_op_vertices_pierce_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Vertices for Pierce Events (" << local_vertices_VF.size() << "):");
      CGAL_SS3_CORE_TRACE_CODE(std::stringstream ss;)
      CGAL_SS3_CORE_TRACE_CODE(for (const VertexSPtr& v : local_vertices_VF))
      CGAL_SS3_CORE_TRACE_CODE(ss << " " << v->id());
      CGAL_SS3_CORE_TRACE_V(16, ss.str());
#else
      std::list<VertexSPtr> local_vertices_VF = polyhedron->vertices();
#endif

      // Pierce events must check with all faces, no choice about this
      collect_pierce_events(local_vertices_VF, polyhedron->facets(), polyhedron,
                            current_time, time_future_bound, queue);
    }

    // == SURFACE EVENTS ==
    {
      // Surface events are not symmetrical, so we need to check both modified edges
      // as the first edge parameter, but also grab all the cases where a modified
      // edge is the second edge.
#if 1
      std::list<EdgeSPtr> local_edges_EE(post_op_edges_.begin(), post_op_edges_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Edges for Surface Events (" << local_edges_EE.size() << ")");
      CGAL_SS3_CORE_TRACE_CODE(for (const EdgeSPtr& e : local_edges_EE))
      CGAL_SS3_CORE_TRACE_V(16, "\t" << e->to_string());

      // this is the modified edges as 'edge_1'
      collect_surface_events(local_edges_EE, polyhedron,
                             current_time, time_future_bound, queue);

      // this is the modified edges as 'edge_2'
      for (const EdgeSPtr& edge_2 : local_edges_EE) {
        ID_set<EdgeSPtr> edges_1;
        for (const FacetSPtr& facet_2 : {edge_2->get_facet_L(), edge_2->get_facet_R()}) {
          for (const VertexSPtr& vertex_1 : facet_2->vertices()) {
            // keep the edge incident to 'vertex_1' which is not incident to 'facet_2'
            EdgeSPtr edge_1;
            for (EdgeWPtr edge_wptr : vertex_1->edges()) {
              if (EdgeSPtr edge = edge_wptr.lock()) {
                if (edge->get_facet_L() != facet_2 && edge->get_facet_R() != facet_2) {
                  edge_1 = edge;
                  break;
                }
              }
            }

            CGAL_SS3_DEBUG_SPTR(edge_1);
            edges_1.insert(edge_1);
          }
        }

        for (const EdgeSPtr& edge_1 : edges_1) {
          collect_surface_event(edge_1, edge_2, polyhedron,
                                current_time, time_future_bound, queue);
        }
      }
#else
      collect_surface_events(polyhedron->edges(), polyhedron,
                             current_time, time_future_bound, queue);
#endif
    }

    // == EDGE SPLIT EVENTS ==
    {
#if 1
      // During collection of edge split events, filtering is only based on incident faces.
      // Thus, regardless of the N-1 event, two unmodified edges cannot have a change
      // of incident faces (since otherwise they would be modified by definition),
      // and thus it is enough to look at modified edges to get the new events.
      //
      // Note that even events that split and create multiple CCs (like an edge merge)
      // do not create new facets, they only create new edge cycles within the same facet.
      std::list<EdgeSPtr> local_edges_EE(post_op_edges_.begin(), post_op_edges_.end());

      CGAL_SS3_CORE_TRACE_V(16, "Local Edges for Edge Split Events (" << local_edges_EE.size() << ")");
      CGAL_SS3_CORE_TRACE_CODE(for (const EdgeSPtr& e : local_edges_EE))
      CGAL_SS3_CORE_TRACE_V(16, "\t" << e->to_string());

      const bool use_canonical_reps = false;
#else
      std::list<EdgeSPtr> local_edges_EE = polyhedron->edges();
      const bool use_canonical_reps = true;
#endif

      // not worth the effort? 'local_edges_EE' is always very small
#ifdef CGAL_SS3_DETECT_EDGE_SPLIT_EVENTS_WITH_BOX_D
      if (time_future_bound.has_value()) {
        collect_edge_split_events_with_boxd(local_edges_EE, polyhedron->edges(), polyhedron,
                                            false /*use_canonical_reps*/, // box_d returns a canonical pair
                                            current_time, time_future_bound, queue);
      } else
#endif
      {
        collect_edge_split_events(local_edges_EE, polyhedron->edges(), polyhedron, use_canonical_reps,
                                  current_time, time_future_bound, queue);
      }
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(2, "Sought All Local Events in: " << timer.time());
#endif
    CGAL_SS3_CORE_TRACE_V(2, "Queue size: " << queue.size());
  }

  /**
    * collects all events for the polyhedron
    */
  void collect_events(const PolyhedronSPtr& polyhedron,
                      const FT& current_time,
                      const std::optional<FT>& time_future_bound,
                      PQ& queue)
  {
    CGAL_SS3_CORE_TRACE_V(2, "Collecting events in [" << current_time
                          << " | " << (time_future_bound.has_value() ? IO::String_factory::fromDouble(CGAL::to_double(*time_future_bound)) : "") << "]");

    Abstract_event_sptr result = Abstract_event_sptr();
    if (!polyhedron || polyhedron->facets().size() == 0) {
      return;
    }

#ifdef CGAL_SS3_RUN_TIMERS
    CGAL::Real_timer timer;
    timer.start();
#endif

    CGAL_SS3_CORE_TRACE_V(8, "Past bound = " << current_time);
    CGAL_SS3_CORE_TRACE_IF(time_future_bound, 8, "Initial future bound = " << *time_future_bound);

    // --- Vanish Events
    collect_vanish_events(polyhedron, current_time, time_future_bound, queue);

    CGAL_assertion_code(for (const EdgeSPtr& edge : polyhedron->edges()))
    CGAL_assertion_code(Hds_utils::get_vanish_time(edge);)

    // --- Contact Event
#ifdef CGAL_SS3_USE_GENERIC_VERTEX_EVENT
    collect_generic_vertex_events(polyhedron, current_time, time_future_bound, queue);
#else
    collect_vertex_events(polyhedron, current_time, time_future_bound, queue);
    collect_flip_vertex_events(polyhedron, current_time, time_future_bound, queue);
    collect_split_merge_events(polyhedron, current_time, time_future_bound, queue);
#endif
    collect_polyhedron_split_events(polyhedron, current_time, time_future_bound, queue);

    // the next event types are particularly slow, so reduce the bound by doing them last
    // so other events lower the bound
    collect_pierce_events(polyhedron, current_time, time_future_bound, queue);
    collect_surface_events(polyhedron, current_time, time_future_bound, queue);

#ifdef CGAL_SS3_DETECT_EDGE_SPLIT_EVENTS_WITH_BOX_D
    if (time_future_bound.has_value()) {
      collect_edge_split_events_with_boxd(polyhedron, current_time, time_future_bound, queue);
    } else
#endif
    {
      collect_edge_split_events(polyhedron, current_time, time_future_bound, queue);
    }

#ifdef CGAL_SS3_RUN_TIMERS
    timer.stop();
    CGAL_SS3_CORE_TRACE_V(2, "Sought All Events in: " << timer.time());
#endif
    CGAL_SS3_CORE_TRACE_V(2, "Queue size: " << queue.size());
  }

  void print_queue(const PQ& queue)
  {
    CGAL_SS3_CORE_TRACE("-------------------------------------------------");
    CGAL_SS3_CORE_TRACE("--- Event queue (size = " << queue.size() << "; iter = " << step_id_ << ") ---");
    CGAL_SS3_CORE_TRACE("-------------------------------------------------");

    PQ duplicate_queue = queue;
    while (!duplicate_queue.empty()) {
      Abstract_event_sptr event = duplicate_queue.top();
      CGAL_SS3_CORE_TRACE("Event E" << event->id()
                            << " T" << event->getType()
                           << " @ " << event->time());
      if (event->is_valid()) {
        if (is_event_obsolete(event)) {
          CGAL_SS3_CORE_TRACE("  Event is obsolete");
        } else {
          CGAL_SS3_CORE_TRACE(event->to_string());
        }
      } else {
        CGAL_SS3_CORE_TRACE(" Event is invalid");
      }
      duplicate_queue.pop();
    }

    CGAL_SS3_CORE_TRACE_CODE(std::stringstream ss;)
    CGAL_SS3_CORE_TRACE_CODE(ss << "Saves:";)
    CGAL_SS3_CORE_TRACE_CODE(for (const FT& save_time : save_times_))
    CGAL_SS3_CORE_TRACE_CODE(ss << " " << save_time;)
    CGAL_SS3_CORE_TRACE(ss.str());
    CGAL_SS3_CORE_TRACE("-------------------------------------------------");
    CGAL_SS3_CORE_TRACE("-------------------------------------------------");
  }

  /**
    * checks if the queue updated with local events is displaying the same events
    * as if it had been built from scratch.
    */
  // this function checks the correctness of the local queue by computing the queue from scratch
  // and checking that the first valid event is the same for both queues
  bool check_queue_correctness(const PQ& queue,
                               const PolyhedronSPtr& polyhedron,
                               const FT& current_time,
                               const std::optional<FT>& time_future_bound)
  {
    CGAL_SS3_CORE_TRACE_V(8, "Checking queue correctness @ " << current_time);
    CGAL_SS3_DEBUG_SPTR(polyhedron);

    // Compute a queue from scratch using collect_events()
    PQ queue_from_scratch;
    collect_events(polyhedron, current_time, time_future_bound, queue_from_scratch);

    // Duplicate the queue since we need to pop events
    PQ duplicate_queue = queue;

    // Tops should be the same
    auto purge_top = [&](PQ& q)
    {
      while (!q.empty()) {
        Abstract_event_sptr event = q.top();
        if (!event->is_valid() ||
            is_event_in_the_past(event, current_time) ||
            is_event_obsolete(event) ||
            !is_actual_event(event, time_future_bound)) {
          q.pop();
        } else {
          break;
        }
      }
    };

    auto is_same_event = [](const Abstract_event_sptr& event_1,
                            const Abstract_event_sptr& event_2)
    {
      if (event_1->getType() != event_2->getType()) {
        return false;
      }

      switch (event_1->getType()) {
        case Event_type::CONST_TIME_EVENT: {
          auto const_event_1 = std::dynamic_pointer_cast<Const_time_event>(event_1);
          auto const_event_2 = std::dynamic_pointer_cast<Const_time_event>(event_2);
          return *const_event_1 == *const_event_2;
        }
        case Event_type::VANISH_EVENT: {
          auto vanish_event_1 = std::dynamic_pointer_cast<Vanish_event>(event_1);
          auto vanish_event_2 = std::dynamic_pointer_cast<Vanish_event>(event_2);
          return *vanish_event_1 == *vanish_event_2;
        }
        case Event_type::EDGE_EVENT: {
          auto edge_event_1 = std::dynamic_pointer_cast<Edge_event>(event_1);
          auto edge_event_2 = std::dynamic_pointer_cast<Edge_event>(event_2);
          return *edge_event_1 == *edge_event_2;
        }
        case Event_type::EDGE_MERGE_EVENT: {
          auto edge_merge_event_1 = std::dynamic_pointer_cast<Edge_merge_event>(event_1);
          auto edge_merge_event_2 = std::dynamic_pointer_cast<Edge_merge_event>(event_2);
          return *edge_merge_event_1 == *edge_merge_event_2;
        }
        case Event_type::TRIANGLE_EVENT: {
          auto triangle_event_1 = std::dynamic_pointer_cast<Triangle_event>(event_1);
          auto triangle_event_2 = std::dynamic_pointer_cast<Triangle_event>(event_2);
          return *triangle_event_1 == *triangle_event_2;
        }
        case Event_type::DBL_EDGE_MERGE_EVENT: {
          auto dbl_edge_merge_event_1 = std::dynamic_pointer_cast<Dbl_edge_merge_event>(event_1);
          auto dbl_edge_merge_event_2 = std::dynamic_pointer_cast<Dbl_edge_merge_event>(event_2);
          return *dbl_edge_merge_event_1 == *dbl_edge_merge_event_2;
        }
        case Event_type::DBL_TRIANGLE_EVENT: {
          auto dbl_triangle_event_1 = std::dynamic_pointer_cast<Dbl_triangle_event>(event_1);
          auto dbl_triangle_event_2 = std::dynamic_pointer_cast<Dbl_triangle_event>(event_2);
          return *dbl_triangle_event_1 == *dbl_triangle_event_2;
        }
        case Event_type::TETRAHEDRON_EVENT: {
          auto tetrahedron_event_1 = std::dynamic_pointer_cast<Tetrahedron_event>(event_1);
          auto tetrahedron_event_2 = std::dynamic_pointer_cast<Tetrahedron_event>(event_2);
          return *tetrahedron_event_1 == *tetrahedron_event_2;
        }
        case Event_type::GENERIC_VERTEX_EVENT: {
          auto generic_vertex_event_1 = std::dynamic_pointer_cast<Generic_vertex_event>(event_1);
          auto generic_vertex_event_2 = std::dynamic_pointer_cast<Generic_vertex_event>(event_2);
          return *generic_vertex_event_1 == *generic_vertex_event_2;
        }
        case Event_type::VERTEX_EVENT: {
          auto vertex_event_1 = std::dynamic_pointer_cast<Vertex_event>(event_1);
          auto vertex_event_2 = std::dynamic_pointer_cast<Vertex_event>(event_2);
          return *vertex_event_1 == *vertex_event_2;
        }
        case Event_type::FLIP_VERTEX_EVENT: {
          auto flip_vertex_event_1 = std::dynamic_pointer_cast<Flip_vertex_event>(event_1);
          auto flip_vertex_event_2 = std::dynamic_pointer_cast<Flip_vertex_event>(event_2);
          return *flip_vertex_event_1 == *flip_vertex_event_2;
        }
        case Event_type::SURFACE_EVENT: {
          auto surface_event_1 = std::dynamic_pointer_cast<Surface_event>(event_1);
          auto surface_event_2 = std::dynamic_pointer_cast<Surface_event>(event_2);
          return *surface_event_1 == *surface_event_2;
        }
        case Event_type::POLYHEDRON_SPLIT_EVENT: {
          auto polyhedron_split_event_1 = std::dynamic_pointer_cast<Polyhedron_split_event>(event_1);
          auto polyhedron_split_event_2 = std::dynamic_pointer_cast<Polyhedron_split_event>(event_2);
          return *polyhedron_split_event_1 == *polyhedron_split_event_2;
        }
        case Event_type::EDGE_SPLIT_EVENT: {
          auto edge_event_1 = std::dynamic_pointer_cast<Edge_split_event>(event_1);
          auto edge_event_2 = std::dynamic_pointer_cast<Edge_split_event>(event_2);
          return *edge_event_1 == *edge_event_2;
        }
        case Event_type::SPLIT_MERGE_EVENT: {
          auto split_merge_event_1 = std::dynamic_pointer_cast<Split_merge_event>(event_1);
          auto split_merge_event_2 = std::dynamic_pointer_cast<Split_merge_event>(event_2);
          return *split_merge_event_1 == *split_merge_event_2;
        }
        case Event_type::PIERCE_EVENT: {
          auto pierce_event_1 = std::dynamic_pointer_cast<Pierce_event>(event_1);
          auto pierce_event_2 = std::dynamic_pointer_cast<Pierce_event>(event_2);
          return *pierce_event_1 == *pierce_event_2;
        }
        default:
          return false;
      }
    };

    // Get rid of the fake events at the top
    purge_top(queue_from_scratch);
    purge_top(duplicate_queue);

    if (!queue_from_scratch.empty() && !duplicate_queue.empty()) {
      Abstract_event_sptr event_scratch = queue_from_scratch.top();
      Abstract_event_sptr event_duplicate = duplicate_queue.top();
      CGAL_SS3_CORE_TRACE_V(1, "First event from scratch: " << event_scratch->to_string());
      CGAL_SS3_CORE_TRACE_V(1, "First event from duplicate: " << event_duplicate->to_string());

      if (!is_same_event(event_scratch, event_duplicate)) {
        CGAL_SS3_CORE_TRACE_V(1, "Error: top events differ");
        CGAL_SS3_CORE_TRACE_V(1, "Event (scratch): " << event_scratch->to_string());
        CGAL_SS3_CORE_TRACE_V(1, "Event (duplicate): " << event_duplicate->to_string());
        CGAL_SS3_CORE_TRACE_V(1, "Different times? " << (event_scratch->time() != event_duplicate->time()));
        return false;
      } else {
        CGAL_SS3_CORE_TRACE_V(1, "First events match");
      }
    }

    // We must find all valid 'from-scratch' events in the duplicate queue
    for (;;) {
      purge_top(queue_from_scratch);
      if (queue_from_scratch.empty()) {
        break;
      }


      Abstract_event_sptr event_scratch = queue_from_scratch.top();
      queue_from_scratch.pop();

      CGAL_SS3_CORE_TRACE_V(16, "Seek\n" << event_scratch->to_string());
      CGAL_assertion(event_scratch->is_valid() && !is_event_obsolete(event_scratch));

      bool found = false;

      // awkward, but in the current design multiple events at a given time can be in different orders
      // since they will be sorted by ID.
      // @fixme could pop and keep a list of all events at the same time, then check that all of them
      // etc. etc. but the underlying issue is that the event queue is not a set (in fact, there may
      // even be multiple events with different types at the same time).
      duplicate_queue = queue;

      while (!duplicate_queue.empty()) {
        Abstract_event_sptr event_duplicate = duplicate_queue.top();
        duplicate_queue.pop();

        if (event_duplicate->time() < event_scratch->time()) {
          CGAL_SS3_CORE_TRACE_V(64, "Ignoring past event @ " << event_duplicate->time());
          continue;
        }

        if (event_duplicate->time() > event_scratch->time()) {
          // events are sorted by increasing time, so it means we missed the 'from scratch' event...
          CGAL_SS3_CORE_TRACE_V(64, "Next event is E" << event_duplicate->id() << " @ " << event_duplicate->time() << "; Breaking.");
          break;
        }

        if (event_duplicate->getType() != event_scratch->getType()) {
          CGAL_SS3_CORE_TRACE_V(64, "Ignoring event E" << event_duplicate->id() << " of type T" << event_duplicate->getType());
          continue;
        }

        if (!event_duplicate->is_valid()) {
          CGAL_SS3_CORE_TRACE_V(64, "Ignoring invalid event E" << event_duplicate->id());
          continue;
        }

        if (is_event_obsolete(event_duplicate)) {
          CGAL_SS3_CORE_TRACE_V(64, "Ignoring obsolete event E" << event_duplicate->id());
          continue;
        }

        CGAL_SS3_CORE_TRACE_V(32, "Maybe this event?\n" << event_duplicate->to_string());

        if (is_actual_event(event_duplicate, time_future_bound) &&
            is_same_event(event_scratch, event_duplicate)) {
          CGAL_SS3_CORE_TRACE_V(32, event_duplicate->id() << " is the event we seek.\n");
          found = true;
          break;
        }

        CGAL_SS3_CORE_TRACE_V(32, event_duplicate->id() << " is *NOT* the event we seek.\n");
      }

      if (!found) {
        CGAL_SS3_CORE_TRACE_V(1, "Error: could not find event in duplicate queue");
        CGAL_SS3_CORE_TRACE_V(1, "Event: " << event_scratch->to_string());
        return false;
      }
    }

    CGAL_SS3_CORE_TRACE_V(16, "OK: found all 'from-scratch' events!");
    return true;
  }

  /**
    * determines the next event.
    */
  Abstract_event_sptr next_event(PQ& queue,
                                 const PolyhedronSPtr& polyhedron,
                                 const FT& current_time,
                                 const std::optional<FT>& time_future_bound)
  {
#ifdef CGAL_SS3_DEBUG_PRINT_QUEUE
    print_queue(queue);
    bool queue_ok = check_queue_correctness(queue, polyhedron, current_time, time_future_bound);
    std::cout << "queue sanity = " << queue_ok << std::endl;
#endif

    // We could "break" directly in run(), but like this, the save events
    // that are farther than the last event are still processed (arbitrarily decision).
    if (polyhedron->empty()) {
      queue = { };
      // do not return here as to allow save events to exist after the last 'real' event
    }

    Abstract_event_sptr event;
    FT time = 0;

    // @todo we revalidate the top event every time when we use const events
    while (!queue.empty()) {
      event = queue.top();
      time = event->time();

      CGAL_SS3_CORE_TRACE_V(8, "Top event E" << event->id() << " Type [" << event->getType() << "]");

      if (!event->is_valid()) {
        CGAL_SS3_CORE_TRACE_V(8, "Skipping invalid event E" << event->id());
        event = {};
        queue.pop();
        continue;
      }

      if (is_event_in_the_past(event, current_time)) {
        CGAL_SS3_CORE_TRACE_V(8, "Skipping event-in-the-past E" << event->id());
        event = {};
        queue.pop();
        continue;
      }

      // This "is_obsolete()" function is only a sufficient condition: if the neighborhoods
      // have changed, then the event should be discarded.
      // "is_actual_..._event()" takes care of the other checks.
      if (is_event_obsolete(event)) {
        CGAL_SS3_CORE_TRACE_V(8, "Skipping obsolete event E" << event->id());
        event = {};
        queue.pop();
        continue;
      }

      // The point of these checks being here and not in the collect is two-fold:
      // - Some of them perform geometric or combinatorial checks that would be difficult
      //   to perform at collect time *when using local updates*. For example, to know
      //   if we do have a pierce event, we need to check if the vertex and the facet do not share
      //   an edge. But combinatorial information can evolve with events between the moment
      //   we first try to collect (locally) the event, and the moment where we pop it.
      // - Some events become irrelevant by the time they pop, and performing the checks at collect
      //   time can be a significant waste of time. Taking the same pierce event example: we need
      //   to check if the movement of the vertex would actually touch the polygon facet, which
      //   is costly. Thus, it's cheaper to delay the check, even if that means computing the event time.
      //
      // "event = ..." is because is_actual_event can change the event type
      const int event_id = event->id();
      event = is_actual_event(event, time_future_bound);
      if (!event) {
        CGAL_SS3_CORE_TRACE_V(8, "Skipping non-event");
        event = {};
        queue.pop();
        continue;
      }
      if (event->id() == -1) // a specialized event keeps the ID of the queued event
        event->set_id(event_id);

      break;
    }

    if (queue.empty()) {
      CGAL_SS3_CORE_TRACE_V(4, "Main queue is empty.");
      return { };
    }

    CGAL_assertion(bool(event));
    CGAL_assertion(time != 0);

    // Check if the next const event would be (strictly) closer
    ConfigurationSPtr config = Configuration::get_instance();
    FT pulse = config->get_double("Algorithm", "const_offset");
    if (pulse != 0) {
      FT next_const_time = floor(CGAL::to_double(current_time / pulse) + 1.0) * pulse;
      if (current_time < next_const_time && next_const_time < time) {
        Const_time_event_sptr const_event = Const_time_event::create();
        const_event->set_time(next_const_time);
        return const_event;
      }
    }

    // if here, the next event is not a const event, but a real event from the queue
    queue.pop();

    CGAL_SS3_DEBUG_SPTR(event);
    return event;
  }

  void add_event(const Abstract_event_sptr& event)
  {
    typename std::list<Abstract_event_sptr>::iterator it = events_.insert(events_.end(), event);
    event->set_list_it(it);
  }

  bool remove_event(const Abstract_event_sptr& event)
  {
    bool result = false;
    events_.erase(event->get_list_it());
    event->set_list_it(typename std::list<Abstract_event_sptr>::iterator());
    return result;
  }

  void shit_to_event_time(const PolyhedronSPtr& polyhedron,
                          const FT& event_time)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);

    Transformation::shift_facets_from_base(polyhedron, event_time);

#ifdef CGAL_SS3_DUMP_FILES
    // below will have degeneracies since we have not yet treated the event
    static int shift_id = -1;
    IO::write_OBJ("results/shift_" + std::to_string(++shift_id) + ".obj", polyhedron,
                  parameters::do_not_triangulate_faces(true));
#endif
  }

  bool save_polyhedron(PolyhedronSPtr polyhedron,
                       const FT& current_time)
  {
    CGAL_SS3_DEBUG_SPTR(polyhedron);

    bool result = true;

    std::stringstream ss_filename, ss_filename_triangulated;
    ss_filename.precision(17);
    ss_filename_triangulated.precision(17);
    ss_filename << save_path_.string() << "/offset_" << current_time << ".obj";
    ss_filename_triangulated << save_path_.string() << "/offset_" << current_time << "_triangulated.obj";

    result = (IO::write_OBJ(ss_filename.str(), polyhedron,
                            parameters::do_not_triangulate_faces(true)) && result);
    result = (IO::write_OBJ(ss_filename_triangulated.str(), polyhedron,
                            parameters::do_not_triangulate_faces(false)) && result);

    return result;
  }

  bool save_skeleton(const StraightSkeletonSPtr& skeleton,
                     const FT& current_time)
  {
    CGAL_SS3_DEBUG_SPTR(skeleton);

    std::stringstream ss_filename;
    ss_filename << save_path_.string() << "/skeleton_" << current_time << ".obj";

    return IO::write_OBJ(ss_filename.str(), skeleton, current_time);
  }

  // This 'handle' is in fact more akin to a collect, but the interesting point
  // is that it happens after pop time
  Event_status handle_const_time_event(Const_time_event_sptr event,
                                       const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#########  Handle Const Event  #########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();
    shit_to_event_time(polyhedron, event_time);

#ifdef CGAL_SS3_DUMP_FILES
    save_polyhedron(polyhedron, event_time);
    save_skeleton(skeleton_, event_time);
#endif

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_edge_event(const Edge_event_sptr& event,
                                 const std::optional<FT>& time_future_bound,
                                 const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#########  Handle Edge Event  ##########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge = event->get_edge();
    VertexSPtr vertex_src = edge->source();
    VertexSPtr vertex_tgt = edge->target();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    Hds_utils::get_spoke(vertex_src)->close_spoke(node);
    Hds_utils::get_spoke(vertex_tgt)->close_spoke(node);

    Hds_utils::get_sheet(edge)->add_node(node);
    clear_sheet(edge);
#endif

    // grab vertices and facets counterclockwise around node
    std::array<VertexSPtr, 4> vertices;
    vertices[0] = vertex_src->prev(edge->get_facet_L());
    vertices[1] = vertex_src->next(edge->get_facet_R());
    vertices[2] = vertex_tgt->prev(edge->get_facet_R());
    vertices[3] = vertex_tgt->next(edge->get_facet_L());

    std::array<FacetSPtr, 4> facets;
    facets[1] = edge->get_facet_R();
    facets[3] = edge->get_facet_L();
    facets[0] = facets[3]->next(vertex_src);
    facets[2] = facets[1]->next(vertex_tgt);

    // check if edge should be flipped
    bool flip_edge = true;

    // Try without a flip first. In practice, it is quite rare so try it first:
    // - checking for self-intersections exits as soon as one is found, so it is faster
    //   when it fails than when it succeeeds
    // - as soon as we fail for the unflipped one, we know that we have to flip and don't need
    //   to check for self-intersections.
    bool not_flipped_valid = false;
    {
      CGAL_SS3_CORE_TRACE_V(16, "== Trying WITHOUT a flip ==");

      /*
      NO FLIP:

            V0                       V3
            \                      /
            E0          F3       E3
              \                  /
      F0     src ------------ tgt      F2
              /                 \
            E1         F1       E2
          /                      \
        V1                       V2

        tgt of Ei = Vi
      */

      VertexSPtr vertex_src_clone = vertex_src->clone();
      VertexSPtr vertex_tgt_clone = vertex_tgt->clone();
      EdgeSPtr edge_no_flip = Edge::create(vertex_src_clone, vertex_tgt_clone);
      std::array<EdgeSPtr, 4> edges;
      edges[0] = Edge::create(vertex_src_clone, vertices[0]->clone());
      edges[1] = Edge::create(vertex_src_clone, vertices[1]->clone());
      edges[2] = Edge::create(vertex_tgt_clone, vertices[2]->clone());
      edges[3] = Edge::create(vertex_tgt_clone, vertices[3]->clone());
      std::vector<FacetSPtr> facets_clone(4);
      for (unsigned int i = 0; i < 4; ++i) {
        facets_clone[i] = Facet::create(); // combinatorics built manually below
        facets_clone[i]->set_plane(facets[i]->supporting_plane());
        CGAL_assertion(facets[i]->has_data());
        facets_clone[i]->set_data(facets[i]->get_data()->clone(facets[i]));
      }

      edge_no_flip->set_facet_R(facets_clone[1]);
      edge_no_flip->set_facet_L(facets_clone[3]);

      // In edge events, we have unbounded faces (degree 1 vertices)
      facets_clone[3]->add_edge(edge_no_flip);
      facets_clone[1]->add_edge(edge_no_flip);
      for (unsigned int i = 0; i < 4; ++i) {
        edges[i]->set_facet_R(facets_clone[(i+3)%4]);
        edges[i]->set_facet_L(facets_clone[i]);
        facets_clone[(i+3)%4]->add_edge(edges[i]);
        facets_clone[i]->add_edge(edges[i]);
      }

      PolyhedronSPtr polyhedron_no_flip = Polyhedron::create(facets_clone);
      not_flipped_valid =
          (Transformation::shift_facets_deg1(polyhedron_no_flip, 1.0) &&
           !Self_intersection::has_self_intersecting_surface(polyhedron_no_flip));
    }

    CGAL_SS3_CORE_TRACE_V(16, "not_flipped_valid = " << not_flipped_valid);

    bool flipped_valid = false;
#if 1
    // if one fails, the other one must be valid, and we can avoid testing for self-intersections
    if (!not_flipped_valid) {
      flipped_valid = true;
    } else
#endif
    {
      CGAL_SS3_CORE_TRACE_V(16, "== Trying WITH a flip ==");

      /*
      FLIP:

                            V0         V3
                F0          \   F3   /
                            E0     E3
                              \   /
              src ------------ tgt
            /   \
          E1     E2
          /   F1   \        F2
        V1         V2

        tgt of Ei = Vi
      */

      VertexSPtr vertex_src_clone = vertex_src->clone();
      VertexSPtr vertex_tgt_clone = vertex_tgt->clone();
      EdgeSPtr edge_flipped = Edge::create(vertex_src_clone, vertex_tgt_clone);
      std::array<EdgeSPtr, 4> edges;
      edges[0] = Edge::create(vertex_tgt_clone, vertices[0]->clone());
      edges[1] = Edge::create(vertex_src_clone, vertices[1]->clone());
      edges[2] = Edge::create(vertex_src_clone, vertices[2]->clone());
      edges[3] = Edge::create(vertex_tgt_clone, vertices[3]->clone());
      std::vector<FacetSPtr> facets_clone(4);
      for (unsigned int i = 0; i < 4; ++i) {
        facets_clone[i] = Facet::create(); // combinatorics built manually below
        facets_clone[i]->set_plane(facets[i]->supporting_plane());
        CGAL_assertion(facets[i]->has_data());
        facets_clone[i]->set_data(facets[i]->get_data()->clone(facets[i]));
      }

      edge_flipped->set_facet_R(facets_clone[2]);
      edge_flipped->set_facet_L(facets_clone[0]);

      facets_clone[0]->add_edge(edge_flipped);
      facets_clone[2]->add_edge(edge_flipped);
      for (unsigned int i = 0; i < 4; ++i) {
        edges[i]->set_facet_R(facets_clone[(i+3)%4]);
        edges[i]->set_facet_L(facets_clone[i]);
        facets_clone[(i+3)%4]->add_edge(edges[i]);
        facets_clone[i]->add_edge(edges[i]);
      }

      PolyhedronSPtr polyhedron_flipped = Polyhedron::create(facets_clone);
      flipped_valid =
          (Transformation::shift_facets_deg1(polyhedron_flipped, 1.0) &&
           !Self_intersection::has_self_intersecting_surface(polyhedron_flipped));
    }

    CGAL_SS3_CORE_TRACE_V(16, "flipped_valid = " << flipped_valid);

    if (flipped_valid && !not_flipped_valid) {
      flip_edge = true;
    } else if (not_flipped_valid && !flipped_valid) {
      flip_edge = false;
    } else if (flipped_valid && not_flipped_valid) {
      const Vector_3 n0 = facets[0]->supporting_plane().orthogonal_vector();
      const Vector_3 n2 = facets[2]->supporting_plane().orthogonal_vector();
      const Vector_3 n1 = facets[1]->supporting_plane().orthogonal_vector();
      const Vector_3 n3 = facets[3]->supporting_plane().orthogonal_vector();
      CGAL::Comparison_result dac = CGAL::compare_angle(n0, n2, n1, n3);

      if (edge_event_ == 0) {
        // convex
        flip_edge = (dac != CGAL::LARGER); // (angle_flipped <= angle_no_flip);
      } else if (edge_event_ == 1) {
        // reflex
        // choose edge that moves faster
        flip_edge = (dac != CGAL::SMALLER); // (angle_flipped >= angle_no_flip);
      } else {
        CGAL_assertion(edge_event_ == 2);
        // flip_when_possible
        flip_edge = true;
      }
    } else {
      return Event_status::EVENT_NOT_HANDLED;
    }

    std::array<EdgeSPtr, 4> edges;
    edges[0] = edge->next(vertex_src);
    edges[1] = edges[0]->next(vertex_src);
    edges[2] = edge->next(vertex_tgt);
    edges[3] = edges[2]->next(vertex_tgt);

    CGAL_SS3_CORE_TRACE_V(16, "flip_edge = " << flip_edge);

    if (flip_edge) {
      facets[3]->remove_vertex(vertex_src);
      facets[2]->add_vertex(vertex_src);
      facets[1]->remove_vertex(vertex_tgt);
      facets[0]->add_vertex(vertex_tgt);

      facets[1]->remove_edge(edge);
      facets[3]->remove_edge(edge);
      edge->set_facet_L(facets[0]);
      edge->set_facet_R(facets[2]);
      facets[0]->add_edge(edge);
      facets[2]->add_edge(edge);

      if (edges[0]->source() == vertex_src) {
        edges[0]->replace_vertex_src(vertex_tgt);
      } else if (edges[0]->target() == vertex_src) {
        edges[0]->replace_vertex_tgt(vertex_tgt);
      }
      if (edges[2]->source() == vertex_tgt) {
        edges[2]->replace_vertex_src(vertex_src);
      } else if (edges[2]->target() == vertex_tgt) {
        edges[2]->replace_vertex_tgt(vertex_src);
      }

      if (time_future_bound.has_value()) {
        Hds_utils::set_final_point(vertex_src, std::nullopt);
        Hds_utils::set_final_point(vertex_tgt, std::nullopt);
      }

      post_op_vertices_VV_ = {{ vertex_src, vertex_tgt }};

      // now, in the facets that have grown in size, we also need to collect
      // vertices that might create new events because they are now separated-enough
      // from other vertices in the cycle
      post_op_vertices_VV_.insert(vertex_src->prev(facets[0]));
      post_op_vertices_VV_.insert(vertex_tgt->next(facets[0]));
      post_op_vertices_VV_.insert(vertex_src->next(facets[2]));
      post_op_vertices_VV_.insert(vertex_tgt->prev(facets[2]));
      CGAL_assertion(post_op_vertices_VV_.size() == 6);
    } else {
      // the edge is not flipped, and the incident facets are not changed,
      // but its convexity however might still change, so invalidate the cache
      Hds_utils::set_reflex_status(edge, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    for (int i = 0; i < 4; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }

    // update spokes and sheets
    for (VertexSPtr vertex_ext : { vertex_src, vertex_tgt }) {
      Hds_utils::set_node(vertex_ext, node);

      SpokeSPtr spoke = create_spoke(vertex_ext);
      skeleton_->add_spoke(spoke);

      // 'edge' is common to both extremities, and is lacking a new sheet at this point
      for (EdgeWPtr inc_edge_w : vertex_ext->edges()) {
        if (EdgeSPtr inc_edge = inc_edge_w.lock()) {
          if (inc_edge != edge) {
            Hds_utils::get_sheet(inc_edge)->add_spoke(spoke);
          }
        }
      }
    }

    // this sets up the two incident spokes, the nodes, etc.
    SheetSPtr sheet = create_sheet(edge);
    skeleton_->add_sheet(sheet);
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex_src, vertex_tgt }};
    post_op_edges_ = {{ edge,
                        edge->next(vertex_src),
                        edge->prev(vertex_src),
                        edge->next(vertex_tgt),
                        edge->prev(vertex_tgt) }};
    post_op_facets_ = {{ facets[0], facets[1], facets[2], facets[3] }};
    CGAL_postcondition(post_op_vertices_.size() == 2 &&
                       post_op_edges_.size() == 5 &&
                       post_op_facets_.size() == 4);

    for (const EdgeSPtr& poe : post_op_edges_) {
        post_op_vertices_pierce_.insert(poe->source());
        post_op_vertices_pierce_.insert(poe->target());
    }
    CGAL_postcondition(post_op_vertices_pierce_.size() == 6);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_edge_merge_event(const Edge_merge_event_sptr& event,
                                       const std::optional<FT>& time_future_bound,
                                       const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "######  Handle Edge Merge Event  #######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    FacetSPtr facet = event->get_facet();
    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();
    FacetSPtr facet_l = edge_1->get_facet_L();
    FacetSPtr facet_r = edge_1->get_facet_R();
    EdgeSPtr edge_toremove_1 = edge_1->next(facet);
    EdgeSPtr edge_toremove_2 = edge_toremove_1->next(facet);

    CGAL_assertion(edge_2 == edge_toremove_2->next(facet));

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    Hds_utils::get_spoke(edge_toremove_1->src(facet))->close_spoke(node);
    Hds_utils::get_spoke(edge_toremove_1->tgt(facet))->close_spoke(node);
    Hds_utils::get_spoke(edge_toremove_2->tgt(facet))->close_spoke(node);

    Hds_utils::get_sheet(edge_toremove_1)->add_node(node);
    Hds_utils::get_sheet(edge_toremove_2)->add_node(node);
    Hds_utils::get_sheet(edge_1)->add_node(node);
    // no need for edge_2, since edge_2's and edge_1's sheets are merged

    merge_sheets(edge_1, edge_2);
#endif

    VertexSPtr vertex = edge_toremove_1->tgt(facet);
    VertexSPtr vertex_1 = edge_1->tgt(facet);
    VertexSPtr vertex_2 = edge_2->src(facet);
    EdgeSPtr edge_b = edge_toremove_1->prev(edge_toremove_1->other(facet));
    EdgeSPtr edge_b1 = edge_1->prev(edge_1->other(facet));
    EdgeSPtr edge_b2 = edge_2->next(edge_2->other(facet));
    facet->remove_vertex(vertex);
    edge_1->other(facet)->add_vertex(vertex);
    if (edge_b1->source() == vertex_1) {
      edge_b1->replace_vertex_src(vertex);
    } else {
      edge_b1->replace_vertex_tgt(vertex);
    }
    if (edge_b2->source() == vertex_2) {
      edge_b2->replace_vertex_src(vertex);
    } else {
      edge_b2->replace_vertex_tgt(vertex);
    }
    if (edge_1->target() == vertex_1) {
      if (edge_2->source() == vertex_2) {
        edge_1->replace_vertex_tgt(edge_2->target());
      } else {
        edge_1->replace_vertex_tgt(edge_2->source());
      }
    } else {
      if (edge_2->source() == vertex_2) {
        edge_1->replace_vertex_src(edge_2->target());
      } else {
        edge_1->replace_vertex_src(edge_2->source());
      }
    }
    edge_toremove_1->get_facet_L()->remove_edge(edge_toremove_1);
    edge_toremove_1->get_facet_R()->remove_edge(edge_toremove_1);
    polyhedron->remove_edge(edge_toremove_1);
    edge_toremove_2->get_facet_L()->remove_edge(edge_toremove_2);
    edge_toremove_2->get_facet_R()->remove_edge(edge_toremove_2);
    polyhedron->remove_edge(edge_toremove_2);
    edge_2->get_facet_L()->remove_edge(edge_2);
    edge_2->get_facet_R()->remove_edge(edge_2);
    polyhedron->remove_edge(edge_2);
    for (auto it_f = vertex_1->facets().begin(); it_f != vertex_1->facets().end(); ) { // no C++11
      FacetWPtr facet_wptr = *it_f++;
      if (FacetSPtr facet = facet_wptr.lock()) {
        facet->remove_vertex(vertex_1);
      }
    }
    polyhedron->remove_vertex(vertex_1);
    for (auto it_f = vertex_2->facets().begin(); it_f != vertex_2->facets().end(); ) { // no C++11
      FacetWPtr facet_wptr = *it_f++;
      if (FacetSPtr facet = facet_wptr.lock()) {
        facet->remove_vertex(vertex_2);
      }
    }
    polyhedron->remove_vertex(vertex_2);

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    Hds_utils::set_node(vertex, node);

    SpokeSPtr spoke = create_spoke(vertex);
    skeleton_->add_spoke(spoke);

    for (EdgeWPtr edge_w : vertex->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        Hds_utils::get_sheet(edge)->add_node(node);
        Hds_utils::get_sheet(edge)->add_spoke(spoke);
      }
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex }};
    post_op_edges_ = {{ edge_1, edge_b1, edge_b, edge_b2 }};
    post_op_facets_ = {{ facet_l, facet_r }};
    for (FacetWPtr wf : vertex->facets()) { post_op_facets_.insert(wf.lock()); }
    CGAL_postcondition(post_op_vertices_.size() == 1 && post_op_edges_.size() == 4 && post_op_facets_.size() == 4);

    // faces are combinatorially smaller so nothing from unmodified vertices
    post_op_vertices_VV_ = {{ vertex }};

    post_op_vertices_pierce_ = {{ vertex }};

    // since all faces are getting smaller, we don't need to check unmodified edges
    post_op_edges_edgesplit_ = {{ edge_1, edge_b1, edge_b, edge_b2 }};
    CGAL_postcondition(post_op_edges_edgesplit_.size() == 4);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_triangle_event(const Triangle_event_sptr& event,
                                     const std::optional<FT>& time_future_bound,
                                     const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#######  Handle Triangle Event  ########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();
    const Point_3& point = event->point();

    shit_to_event_time(polyhedron, event_time);

    std::array<VertexSPtr, 3> vertices = event->get_vertices();
    FacetSPtr facet = event->get_facet();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(point);
    skeleton_->add_node(node);

    for (unsigned int i = 0; i < 3; ++i) {
      Hds_utils::get_spoke(vertices[i])->close_spoke(node);
    }
    std::array<EdgeSPtr, 3> edges = event->get_edges();
    for (unsigned int i = 0; i < 3; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }
#endif

    if (facet->vertices().size() == 3) {
      polyhedron->remove_facet(facet);
    }
    for (unsigned int i = 0; i < 3; ++i) {
      EdgeSPtr edge = vertices[i]->find_edge(vertices[(i+1)%3]);
      if (edge->get_facet_L()) {
        edge->get_facet_L()->remove_edge(edge);
      }
      if (edge->get_facet_R()) {
        edge->get_facet_R()->remove_edge(edge);
      }
      polyhedron->remove_edge(edge);
    }
    VertexSPtr new_vertex = Vertex::create(point);
    Skeleton_vertex_data::create(new_vertex);
    for (unsigned int i = 0; i < 3; ++i) {
      EdgeSPtr edge = vertices[i]->edges().front().lock();
      if (edge->source() == vertices[i]) {
        edge->replace_vertex_src(new_vertex);
      } else if (edge->target() == vertices[i]) {
        edge->replace_vertex_tgt(new_vertex);
      }
      edge->get_facet_L()->remove_vertex(vertices[i]);
      edge->get_facet_R()->remove_vertex(vertices[i]);
      facet->remove_vertex(vertices[i]);
      polyhedron->remove_vertex(vertices[i]);
      if (!edge->get_facet_L()->contains_vertex(new_vertex)) {
        edge->get_facet_L()->add_vertex(new_vertex);
      }
      if (!edge->get_facet_R()->contains_vertex(new_vertex)) {
        edge->get_facet_R()->add_vertex(new_vertex);
      }
    }
    polyhedron->add_vertex(new_vertex);

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(new_vertex, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    Hds_utils::set_node(new_vertex, node);

    SpokeSPtr spoke = create_spoke(new_vertex);
    skeleton_->add_spoke(spoke);

    for (EdgeWPtr edge_w : new_vertex->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        Hds_utils::get_sheet(edge)->add_node(node);
        Hds_utils::get_sheet(edge)->add_spoke(spoke);
      }
    }

    CGAL_postcondition(spoke->sheets().size() == 3);
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ new_vertex }};
    for (EdgeWPtr we : new_vertex->edges()) {
      post_op_edges_.insert(EdgeSPtr(we.lock()));
    }
    for (FacetWPtr wf : new_vertex->facets()) {
      post_op_facets_.insert(wf.lock());
    }
    CGAL_postcondition(post_op_vertices_.size() == 1 && post_op_edges_.size() == 3 && post_op_facets_.size() == 3);

    // faces are combinatorially smaller so nothing from unmodified vertices
    post_op_vertices_VV_ = {{ new_vertex }};

    post_op_vertices_pierce_ = {{ new_vertex}};

    // faces are getting smaller so no need to check unmodified edges
    post_op_edges_edgesplit_ = post_op_edges_;
    CGAL_postcondition(post_op_edges_edgesplit_.size() == 3);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_dbl_edge_merge_event(const Dbl_edge_merge_event_sptr& event,
                                           const std::optional<FT>& /*time_future_bound*/,
                                           const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#######  Handle Dbl Edge Event  ########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge_11 = event->get_edge_11();
    EdgeSPtr edge_12 = event->get_edge_12();
    EdgeSPtr edge_21 = event->get_edge_21();
    EdgeSPtr edge_22 = event->get_edge_22();

    std::array<VertexSPtr, 4> vertices = event->get_vertices();
    std::array<EdgeSPtr, 4> edges = event->get_edges();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    for (unsigned int i = 0; i < 4; ++i) {
      Hds_utils::get_spoke(vertices[i])->close_spoke(node);
    }
    for (unsigned int i = 0; i < 4; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }

    Hds_utils::get_sheet(edge_11)->add_node(node);
    Hds_utils::get_sheet(edge_21)->add_node(node);
    // no need for _2 because we merge sheets

    merge_sheets(edge_11, edge_12);
    merge_sheets(edge_21, edge_22);
#endif

    for (unsigned int i = 0; i < 4; ++i) {
      EdgeSPtr edge = edges[i];
      edge->get_facet_L()->remove_edge(edge);
      edge->get_facet_R()->remove_edge(edge);
      polyhedron->remove_edge(edge);
    }

    if (edge_11->target() == vertices[0]) {
      if (edge_12->source() == vertices[2]) {
        edge_11->replace_vertex_tgt(edge_12->target());
      } else {
        edge_11->replace_vertex_tgt(edge_12->source());
      }
    } else {
      if (edge_12->source() == vertices[2]) {
        edge_11->replace_vertex_src(edge_12->target());
      } else {
        edge_11->replace_vertex_src(edge_12->source());
      }
    }
    edge_12->get_facet_L()->remove_edge(edge_12);
    edge_12->get_facet_R()->remove_edge(edge_12);
    polyhedron->remove_edge(edge_12);
    if (edge_21->target() == vertices[1]) {
      if (edge_22->source() == vertices[3]) {
        edge_21->replace_vertex_tgt(edge_22->target());
      } else {
        edge_21->replace_vertex_tgt(edge_22->source());
      }
    } else {
      if (edge_22->source() == vertices[3]) {
        edge_21->replace_vertex_src(edge_22->target());
      } else {
        edge_21->replace_vertex_src(edge_22->source());
      }
    }
    edge_22->get_facet_L()->remove_edge(edge_22);
    edge_22->get_facet_R()->remove_edge(edge_22);
    polyhedron->remove_edge(edge_22);
    for (unsigned int i = 0; i < 4; ++i) {
      VertexSPtr vertex = vertices[i];
      for (auto it_f = vertex->facets().begin(); it_f != vertex->facets().end(); ) { // no C++11
        FacetWPtr facet_wptr = *it_f++;
        if (FacetSPtr facet = facet_wptr.lock()) {
          facet->remove_vertex(vertex);
        }
      }
      polyhedron->remove_vertex(vertex);
    }

    // Gather relevant elements for local queue updates
    post_op_vertices_.clear();
    post_op_edges_ = {{ edge_11, edge_21 }};
    post_op_facets_ = {{ edge_11->get_facet_L(),
                         edge_11->get_facet_R(),
                         edge_21->get_facet_L(),
                         edge_21->get_facet_R() }};
    CGAL_postcondition(post_op_vertices_.empty() && post_op_edges_.size() == 2 && post_op_facets_.size() == 4);

    // faces are combinatorially smaller so nothing from unmodified vertices
    post_op_vertices_VV_.clear();

    // no new vertices & only reducing the size of facets so no edge disconnection
    post_op_vertices_pierce_.clear();

    post_op_edges_edgesplit_.clear();

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_dbl_triangle_event(const Dbl_triangle_event_sptr& event,
                                         const std::optional<FT>& /*time_future_bound*/,
                                         const PolyhedronSPtr& polyhedron) {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#####  Handle Dbl Triangle Event  ######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge = event->get_edge();

    std::array<VertexSPtr, 4> vertices = event->get_vertices();
    std::array<EdgeSPtr, 5> edges = event->get_edges();

    FacetSPtr facet_l = edge->get_facet_L();
    FacetSPtr facet_r = edge->get_facet_R();
    VertexSPtr vertex_l = edge->next(facet_l)->tgt(facet_l);
    VertexSPtr vertex_r = edge->next(facet_r)->tgt(facet_r);
    EdgeSPtr edge_l = edge->next(facet_l);
    FacetSPtr facet_ll = edge_l->other(facet_l);
    edge_l = edge_l->prev(facet_ll);
    EdgeSPtr edge_r = edge->next(facet_r);
    FacetSPtr facet_rr = edge_r->other(facet_r);
    edge_r = edge_r->prev(facet_rr);

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    for (unsigned int i = 0; i < 4; ++i) {
      Hds_utils::get_spoke(vertices[i])->close_spoke(node);
    }
    for (unsigned int i = 0; i < 5; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }

    Hds_utils::get_sheet(edge_l)->add_node(node);

    merge_sheets(edge_l, edge_r);
#endif

    if (facet_l->edges().size() == 3) {
      polyhedron->remove_facet(facet_l);
    }
    if (facet_r->edges().size() == 3) {
      polyhedron->remove_facet(facet_r);
    }
    for (unsigned int i = 0; i < 5; ++i) {
      EdgeSPtr edge = edges[i];
      if (edge->get_facet_L()) {
        edge->get_facet_L()->remove_edge(edge);
      }
      if (edge->get_facet_R()) {
        edge->get_facet_R()->remove_edge(edge);
      }
      polyhedron->remove_edge(edge);
    }

    if (edge_l->source() == vertex_l) {
      if (edge_r->target() == vertex_r) {
        edge_l->replace_vertex_src(edge_r->source());
      } else {
        edge_l->replace_vertex_src(edge_r->target());
      }
    } else {
      if (edge_r->target() == vertex_r) {
        edge_l->replace_vertex_tgt(edge_r->source());
      } else {
        edge_l->replace_vertex_tgt(edge_r->target());
      }
    }
    edge_r->get_facet_L()->remove_edge(edge_r);
    edge_r->get_facet_R()->remove_edge(edge_r);
    polyhedron->remove_edge(edge_r);

    for (unsigned int i = 0; i < 4; ++i) {
      VertexSPtr vertex = vertices[i];
      for (auto it_f = vertex->facets().begin(); it_f != vertex->facets().end(); ) { // no C++11
        FacetWPtr facet_wptr = *it_f++;
        if (FacetSPtr facet = facet_wptr.lock()) {
          facet->remove_vertex(vertex);
        }
      }
      polyhedron->remove_vertex(vertex);
    }

    // Gather relevant elements for local queue updates
    post_op_vertices_.clear();
    post_op_edges_ = {{ edge_l }};
    post_op_facets_ = {{ facet_ll, facet_rr }};
    CGAL_postcondition(post_op_vertices_.empty() && post_op_edges_.size() == 1 && post_op_facets_.size() == 2);

    // faces are combinatorially smaller so nothing from unmodified vertices
    post_op_vertices_VV_.clear();

    // no new vertices & only reducing the size of facets so no edge disconnection
    post_op_vertices_pierce_.clear();

    // faces are getting smaller so no need to check unmodified edges
    post_op_edges_edgesplit_ = {{ edge_l }};

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_tetrahedron_event(const Tetrahedron_event_sptr& event,
                                        const std::optional<FT>& /*time_future_bound*/,
                                        const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "######  Handle Tetrahedron Event  ######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    std::array<VertexSPtr, 4> vertices = event->get_vertices();
    std::array<EdgeSPtr, 6> edges = event->get_edges();
    std::array<FacetSPtr, 4> facets = event->get_facets();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    for (unsigned int i = 0; i < 4; ++i) {
      Hds_utils::get_spoke(vertices[i])->close_spoke(node);
    }
    for (unsigned int i = 0; i < 6; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }
#endif

    for (unsigned int i = 0; i < 4; ++i) {
      if (facets[i]->vertices().size() == 3) {
        polyhedron->remove_facet(facets[i]);
      }
    }
    for (unsigned int i = 0; i < 6; ++i) {
      EdgeSPtr edge = edges[i];
      if (edge->get_facet_L()) {
        edge->get_facet_L()->remove_edge(edge);
      }
      if (edge->get_facet_R()) {
        edge->get_facet_R()->remove_edge(edge);
      }
      polyhedron->remove_edge(edge);
    }
    for (unsigned int i = 0; i < 4; ++i) {
      VertexSPtr vertex = vertices[i];
      for (auto it_f = vertex->facets().begin(); it_f != vertex->facets().end(); ) { // no C++11
        FacetWPtr facet_wptr = *it_f++;
        if (FacetSPtr facet = facet_wptr.lock()) {
          facet->remove_vertex(vertex);
        }
      }
      polyhedron->remove_vertex(vertex);
    }

    // Gather relevant elements for local queue updates
    post_op_vertices_.clear();
    post_op_edges_.clear();
    post_op_facets_.clear();
    CGAL_postcondition(post_op_vertices_.empty() && post_op_edges_.empty() && post_op_facets_.empty());

    // no new vertices & only reducing the size of facets so no edge disconnection
    post_op_vertices_VV_.clear();
    post_op_vertices_pierce_.clear();
    post_op_edges_edgesplit_.clear();

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  template <typename VertexEvent>
  static bool is_event_point_on_edge(const VertexEvent& event,
                                     const EdgeSPtr& edge)
  {
    // check if the crash point is on the edge
    const Point_3& p = event->point();
    const FT& event_time = event->time();
    const Point_3 s = Transformation::offset_point_from_base(edge->source(), event_time);
    const Point_3 t = Transformation::offset_point_from_base(edge->target(), event_time);
    CGAL_assertion(CGAL::collinear(s, p, t));
    return CGAL::collinear_are_strictly_ordered_along_line(s, p, t);
  };

  Event_status handle_generic_vertex_event(const Generic_vertex_event_sptr& event,
                                           const std::optional<FT>& time_future_bound,
                                           const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "####  Handle Generic Vertex Event  #####");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();
    CGAL_SS3_DEBUG_SPTR(vertex_1);
    CGAL_SS3_DEBUG_SPTR(vertex_2);
    CGAL_precondition(vertex_1 != vertex_2 && facet_1 != facet_2);

    EdgeSPtr edge_merge_1, edge_11, edge_12;
    EdgeSPtr edge_merge_2, edge_21, edge_22;
    identify_incident_edges(vertex_1, facet_1, facet_2, edge_merge_1, edge_11, edge_12);
    identify_incident_edges(vertex_2, facet_1, facet_2, edge_merge_2, edge_21, edge_22);

    // The third facet at each vertex
    const FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    const FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);
    // vertex_1 and vertex_2 share exactly two facets
    CGAL_assertion(facet_1b != facet_2b);

    // determines which specialized event the generic vertex event supported by (vertex_1,
    // vertex_2, facet_1, facet_2) resolves into.

    bool is_split_merge_event = false;
    std::list<EdgeSPtr> common_edges = facet_1b->find_edges(facet_2b);
    for (const EdgeSPtr& edge : common_edges) {
      if (is_event_point_on_edge(event, edge)) {
        CGAL_SS3_CORE_TRACE_V(16, "Generic vertex event is a split-merge event");
        is_split_merge_event = true;
        break;
      }
    }

    auto initialize_specialized_event = [](const Generic_vertex_event_sptr& event,
                                           auto& specialized_event)
    {
      specialized_event->set_id(event->id());
      specialized_event->set_time(event->time());
      specialized_event->set_point(event->point());
      specialized_event->set_vertex_1(event->get_vertex_1());
      specialized_event->set_vertex_2(event->get_vertex_2());
      specialized_event->set_facet_1(event->get_facet_1());
      specialized_event->set_facet_2(event->get_facet_2());
    };

    if (is_split_merge_event) {
      // facet_1b and facet_2b are adjacent and the event point is interior to the edge they share,
      // which must be split while edge_merge_1 and edge_merge_2 merge.
      Split_merge_event_sptr split_merge_event = Split_merge_event::create();
      initialize_specialized_event(event, split_merge_event);
      return handle_split_merge_event(split_merge_event, time_future_bound, polyhedron);
    } else {
      // probably could:
      // - simplify both tests to just checking if
      //     edge_11->next(vertex_1) == edge_12 and edge_21->next(vertex_2) == edge_22
      // - early exit on is_vertex_event == true
      // but those tests are very cheap and it's clearer that way.

      const bool is_vertex_event =
        ((edge_11->next(vertex_1) == edge_12 && edge_22->next(vertex_2) == edge_21) ||
        (edge_12->next(vertex_1) == edge_11 && edge_21->next(vertex_2) == edge_22));

      const bool is_flip_vertex_event =
        (edge_12->next(vertex_1) == edge_11 && edge_22->next(vertex_2) == edge_21);

      CGAL_SS3_CORE_TRACE_V(3, "is_vertex_event: " << is_vertex_event);
      CGAL_SS3_CORE_TRACE_V(3, "is_flip_vertex_event: " << is_flip_vertex_event);

      CGAL_assertion(int(is_vertex_event) + int(is_flip_vertex_event) == 1);

      if (is_vertex_event) {
        // facet_1b and facet_2b are not adjacent, and the edges rotate in opposite senses
        // around vertex_1 and vertex_2: the two vertices merge.
        Vertex_event_sptr vertex_event = Vertex_event::create();
        initialize_specialized_event(event, vertex_event);
        return handle_vertex_event(vertex_event, time_future_bound, polyhedron);
      } else {
        // facet_1b and facet_2b are not adjacent, and the edges rotate in the same sense
        // around vertex_1 and vertex_2: the two vertices flip.
        Flip_vertex_event_sptr flip_vertex_event = Flip_vertex_event::create();
        initialize_specialized_event(event, flip_vertex_event);
        return handle_flip_vertex_event(flip_vertex_event, time_future_bound, polyhedron);
      }
    }
  }

  Event_status handle_vertex_event(const Vertex_event_sptr& event,
                                   const std::optional<FT>& time_future_bound,
                                   const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "########  Handle Vertex Event  #########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

    EdgeSPtr edge_tomerge_1 = EdgeSPtr();
    EdgeSPtr edge_11 = EdgeSPtr();
    EdgeSPtr edge_12 = EdgeSPtr();
    EdgeSPtr edge_tomerge_2 = EdgeSPtr();
    EdgeSPtr edge_21 = EdgeSPtr();
    EdgeSPtr edge_22 = EdgeSPtr();
    for (EdgeWPtr edge_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_tomerge_1 = edge;
          continue;
        }
        if (edge->get_facet_L() == facet_1 || edge->get_facet_R() == facet_1) {
          edge_11 = edge;
        }
        if (edge->get_facet_L() == facet_2 || edge->get_facet_R() == facet_2) {
          edge_12 = edge;
        }
      }
    }
    for (EdgeWPtr edge_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_tomerge_2 = edge;
          continue;
        }
        if (edge->get_facet_L() == facet_1 || edge->get_facet_R() == facet_1) {
          edge_21 = edge;
        }
        if (edge->get_facet_L() == facet_2 || edge->get_facet_R() == facet_2) {
          edge_22 = edge;
        }
      }
    }
    FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    Hds_utils::get_spoke(vertex_1)->close_spoke(node);
    Hds_utils::get_spoke(vertex_2)->close_spoke(node);

    Hds_utils::get_sheet(edge_11)->add_node(node);
    Hds_utils::get_sheet(edge_12)->add_node(node);
    Hds_utils::get_sheet(edge_21)->add_node(node);
    Hds_utils::get_sheet(edge_22)->add_node(node);

    Hds_utils::get_sheet(edge_tomerge_1)->add_node(node);
    // no need it to edge_tomerge_2's sheet because that sheet gets merged with edge_tomerge_1's

    merge_sheets(edge_tomerge_1, edge_tomerge_2);
#endif

    if (edge_tomerge_1->source() == vertex_1) {
      if (edge_tomerge_2->source() == vertex_2) {
        edge_tomerge_1->replace_vertex_src(edge_tomerge_2->target());
      } else {
        edge_tomerge_1->replace_vertex_src(edge_tomerge_2->source());
      }
    } else {
      if (edge_tomerge_2->source() == vertex_2) {
        edge_tomerge_1->replace_vertex_tgt(edge_tomerge_2->target());
      } else {
        edge_tomerge_1->replace_vertex_tgt(edge_tomerge_2->source());
      }
    }
    facet_1->remove_vertex(vertex_2);
    facet_2->remove_vertex(vertex_1);
    facet_1b->add_vertex(vertex_2);
    facet_2b->add_vertex(vertex_1);
    edge_tomerge_2->replace_vertex_src(vertex_1);
    edge_tomerge_2->replace_vertex_tgt(vertex_2);
    edge_tomerge_2->replace_facet_L(facet_1b);
    edge_tomerge_2->replace_facet_R(facet_2b);
    if (edge_12->source() == vertex_1) {
      edge_12->replace_vertex_src(vertex_2);
    } else {
      edge_12->replace_vertex_tgt(vertex_2);
    }
    if (edge_21->source() == vertex_2) {
      edge_21->replace_vertex_src(vertex_1);
    } else {
      edge_21->replace_vertex_tgt(vertex_1);
    }

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex_1, std::nullopt);
      Hds_utils::set_final_point(vertex_2, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    clear_sheet(edge_tomerge_2);

    Hds_utils::set_node(vertex_1, node);
    Hds_utils::set_node(vertex_2, node);

    SpokeSPtr spoke_1 = create_spoke(vertex_1);
    skeleton_->add_spoke(spoke_1);
    SpokeSPtr spoke_2 = create_spoke(vertex_2);
    skeleton_->add_spoke(spoke_2);

    Hds_utils::get_sheet(edge_11)->add_spoke(spoke_1);
    Hds_utils::get_sheet(edge_21)->add_spoke(spoke_1);
    Hds_utils::get_sheet(edge_12)->add_spoke(spoke_2);
    Hds_utils::get_sheet(edge_22)->add_spoke(spoke_2);

    SheetSPtr sheet = create_sheet(edge_tomerge_2);
    skeleton_->add_sheet(sheet);

    CGAL_postcondition(spoke_1->sheets().size() == 3);
    CGAL_postcondition(spoke_2->sheets().size() == 3);
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex_1, vertex_2 }};
    post_op_edges_ = {{ edge_tomerge_1, edge_12, edge_21, edge_tomerge_2, edge_11, edge_22 }};
    for (FacetWPtr wf : vertex_1->facets()) { post_op_facets_.insert(wf.lock()); }
    for (FacetWPtr wf : vertex_2->facets()) { post_op_facets_.insert(wf.lock()); }
    CGAL_postcondition(post_op_vertices_.size() == 2 && post_op_edges_.size() == 6 && post_op_facets_.size() == 4);

    // facets incident to 'edge_merge_2' have grown
    post_op_vertices_VV_ = {{ vertex_1, vertex_2 }};
    post_op_vertices_VV_.insert(vertex_1->prev(facet_1b));
    post_op_vertices_VV_.insert(vertex_2->next(facet_1b));
    // post_op_vertices_VV_.insert(vertex_1->next(facet_2b)); redundant?
    // post_op_vertices_VV_.insert(vertex_2->prev(facet_2b));

    // probably could improve this but _vertex events are rare_, so we are rarely
    // looking for new pierce events after a vertex event so it doesn't matter much
    for (const EdgeSPtr& poe : post_op_edges_) {
      post_op_vertices_pierce_.insert(poe->source());
      post_op_vertices_pierce_.insert(poe->target());
    }

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_flip_vertex_event(const Flip_vertex_event_sptr& event,
                                        const std::optional<FT>& time_future_bound,
                                        const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "######  Handle Flip Vertex Event  ######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    Hds_utils::get_spoke(vertex_1)->close_spoke(node);
    Hds_utils::get_spoke(vertex_2)->close_spoke(node);

    for (VertexSPtr vertex : { vertex_1, vertex_2 }) {
      for (EdgeWPtr edge_w : vertex->edges()) {
        if (EdgeSPtr edge = edge_w.lock()) {
          Hds_utils::get_sheet(edge)->add_node(node);
        }
      }
    }
#endif

    EdgeSPtr edge_1;
    for (EdgeWPtr edge_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_1 = edge;
          break;
        }
      }
    }
    EdgeSPtr edge_2;
    for (EdgeWPtr edge_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_2 = edge;
          break;
        }
      }
    }

    if (edge_1->source() == vertex_1) {
      edge_1->replace_vertex_src(vertex_2);
    } else if (edge_1->target() == vertex_1) {
      edge_1->replace_vertex_tgt(vertex_2);
    }
    if (edge_2->source() == vertex_2) {
      edge_2->replace_vertex_src(vertex_1);
    } else if (edge_2->target() == vertex_2) {
      edge_2->replace_vertex_tgt(vertex_1);
    }

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex_1, std::nullopt);
      Hds_utils::set_final_point(vertex_2, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    Hds_utils::set_node(vertex_1, node);
    Hds_utils::set_node(vertex_2, node);

    SpokeSPtr spoke_1 = create_spoke(vertex_1);
    skeleton_->add_spoke(spoke_1);
    SpokeSPtr spoke_2 = create_spoke(vertex_2);
    skeleton_->add_spoke(spoke_2);

    for (VertexSPtr vertex : { vertex_1, vertex_2 }) {
      for (EdgeWPtr edge_w : vertex->edges()) {
        if (EdgeSPtr edge = edge_w.lock()) {
          Hds_utils::get_sheet(edge)->add_spoke(Hds_utils::get_spoke(vertex));
        }
      }
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex_1, vertex_2 }};
    for (EdgeWPtr we : vertex_1->edges()) { post_op_edges_.insert(EdgeSPtr(we.lock())); }
    for (EdgeWPtr we : vertex_2->edges()) { post_op_edges_.insert(EdgeSPtr(we.lock())); }
    for (FacetWPtr wf : vertex_1->facets()) { post_op_facets_.insert(wf.lock()); }
    for (FacetWPtr wf : vertex_2->facets()) { post_op_facets_.insert(wf.lock()); }
    CGAL_postcondition(post_op_vertices_.size() == 2 && post_op_edges_.size() == 6 && post_op_facets_.size() == 4);

    // facets did not grow combinatorially
    post_op_vertices_VV_ = {{ vertex_1, vertex_2 }};

    // probably could improve this but flip vertex events are uncommon, so we are rarely
    // looking for new pierce events after a vertex event, and it does not matter much
    for (const EdgeSPtr& poe : post_op_edges_) {
      post_op_vertices_pierce_.insert(poe->source());
      post_op_vertices_pierce_.insert(poe->target());
    }

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_surface_event(const Surface_event_sptr& event,
                                    const std::optional<FT>& time_future_bound,
                                    const PolyhedronSPtr& polyhedron)
{
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "#######  Handle Surface Event  #########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();
    const Point_3& point = event->point();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();
    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    VertexSPtr vertex = VertexSPtr();
    EdgeSPtr edge_b1 = EdgeSPtr();
    EdgeSPtr edge_b2 = EdgeSPtr();
    if (edge_2->get_facet_L() == facet_1_src) {
      vertex = edge_1->source();
      edge_b1 = edge_1->prev(edge_1->get_facet_L());
      edge_b2 = edge_1->next(edge_1->get_facet_R());
    } else if (edge_2->get_facet_R() == facet_1_src) {
      vertex = edge_1->source();
      edge_b1 = edge_1->next(edge_1->get_facet_R());
      edge_b2 = edge_1->prev(edge_1->get_facet_L());
    } else if (edge_2->get_facet_L() == facet_1_tgt) {
      vertex = edge_1->target();
      edge_b1 = edge_1->prev(edge_1->get_facet_R());
      edge_b2 = edge_1->next(edge_1->get_facet_L());
    } else if (edge_2->get_facet_R() == facet_1_tgt) {
      vertex = edge_1->target();
      edge_b1 = edge_1->next(edge_1->get_facet_L());
      edge_b2 = edge_1->prev(edge_1->get_facet_R());
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(point);
    skeleton_->add_node(node);

    if (facet_1_src == edge_2->get_facet_L() || facet_1_src == edge_2->get_facet_R()) {
      Hds_utils::get_spoke(edge_1->source())->close_spoke(node);
    }
    if (facet_1_tgt == edge_2->get_facet_L() || facet_1_tgt == edge_2->get_facet_R()) {
      Hds_utils::get_spoke(edge_1->target())->close_spoke(node);
    }

    for (EdgeWPtr edge_w : vertex->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        Hds_utils::get_sheet(edge)->add_node(node);
      }
    }

    Hds_utils::get_sheet(edge_2)->add_node(node);
#endif

    VertexSPtr vertex_21 = Vertex::create(point);
    VertexSPtr vertex_22 = Vertex::create(point);
    Skeleton_vertex_data::create(vertex_21);
    Skeleton_vertex_data::create(vertex_22);
    polyhedron->add_vertex(vertex_21);
    polyhedron->add_vertex(vertex_22);
    if (edge_b1->source() == vertex) {
      edge_b1->replace_vertex_src(vertex_21);
    } else if (edge_b1->target() == vertex) {
      edge_b1->replace_vertex_tgt(vertex_21);
    }
    if (edge_b2->source() == vertex) {
      edge_b2->replace_vertex_src(vertex_22);
    } else if (edge_b2->target() == vertex) {
      edge_b2->replace_vertex_tgt(vertex_22);
    }
    edge_b1->get_facet_L()->add_vertex(vertex_21);
    edge_b1->get_facet_R()->add_vertex(vertex_21);
    edge_b2->get_facet_L()->add_vertex(vertex_22);
    edge_b2->get_facet_R()->add_vertex(vertex_22);

    EdgeSPtr edge_tmp = edge_2->split(vertex);
    EdgeSPtr edge_21 = edge_2->split(vertex_21);
    EdgeSPtr edge_22 = edge_tmp;
    edge_tmp = edge_22->split(vertex_22);

    Skeleton_edge_data::create(edge_tmp);
    Skeleton_edge_data::create(edge_21);
    Skeleton_edge_data::create(edge_22);

    if (edge_2->get_facet_L() == facet_1_src ||
        edge_2->get_facet_L() == facet_1_tgt) {
      edge_2->get_facet_L()->remove_vertex(vertex);
      if (vertex == edge_1->source()) {
        edge_21->replace_facet_L(edge_1->get_facet_L());
        edge_22->replace_facet_L(edge_1->get_facet_R());
      } else if (vertex == edge_1->target()) {
        edge_21->replace_facet_L(edge_1->get_facet_R());
        edge_22->replace_facet_L(edge_1->get_facet_L());
      }
    } else {
      edge_2->get_facet_R()->remove_vertex(vertex);
      if (vertex == edge_1->source()) {
        edge_21->replace_facet_R(edge_1->get_facet_R());
        edge_22->replace_facet_R(edge_1->get_facet_L());
      } else if (vertex == edge_1->target()) {
        edge_21->replace_facet_R(edge_1->get_facet_L());
        edge_22->replace_facet_R(edge_1->get_facet_R());
      }
    }

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex, std::nullopt);
      Hds_utils::set_final_point(vertex_21, std::nullopt);
      Hds_utils::set_final_point(vertex_22, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    set_sheet(edge_tmp, Hds_utils::get_sheet(edge_2));

    Hds_utils::set_node(vertex, node);
    SpokeSPtr spoke = create_spoke(vertex);
    skeleton_->add_spoke(spoke);
    Hds_utils::get_sheet(edge_1)->add_spoke(spoke); // other 2 sheets are edge_21/edge_22's, created below

    Hds_utils::set_node(vertex_21, node);
    SpokeSPtr spoke_21 = create_spoke(vertex_21);
    skeleton_->add_spoke(spoke_21);
    Hds_utils::get_sheet(edge_b1)->add_spoke(spoke_21);
    Hds_utils::get_sheet(edge_2)->add_spoke(spoke_21); // third sheet is edge_21's, created below

    Hds_utils::set_node(vertex_22, node);
    SpokeSPtr spoke_22 = create_spoke(vertex_22);
    skeleton_->add_spoke(spoke_22);
    Hds_utils::get_sheet(edge_b2)->add_spoke(spoke_22);
    Hds_utils::get_sheet(edge_tmp)->add_spoke(spoke_22); // third sheet is edge_22's, created below

    SheetSPtr sheet_21 = create_sheet(edge_21);
    skeleton_->add_sheet(sheet_21);

    SheetSPtr sheet_22 = create_sheet(edge_22);
    skeleton_->add_sheet(sheet_22);
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex, vertex_21, vertex_22 }};
    for (const VertexSPtr& v : post_op_vertices_) {
      for (EdgeWPtr edge_w : v->edges()) {
        if (EdgeSPtr edge = edge_w.lock()) {
          post_op_edges_.insert(edge);
        }
      }
    }

    post_op_facets_ = {{ edge_1->get_facet_L(), edge_1->get_facet_R(),
                         edge_2->get_facet_L(), edge_2->get_facet_R() }};

    post_op_vertices_VV_ = {{ vertex, vertex_21, vertex_22 }};
    for (const VertexSPtr& v : { vertex, vertex_21, vertex_22 }) {
      for (EdgeWPtr we : v->edges()) {
        EdgeSPtr e = we.lock();
        post_op_vertices_VV_.insert(e->other(v));
      }
    }

    CGAL_postcondition(post_op_vertices_.size() == 3 &&
                       post_op_edges_.size() == 7 &&
                       post_op_facets_.size() == 4);

    // @speed the vertex at the top of the wavefront-reflex edge is not a modified vertex, so the only
    // event that could appear is with the facet it just go disconnected from (i.e.,
    // edge_2->other_face)?
    post_op_vertices_pierce_ = {{ edge_1->source(), edge_1->target(), vertex_21, vertex_22 }};
    CGAL_postcondition(post_op_vertices_pierce_.size() == 4);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_polyhedron_split_event(const Polyhedron_split_event_sptr& event,
                                             const std::optional<FT>& time_future_bound,
                                             const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "####  Handle Polyhedron Split Event  ###");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();
    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    VertexSPtr vertex_l = VertexSPtr();
    VertexSPtr vertex_r = VertexSPtr();
    if (edge_2->get_facet_L() == facet_1_src &&
        edge_2->get_facet_R() == facet_1_tgt) {
      vertex_l = edge_1->source();
      vertex_r = edge_1->target();
    }
    if (edge_2->get_facet_L() == facet_1_tgt &&
        edge_2->get_facet_R() == facet_1_src) {
      vertex_l = edge_1->target();
      vertex_r = edge_1->source();
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    if (facet_1_src == edge_2->get_facet_L() || facet_1_src == edge_2->get_facet_R()) {
      Hds_utils::get_spoke(edge_1->source())->close_spoke(node);
    }
    if (facet_1_tgt == edge_2->get_facet_L() || facet_1_tgt == edge_2->get_facet_R()) {
      Hds_utils::get_spoke(edge_1->target())->close_spoke(node);
    }

    std::array<EdgeSPtr, 4> edges;
    edges[0] = edge_1->next(vertex_l);
    edges[1] = edges[0]->next(vertex_l);
    edges[2] = edge_1->next(vertex_r);
    edges[3] = edges[2]->next(vertex_r);

    Hds_utils::get_sheet(edge_1)->add_node(node);
    for (int i = 0; i < 4; ++i) {
      Hds_utils::get_sheet(edges[i])->add_node(node);
    }
    Hds_utils::get_sheet(edge_2)->add_node(node);
#endif

    EdgeSPtr edge_22;
    if (edge_2->get_facet_L() == facet_1_src &&
        edge_2->get_facet_R() == facet_1_tgt) {
      EdgeSPtr edge_l = edge_1->prev(edge_1->target());
      if (edge_l->source() == vertex_r) {
        edge_l->replace_vertex_src(vertex_l);
      } else if (edge_l->target() == vertex_r) {
        edge_l->replace_vertex_tgt(vertex_l);
      }
      EdgeSPtr edge_r = edge_1->prev(edge_1->source());
      if (edge_r->source() == vertex_l) {
        edge_r->replace_vertex_src(vertex_r);
      } else if (edge_r->target() == vertex_l) {
        edge_r->replace_vertex_tgt(vertex_r);
      }

      edge_1->get_facet_R()->remove_vertex(vertex_l);
      edge_2->get_facet_R()->add_vertex(vertex_l);
      edge_1->get_facet_L()->remove_vertex(vertex_r);
      edge_2->get_facet_L()->add_vertex(vertex_r);

      edge_22 = edge_1;
      edge_22->replace_vertex_tgt(edge_2->target());
      edge_2->replace_vertex_tgt(vertex_l);
      edge_22->replace_vertex_src(vertex_r);

      edge_22->replace_facet_L(edge_2->get_facet_L());
      edge_22->replace_facet_R(edge_2->get_facet_R());
    }
    // @todo just else it...
    if (edge_2->get_facet_L() == facet_1_tgt &&
        edge_2->get_facet_R() == facet_1_src) {
      vertex_l = edge_1->target();
      vertex_r = edge_1->source();

      EdgeSPtr edge_l = edge_1->next(edge_1->source());
      if (edge_l->source() == vertex_r) {
        edge_l->replace_vertex_src(vertex_l);
      } else if (edge_l->target() == vertex_r) {
        edge_l->replace_vertex_tgt(vertex_l);
      }
      EdgeSPtr edge_r = edge_1->next(edge_1->target());
      if (edge_r->source() == vertex_l) {
        edge_r->replace_vertex_src(vertex_r);
      } else if (edge_r->target() == vertex_l) {
        edge_r->replace_vertex_tgt(vertex_r);
      }

      edge_1->get_facet_R()->remove_vertex(vertex_l);
      edge_2->get_facet_R()->add_vertex(vertex_l);
      edge_1->get_facet_L()->remove_vertex(vertex_r);
      edge_2->get_facet_L()->add_vertex(vertex_r);

      edge_22 = edge_1;
      edge_22->replace_vertex_tgt(edge_2->target());
      edge_2->replace_vertex_tgt(vertex_r);
      edge_22->replace_vertex_src(vertex_l);

      edge_22->replace_facet_L(edge_2->get_facet_L());
      edge_22->replace_facet_R(edge_2->get_facet_R());
    }

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex_l, std::nullopt);
      Hds_utils::set_final_point(vertex_r, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    Hds_utils::set_node(vertex_l, node);
    Hds_utils::set_node(vertex_r, node);

    SpokeSPtr spoke_l = create_spoke(vertex_l);
    skeleton_->add_spoke(spoke_l);
    SpokeSPtr spoke_r = create_spoke(vertex_r);
    skeleton_->add_spoke(spoke_r);

    set_sheet(edge_22, Hds_utils::get_sheet(edge_2));

    Hds_utils::get_sheet(edge_2)->add_spoke(spoke_l);
    Hds_utils::get_sheet(edge_2)->add_spoke(spoke_r);

    for (EdgeWPtr edge_w : vertex_l->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        if (Hds_utils::get_sheet(edge) != Hds_utils::get_sheet(edge_2)) {
          Hds_utils::get_sheet(edge)->add_spoke(spoke_l);
        }
      }
    }

    for (EdgeWPtr edge_w : vertex_r->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        if (Hds_utils::get_sheet(edge) != Hds_utils::get_sheet(edge_2)) {
          Hds_utils::get_sheet(edge)->add_spoke(spoke_r);
        }
      }
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex_l, vertex_r }};
    for (const VertexSPtr& v : post_op_vertices_) {
      for (EdgeWPtr we : v->edges()) {
        post_op_edges_.insert(EdgeSPtr(we.lock()));
      }
    }
    for (FacetWPtr wf : vertex_l->facets()) { post_op_facets_.insert(wf.lock()); }
    for (FacetWPtr wf : vertex_r->facets()) { post_op_facets_.insert(wf.lock()); }
    CGAL_postcondition(post_op_vertices_.size() == 2 && post_op_edges_.size() == 6 && post_op_facets_.size() == 4);

    post_op_vertices_VV_ = {{ vertex_l, vertex_r }};

    // probably could improve this but flip vertex events are rare_, so we are rarely
    // looking for new pierce events after a vertex event so it doesn't matter much
    post_op_vertices_pierce_ = {{ vertex_l, vertex_r }};

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_split_merge_event(const Split_merge_event_sptr& event,
                                        const std::optional<FT>& time_future_bound,
                                        const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "######  Handle Split Merge Event  ######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();

    shit_to_event_time(polyhedron, event_time);

    const VertexSPtr& vertex_1 = event->get_vertex_1();
    const VertexSPtr& vertex_2 = event->get_vertex_2();
    const FacetSPtr& facet_1 = event->get_facet_1();
    const FacetSPtr& facet_2 = event->get_facet_2();

    EdgeSPtr edge_tomerge_1 = EdgeSPtr();
    EdgeSPtr edge_11 = EdgeSPtr();
    EdgeSPtr edge_12 = EdgeSPtr();
    EdgeSPtr edge_tomerge_2 = EdgeSPtr();
    EdgeSPtr edge_21 = EdgeSPtr();
    EdgeSPtr edge_22 = EdgeSPtr();
    for (EdgeWPtr edge_wptr : vertex_1->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_tomerge_1 = edge;
          continue;
        }
        if (edge->get_facet_L() == facet_1 || edge->get_facet_R() == facet_1) {
          edge_11 = edge;
        }
        if (edge->get_facet_L() == facet_2 || edge->get_facet_R() == facet_2) {
          edge_12 = edge;
        }
      }
    }
    for (EdgeWPtr edge_wptr : vertex_2->edges()) {
      if (EdgeSPtr edge = edge_wptr.lock()) {
        if ((edge->get_facet_L() == facet_1 && edge->get_facet_R() == facet_2) ||
            (edge->get_facet_L() == facet_2 && edge->get_facet_R() == facet_1)) {
          edge_tomerge_2 = edge;
          continue;
        }
        if (edge->get_facet_L() == facet_1 || edge->get_facet_R() == facet_1) {
          edge_21 = edge;
        }
        if (edge->get_facet_L() == facet_2 || edge->get_facet_R() == facet_2) {
          edge_22 = edge;
        }
      }
    }
    FacetSPtr facet_1b = get_third_facet(vertex_1, facet_1, facet_2);
    FacetSPtr facet_2b = get_third_facet(vertex_2, facet_1, facet_2);

    EdgeSPtr edge_to_split = EdgeSPtr();
    std::list<EdgeSPtr> common_edges = facet_1b->find_edges(facet_2b);
    for (const EdgeSPtr& edge : common_edges) {
      if (is_event_point_on_edge(event, edge)) {
        edge_to_split = edge;
        break;
      }
    }
    CGAL_SS3_DEBUG_SPTR(edge_to_split);

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(event->point());
    skeleton_->add_node(node);

    Hds_utils::get_spoke(vertex_1)->close_spoke(node);
    Hds_utils::get_spoke(vertex_2)->close_spoke(node);

    for (EdgeSPtr e : {edge_11, edge_12, edge_21, edge_22}) {
      Hds_utils::get_sheet(e)->add_node(node);
    }
    Hds_utils::get_sheet(edge_to_split)->add_node(node);
    Hds_utils::get_sheet(edge_tomerge_1)->add_node(node);

    merge_sheets(edge_tomerge_1, edge_tomerge_2);
#endif

    if (edge_tomerge_1->source() == vertex_1) {
      if (edge_tomerge_2->source() == vertex_2) {
        edge_tomerge_1->replace_vertex_src(edge_tomerge_2->target());
      } else {
        edge_tomerge_1->replace_vertex_src(edge_tomerge_2->source());
      }
    } else {
      if (edge_tomerge_2->source() == vertex_2) {
        edge_tomerge_1->replace_vertex_tgt(edge_tomerge_2->target());
      } else {
        edge_tomerge_1->replace_vertex_tgt(edge_tomerge_2->source());
      }
    }
    if (edge_12->target() == vertex_1) {
      edge_12->replace_vertex_tgt(vertex_2);
    } else {
      edge_12->replace_vertex_src(vertex_2);
    }
    if (edge_21->target() == vertex_2) {
      edge_21->replace_vertex_tgt(vertex_1);
    } else {
      edge_21->replace_vertex_src(vertex_1);
    }
    facet_1->remove_vertex(vertex_2);
    facet_2->remove_vertex(vertex_1);
    facet_1b->add_vertex(vertex_2);
    facet_2b->add_vertex(vertex_1);
    if (edge_to_split->get_facet_L() == facet_1b &&
        edge_to_split->get_facet_R() == facet_2b) {
      edge_tomerge_2->replace_vertex_src(edge_to_split->source());
      edge_tomerge_2->replace_vertex_tgt(vertex_2);
      edge_to_split->replace_vertex_src(vertex_1);
    } else if (edge_to_split->get_facet_L() == facet_2b &&
               edge_to_split->get_facet_R() == facet_1b) {
      edge_tomerge_2->replace_vertex_tgt(edge_to_split->target());
      edge_tomerge_2->replace_vertex_src(vertex_2);
      edge_to_split->replace_vertex_tgt(vertex_1);
    }
    edge_tomerge_2->replace_facet_L(edge_to_split->get_facet_L());
    edge_tomerge_2->replace_facet_R(edge_to_split->get_facet_R());

    if (time_future_bound.has_value()) {
      Hds_utils::set_final_point(vertex_1, std::nullopt);
      Hds_utils::set_final_point(vertex_2, std::nullopt);
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    Hds_utils::set_node(vertex_1, node);
    Hds_utils::set_node(vertex_2, node);

    SpokeSPtr spoke_1 = create_spoke(vertex_1);
    skeleton_->add_spoke(spoke_1);
    SpokeSPtr spoke_2 = create_spoke(vertex_2);
    skeleton_->add_spoke(spoke_2);

    set_sheet(edge_tomerge_2, Hds_utils::get_sheet(edge_to_split));

    for (VertexSPtr vertex : { vertex_1, vertex_2 }) {
      for (EdgeWPtr edge_w : vertex->edges()) {
        if (EdgeSPtr edge = edge_w.lock()) {
          Hds_utils::get_sheet(edge)->add_spoke(Hds_utils::get_spoke(vertex));
        }
      }
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertex_1, vertex_2 }};
    for (const VertexSPtr& v : post_op_vertices_) {
      for (EdgeWPtr we : v->edges()) {
        post_op_edges_.insert(EdgeSPtr(we.lock()));
      }
    }
    post_op_edges_.insert(edge_tomerge_1);
    post_op_edges_.insert(edge_tomerge_2);
    for (FacetWPtr wf : vertex_1->facets()) { post_op_facets_.insert(wf.lock()); }
    for (FacetWPtr wf : vertex_2->facets()) { post_op_facets_.insert(wf.lock()); }
    CGAL_postcondition(post_op_vertices_.size() == 2 && post_op_edges_.size() == 7 && post_op_facets_.size() == 4);

    // disconnected CCs within the face, yet still need to be considered for potential VVs
    post_op_vertices_VV_ = {{ vertex_1, vertex_2 }};
    for (const VertexSPtr& v : { vertex_1, vertex_2 }) {
      for (EdgeWPtr edge_wptr : v->edges()) {
        if (EdgeSPtr edge = edge_wptr.lock()) {
          post_op_vertices_VV_.insert(edge->other(v));
        }
      }
    }

    post_op_vertices_pierce_ = {{ vertex_1, vertex_2 }};

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_edge_split_event(const Edge_split_event_sptr& event,
                                       const std::optional<FT>& time_future_bound,
                                       const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "######  Handle Edge Split Event  #######");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    // this check must be performed **BEFORE** the shift because after the shift there is
    // an intersection between the two edges, and so the points becomes coplanar
    int orientation = Kernel_wrapper::orientation(Hds_utils::supporting_line(event->get_edge_1()),
                                                  Hds_utils::supporting_line(event->get_edge_2()));
    CGAL_assertion(orientation != 0);

    if (Hds_utils::moves_outward(event->get_edge_1()->get_facet_L())) {
      orientation = - orientation;
    }

    const FT& event_time = event->time();
    const Point_3& point = event->point();

    shit_to_event_time(polyhedron, event_time);

    EdgeSPtr edge_1 = event->get_edge_1();
    EdgeSPtr edge_2 = event->get_edge_2();
    FacetSPtr facet_l1 = edge_1->get_facet_L();
    FacetSPtr facet_r1 = edge_1->get_facet_R();
    FacetSPtr facet_l2 = edge_2->get_facet_L();
    FacetSPtr facet_r2 = edge_2->get_facet_R();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(point);
    skeleton_->add_node(node);

    FacetSPtr facet_1_src = edge_1->get_facet_src();
    FacetSPtr facet_1_tgt = edge_1->get_facet_tgt();

    if (facet_1_src == facet_l2 || facet_1_src == facet_r2) {
      Hds_utils::get_spoke(edge_1->source())->close_spoke(node);
    }
    if (facet_1_tgt == facet_l2 || facet_1_tgt == facet_r2) {
      Hds_utils::get_spoke(edge_1->target())->close_spoke(node);
    }

    Hds_utils::get_sheet(edge_1)->add_node(node);
    Hds_utils::get_sheet(edge_2)->add_node(node);
#endif

    std::array<VertexSPtr, 4> vertices;
    for (unsigned int i = 0; i < 4; ++i) {
      vertices[i] = Vertex::create(point);
      Skeleton_vertex_data::create(vertices[i]);
      polyhedron->add_vertex(vertices[i]);
    }
    std::array<EdgeSPtr, 4> edges;
    for (unsigned int i = 0; i < 4; ++i) {
      edges[i] = Edge::create(vertices[i], vertices[(i+1)%4]);
      Skeleton_edge_data::create(edges[i]);
      polyhedron->add_edge(edges[i]);
    }

    if (orientation > 0) {
      edges[0]->set_facet_L(edge_2->get_facet_R());
      edges[0]->set_facet_R(edge_1->get_facet_R());
      edges[1]->set_facet_L(edge_2->get_facet_L());
      edges[1]->set_facet_R(edge_1->get_facet_R());
      edges[2]->set_facet_L(edge_2->get_facet_L());
      edges[2]->set_facet_R(edge_1->get_facet_L());
      edges[3]->set_facet_L(edge_2->get_facet_R());
      edges[3]->set_facet_R(edge_1->get_facet_L());
    } else {
      edges[0]->set_facet_L(edge_1->get_facet_L());
      edges[0]->set_facet_R(edge_2->get_facet_L());
      edges[1]->set_facet_L(edge_1->get_facet_L());
      edges[1]->set_facet_R(edge_2->get_facet_R());
      edges[2]->set_facet_L(edge_1->get_facet_R());
      edges[2]->set_facet_R(edge_2->get_facet_R());
      edges[3]->set_facet_L(edge_1->get_facet_R());
      edges[3]->set_facet_R(edge_2->get_facet_L());
    }
    EdgeSPtr edge_12 = edge_1->split(vertices[2]);
    EdgeSPtr edge_22 = edge_2->split(vertices[3]);
    Skeleton_edge_data::create(edge_12);
    Skeleton_edge_data::create(edge_22);
    edge_1->replace_vertex_tgt(vertices[0]);
    edge_2->replace_vertex_tgt(vertices[1]);
    for (unsigned int i = 0; i < 4; ++i) {
      // adds the vertices also
      edges[i]->get_facet_L()->add_edge(edges[i]);
      edges[i]->get_facet_R()->add_edge(edges[i]);
    }

    if (time_future_bound.has_value()) {
      for (std::size_t i=0; i<4; ++i) {
        Hds_utils::set_final_point(vertices[i], std::nullopt);
      }
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    set_sheet(edge_12, Hds_utils::get_sheet(edge_1));
    set_sheet(edge_22, Hds_utils::get_sheet(edge_2));

    for (unsigned int i = 0; i < 4; ++i) {
      SkelVertexDataSPtr vertex_data = std::dynamic_pointer_cast<Skeleton_vertex_data>(vertices[i]->get_data());
      vertex_data->set_node(node);
      SpokeSPtr spoke = create_spoke(vertices[i]);
      skeleton_->add_spoke(spoke);

      for (EdgeWPtr ew : vertices[i]->edges()) {
        if (EdgeSPtr e = ew.lock()) {
          // could abuse the fact that new edges have no data or sheet yet, but this is clearer
          if (std::find(edges.begin(), edges.end(), e) == edges.end()) {
            Hds_utils::get_sheet(e)->add_spoke(spoke); // other 2 are added when sheets are created below
          }
        }
      }
    }
    for (unsigned int i = 0; i < 4; ++i) {
      SheetSPtr sheet = create_sheet(edges[i]);
      skeleton_->add_sheet(sheet);
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertices[0], vertices[1], vertices[2], vertices[3] }};
    for (const VertexSPtr& v : post_op_vertices_) {
      for (EdgeWPtr we : v->edges()) {
        post_op_edges_.insert(EdgeSPtr(we.lock()));
      }
    }
    post_op_facets_ = {{ facet_l1, facet_r1, facet_l2, facet_r2 }};
    CGAL_postcondition(post_op_vertices_.size() == 4 && post_op_edges_.size() == 8 && post_op_facets_.size() == 4);

    post_op_vertices_VV_ = {{ vertices[0], vertices[1], vertices[2], vertices[3] }};
    for (const VertexSPtr& v : { vertices[0], vertices[1], vertices[2], vertices[3] }) {
      for (EdgeWPtr we : v->edges()) {
        EdgeSPtr e = we.lock();
        post_op_vertices_VV_.insert(e->other(v));
      }
    }

    // facets grow so we also need to check vertices that are extremities of edges
    // being subdivided
    for (const EdgeSPtr& poe : post_op_edges_) {
      post_op_vertices_pierce_.insert(poe->source());
      post_op_vertices_pierce_.insert(poe->target());
    }
    CGAL_postcondition(post_op_vertices_pierce_.size() == 8);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_pierce_event(const Pierce_event_sptr& event,
                                   const std::optional<FT>& time_future_bound,
                                   const PolyhedronSPtr& polyhedron)
  {
    CGAL_SS3_CORE_TRACE_V(4, "########################################");
    CGAL_SS3_CORE_TRACE_V(4, "########  Handle Pierce Event  #########");
    CGAL_SS3_CORE_TRACE_V(4, "########################################");

    CGAL_SS3_DEBUG_SPTR(event);

    CGAL_SS3_CORE_TRACE_V(4, event->to_string());

    const FT& event_time = event->time();
    const Point_3& point = event->point();

    shit_to_event_time(polyhedron, event_time);

    VertexSPtr vertex = event->get_vertex();
    FacetSPtr facet = event->get_facet();

#ifndef CGAL_SS3_NO_SKELETON_DS
    NodeSPtr node = Node::create();
    node->set_time(event_time);
    node->set_point(point);
    skeleton_->add_node(node);

    Hds_utils::get_spoke(vertex)->close_spoke(node);

    for (EdgeWPtr edge_w : vertex->edges()) {
      if (EdgeSPtr edge = edge_w.lock()) {
        Hds_utils::get_sheet(edge)->add_node(node);
      }
    }
#endif

    // the 3 new vertices are handled below; since we grow faces,
    // we need to check the other extremities of the edges
    for (EdgeWPtr ew : vertex->edges()) {
      EdgeSPtr edge = ew.lock();
      post_op_vertices_pierce_.insert(edge->other(vertex));
    }

    CGAL_postcondition(post_op_vertices_pierce_.size() == 3);

    std::array<FacetSPtr, 3> facets;
    std::array<EdgeSPtr, 3> edges;
    EdgeSPtr edge = vertex->first_edge();
    for (unsigned int i = 0; i < 3; ++i) {
      edges[i] = edge;
      if (edge->source() == vertex) {
        facets[i] = edge->get_facet_L();
      } else if (edge->target() == vertex) {
        facets[i] = edge->get_facet_R();
      }
      edge = edge->next(vertex);
    }

    std::array<VertexSPtr, 3> vertices;
    for (unsigned int i = 0; i < 3; ++i) {
      vertices[i] = Vertex::create(point);
      Skeleton_vertex_data::create(vertices[i]);
      facet->add_vertex(vertices[i]);
      polyhedron->add_vertex(vertices[i]);
    }
    for (unsigned int i = 0; i < 3; ++i) {
      EdgeSPtr edge = edges[i];
      if (edge->source() == vertex) {
        edge->replace_vertex_src(vertices[i]);
      } else if (edge->target() == vertex) {
        edge->replace_vertex_tgt(vertices[i]);
      }
      facets[i]->remove_vertex(vertex);
      facets[i]->add_vertex(vertices[i]);
      facets[(i+2)%3]->add_vertex(vertices[i]);
    }
    vertex->facets().clear();
    vertex->edges().clear();
    polyhedron->remove_vertex(vertex);
    std::array<EdgeSPtr, 3> new_edges;
    for (unsigned int i = 0; i < 3; ++i) {
      new_edges[i] = Edge::create(vertices[i], vertices[(i+1)%3]);
      Skeleton_edge_data::create(new_edges[i]);
      new_edges[i]->set_facet_L(facet);
      new_edges[i]->set_facet_R(facets[i]);
      facet->add_edge(new_edges[i]);
      facets[i]->add_edge(new_edges[i]);
      polyhedron->add_edge(new_edges[i]);
    }

    if (time_future_bound.has_value()) {
      for (std::size_t i=0; i<3; ++i) {
        Hds_utils::set_final_point(vertices[i], std::nullopt);
      }
    }

#ifndef CGAL_SS3_NO_SKELETON_DS
    for (unsigned int i = 0; i < 3; ++i) {
      Hds_utils::set_node(vertices[i], node);
      SpokeSPtr spoke = create_spoke(vertices[i]);
      skeleton_->add_spoke(spoke);
      Hds_utils::get_sheet(edges[i])->add_spoke(spoke); // other 2 sheets are the new edges', created below
    }
    for (unsigned int i = 0; i < 3; ++i) {
      SheetSPtr sheet = create_sheet(new_edges[i]);
      skeleton_->add_sheet(sheet);
    }
#endif

    // Gather relevant elements for local queue updates
    post_op_vertices_ = {{ vertices[0], vertices[1], vertices[2] }};
    for (const VertexSPtr& v : post_op_vertices_) {
      for (EdgeWPtr we : v->edges()) {
        if (EdgeSPtr e = we.lock()) {
          post_op_edges_.insert(e);
        }
      }
    }
    for (unsigned int i = 0; i < 3; ++i) {
      post_op_facets_.insert(new_edges[i]->get_facet_L());
      post_op_facets_.insert(new_edges[i]->get_facet_R());
    }
    CGAL_postcondition(post_op_vertices_.size() == 3 && post_op_edges_.size() == 6 && post_op_facets_.size() == 4);

    post_op_vertices_VV_ = {{ vertices[0], vertices[1], vertices[2] }};
    for (const VertexSPtr& v : { vertices[0], vertices[1], vertices[2] }) {
      for (EdgeWPtr we : v->edges()) {
        if (EdgeSPtr e = we.lock()) {
          post_op_vertices_VV_.insert(e->other(v));
        }
      }
    }

    // post_op_vertices_pierce_ was filled with other edge extremities during handling (see above)
    post_op_vertices_pierce_.insert(vertices[0]);
    post_op_vertices_pierce_.insert(vertices[1]);
    post_op_vertices_pierce_.insert(vertices[2]);

    add_event(event);

    return Event_status::EVENT_HANDLED;
  }

  Event_status handle_event(Abstract_event_sptr event,
                            const std::optional<FT>& time_future_bound,
                            const PolyhedronSPtr& polyhedron)
  {
    Event_status result = Event_status::NON_EVENT;

    CGAL_assertion(event->getType() != Event_type::VANISH_EVENT);

    if (event->getType() == Event_type::CONST_TIME_EVENT) {
      result = handle_const_time_event(std::dynamic_pointer_cast<Const_time_event>(event), polyhedron);
    } else if (event->getType() == Event_type::EDGE_EVENT) {
      result = handle_edge_event(std::dynamic_pointer_cast<Edge_event>(event),
                                 time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::EDGE_MERGE_EVENT) {
      result = handle_edge_merge_event(std::dynamic_pointer_cast<Edge_merge_event>(event),
                                       time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::TRIANGLE_EVENT) {
      result = handle_triangle_event(std::dynamic_pointer_cast<Triangle_event>(event),
                                     time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::DBL_EDGE_MERGE_EVENT) {
      result = handle_dbl_edge_merge_event(std::dynamic_pointer_cast<Dbl_edge_merge_event>(event),
                                           time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::DBL_TRIANGLE_EVENT) {
      result = handle_dbl_triangle_event(std::dynamic_pointer_cast<Dbl_triangle_event>(event),
                                         time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::TETRAHEDRON_EVENT) {
      result = handle_tetrahedron_event(std::dynamic_pointer_cast<Tetrahedron_event>(event),
                                       time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::GENERIC_VERTEX_EVENT) {
      result = handle_generic_vertex_event(std::dynamic_pointer_cast<Generic_vertex_event>(event),
                                           time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::VERTEX_EVENT) {
      result = handle_vertex_event(std::dynamic_pointer_cast<Vertex_event>(event),
                                   time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::FLIP_VERTEX_EVENT) {
      result = handle_flip_vertex_event(std::dynamic_pointer_cast<Flip_vertex_event>(event),
                                        time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::SURFACE_EVENT) {
      result = handle_surface_event(std::dynamic_pointer_cast<Surface_event>(event),
                                    time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::POLYHEDRON_SPLIT_EVENT) {
      result = handle_polyhedron_split_event(std::dynamic_pointer_cast<Polyhedron_split_event>(event),
                                             time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::SPLIT_MERGE_EVENT) {
      result = handle_split_merge_event(std::dynamic_pointer_cast<Split_merge_event>(event),
                                        time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::EDGE_SPLIT_EVENT) {
      result = handle_edge_split_event(std::dynamic_pointer_cast<Edge_split_event>(event),
                                       time_future_bound, polyhedron);
    } else if (event->getType() == Event_type::PIERCE_EVENT) {
      result = handle_pierce_event(std::dynamic_pointer_cast<Pierce_event>(event),
                                   time_future_bound, polyhedron);
    } else {
      CGAL_SS3_CORE_TRACE_V(1, "Error: Cannot handle event of type " << event->getType());
      CGAL_assertion(false);
      result = Event_status::EVENT_NOT_HANDLED;
    }

    CGAL_SS3_CORE_TRACE_V(4, "-- Finished handling Event --");

#ifndef CGAL_SS3_NO_SKELETON_DS
    CGAL_postcondition_code(for (const VertexSPtr& v : polyhedron->vertices()) {)
    CGAL_postcondition(Hds_utils::get_node(v) != NodeSPtr());
    CGAL_postcondition(Hds_utils::get_spoke(v) != SpokeSPtr());
    CGAL_postcondition_code(})
    CGAL_postcondition_code(for (const EdgeSPtr& e : polyhedron->edges()))
    CGAL_postcondition(Hds_utils::get_sheet(e) != SheetSPtr());
#endif

    CGAL_postcondition(polyhedron->is_consistent());

    return result;
  }

  StraightSkeletonSPtr get_skeleton() const
  {
#ifdef CGAL_SS3_NO_SKELETON_DS
    CGAL_SS3_CORE_TRACE_V(1, "Warning: no skeleton to return as it was not built");
#endif
    return this->skeleton_;
  }

  std::list<Abstract_event_sptr>& events()
  {
    return this->events_;
  }

  int count_events(Event_type type) const
  {
    int result = 0;
    typename std::list<Abstract_event_sptr>::const_iterator it_e = events_.begin();
    while (it_e != events_.end()) {
      Abstract_event_sptr event = *it_e++;
      if (event->getType() == type) {
        result += 1;
      }
    }
    return result;
  }

  std::string events_summary() const
  {
    std::stringstream sstr;
    sstr << "Events: " << events_.size() << std::endl;
    sstr << "    ConstTimeEvents:       " << count_events(Event_type::CONST_TIME_EVENT) << std::endl;
    sstr << "  VanishEvents:" << std::endl;
    sstr << "    GenericVanishEvents:   " << count_events(Event_type::VANISH_EVENT) << std::endl;
    sstr << "    EdgeEvents:            " << count_events(Event_type::EDGE_EVENT) << std::endl;
    sstr << "    EdgeMergeEvents:       " << count_events(Event_type::EDGE_MERGE_EVENT) << std::endl;
    sstr << "    TriangleEvents:        " << count_events(Event_type::TRIANGLE_EVENT) << std::endl;
    sstr << "    DblEdgeMergeEvents:    " << count_events(Event_type::DBL_EDGE_MERGE_EVENT) << std::endl;
    sstr << "    DblTriangleEvents:     " << count_events(Event_type::DBL_TRIANGLE_EVENT) << std::endl;
    sstr << "    TetrahedronEvents:     " << count_events(Event_type::TETRAHEDRON_EVENT) << std::endl;
    sstr << "  ContactEvents:" << std::endl;
    sstr << "    GenericVertexEvents:   " << count_events(Event_type::GENERIC_VERTEX_EVENT) << std::endl;
    sstr << "    VertexEvents:          " << count_events(Event_type::VERTEX_EVENT) << std::endl;
    sstr << "    FlipVertexEvents:      " << count_events(Event_type::FLIP_VERTEX_EVENT) << std::endl;
    sstr << "    SurfaceEvents:         " << count_events(Event_type::SURFACE_EVENT) << std::endl;
    sstr << "    PolyhedronSplitEvents: " << count_events(Event_type::POLYHEDRON_SPLIT_EVENT) << std::endl;
    sstr << "    SplitMergeEvents:      " << count_events(Event_type::SPLIT_MERGE_EVENT) << std::endl;
    sstr << "    EdgeSplitEvents:       " << count_events(Event_type::EDGE_SPLIT_EVENT) << std::endl;
    sstr << "    PierceEvents:          " << count_events(Event_type::PIERCE_EVENT) << std::endl;
    sstr << ")" << std::endl;
    return sstr.str();

  }

private:
  // IDs are only used to break ties between events in the queue: later pushes have higher IDs
  void push_event(const Abstract_event_sptr& event, PQ& queue)
  {
    CGAL_precondition(event->id() == -1);
    event->set_id(next_event_id_++);
    queue.push(event);
  }

private:
  PolyhedronSPtr polyhedron_;
  Abstract_vertex_splitter_sptr vertex_splitter_;
  int edge_event_;

  Base_mesh_offset_visitor<GeomTraits>* visitor_ = nullptr;

  std::vector<FT> save_times_;
  std::filesystem::path save_path_;

  std::list<Abstract_event_sptr> events_;
  StraightSkeletonSPtr skeleton_;
  int next_event_id_ = 0;

  int step_id_;

  ID_set<VertexSPtr> post_op_vertices_;
  ID_set<EdgeSPtr> post_op_edges_;
  ID_set<FacetSPtr> post_op_facets_;
  ID_set<VertexSPtr> post_op_vertices_VV_;
  ID_set<VertexSPtr> post_op_vertices_pierce_;
  ID_set<EdgeSPtr> post_op_edges_edgesplit_;
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_STRAIGHT_SKELETON_BUILDER_3_H */
