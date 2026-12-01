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
 * file   data/3d/skel/AbstractEvent.h
 * author Gernot Walzl
 * date   2012-03-27
 */

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_ABSTRACT_EVENT_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_ABSTRACT_EVENT_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/debug.h>
#include <CGAL/Straight_skeleton_3/IO/String_factory.h>

#include <CGAL/number_utils.h>

#include <array>
#include <iostream>
#include <list>
#include <memory>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

enum class Event_type : int {
  NON_EVENT = -1,
  CONST_TIME_EVENT = 0,
  VANISH_EVENT = 1,
  EDGE_EVENT = 2,
  EDGE_MERGE_EVENT = 3,
  TRIANGLE_EVENT = 4,
  DBL_EDGE_MERGE_EVENT = 5,
  DBL_TRIANGLE_EVENT = 6,
  TETRAHEDRON_EVENT = 7,
  GENERIC_VERTEX_EVENT = 8,
  VERTEX_EVENT = 9,
  FLIP_VERTEX_EVENT = 10,
  SURFACE_EVENT = 11,
  POLYHEDRON_SPLIT_EVENT = 12,
  SPLIT_MERGE_EVENT = 13,
  EDGE_SPLIT_EVENT = 14,
  PIERCE_EVENT = 15
};

inline std::string event_type_to_string(const Event_type type)
{
  switch (type) {
    case Event_type::CONST_TIME_EVENT: return "Const_time_event";
    case Event_type::VANISH_EVENT: return "Vanish_event";
    case Event_type::EDGE_EVENT: return "Edge_event";
    case Event_type::EDGE_MERGE_EVENT: return "Edge_merge_event";
    case Event_type::TRIANGLE_EVENT: return "Triangle_event";
    case Event_type::DBL_EDGE_MERGE_EVENT: return "Dbl_edge_merge_event";
    case Event_type::DBL_TRIANGLE_EVENT: return "Dbl_triangle_event";
    case Event_type::TETRAHEDRON_EVENT: return "Tetrahedron_event";
    case Event_type::GENERIC_VERTEX_EVENT: return "Generic_vertex_event";
    case Event_type::VERTEX_EVENT: return "Vertex_event";
    case Event_type::FLIP_VERTEX_EVENT: return "Flip_vertex_event";
    case Event_type::SURFACE_EVENT: return "Surface_event";
    case Event_type::POLYHEDRON_SPLIT_EVENT: return "Polyhedron_split_event";
    case Event_type::SPLIT_MERGE_EVENT: return "Split_merge_event";
    case Event_type::EDGE_SPLIT_EVENT: return "Edge_split_event";
    case Event_type::PIERCE_EVENT: return "Pierce_event";
    case Event_type::NON_EVENT: return "Non_event";
    default: return "Abstract_event";
  }
}

inline std::ostream& operator<<(std::ostream& out, const Event_type type)
{
  out << event_type_to_string(type);
  return out;
}

template <typename GeomTraits>
class Abstract_event
{
  using Abstract_event_sptr = std::shared_ptr<Abstract_event<GeomTraits> >;

  using FT = typename GeomTraits::FT;

public:
  Abstract_event(Event_type type = Event_type::NON_EVENT)
    : type_(type),
      id_(-1)
  { }

  virtual ~Abstract_event() { /*intentionally does nothing*/ }

  typename std::list<Abstract_event_sptr>::iterator get_list_it() const
  {
    return this->list_it_;
  }

  void set_list_it(typename std::list<Abstract_event_sptr>::iterator list_it)
  {
    this->list_it_ = list_it;
  }

  int id() const
  {
    return this->id_;
  }

  void set_id(const int id)
  {
    this->id_ = id;
  }

  const FT& time() const
  {
    return time_;
  }

  void set_time(const FT& time)
  {
    this->time_ = time;
  }

  Event_type getType() const {
    return this->type_;
  }

  virtual bool is_valid() const
  {
    return true;
  }

  virtual bool is_obsolete() const
  {
    return false;
  }

  virtual std::string to_string() const
  {
    std::stringstream sstr;
    sstr << event_type_to_string(getType());
    sstr << "(offset=" << IO::String_factory::fromDouble(CGAL::to_double(time())) << ")";
    return sstr.str();
  }

protected:
  typename std::list<Abstract_event_sptr>::iterator list_it_;

  Event_type type_;
  int id_; // id of the event
  FT time_;
};

template <typename GeomTraits>
class Abstract_event_compare
  : public CGAL::cpp98::binary_function<bool,
                                        std::shared_ptr<Abstract_event<GeomTraits> >,
                                        std::shared_ptr<Abstract_event<GeomTraits> > >
{
public:
  bool operator()(const std::shared_ptr<Abstract_event<GeomTraits> >& eventA,
                  const std::shared_ptr<Abstract_event<GeomTraits> >& eventB) const
  {
    CGAL_SS3_DEBUG_SPTR(eventA);
    CGAL_SS3_DEBUG_SPTR(eventB);
    Comparison_result cmp = CGAL::compare(eventA->time(), eventB->time());
    if (cmp == CGAL::EQUAL) {
      if (eventA->getType() == eventB->getType()) {
        // Give priority to newer (higher) IDs. The point is that if an event has been updated
        // to a different type and appears multiple (non-zombie) times, it will be processed
        // with the updated type.
        return eventA->id() < eventB->id();
      }
      return (eventA->getType() > eventB->getType());
    }

    // the top of the priority queue is the earliest event
    return (cmp == CGAL::LARGER);
  }
};

// The incident facets of the vertex, and its incident edges with the vertex and the facet
// at their other end: an event at a vertex also depends on its incident edges (adjacency,
// and vanish times, see crash_time())
template <typename GeomTraits>
struct Vertex_facet_neighborhood
{
  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using VertexSPtr = typename Polyhedron::VertexSPtr;
  using EdgeWPtr = typename Polyhedron::EdgeWPtr;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;
  using FacetWPtr = typename Polyhedron::FacetWPtr;
  using FacetSPtr = typename Polyhedron::FacetSPtr;

  Vertex_facet_neighborhood() {}
  Vertex_facet_neighborhood(const VertexSPtr& v)
    : incident_facets_(Vertex_facet_neighborhood::collect_incident_facets(v)),
      incident_edges_(Vertex_facet_neighborhood::collect_incident_edges(v))
  { }

  // for each incident edge: its ID, and the IDs of the vertex and of the facet at its other end
  static std::array<int, 9> collect_incident_edges(const VertexSPtr& vertex)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    std::array<int, 9> result;
    result.fill(-1);
    const std::list<EdgeWPtr>& ies = vertex->edges();
    CGAL_assertion(ies.size() == 3);
    typename std::list<EdgeWPtr>::const_iterator it = ies.begin();
    for (int i = 0; i < 3 && it != ies.end(); ++i, ++it) {
      if (EdgeSPtr e = it->lock()) {
        const bool is_src = (e->source() == vertex);
        result[3*i] = e->id();
        result[3*i + 1] = (is_src ? e->target() : e->source())->id();
        result[3*i + 2] = (is_src ? e->get_facet_tgt() : e->get_facet_src())->id();
      } else {
        CGAL_assertion(false);
      }
    }
    return result;
  }

  static std::array<int, 3> collect_incident_facets(const VertexSPtr& vertex)
  {
    CGAL_SS3_DEBUG_SPTR(vertex);
    std::array<int, 3> result;
    const std::list<FacetWPtr>& ifs = vertex->facets();
    CGAL_assertion(ifs.size() == 3);
    typename std::list<FacetWPtr>::const_iterator it = ifs.begin();
    for (int i = 0; i < 3; ++i, ++it) {
      if (FacetSPtr f = it->lock()) {
        result[i] = f->id();
      } else {
        CGAL_assertion(false);
        result[i] = -1;
      }
    }
    return result;
  }

  bool check_neighborhood_consistency(const VertexSPtr& other) const
  {
    CGAL_SS3_DEBUG_SPTR(other);
    const std::array<int, 3>& other_ifs = collect_incident_facets(other);
    const bool result = (incident_facets_ == other_ifs) &&
                        (incident_edges_ == collect_incident_edges(other));
    // std::cout << "  Compare: " << incident_facets_[0] << " (old) " << other_ifs[0] << " (new)" << std::endl;
    // std::cout << "  Compare: " << incident_facets_[1] << " (old) " << other_ifs[1] << " (new)" << std::endl;
    // std::cout << "  Compare: " << incident_facets_[2] << " (old) " << other_ifs[2] << " (new)" << std::endl;
    return result;
  }

private:
  std::array<int, 3> incident_facets_;
  std::array<int, 9> incident_edges_;
};

template <typename GeomTraits>
struct Edge_facet_neighborhood
{
  using Polyhedron = HDS::Polyhedron<GeomTraits>;
  using EdgeSPtr = typename Polyhedron::EdgeSPtr;

  Edge_facet_neighborhood() {}
  Edge_facet_neighborhood(const EdgeSPtr& e)
    : incident_facets_(collect_incident_facets(e))
  { }

  static std::array<int, 4> collect_incident_facets(const EdgeSPtr& edge)
  {
    CGAL_SS3_DEBUG_SPTR(edge);
    std::array<int, 4> result = {{ edge->get_facet_L()->id(),
                                   edge->get_facet_R()->id(),
                                   edge->get_facet_src()->id(),
                                   edge->get_facet_tgt()->id() }};
    return result;
  }

  bool check_neighborhood_consistency(const EdgeSPtr& other) const
  {
    CGAL_SS3_DEBUG_SPTR(other);

    const std::array<int, 4>& other_ifs = collect_incident_facets(other);
    const bool result = (incident_facets_ == other_ifs);
    // if (!result) {
    //   std::cout << "  Compare: " << incident_facets_[0] << " (old) " << other_ifs[0] << " (new)" << std::endl;
    //   std::cout << "  Compare: " << incident_facets_[1] << " (old) " << other_ifs[1] << " (new)" << std::endl;
    //   std::cout << "  Compare: " << incident_facets_[2] << " (old) " << other_ifs[2] << " (new)" << std::endl;
    //   std::cout << "  Compare: " << incident_facets_[3] << " (old) " << other_ifs[3] << " (new)" << std::endl;
    // }
    return result;
  }

private:
  std::array<int, 4> incident_facets_;
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_ABSTRACT_EVENT_H */
