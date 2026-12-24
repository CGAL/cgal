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
 * file   data/3d/skel/Straight_skeleton_3.h
 * author Gernot Walzl
 * date   2011-11-26
 */

#ifndef CGAL_STRAIGHT_SKELETON_3_H
#define CGAL_STRAIGHT_SKELETON_3_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/kernel/Kernel_wrapper.h>
#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Geom_utils.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/HDS_utils.h>
#include <CGAL/Straight_skeleton_3/internal/algorithm/Polyhedron_transformation.h>
#include <CGAL/Straight_skeleton_3/IO/String_factory.h>

#include <CGAL/unordered_flat_map.h>
#include <CGAL/unordered_flat_set.h>

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <list>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace CGAL {

namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

template <typename GeomTraits>
class Hds_utils;

template <typename GeomTraits>
class Polyhedron_transformation;

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3

/*!
 * \ingroup PkgStraightSkeleton3Classes
 *
 * The class `Straight_skeleton_3` is a data structure providing access
 * to the combinatorial and geometrical information of a 3D straight skeleton.
 *
 * A 3D straight skeleton is composed of nodes, spokes, and sheets.
 *
 * - Nodes are either vertices of the polyhedron, or points at which topological changes (events)
 *   have occurred during the propagation of the facets of the polyhedron.
 * - Spokes connect two nodes, and are either edges of the polyhedron, or traces of the vertices
 *   of the polyhedron during the propagation of the facets of the polyhedron. Such a vertex spawns
 *   at the source of the spoke, and disappears at the target of the spoke.
 * - Sheets are 2D surfaces bounded by spokes, and are either facets of the polyhedron, or traces
 *   of the edges of the polyhedron during the propagation of the facets of the polyhedron.
 *
 * The polyhedron is the input mesh *after* preprocessing (see Section \ref Straight_skeleton_3Output).
 * Its vertices, edges, and facets are the <em>contour</em> nodes, spokes, and sheets, which are identified
 * by the functions `is_contour()`.
 *
 * If the skeleton was only constructed up to a maximum time (this is necessarily the case
 * for an exterior skeleton), the straight skeleton may be partial, i.e., some spokes
 * and sheets may be unbounded.
 *
 * \tparam GeomTraits must be a model of `Kernel` providing exact constructions, and be the same type
 *         as the one used to construct the straight skeleton.
 */
template <typename GeomTraits>
class Straight_skeleton_3
  : public std::enable_shared_from_this<Straight_skeleton_3<GeomTraits> >
{
  using Geom_traits = GeomTraits;
  using FT = typename Geom_traits::FT;
  using Point_3 = typename Geom_traits::Point_3;
  using Plane_3 = typename Geom_traits::Plane_3;

  using Polyhedron = Straight_skeletons_3::internal::HDS::Polyhedron<Geom_traits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;
  using FacetSPtr = typename Polyhedron::FacetSPtr;

public:
  using StraightSkeletonWPtr = std::weak_ptr<Straight_skeleton_3<Geom_traits> >;
  using StraightSkeletonSPtr = std::shared_ptr<Straight_skeleton_3<Geom_traits> >;

private:
  using String_factory = Straight_skeletons_3::IO::String_factory;
  using Kernel_wrapper = Straight_skeletons_3::internal::kernel::Kernel_wrapper<Geom_traits>;
  using Geom_utils = Straight_skeletons_3::internal::algorithm::Geom_utils<Geom_traits>;
  using Hds_utils = Straight_skeletons_3::internal::algorithm::Hds_utils<Geom_traits>;
  using Transformation = Straight_skeletons_3::internal::algorithm::Polyhedron_transformation<GeomTraits>;

public:
  class Node;
  class Spoke;
  class Sheet;

public:
  /*!
  * The class `Node` represents a node of the straight skeleton, i.e., a combinatorial entity
  * representing either a vertex of the polyhedron (a contour node), or a point in 3D space
  * at which an event has occurred during the propagation of the facets of the polyhedron
  * (a skeleton node).
  *
  * A node stores its 3D position, the time at which it was created, and the incident spokes and sheets.
  *
  * \sa `CGAL::Straight_skeleton_3`
  * \sa `CGAL::Straight_skeleton_3::Spoke`
  * \sa `CGAL::Straight_skeleton_3::Sheet`
  */
  class Node
    : public std::enable_shared_from_this<Node>
  {
  public:
    /*!
    * the field type used for coordinates and time values.
    */
    using FT = typename Geom_traits::FT;

    /*!
    * the point type used for the position of the node.
    */
    using Point_3 = typename Geom_traits::Point_3;

    /*!
    * the type used for the unique identifier of the node.
    */
    using Id = int;

    using NodeSPtr = std::shared_ptr<Node>;
    using SpokeWPtr = std::weak_ptr<Spoke>;
    using SpokeSPtr = std::shared_ptr<Spoke>;
    using SheetWPtr = std::weak_ptr<Sheet>;
    using SheetSPtr = std::shared_ptr<Sheet>;

  public:
    Node()
      : id_(-1)
    { }

    static NodeSPtr create()
    {
      return std::make_shared<Node>();
    }

    /*!
    * returns the position of the node.
    */
    const Point_3& point() const
    {
      return point_;
    }

    void set_point(const Point_3& point)
    {
      this->point_ = point;
    }

    /*!
    * returns the time at which the node was created.
    * Contour nodes have time `0`, and skeleton nodes have positive time.
    */
    const FT& time() const
    {
      return time_;
    }

    /*!
    * returns whether the node is a contour node, i.e., if it is a vertex of the polyhedron.
    */
    bool is_contour() const
    {
      return CGAL::is_zero(time_);
    }

    void set_time(const FT& time)
    {
      this->time_ = time;
    }

    StraightSkeletonSPtr get_skeleton() const
    {
      return this->skel_.lock();
    }

    void set_skeleton(const StraightSkeletonWPtr& skel)
    {
      this->skel_ = skel;
    }

    typename std::list<NodeSPtr>::iterator get_list_it() const
    {
      return this->list_it_;
    }

    void set_list_it(typename std::list<NodeSPtr>::iterator list_it)
    {
      this->list_it_ = list_it;
    }

    /*!
    * returns the identifier of the node.
    */
    Id id() const
    {
      return this->id_;
    }

    void set_id(const Id id)
    {
      this->id_ = id;
    }

    void add_spoke(const SpokeSPtr& spoke)
    {
      CGAL_SS3_DEBUG_SPTR(spoke);
      CGAL_precondition(!has_incident_spoke(spoke));
      typename std::list<SpokeWPtr>::iterator it = spokes_.insert(spokes_.end(), SpokeWPtr(spoke));
      if (spoke->source().get() == this) {
        spoke->set_source_list_it(it);
      } else if (spoke->has_target()) {
        if (spoke->target().get() == this) {
          spoke->set_target_list_it(it);
        }
      }
    }

    bool remove_spoke(const SpokeSPtr& spoke)
    {
      CGAL_SS3_DEBUG_SPTR(spoke);
      CGAL_precondition(has_incident_spoke(spoke));
      bool result = false;
      if (spoke->source().get() == this) {
        spokes_.erase(spoke->get_source_list_it());
        spoke->set_source_list_it(typename std::list<SpokeWPtr>::iterator());
        result = true;
      } else if (spoke->has_target()) {
        if (spoke->target().get() == this) {
          spokes_.erase(spoke->get_target_list_it());
          spoke->set_target_list_it(typename std::list<SpokeWPtr>::iterator());
          result = true;
        }
      }
      return result;
    }

    void add_sheet(const SheetWPtr& sheet)
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      CGAL_precondition(!has_incident_sheet(sheet));
      sheets_.insert(sheets_.end(), sheet);
    }

    bool remove_sheet(const SheetWPtr& sheet)
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      CGAL_precondition(has_incident_sheet(sheet));
      bool result = false;
      typename std::list<SheetWPtr>::iterator it =
        STL_Extension::internal::weak_find(sheets_.begin(), sheets_.end(), sheet);
      if (it != sheets_.end()) {
        sheets_.erase(it);
        result = true;
      }
      return result;
    }

    bool has_incident_spoke(const SpokeSPtr& spoke) const
    {
      CGAL_SS3_DEBUG_SPTR(spoke);
      SpokeWPtr spoke_wptr = SpokeWPtr(spoke);
      bool result = (spokes_.end() != STL_Extension::internal::weak_find(spokes_.begin(), spokes_.end(), spoke_wptr));
      return result;
    }

    bool has_incident_sheet(const SheetWPtr& sheet) const
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      bool result = (sheets_.end() != STL_Extension::internal::weak_find(sheets_.begin(), sheets_.end(), sheet));
      return result;
    }

    void clear()
    {
      typename std::list<SheetWPtr>::iterator it_s = sheets_.begin();
      while (it_s != sheets_.end()) {
        const SheetWPtr& sheet_wptr = *it_s++;
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          remove_sheet(sheet);
        }
      }
      sheets_.clear();
      typename std::list<SpokeWPtr>::iterator it_a = spokes_.begin();
      while (it_a != spokes_.end()) {
        const SpokeWPtr& spoke_wptr = *it_a++;
        if (SpokeSPtr spoke = spoke_wptr.lock()) {
          remove_spoke(spoke);
        }
      }
      spokes_.clear();
    }

    /*!
    * returns the list of incident spokes.
    */
    std::list<std::weak_ptr<Spoke> >& spokes()
    {
      return this->spokes_;
    }

    /*!
    * returns the list of incident spokes.
    */
    const std::list<std::weak_ptr<Spoke> >& spokes() const
    {
      return this->spokes_;
    }

    /*!
    * returns the list of incident sheets.
    */
    std::list<std::weak_ptr<Sheet> >& sheets()
    {
      return this->sheets_;
    }

    /*!
    * returns the list of incident sheets.
    */
    const std::list<std::weak_ptr<Sheet> >& sheets() const
    {
      return this->sheets_;
    }

    /*!
    * returns the contour sheets whose regions are incident to the node:
    * three for a contour node, and four for a skeleton node.
    *
    * \sa `Sheet::defining_contour_facets()`
    */
    std::vector<std::shared_ptr<Sheet> > defining_contour_facets() const
    {
      std::vector<SheetSPtr> result;
      for (const SheetWPtr& sheet_wptr : sheets_) {
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          for (const SheetSPtr& contour_sheet : sheet->defining_contour_facets()) {
            result.push_back(contour_sheet);
          }
        }
      }
      std::sort(result.begin(), result.end(), [](const SheetSPtr& l, const SheetSPtr& r) { return l->id() < r->id(); });
      result.erase(std::unique(result.begin(), result.end()), result.end());
      return result;
    }

    /*!
    * returns the number of spokes incident to the node.
    */
    unsigned int degree() const
    {
      unsigned int result = 0;
      typename std::list<SpokeWPtr>::const_iterator it_a = spokes_.begin();
      while (it_a != spokes_.end()) {
        const SpokeWPtr& spoke_wptr = *it_a++;
        if (!spoke_wptr.expired()) {
          ++result;
        }
      }
      return result;
    }

    /*!
    * returns combinatorial and geometrical information about the node as a string.
    */
    std::string to_string() const
    {
      std::string result(is_contour() ? "Node[*](" : "Node(");
      if (id_ != -1) {
        result += "id=" + String_factory::fromInteger(id_) + ", ";
      } else {
        result += String_factory::fromPointer(this) + ", ";
      }
      result += "<" + String_factory::fromDouble(CGAL::to_double(point().x())) + " ";
      result += String_factory::fromDouble(CGAL::to_double(point().y())) + " ";
      result += String_factory::fromDouble(CGAL::to_double(point().z())) + ">";
      result += ", spokes={";
      bool first = true;
      for (const SpokeWPtr& spoke_wptr : spokes_) {
        if (SpokeSPtr spoke = spoke_wptr.lock()) {
          if (!first) result += ", ";
          result += String_factory::fromInteger(spoke->id());
          first = false;
        }
      }
      result += "}";
      result += ", sheets={";
      first = true;
      for (const SheetWPtr& sheet_wptr : sheets_) {
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          if (!first) result += ", ";
          result += String_factory::fromInteger(sheet->id());
          first = false;
        }
      }
      result += "}";

      result += ")";
      return result;
    }

  protected:
    Point_3 point_;
    FT time_;
    Id id_;

    std::list<SpokeWPtr> spokes_;
    std::list<SheetWPtr> sheets_;
    StraightSkeletonWPtr skel_;

    typename std::list<NodeSPtr>::iterator list_it_;
  };

public:
  /*!
  * The class `Spoke` represents a spoke of the straight skeleton, i.e., a connection between two nodes,
  * which is either an edge of the polyhedron (a contour spoke), or the trace of a vertex of the polyhedron
  * (a skeleton spoke).
  *
  * If the skeleton is partial because the propagation was interrupted, some spokes may be unbounded
  * and have only a source node. In this case, the velocity of the spoke gives the position
  * of the corresponding vertex of the polyhedron at any time after the time of the source.
  *
  * \sa `CGAL::Straight_skeleton_3`
  * \sa `CGAL::Straight_skeleton_3::Node`
  * \sa `CGAL::Straight_skeleton_3::Sheet`
  */
  class Spoke
    : public std::enable_shared_from_this<Spoke>
  {
  public:
    /*!
    * the vector type used for the velocity of the spoke.
    */
    using Vector_3 = typename Geom_traits::Vector_3;
    /*!
    * the line type used for the supporting line of the spoke.
    */
    using Line_3 = typename Geom_traits::Line_3;

    /*!
    * the type used for the unique identifier of the spoke.
    */
    using Id = int;

    using NodeSPtr = std::shared_ptr<Node>;
    using SpokeWPtr = std::weak_ptr<Spoke>;
    using SpokeSPtr = std::shared_ptr<Spoke>;
    using SheetWPtr = std::weak_ptr<Sheet>;
    using SheetSPtr = std::shared_ptr<Sheet>;

  public:
    Spoke(const NodeSPtr& node_src, const Vector_3& velocity)
    {
      node_src_ = node_src;
      velocity_ = velocity;
      id_ = -1;
    }

    Spoke(const NodeSPtr& node_src, const NodeSPtr& node_tgt)
    {
      node_src_ = node_src;
      node_tgt_ = node_tgt;
      id_ = -1;
    }

    ~Spoke() {
      node_src_.reset();
      node_tgt_.reset();
      velocity_.reset();
      sheets_.clear();
    }

    static SpokeSPtr create(const NodeSPtr& node_src, const Vector_3& velocity)
    {
      SpokeSPtr result = std::make_shared<Spoke>(node_src, velocity);
      node_src->add_spoke(result);
      return result;
    }

    static SpokeSPtr create(const NodeSPtr& node_src, const NodeSPtr& node_tgt)
    {
      SpokeSPtr result = std::make_shared<Spoke>(node_src, node_tgt);
      node_src->add_spoke(result);
      node_tgt->add_spoke(result);
      return result;
    }

    /*!
    * returns whether the spoke is a contour spoke, i.e., if it is an edge of the polyhedron,
    * whose source and target are contour nodes.
    */
    bool is_contour() const
    {
      return node_tgt_ && node_src_->is_contour() && node_tgt_->is_contour();
    }

    /*!
    * returns the source node of the spoke.
    */
    std::shared_ptr<Node> source() const
    {
      CGAL_SS3_DEBUG_SPTR(node_src_);
      return node_src_;
    }

    void set_source(const NodeSPtr& node_src)
    {
      CGAL_SS3_DEBUG_SPTR(node_src);
      CGAL_precondition(!has_source() && !has_target());
      this->node_src_ = node_src;
    }

    typename std::list<SpokeWPtr>::iterator get_source_list_it() const
    {
      return this->node_src_list_it_;
    }

    void set_source_list_it(typename std::list<SpokeWPtr>::iterator node_src_list_it)
    {
      this->node_src_list_it_ = node_src_list_it;
    }

    bool has_source() const
    {
      return bool(node_src_);
    }

    /*!
    * returns the target node of the spoke.
    * Note that for unbounded spokes, this function returns a null pointer.
    * \sa `has_target()`
    */
    std::shared_ptr<Node> target() const
    {
      CGAL_SS3_DEBUG_SPTR(node_tgt_);
      return node_tgt_;
    }

    void set_target(const NodeSPtr& node_tgt)
    {
      CGAL_SS3_DEBUG_SPTR(node_tgt);
      CGAL_precondition(has_source() && !has_target());
      this->node_tgt_ = node_tgt;
    }

    typename std::list<SpokeWPtr>::iterator get_target_list_it() const
    {
      return this->tgt_list_it_;
    }

    void set_target_list_it(typename std::list<SpokeWPtr>::iterator node_tgt_list_it)
    {
      this->tgt_list_it_ = node_tgt_list_it;
    }

    /*!
    * returns whether the spoke has a target node.
    */
    bool has_target() const
    {
      return bool(node_tgt_);
    }

    /*!
    * returns the endpoint of the spoke that is not `node`, which is a null pointer
    * if `node` is the source of an unbounded spoke.
    * \pre `node` is either the source or the target of this spoke.
    */
    NodeSPtr other(const NodeSPtr& node) const
    {
      CGAL_precondition(node == node_src_ || node == node_tgt_);
      if (node == node_src_) {
        return node_tgt_;
      } else {
        return node_src_;
      }
    }

    void close_spoke(const NodeSPtr& node_tgt)
    {
      CGAL_SS3_DEBUG_SPTR(node_tgt);
      CGAL_precondition(has_source() && !has_target());
      set_target(node_tgt);
      node_tgt->add_spoke(this->shared_from_this());
    }

    /*!
    * returns the velocity of the vertex of the polyhedron that traces the spoke, i.e.,
    * its displacement per unit of time.
    *
    * \pre `!is_contour()`
    */
    const Vector_3& velocity() const
    {
      CGAL_precondition(!is_contour());
      return *(this->velocity_);
    }

    StraightSkeletonSPtr get_skeleton() const
    {
      return this->skel_.lock();
    }

    void set_skeleton(const StraightSkeletonWPtr& skel)
    {
      this->skel_ = skel;
    }

    typename std::list<SpokeSPtr>::iterator get_list_it() const
    {
      return this->list_it_;
    }

    void set_list_it(typename std::list<SpokeSPtr>::iterator list_it)
    {
      this->list_it_ = list_it;
    }

    /*!
    * returns the identifier of the spoke.
    */
    Id id() const
    {
      return this->id_;
    }

    void set_id(const Id id)
    {
      this->id_ = id;
    }

    void add_sheet(const SheetWPtr& sheet)
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      CGAL_precondition(!has_incident_sheet(sheet));
      sheets_.insert(sheets_.end(), sheet);
    }

    bool remove_sheet(const SheetWPtr& sheet)
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      CGAL_precondition(has_incident_sheet(sheet));
      bool result = false;
      typename std::list<SheetWPtr>::iterator it =
        STL_Extension::internal::weak_find(sheets_.begin(), sheets_.end(), sheet);
      if (it != sheets_.end()) {
        sheets_.erase(it);
        result = true;
      }
      return result;
    }

    bool has_incident_sheet(const SheetWPtr& sheet) const
    {
      CGAL_SS3_DEBUG_WPTR(sheet);
      bool result = (sheets_.end() != STL_Extension::internal::weak_find(sheets_.begin(), sheets_.end(), sheet));
      return result;
    }

    /*!
    * returns the list of incident sheets.
    */
    std::list<std::weak_ptr<Sheet> >& sheets()
    {
      return this->sheets_;
    }

    /*!
    * returns the list of incident sheets.
    */
    const std::list<std::weak_ptr<Sheet> >& sheets() const
    {
      return this->sheets_;
    }

    /*!
    * returns the contour sheets whose regions are incident to the spoke:
    * two for a contour spoke, and three for a skeleton spoke.
    *
    * \sa `Sheet::defining_contour_facets()`
    */
    std::vector<std::shared_ptr<Sheet> > defining_contour_facets() const
    {
      std::vector<SheetSPtr> result;
      for (const SheetWPtr& sheet_wptr : sheets_) {
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          for (const SheetSPtr& contour_sheet : sheet->defining_contour_facets()) {
            result.push_back(contour_sheet);
          }
        }
      }
      std::sort(result.begin(), result.end(), [](const SheetSPtr& l, const SheetSPtr& r) { return l->id() < r->id(); });
      result.erase(std::unique(result.begin(), result.end()), result.end());
      return result;
    }

    /*!
    * returns the other spoke incident to `node` in the given `sheet`, or a null pointer if there is
    * no such spoke.
    * \pre `sheet` contains this spoke, and `node` is either the source or target of this spoke.
    */
    std::shared_ptr<Spoke> next(const std::shared_ptr<Sheet>& sheet, const std::shared_ptr<Node>& node) const
    {
      CGAL_precondition(has_incident_sheet(sheet));
      CGAL_precondition(node == node_src_ || node == node_tgt_);
      SpokeSPtr result = SpokeSPtr();
      // check the spokes incident to the node
      const std::list<SpokeWPtr>& wspokes = node->spokes();
      typename std::list<SpokeWPtr>::const_iterator it = wspokes.begin();
      while (it != wspokes.end()) {
        const SpokeWPtr& spoke_wptr = *it++;
        CGAL_SS3_DEBUG_WPTR(spoke_wptr);
        if (SpokeSPtr spoke = spoke_wptr.lock()) {
          if (spoke.get() == this) {
            continue;
          }
          if (spoke->has_incident_sheet(sheet)) {
            result = spoke;
            break;
          }
        }
      }
      return result;
    }

    /*!
    * returns the 3D line supporting the spoke.
    */
    Line_3 supporting_line() const
    {
      Line_3 result;
      if (node_tgt_) {
        result = { node_src_->point(), node_tgt_->point() };
      } else if (velocity_.has_value()) {
        result = { node_src_->point(), *velocity_ };
      }
      return result;
    }

    /*!
    * returns combinatorial and geometrical information about the spoke as a string.
    */
    std::string to_string() const
    {
      std::string result(is_contour() ? "Spoke[*](" : "Spoke(");
      // Spoke ID
      if (id_ != -1) {
        result += "id=" + String_factory::fromInteger(id_) + ", ";
      } else {
        result += String_factory::fromPointer(this) + ", ";
      }
      // Node IDs
      result += "src=";
      if (node_src_) {
        result += String_factory::fromInteger(node_src_->id());
      } else {
        result += "-1";
      }
      result += ", tgt=";
      if (node_tgt_) {
        result += String_factory::fromInteger(node_tgt_->id());
      } else {
        result += "-1";
      }
      // Incident sheet IDs
      result += ", sheets={";
      bool first = true;
      for (const SheetWPtr& sheet_wptr : sheets_) {
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          if (!first) result += ", ";
          result += String_factory::fromInteger(sheet->id());
          first = false;
        }
      }
      result += "}";

      result += ")";
      return result;
    }

  protected:
    NodeSPtr node_src_;
    typename std::list<SpokeWPtr>::iterator node_src_list_it_;
    NodeSPtr node_tgt_;
    typename std::list<SpokeWPtr>::iterator tgt_list_it_;
    std::optional<Vector_3> velocity_; // no velocity for contour spokes
    typename std::list<SheetWPtr> sheets_; // every spoke has 3 sheets
    StraightSkeletonWPtr skel_;

    typename std::list<SpokeSPtr>::iterator list_it_;

    Id id_;
  };

public:
  /*!
  * The class `Sheet` represents a sheet of the straight skeleton, i.e., a 2D surface bounded by spokes,
  * which is either a facet of the polyhedron (a contour sheet), or the trace of an edge of the polyhedron
  * (a skeleton sheet).
  *
  * In the case of a partial straight skeleton, the sheet may be unbounded.
  *
  * \sa `CGAL::Straight_skeleton_3`
  * \sa `CGAL::Straight_skeleton_3::Node`
  * \sa `CGAL::Straight_skeleton_3::Spoke`
  */
  class Sheet
    : public std::enable_shared_from_this<Sheet>
  {
  public:
    /*!
    * the plane type used for the supporting plane of the sheet.
    */
    using Plane_3 = typename Geom_traits::Plane_3;

    /*!
    * the type used for the unique identifier of the sheet.
    */
    using Id = int;

    using NodeSPtr = std::shared_ptr<Node>;
    using SpokeSPtr = std::shared_ptr<Spoke>;
    using SheetSPtr = std::shared_ptr<Sheet>;

    using EdgeWPtr = typename Polyhedron::EdgeWPtr;
    using FacetSPtr = typename Polyhedron::FacetSPtr;

  public:
    Sheet()
      : id_(-1)
    { }

    ~Sheet()
    {
      facet_b_.reset();
      facet_f_.reset();
    }

    static SheetSPtr create()
    {
      return std::make_shared<Sheet>();
    }

    /*!
    * returns whether the sheet is a contour sheet, i.e., if it is a facet of the polyhedron.
    */
    bool is_contour() const
    {
      return !input_faces_.empty();
    }

    /*!
    * returns the contour sheets whose regions are incident to the sheet:
    * the sheet itself for a contour sheet, and otherwise the two contour sheets whose fronts meet
    * along the sheet, ordered such that the normal of `supporting_plane()` points from
    * the region of the first one to the region of the second one.
    */
    std::vector<std::shared_ptr<Sheet> > defining_contour_facets() const
    {
      if (is_contour()) {
        return { std::const_pointer_cast<Sheet>(this->shared_from_this()) };
      }
      CGAL_precondition(contour_sheets_[0] && contour_sheets_[1]);
      CGAL_assertion(contour_sheets_[0] != contour_sheets_[1]);
      return { contour_sheets_[0], contour_sheets_[1] };
    }

    void set_contour_sheets(const SheetSPtr& contour_sheet_b,
                            const SheetSPtr& contour_sheet_f)
    {
      CGAL_precondition(!is_contour());
      contour_sheets_ = { contour_sheet_b, contour_sheet_f };
    }

    /*!
    * returns the indices of the faces of the input mesh that form the contour sheet.
    *
    * The correspondence is with the input mesh *before* preprocessing: the indices of the faces
    * are taken from the named parameter `face_index_map` of `CGAL::create_straight_skeleton_3()`.
    * Adjacent coplanar faces of the input mesh form a single facet of the polyhedron, and the
    * perturbation step can split a facet into several facets, which then have the same input faces.
    *
    * \pre `is_contour()`
    */
    const std::vector<std::size_t>& input_faces() const
    {
      CGAL_precondition(is_contour());
      return input_faces_;
    }

    void set_input_faces(const std::vector<std::size_t>& input_faces)
    {
      CGAL_precondition(!input_faces.empty());
      input_faces_ = input_faces;
    }

    FacetSPtr get_facet_B() const
    {
      CGAL_SS3_DEBUG_SPTR(facet_b_);
      return facet_b_;
    }

    void set_facet_B(const FacetSPtr& facet_b)
    {
      CGAL_SS3_DEBUG_SPTR(facet_b);
      facet_b_ = facet_b;
    }

    FacetSPtr get_facet_F() const
    {
      CGAL_SS3_DEBUG_SPTR(facet_f_);
      return facet_f_;
    }

    void set_facet_F(const FacetSPtr& facet_f)
    {
      CGAL_SS3_DEBUG_SPTR(facet_f);
      facet_f_ = facet_f;
    }

    void add_edge(const EdgeWPtr& edge)
    {
      CGAL_precondition(STL_Extension::internal::weak_find(edges_.begin(), edges_.end(), edge) == edges_.end());
      edges_.push_back(edge);
    }

    void remove_edge(const EdgeWPtr& edge)
    {
      auto it = STL_Extension::internal::weak_find(edges_.begin(), edges_.end(), edge);
      if (it != edges_.end()) {
        edges_.erase(it);
      }
    }

    const std::list<EdgeWPtr>& edges() const
    {
      return edges_;
    }

    StraightSkeletonSPtr get_skeleton() const
    {
      return this->skel_.lock();
    }

    void set_skeleton(const StraightSkeletonWPtr& skel)
    {
      this->skel_ = skel;
    }

    typename std::list<SheetSPtr>::iterator get_list_it() const
    {
      return this->list_it_;
    }

    void set_list_it(typename std::list<SheetSPtr>::iterator list_it)
    {
      this->list_it_ = list_it;
    }

    /*!
    * returns the identifier of the sheet.
    */
    Id id() const
    {
      return this->id_;
    }

    void set_id(const Id id)
    {
      this->id_ = id;
    }

    /*!
    * returns the supporting plane of the sheet.
    */
    const Plane_3& supporting_plane() const
    {
      return this->plane_;
    }

    void set_plane(const Plane_3& plane)
    {
      this->plane_ = plane;
    }

    void add_node(const NodeSPtr& node)
    {
      CGAL_SS3_DEBUG_SPTR(node);
      CGAL_precondition((std::find(nodes_.begin(), nodes_.end(), node) == nodes_.end()));
      /*std::list<NodeSPtr>::iterator it =*/ nodes_.insert(nodes_.end(), node);
      const SheetWPtr self = this->weak_from_this();
      if (!node->has_incident_sheet(self)) {
        node->add_sheet(self);
      }
    }

    bool remove_node(const NodeSPtr& node)
    {
      CGAL_SS3_DEBUG_SPTR(node);
      bool result = false;
      nodes_.remove(node);
      result = node->remove_sheet(this->weak_from_this());
      return result;
    }

    void add_spoke(const SpokeSPtr& spoke)
    {
      CGAL_SS3_DEBUG_SPTR(spoke);
      /*std::list<SpokeSPtr>::iterator it =*/ spokes_.insert(spokes_.end(), spoke);
      spoke->add_sheet(this->weak_from_this());
    }

    bool remove_spoke(const SpokeSPtr& spoke)
    {
      CGAL_SS3_DEBUG_SPTR(spoke);
      bool result = false;
      spokes_.remove(spoke);
      result = spoke->remove_sheet(this->weak_from_this());
      return result;
    }

    // merge 'sheet' into this sheet.
    void merge(const SheetSPtr& sheet)
    {
      CGAL_SS3_DEBUG_SPTR(sheet);

      CGAL_precondition((this->facet_b_ == sheet->get_facet_B() && this->facet_f_ == sheet->get_facet_F()) ||
                        (this->facet_b_ == sheet->get_facet_F() && this->facet_f_ == sheet->get_facet_B()));

      // copy all spokes that do not yet exist in the sheet
      for (const SpokeSPtr& spoke : sheet->spokes()) {
        if (std::find(spokes_.begin(), spokes_.end(), spoke) == spokes_.end()) {
          add_spoke(spoke);
        }
      }

      // copy all nodes that do not yet exist in the sheet
      for (const NodeSPtr& node : sheet->nodes()) {
        if (std::find(nodes_.begin(), nodes_.end(), node) == nodes_.end()) {
          add_node(node);
        }
      }
    }

    /*!
    * returns the list of spokes of the sheet.
    * \note The spokes are neither ordered along the boundary of the sheet nor consistently oriented:
    *       use `Spoke::next()` to walk along the boundary of the sheet.
    */
    std::list<std::shared_ptr<Spoke> >& spokes()
    {
      return this->spokes_;
    }

    /*!
    * returns the list of spokes of the sheet.
    * \note The spokes are neither ordered along the boundary of the sheet nor consistently oriented:
    *       use `Spoke::next()` to walk along the boundary of the sheet.
    */
    const std::list<std::shared_ptr<Spoke> >& spokes() const
    {
      return this->spokes_;
    }

    /*!
    * returns the list of nodes of the sheet.
    */
    std::list<std::shared_ptr<Node> >& nodes()
    {
      return this->nodes_;
    }

    /*!
    * returns the list of nodes of the sheet.
    */
    const std::list<std::shared_ptr<Node> >& nodes() const
    {
      return this->nodes_;
    }

    /*!
    * returns combinatorial and geometrical information about the sheet as a string.
    */
    std::string to_string() const
    {
      std::stringstream result;
      result << (is_contour() ? "Sheet[*](" : "Sheet(");
      if (id_ != -1) {
        result << "id=" << String_factory::fromInteger(id_) << ", ";
      } else {
        result << String_factory::fromPointer(this) << ", ";
      }

      // node IDs
      result << "nodes={";
      bool first = true;
      for (const NodeSPtr& node : nodes_) {
        if (!first) result << ", ";
        result << String_factory::fromInteger(node->id());
        first = false;
      }
      result << "}, ";

      // spoke IDs
      result << "spokes={";
      first = true;
      for (const SpokeSPtr& spoke : spokes_) {
        if (!first) result << ", ";
        result << String_factory::fromInteger(spoke->id());
        first = false;
      }
      result << "}";

      result << ")";
      return result.str();
    }

  protected:
    // Facets of the **static** polyhedron.
    // Twice the same facet for a contour sheet.
    FacetSPtr facet_b_;
    FacetSPtr facet_f_;

    // for a skeleton sheet, the contour sheets of `facet_b_` and `facet_f_`
    std::array<SheetSPtr, 2> contour_sheets_;
    // for a contour sheet, the indices of its input faces (empty for other sheets)
    std::vector<std::size_t> input_faces_;

    Id id_;
    Plane_3 plane_;

    // these are edges of the *mutable* polyhedron, whose active movement traces the sheet
    std::list<EdgeWPtr> edges_;

    std::list<SpokeSPtr> spokes_;
    std::list<NodeSPtr> nodes_;
    StraightSkeletonWPtr skel_;

    typename std::list<SheetSPtr>::iterator list_it_;
  };

public:
  /// \name Types
  /// @{

  /// the type of the pointers to nodes stored in the skeleton
  using NodeSPtr = std::shared_ptr<Node>;
  /// the type of the pointers to nodes stored in incidence lists
  using NodeWPtr = std::weak_ptr<Node>;
  /// the type of the pointers to spokes stored in the skeleton
  using SpokeSPtr = std::shared_ptr<Spoke>;
  /// the type of the pointers to spokes stored in incidence lists
  using SpokeWPtr = std::weak_ptr<Spoke>;
  /// the type of the pointers to sheets stored in the skeleton
  using SheetSPtr = std::shared_ptr<Sheet>;
  /// the type of the pointers to sheets stored in incidence lists
  using SheetWPtr = std::weak_ptr<Sheet>;

  /// @}

public:
  ~Straight_skeleton_3()
  {
    polyhedron_.reset();
    sheets_.clear();
    spokes_.clear();
    nodes_.clear();
  }

  static StraightSkeletonSPtr create()
  {
    return std::make_shared<Straight_skeleton_3>();
  }

  void add_node(const NodeSPtr& node)
  {
    if (node->id() == -1)
      node->set_id(next_node_id_++);
    typename std::list<NodeSPtr>::iterator it = nodes_.insert(nodes_.end(), node);
    node->set_skeleton(this->weak_from_this());
    node->set_list_it(it);
  }

  bool remove_node(NodeSPtr node)
  {
    bool result = false;
    if (node->get_skeleton().get() == this) {
      nodes_.erase(node->get_list_it());
      node->set_skeleton(StraightSkeletonWPtr());
      node->set_list_it(typename std::list<NodeSPtr>::iterator());
      result = true;
    }
    return result;
  }

  void add_spoke(const SpokeSPtr& spoke)
  {
    if (spoke->id() == -1)
      spoke->set_id(next_spoke_id_++);
    typename std::list<SpokeSPtr>::iterator it = spokes_.insert(spokes_.end(), spoke);
    spoke->set_skeleton(this->weak_from_this());
    spoke->set_list_it(it);
  }

  bool remove_spoke(SpokeSPtr spoke)
  {
    bool result = false;
    if (spoke->get_skeleton().get() == this) {
      spokes_.erase(spoke->get_list_it());
      spoke->set_skeleton(StraightSkeletonWPtr());
      spoke->set_list_it(typename std::list<SpokeSPtr>::iterator());
      result = true;
    }
    return result;
  }

  void add_sheet(const SheetSPtr& sheet)
  {
    if (sheet->id() == -1)
      sheet->set_id(next_sheet_id_++);
    typename std::list<SheetSPtr>::iterator it = sheets_.insert(sheets_.end(), sheet);
    sheet->set_skeleton(this->weak_from_this());
    sheet->set_list_it(it);
  }

  bool remove_sheet(SheetSPtr sheet)
  {
    bool result = false;
    if (sheet->get_skeleton().get() == this) {
      sheets_.erase(sheet->get_list_it());
      sheet->set_skeleton(StraightSkeletonWPtr());
      sheet->set_list_it(typename std::list<SheetSPtr>::iterator());
      result = true;
    }
    return result;
  }

  void merge_sheets(const SheetSPtr& sheet_into,
                    const SheetSPtr& sheet_from)
  {
    CGAL_SS3_DEBUG_SPTR(sheet_into);
    CGAL_SS3_DEBUG_SPTR(sheet_from);

    sheet_into->merge(sheet_from);

    for (const NodeSPtr& node : sheet_from->nodes()) {
      node->remove_sheet(sheet_from);
    }
    for (const SpokeSPtr& spoke : sheet_from->spokes()) {
      spoke->remove_sheet(sheet_from);
    }
    remove_sheet(sheet_from);
  }

  PolyhedronSPtr get_polyhedron() const {
      return this->polyhedron_;
  }

  void set_polyhedron(const PolyhedronSPtr& polyhedron) {
      this->polyhedron_ = polyhedron;
  }

public:
  /*!
   * returns the sheets of the straight skeleton.
   */
  std::list<std::shared_ptr<Sheet> >& sheets()
  {
    return this->sheets_;
  }

  /*!
   * returns the sheets of the straight skeleton.
   */
  const std::list<std::shared_ptr<Sheet> >& sheets() const
  {
    return this->sheets_;
  }

  /*!
   * returns the spokes of the straight skeleton.
   */
  std::list<std::shared_ptr<Spoke> >& spokes()
  {
    return this->spokes_;
  }

  /*!
   * returns the spokes of the straight skeleton.
   */
  const std::list<std::shared_ptr<Spoke> >& spokes() const
  {
    return this->spokes_;
  }

  /*!
   * returns the nodes of the straight skeleton.
   */
  std::list<std::shared_ptr<Node> >& nodes()
  {
    return this->nodes_;
  }

  /*!
   * returns the nodes of the straight skeleton.
   */
  const std::list<std::shared_ptr<Node> >& nodes() const
  {
    return this->nodes_;
  }

public:
  // sets the identifiers of the elements to their positions in the lists
  void initialize_all_IDs()
  {
    int id = 0;
    for (const SheetSPtr& sheet : sheets_) {
      sheet->set_id(id++);
    }
    id = 0;
    for (const SpokeSPtr& spoke : spokes_) {
      spoke->set_id(id++);
    }
    id = 0;
    for (const NodeSPtr& node : nodes_) {
      node->set_id(id++);
    }
    next_sheet_id_ = static_cast<typename Sheet::Id>(sheets_.size());
    next_spoke_id_ = static_cast<typename Spoke::Id>(spokes_.size());
    next_node_id_ = static_cast<typename Node::Id>(nodes_.size());
  }

  bool is_consistent(bool no_unbounded_elements = false) const
  {
    bool result = true;

    // Check for duplicate elements
    {
      CGAL::unordered_flat_set<NodeSPtr> node_set;
      for (const NodeSPtr& node : nodes_) {
        if (!node_set.insert(node).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate node in nodes_ list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }
      }
      CGAL::unordered_flat_set<SpokeSPtr> spoke_set;
      for (const SpokeSPtr& spoke : spokes_) {
        if (!spoke_set.insert(spoke).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate spoke in spokes_ list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }
      }
      CGAL::unordered_flat_set<SheetSPtr> sheet_set;
      for (const SheetSPtr& sheet : sheets_) {
        if (!sheet_set.insert(sheet).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate sheet in sheets_ list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }
      }
    }

    // Check uniqueness of Node IDs
    {
      CGAL::unordered_flat_set<int> node_ids;
      for (const NodeSPtr& node : nodes_) {
        int id = node->id();
        if (!node_ids.insert(id).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate Node ID in nodes_ list: " << id);
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }
      }
    }
    // Check uniqueness of Spoke IDs
    {
      CGAL::unordered_flat_set<int> spoke_ids;
      for (const SpokeSPtr& spoke : spokes_) {
        int id = spoke->id();
        if (!spoke_ids.insert(id).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate Spoke ID in spokes_ list: " << id);
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }
      }
    }
    // Check uniqueness of Sheet IDs
    {
      CGAL::unordered_flat_set<int> sheet_ids;
      for (const SheetSPtr& sheet : sheets_) {
        int id = sheet->id();
        if (!sheet_ids.insert(id).second) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: duplicate Sheet ID in sheets_ list: " << id);
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }
      }
    }

    typename std::list<NodeSPtr>::const_iterator it_n = nodes_.begin();
    while (it_n != nodes_.end()) {
      const NodeSPtr& node = *it_n++;
      CGAL_SS3_DEBUG_SPTR(node);
      if (node->get_skeleton().get() != this) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: node's skeleton pointer is incorrect");
        CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
        result = false;
        break;
      }
      typename std::list<SpokeWPtr>::const_iterator it_a = node->spokes().begin();
      while (it_a != node->spokes().end()) {
        const SpokeWPtr& spoke_wptr = *it_a++;
        CGAL_SS3_DEBUG_WPTR(spoke_wptr);
        SpokeSPtr spoke = spoke_wptr.lock();
        if (spoke_wptr.expired() || !spoke) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid SpokeWPtr (expired or cannot lock) in node's spoke list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }

        if (std::find(spokes_.begin(), spokes_.end(), spoke) == spokes_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: node references a spoke not present in the skeleton's spoke list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }

        if (node != spoke->source() && node != spoke->target()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: incident spoke does not have node as endpoint");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }
      }
      typename std::list<SheetWPtr>::const_iterator it_s = node->sheets().begin();
      while (it_s != node->sheets().end()) {
        const SheetWPtr& sheet_wptr = *it_s++;
        CGAL_SS3_DEBUG_WPTR(sheet_wptr);
        SheetSPtr sheet = sheet_wptr.lock();
        if (sheet_wptr.expired() || !sheet) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid SheetWPtr (expired or cannot lock) in node's sheet list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }

        if (std::find(sheets_.begin(), sheets_.end(), sheet) == sheets_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: node references a sheet not present in the skeleton's sheet list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }

        const std::list<NodeSPtr>& nodes = sheet->nodes();
        if (nodes.end() == std::find(nodes.begin(), nodes.end(), node)) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: incident sheet does not have node");
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }
      }

      // In general position, a node is incident to four spokes and six sheets,
      // among which three contour spokes and three contour sheets for a contour node
      unsigned int num_spokes = 0, num_contour_spokes = 0;
      for (const SpokeWPtr& spoke_wptr : node->spokes()) {
        if (SpokeSPtr spoke = spoke_wptr.lock()) {
          ++num_spokes;
          if (spoke->is_contour()) {
            ++num_contour_spokes;
          }
        }
      }
      unsigned int num_sheets = 0, num_contour_sheets = 0;
      for (const SheetWPtr& sheet_wptr : node->sheets()) {
        if (SheetSPtr sheet = sheet_wptr.lock()) {
          ++num_sheets;
          if (sheet->is_contour()) {
            ++num_contour_sheets;
          }
        }
      }
      const unsigned int num_contours = node->is_contour() ? 3 : 0;
      if (num_spokes != 4 || num_sheets != 6 || num_contour_spokes != num_contours || num_contour_sheets != num_contours) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid number of incident spokes or sheets of node");
        CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
        CGAL_SS3_SKEL_DS_TRACE_V(1, "spokes: " << num_spokes << " (" << num_contour_spokes << " contour), "
                                    "sheets: " << num_sheets << " (" << num_contour_sheets << " contour)");
        result = false;
        break;
      }
    }

    typename std::list<SpokeSPtr>::const_iterator it_a = spokes_.begin();
    while (it_a != spokes_.end()) {
      const SpokeSPtr& spoke = *it_a++;
      CGAL_SS3_DEBUG_SPTR(spoke);
      SpokeWPtr spoke_wptr(spoke);

      if (spoke->get_skeleton().get() != this) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke's skeleton pointer is incorrect");
        CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
        result = false;
        break;
      }

      if (!spoke->source()) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke does not have source");
        result = false;
        break;
      }

      if (std::find(nodes_.begin(), nodes_.end(), spoke->source()) == nodes_.end()) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke source is not a node present in the skeleton's node list");
        CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->source()->to_string());
        result = false;
        break;
      }

      const std::list<SpokeWPtr>& wspokes = spoke->source()->spokes();
      if (wspokes.end() == STL_Extension::internal::weak_find(wspokes.begin(), wspokes.end(), spoke_wptr)) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke's source node does not have spoke");
        CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
        CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->source()->to_string());
        result = false;
        break;
      }

      if (spoke->has_target()) {
        if (std::find(nodes_.begin(), nodes_.end(), spoke->target()) == nodes_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke target is not a node present in the skeleton's node list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->target()->to_string());
          result = false;
          break;
        }

        const std::list<SpokeWPtr>& wspokes_tgt = spoke->target()->spokes();
        if (wspokes_tgt.end() == STL_Extension::internal::weak_find(wspokes_tgt.begin(), wspokes_tgt.end(), spoke_wptr)) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke's target node does not have spoke");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->target()->to_string());
          result = false;
          break;
        }
      } else {
        if (no_unbounded_elements) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke does not have target (full skeleton)");
          result = false;
          break;
        }
      }
      unsigned int num_sheets = 0, num_contour_sheets = 0;
      typename std::list<SheetWPtr>::const_iterator it_s = spoke->sheets().begin();
      while (it_s != spoke->sheets().end()) {
        const SheetWPtr& sheet_wptr = *it_s++;
        CGAL_SS3_DEBUG_WPTR(sheet_wptr);
        SheetSPtr sheet = sheet_wptr.lock();
        if (sheet_wptr.expired() || !sheet) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid SheetWPtr (expired or cannot lock) in spoke's sheet list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }

        if (std::find(sheets_.begin(), sheets_.end(), sheet) == sheets_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke references a sheet that is not present in the skeleton's sheet list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }

        ++num_sheets;
        if (sheet->is_contour()) {
          ++num_contour_sheets;
        }

        const std::list<SpokeSPtr>& spokes = sheet->spokes();
        if (spokes.end() == std::find(spokes.begin(), spokes.end(), spoke)) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: spoke's sheet does not have spoke");
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }
      }

      // a spoke is incident to three sheets, among which two contour sheets for a contour spoke
      if (num_sheets != 3 || num_contour_sheets != (spoke->is_contour() ? 2 : 0)) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid number of incident sheets of spoke");
        CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
        CGAL_SS3_SKEL_DS_TRACE_V(1, "sheets: " << num_sheets << " (" << num_contour_sheets << " contour)");
        result = false;
        break;
      }
    }
    typename std::list<SheetSPtr>::const_iterator it_s = sheets_.begin();
    while (it_s != sheets_.end()) {
      const SheetSPtr& sheet = *it_s++;
      CGAL_SS3_DEBUG_SPTR(sheet);
      SheetWPtr sheet_wptr(sheet);
      if (sheet->get_skeleton().get() != this) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet's skeleton pointer is incorrect");
        CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
        result = false;
        break;
      }
      if (!polyhedron_->has_facet(sheet->get_facet_B())) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet's facet B is not in the polyhedron");
        CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
        result = false;
      }
      if (!polyhedron_->has_facet(sheet->get_facet_F())) {
        CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet's facet F is not in the polyhedron");
        CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
        result = false;
      }
      typename std::list<NodeSPtr>::const_iterator it_n = sheet->nodes().begin();
      while (it_n != sheet->nodes().end()) {
        const NodeSPtr& node = *it_n++;
        CGAL_SS3_DEBUG_SPTR(node);

        if (std::find(nodes_.begin(), nodes_.end(), node) == nodes_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet references a node that is not present in the skeleton's node list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }

        const std::list<SheetWPtr>& wsheets = node->sheets();
        if (wsheets.end() == STL_Extension::internal::weak_find(wsheets.begin(), wsheets.end(), sheet_wptr)) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet's node does not have sheet");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
          result = false;
          break;
        }
      }

      // check that a node only has two incident spokes at most in the same sheet
      CGAL::unordered_flat_map<NodeSPtr, int> spoke_nodes;

      typename std::list<SpokeSPtr>::const_iterator it_a = sheet->spokes().begin();
      while (it_a != sheet->spokes().end()) {
        const SpokeSPtr& spoke = *it_a++;
        CGAL_SS3_DEBUG_SPTR(spoke);

        if (std::find(spokes_.begin(), spokes_.end(), spoke) == spokes_.end()) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet references a spoke that is not present in the skeleton's spoke list");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }

        const std::list<SheetWPtr>& wsheets = spoke->sheets();
        if (wsheets.end() == STL_Extension::internal::weak_find(wsheets.begin(), wsheets.end(), sheet_wptr)) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet's spoke does not have sheet");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
          result = false;
          break;
        }

        spoke_nodes[spoke->source()]++;
        if (spoke->has_target()) {
          spoke_nodes[spoke->target()]++;
        }
        for (const auto& [node, count] : spoke_nodes) {
          if (count > 2) {
            CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: sheet has a node with more than two incident spokes in the sheet");
            CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
            CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
            result = false;
            break;
          }
          CGAL_SS3_DEBUG_SPTR(node);
          const std::list<NodeSPtr>& nodes = sheet->nodes();
          if (nodes.end() == std::find(nodes.begin(), nodes.end(), node)) {
            CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: Nodes of spoke of sheet should be nodes of sheet");
            CGAL_SS3_SKEL_DS_TRACE_V(1, node->to_string());
            CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
            CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
            result = false;
            break;
          }
        }
      }

      // A contour sheet is bounded by contour spokes, and another sheet lies between the regions
      // of two distinct contour sheets of the skeleton
      if (sheet->is_contour()) {
        for (const SpokeSPtr& spoke : sheet->spokes()) {
          if (!spoke->is_contour()) {
            CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: contour sheet has a spoke that is not a contour");
            CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
            CGAL_SS3_SKEL_DS_TRACE_V(1, spoke->to_string());
            result = false;
            break;
          }
        }
      } else {
        const std::vector<SheetSPtr> contour_sheets = sheet->defining_contour_facets();
        if (contour_sheets.size() != 2 || contour_sheets[0] == contour_sheets[1] ||
            !contour_sheets[0]->is_contour() || !contour_sheets[1]->is_contour() ||
            contour_sheets[0]->get_skeleton().get() != this || contour_sheets[1]->get_skeleton().get() != this) {
          CGAL_SS3_SKEL_DS_TRACE_V(1, "Error: invalid contour sheets of sheet");
          CGAL_SS3_SKEL_DS_TRACE_V(1, sheet->to_string());
          result = false;
          break;
        }
      }
    }

    return result;
  }

  std::string to_string() const
  {
    std::stringstream sstr;
    sstr << "Straight_skeleton_3\n";
    sstr << "  Nodes:  " << nodes_.size() << std::endl;
    for (const NodeSPtr& node : nodes_) {
      sstr << "    " << node->to_string() << "\n";
    }
    sstr << "  Spokes:   " << spokes_.size() << std::endl;
    for (const SpokeSPtr& spoke : spokes_) {
      sstr << "    " << spoke->to_string() << "\n";
    }
    sstr << "  Sheets: " << sheets_.size() << std::endl;
    for (const SheetSPtr& sheet : sheets_) {
      sstr << "    " << sheet->to_string() << "\n";
    }
    return sstr.str();
  }

  // dumps skeleton nodes in an .xyz format
  void dump_nodes(const std::filesystem::path& filename,
                  const FT& time) const
  {
    std::ofstream nodes_out(filename);
    nodes_out.precision(17);
    for (const NodeSPtr& node : nodes_) {
      if (node->time() <= time) {
        nodes_out << node->point() << "\n";
      }
    }
    nodes_out.close();
  }

  // dumps spokes in a CGAL polylines format
  // If the skeleton isn't complete, partial spokes are drawn using their velocity,
  // and, if `time` is chosen too large, might overshoot the real spoke of the complete skeleton.
  void dump_spokes(const std::filesystem::path& filename,
                   const FT& time) const
  {
    std::ofstream spokes_out(filename);
    spokes_out.precision(17);
    for (const SpokeSPtr& spoke : spokes_) {
      CGAL_assertion(spoke->has_source());
      if (spoke->source()->time() >= time) {
        continue;
      }

      spokes_out << "2 ";
      spokes_out << spoke->source()->point() << " ";
      if (spoke->has_target() && spoke->target()->time() <= time) {
        spokes_out << spoke->target()->point() << "\n";
      } else {
        spokes_out << spoke->source()->point() + (time - spoke->source()->time()) * spoke->velocity() << "\n";
      }
    }
    spokes_out.close();
  }

protected:
  PolyhedronSPtr polyhedron_;

  std::list<NodeSPtr> nodes_;
  std::list<SpokeSPtr> spokes_;
  std::list<SheetSPtr> sheets_;

  typename Node::Id next_node_id_ = 0;
  typename Spoke::Id next_spoke_id_ = 0;
  typename Sheet::Id next_sheet_id_ = 0;
};

} // namespace CGAL

#endif // CGAL_STRAIGHT_SKELETON_3_H
