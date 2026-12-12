// Copyright (c) 2026 GeometryFactory
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Ange Clement

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_GRAPH_DEFINITIONS_H
#define CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_GRAPH_DEFINITIONS_H

#include <CGAL/license/Feature_graph.h>

#include <cstddef>
#include <list>
#include <variant>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>

namespace CGAL
{

namespace Feature_graph
{

namespace internal
{

template <typename Vertex>
using Line = std::list<Vertex>;
template <typename Vertex>
using Polyline = std::vector<Line<Vertex> >;

// feature graph type returned by detect_sharp_features. Optimized for fast iterations.
template <typename K>
using Feature_graph =
  boost::adjacency_list<boost::listS, boost::vecS, boost::undirectedS, typename K::Point_3>;

// feature graph type used for at the creation.
// Optimized for fast addition and removal of elements, but do not store points.
// Preserve vertex and edge iterators on addition and removal
using Construction_feature_graph =
  boost::adjacency_list<boost::listS, boost::listS, boost::undirectedS,
    boost::property<boost::vertex_index_t, std::size_t>>;

// variable type that can hold either a vertex, halfedge, or face descriptor of the input mesh
template <typename FaceListGraph>
using Face_list_graph_descriptor_holder = std::variant<
  typename boost::graph_traits<FaceListGraph>::vertex_descriptor,
  typename boost::graph_traits<FaceListGraph>::halfedge_descriptor,
  typename boost::graph_traits<FaceListGraph>::face_descriptor>;

} // namespace internal

} // namespace Feature_graph

} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_GRAPH_DEFINITIONS_H