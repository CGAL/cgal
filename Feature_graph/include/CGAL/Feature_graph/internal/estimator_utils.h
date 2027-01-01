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

#ifndef CGAL_FEATURE_GRAPH_ESTIMATOR_UTILS_H
#define CGAL_FEATURE_GRAPH_ESTIMATOR_UTILS_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/image_Khalimsky_coordinates.h>

namespace CGAL {

namespace Feature_graph {

namespace internal
{

struct Dummy_sharpness_estimator
{
  typedef void Sharpness_number_type;
  template <typename DimensionTag, typename Descriptor, typename Domain>
  void operator()(const Descriptor& element_descriptor, const Domain& domain) const
  {
    CGAL_error_msg("Dummy sharpness estimator called.");
  }
};

struct Dummy_normal_estimator
{
  typedef void Normal_number_type;
  template <typename DimensionTag, typename Descriptor, typename Domain>
  void operator()(const Descriptor& element_descriptor, const Domain& domain) const
  {
    CGAL_error_msg("Dummy normal estimator called.");
  }
};

template <typename ElementValueMap, typename ValueType>
struct Image_container_estimator
{
  const ElementValueMap& element_value_map;

  Image_container_estimator(const ElementValueMap& element_value_map)
    : element_value_map(element_value_map)
  { }

  template <typename DimensionTag, typename Descriptor, typename Domain>
  ValueType operator()(const Descriptor& element_descriptor, const Domain& domain) const
  {
    return element_value_map.at(element_descriptor);
  }
};

template <typename ElementSharpnessMap, typename SharpnessType>
struct Image_container_sharpness_estimator
 : public Image_container_estimator<ElementSharpnessMap, SharpnessType>
{
  typedef SharpnessType Sharpness_number_type;
  using Base = Image_container_estimator<ElementSharpnessMap, SharpnessType>;

  Sharpness_number_type selection_threshold;

  Image_container_sharpness_estimator(const ElementSharpnessMap& sharpness_container, const Sharpness_number_type& selection_threshold)
    : Base(sharpness_container), selection_threshold(selection_threshold)
  { }

  template <typename DimensionTag, typename Descriptor, typename Domain>
  Sharpness_number_type operator()(const Descriptor& element_descriptor, const Domain& domain) const
  {
    return Base::template operator()<DimensionTag>(element_descriptor, domain) - selection_threshold;
  }
};

template <typename ElementNormalMap, typename NormalType>
struct Image_container_normal_estimator
 : public Image_container_estimator<ElementNormalMap, NormalType>
{
  typedef NormalType Normal_type;
  using Base = Image_container_estimator<ElementNormalMap, NormalType>;
  using Base::Base; // Inherit constructor from base class
};

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_ESTIMATOR_UTILS_H