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

#ifndef CGAL_FEATURE_GRAPH_IMAGE_AMBROSIOTORTORELLI_H
#define CGAL_FEATURE_GRAPH_IMAGE_AMBROSIOTORTORELLI_H

#include <CGAL/license/Feature_graph.h>

#include <cstddef>
#include <unordered_map>

#include <CGAL/Feature_graph/internal/DGtal_interface.h>
#include <CGAL/Feature_graph/internal/estimator_utils.h>

#include <boost/property_map/property_map.hpp>

namespace CGAL {

namespace Feature_graph {

template <typename Vector_3>
struct Image_AmbrosioTortorelli
{
public:
  typedef Vector_3 Normal_type;
  typedef double Sharpness_type;
  typedef internal::Image_container_sharpness_estimator<
      std::unordered_map<std::size_t, Sharpness_type>,
    Sharpness_type> Sharpness_estimator;
  typedef internal::Image_container_normal_estimator<
      std::unordered_map<std::size_t, Normal_type>,
    Normal_type> Normal_estimator;

  const static inline Sharpness_type default_selection_threshold = Sharpness_type(0.25);

  Image_AmbrosioTortorelli() { }

  template <typename Image>
  Image_AmbrosioTortorelli(const Image& image,
    const Sharpness_type& selection_threshold = default_selection_threshold,
    const float value_outside = 0.0,
    const double& alpha = 0.05, const double& lambda = 0.02,
    const double& width_start = 2.0, const double& width_end = 0.5, const double& width_divide = 2.0)
    : selection_threshold(selection_threshold)
  {
    using SharpnessPropertyMap = boost::associative_property_map<std::unordered_map<std::size_t, Sharpness_type>>;
    using NormalPropertyMap = boost::associative_property_map<std::unordered_map<std::size_t, Normal_type>>;
    internal::compute_AmbrosioTortorelli_on_labelled_image<Image, SharpnessPropertyMap, Sharpness_type, NormalPropertyMap, Normal_type>(
        image, SharpnessPropertyMap(sharpness_values), NormalPropertyMap(normals),
        alpha, lambda, width_start, width_end, width_divide, value_outside);
  }

  Sharpness_estimator sharpness_estimator() const
  {
    return Sharpness_estimator(sharpness_values, selection_threshold);
  }
  Normal_estimator normal_estimator() const
  {
    return Normal_estimator(normals);
  }

  // Undocumented
  // writes selection threshold, then khalimsky indice with sharpness values
  bool write_sharpness(std::ostream& out) const
  {
    if(!out)
      return false;
    out << "SHARPNESS " << selection_threshold << "\n";
    out << sharpness_values.size() << "\n";
    for(const auto& kv : sharpness_values)
      out << kv.first << " " << kv.second << "\n";
    return true;
  }
  // writes khalimsky indices with normals
  bool write_normals(std::ostream& out) const
  {
    if (!out)
      return false;
    out << "NORMAL\n";
    out << normals.size() << "\n";
    for(const auto& kv : normals)
    {
      Normal_type normal = kv.second;
      out << kv.first << " " << static_cast<double>(normal[0]) << " " << static_cast<double>(normal[1]) << " " << static_cast<double>(normal[2]) << "\n";
    }
    return true;
  }
  bool read_sharpness(std::istream& in)
  {
    if(!in)
      return false;
    std::string magic;
    in >> magic;
    if(magic != "SHARPNESS")
      return false;
    in >> selection_threshold;
    if(!in)
      return false;
    std::size_t size;
    in >> size;
    if(!in)
      return false;
    sharpness_values.clear();
    for(std::size_t i = 0; i < size; ++i)
    {
      std::size_t key;
      Sharpness_type value;
      in >> key >> value;
      if(!in)
        return false;
      sharpness_values[key] = value;
    }
    return true;
  }
  bool read_normals(std::istream& in)
  {
    if(!in)
      return false;
    std::string magic;
    in >> magic;
    if(magic != "NORMAL")
      return false;
    std::size_t size;
    in >> size;
    if(!in)
      return false;
    normals.clear();
    for(std::size_t i = 0; i < size; ++i)
    {
      std::size_t key;
      double x, y, z;
      in >> key >> x >> y >> z;
      if(!in)
        return false;
      normals[key] = Normal_type(x, y, z);
    }
    return true;
  }

private:
  std::unordered_map<std::size_t, Sharpness_type> sharpness_values; // on pointels, linels and surfels
  std::unordered_map<std::size_t, Normal_type> normals; // only on surfels
  Sharpness_type selection_threshold;
};

} /* namespace Feature_graph */

} /* namespace CGAL */

#endif // CGAL_FEATURE_GRAPH_IMAGE_AMBROSIOTORTORELLI_H