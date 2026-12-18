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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_DGTAL_INTERFACE_H
#define CGAL_FEATURE_GRAPH_INTERNAL_DGTAL_INTERFACE_H

#include <CGAL/license/Feature_graph.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <vector>

#include <boost/math/constants/constants.hpp>

#include <DGtal/base/Common.h>
#include <DGtal/graph/BreadthFirstVisitor.h>
#include <DGtal/helpers/Shortcuts.h>
#include <DGtal/helpers/ShortcutsGeometry.h>
#include <DGtal/helpers/StdDefs.h>
// This file must be included before CGAL files that uses Eigen.
#include <DGtal/dec/ATSolver2D.h>
#include <DGtal/dec/DiscreteExteriorCalculusFactory.h>

#include <CGAL/Feature_graph/internal/image_Khalimsky_coordinates.h>
#include <CGAL/assertions.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// The image is borrowed and must remain alive while this wrapper is used.
template <typename Image>
struct Labelled_image_to_binary_wrapper
{
  typedef std::array<int, 3> Point;

  std::reference_wrapper<const Image> image;
  std::size_t xdim;
  std::size_t ydim;
  std::size_t zdim;
  float label;
  float value_outside;
  std::size_t padding;

  Labelled_image_to_binary_wrapper(const Image& image, const float& label, const float& value_outside, const std::size_t& padding = 1)
    : image(std::cref(image)), xdim(image.xdim()), ydim(image.ydim()), zdim(image.zdim()),
      label(label), value_outside(value_outside), padding(padding)
  { }
  template <typename IntegerVector_3>
  bool operator()(const IntegerVector_3& coords) const
  {
    // Catch the added padding around the image
    if (coords[0] < padding || coords[1] < padding || coords[2] < padding ||
        coords[0] >= xdim + padding || coords[1] >= ydim + padding || coords[2] >= zdim + padding)
      return value_outside == label;
    return image.get().value(coords[0]-padding, coords[1]-padding, coords[2]-padding) == label;
  }
};

template <typename KSpace, typename Image>
void make_DGtal_surfaces_from_image(const KSpace& kSpace, const Image& image,
  std::vector<DGtal::CountedPtr<typename DGtal::Shortcuts<KSpace>::DigitalSurface>>& surfaces,
  std::vector<float>& surfaces_domain,
  const float& value_outside = 0.0,
  const std::size_t& padding = 1)
{
  using SH = DGtal::Shortcuts<KSpace>;
  using SHG = DGtal::ShortcutsGeometry<KSpace>;
  DGtal::Parameters params = SH::defaultParameters() | SHG::defaultParameters();
  // find all image labels
  std::set<float> labels;
  for (std::size_t z = 0; z < image.zdim(); z++)
  for (std::size_t y = 0; y < image.ydim(); y++)
  for (std::size_t x = 0; x < image.xdim(); x++)
  {
    labels.insert(image.value(x,y,z));
  }
  labels.erase(value_outside);
  // create a surface per label
  for (const float& label : labels)
  {
    DGtal::CountedPtr<Labelled_image_to_binary_wrapper<Image>> binary_image_ptr(
      new Labelled_image_to_binary_wrapper<Image>(image, label, value_outside, padding));
    surfaces.push_back(SH::makeDigitalSurface(binary_image_ptr, kSpace, params));
    surfaces_domain.push_back(label);
  }
}

template <typename KSpace>
struct Similar_normal_predicate
{
  using SH = DGtal::Shortcuts<KSpace>;
  using RealVector = typename SH::RealVector;
  using RealVectors = typename SH::RealVectors;

  using Vertex = typename SH::SCell;

  const RealVector* base_normal = nullptr;
  const RealVectors* normals = nullptr;
  const std::map<Vertex, std::size_t>* surfel_scell_index = nullptr;
  const double* cos_angle_threshold = nullptr;

  Similar_normal_predicate(const double &cos_angle_threshold,
    const RealVector& base_normal,
    const RealVectors& normals,
    const std::map<Vertex, std::size_t>& surfel_scell_index)
    : cos_angle_threshold(&cos_angle_threshold), base_normal(&base_normal), normals(&normals),
      surfel_scell_index(&surfel_scell_index)
  {}

  bool operator()(const Vertex &surfel) const
  {
    const std::size_t& surfel_id = surfel_scell_index->at(surfel);
    const RealVector& surfel_normal = (*normals)[surfel_id];
    const double& cos_normal_angle = base_normal->dot(surfel_normal);
    return cos_normal_angle > *cos_angle_threshold;
  }
};

// regularizes the normal estimation.
// For each surfel, a patch is created that contains surfels
// that have normal close to the initial surfel.
// If the patch has a few number of surfel, then invert the normal of the initial surfel.
template <typename KSpace>
void regularize_inversion_on_normals(
  const typename DGtal::Shortcuts<KSpace>::DigitalSurface &surface,
  const typename DGtal::Shortcuts<KSpace>::SurfelRange &surfels,
  typename DGtal::Shortcuts<KSpace>::RealVectors &normals,
  const double angle_threshold = boost::math::constants::pi<double>()*.25,
  const std::size_t number_of_surfel_threshold = 8)
{
  using SH = DGtal::Shortcuts<KSpace>;
  using SCell = typename SH::SCell;
  using RealVector = typename SH::RealVector;
  using RealVectors = typename SH::RealVectors;
  const double &cos_angle_threshold = std::cos(angle_threshold);

  std::map<SCell, std::size_t> surfel_scell_index;
  for (std::size_t surfel_id = 0, nb_surfel = surfels.size(); surfel_id < nb_surfel; surfel_id++)
  {
    surfel_scell_index.emplace(surfels[surfel_id], surfel_id);
  }
  for (std::size_t surfel_id = 0, nb_surfel = surfels.size(); surfel_id < nb_surfel; surfel_id++)
  {
    const SCell& surfel_scell = surfels[surfel_id];
    const RealVector &surfel_normal = normals[surfel_id];
    Similar_normal_predicate<KSpace> normal_predicate(
      cos_angle_threshold, surfel_normal, normals, surfel_scell_index);
    DGtal::BreadthFirstVisitor<typename SH::DigitalSurface> visitor( surface, surfel_scell );
    std::size_t visited_surfel_number = 0;
    while (!visitor.finished() && visited_surfel_number < number_of_surfel_threshold)
    {
      visited_surfel_number++;
      visitor.expand(normal_predicate);
    }
    if (visited_surfel_number < number_of_surfel_threshold)
    {
      for (const SCell &surfel_inverted : visitor.markedVertices())
      {
        normals[surfel_scell_index.at(surfel_inverted)] *= -1.0;
      }
    }
  }
}

template <typename IntegerPoint>
IntegerPoint remove_padding_kpace(const IntegerPoint& k_point, const std::size_t padding)
{
  IntegerPoint result = k_point;
  const std::size_t k_space_padding = 2*padding;
  CGAL_assertion(result[0] >= k_space_padding);
  CGAL_assertion(result[1] >= k_space_padding);
  CGAL_assertion(result[2] >= k_space_padding);
  result[0] -= k_space_padding;
  result[1] -= k_space_padding;
  result[2] -= k_space_padding;
  return result;
}

// normals are for surfaces
// values are for all elements
// values already present in property maps are replaced on conflict
template <typename KSpace,
  typename SharpnessPropertyMap, typename Sharpness_type,
  typename SurfelNormalPropertyMap, typename NormalType>
void compute_AT_normals_and_values_from_surface(
  const KSpace& kSpace,
  const typename DGtal::Shortcuts<KSpace>::DigitalSurface &surface,
  const typename DGtal::Shortcuts<KSpace>::CellRange &pointels,
  const typename DGtal::Shortcuts<KSpace>::CellRange &linels,
  const typename DGtal::Shortcuts<KSpace>::CellRange &surfels,
  const typename DGtal::Shortcuts<KSpace>::SurfelRange &signed_surfels,
  const typename DGtal::Shortcuts<KSpace>::RealVectors &normals,
  SharpnessPropertyMap sharpness_property_map,
  SurfelNormalPropertyMap surfel_normal_property_map,
  const double alpha = 0.05,
  const double lambda = 0.02,
  const double width_start = 2.0,
  const double width_end = 0.25,
  const double width_divide = 2.0,
  const std::size_t padding = 1)
{
  using SH = DGtal::Shortcuts<KSpace>;

  // create solver
  using CalculusFactory = DGtal::DiscreteExteriorCalculusFactory<DGtal::EigenLinearAlgebraBackend>;
  const auto calculus =
    CalculusFactory::createFromNSCells<2>(signed_surfels.begin(), signed_surfels.end());
  DGtal::ATSolver2D<KSpace> at_solver(calculus, 1);
  at_solver.initInputVectorFieldU2(normals, signed_surfels.cbegin(), signed_surfels.cend());
  at_solver.setUp(alpha, lambda);
  at_solver.solveGammaConvergence(width_start, width_end, width_divide);

  // recover normals on surfels
  std::vector<typename SH::RealVector> out_surfel_normals;
  out_surfel_normals.resize(normals.size());
  at_solver.getOutputVectorFieldU2(
    out_surfel_normals, signed_surfels.cbegin(), signed_surfels.cend());

  // $max = dim - 1 + 2*padding$ and $k\_dim = dim * 2 + 1$
  // => $k\_dim = (max + 1 - 2*padding) * 2 + 1$
  // => $k\_dim = 2*max - 4*padding + 3$
  std::size_t k_dim_x = 2*kSpace.max(0) - 4*padding + 3;
  std::size_t k_dim_y = 2*kSpace.max(1) - 4*padding + 3;

  for (std::size_t surfel_id = 0, number_of_signed_surfels = signed_surfels.size();
    surfel_id < number_of_signed_surfels; surfel_id++)
  {
    const typename SH::SCell& surfel_cell = signed_surfels[surfel_id];
    const typename SH::RealVector& normal = out_surfel_normals[surfel_id];
    // remove the padding to get the original KSpace coordinates
    auto surfel_kspace_coords = remove_padding_kpace(kSpace.sKCoords(surfel_cell), padding);
    CGAL_assertion(surfel_kspace_coords[0] < k_dim_x);
    CGAL_assertion(surfel_kspace_coords[1] < k_dim_y);
    CGAL_assertion(surfel_kspace_coords[2] < 2*kSpace.max(2) - 4*padding + 3);
    const std::size_t surfel_coordinate_index =
      get_Khalimsky_index_from_Khalimsky_coordinates(k_dim_x, k_dim_y, surfel_kspace_coords);
    put(surfel_normal_property_map, surfel_coordinate_index,
      NormalType(normal[0], normal[1], normal[2]));
  }

  // recover sharpness on pointels
  std::vector<double> out_pointel_values;
  out_pointel_values.resize(pointels.size());
  at_solver.getOutputScalarFieldV0(
    out_pointel_values, pointels.cbegin(), pointels.cend(), at_solver.Average);
  for (std::size_t pointel_id = 0, number_of_pointels = pointels.size();
    pointel_id < number_of_pointels; pointel_id++)
  {
    const typename SH::Cell& pointel_cell = pointels[pointel_id];
    // convert AT values (0 is sharp, 1 is smooth) to sharpness measure (1 is sharp, 0 is smooth)
    const double& value = 1.0 - out_pointel_values[pointel_id];
    // remove the padding to get the original KSpace coordinates
    auto pointel_kspace_coords = remove_padding_kpace(kSpace.uKCoords(pointel_cell), padding);
    CGAL_assertion(pointel_kspace_coords[0] < k_dim_x);
    CGAL_assertion(pointel_kspace_coords[1] < k_dim_y);
    CGAL_assertion(pointel_kspace_coords[2] < 2*kSpace.max(2) - 4*padding + 3);
    const std::size_t pointel_coordinate_index =
      get_Khalimsky_index_from_Khalimsky_coordinates(k_dim_x, k_dim_y, pointel_kspace_coords);
    put(sharpness_property_map, pointel_coordinate_index, Sharpness_type(value));
  }

  // recover sharpness on linel
  std::vector<double> out_linel_values;
  out_linel_values.resize(linels.size());
  at_solver.getOutputScalarFieldV0(
    out_linel_values, linels.cbegin(), linels.cend(), at_solver.Average);
  for (std::size_t linel_id = 0, number_of_linels = linels.size();
    linel_id < number_of_linels; linel_id++)
  {
    const typename SH::Cell& linel_cell = linels[linel_id];
    // convert AT values (0 is sharp, 1 is smooth) to sharpness measure (1 is sharp, 0 is smooth)
    const double& value = 1.0 - out_linel_values[linel_id];
    // remove the padding to get the original KSpace coordinates
    auto linel_kspace_coords = remove_padding_kpace(kSpace.uKCoords(linel_cell), padding);
    CGAL_assertion(linel_kspace_coords[0] < k_dim_x);
    CGAL_assertion(linel_kspace_coords[1] < k_dim_y);
    CGAL_assertion(linel_kspace_coords[2] < 2*kSpace.max(2) - 4*padding + 3);
    const std::size_t linel_coordinate_index =
      get_Khalimsky_index_from_Khalimsky_coordinates(k_dim_x, k_dim_y, linel_kspace_coords);
    put(sharpness_property_map, linel_coordinate_index, Sharpness_type(value));
  }

  // recover sharpness on surfel
  std::vector<double> out_surfel_values;
  out_surfel_values.resize(surfels.size());
  at_solver.getOutputScalarFieldV0(
    out_surfel_values, surfels.cbegin(), surfels.cend(), at_solver.Average);
  for (std::size_t surfel_id = 0, number_of_surfels = surfels.size();
    surfel_id < number_of_surfels; surfel_id++)
  {
    const typename SH::Cell& surfel_cell = surfels[surfel_id];
    // convert AT values (0 is sharp, 1 is smooth) to sharpness measure (1 is sharp, 0 is smooth)
    const double& value = 1.0 - out_surfel_values[surfel_id];
    // remove the padding to get the original KSpace coordinates
    auto surfel_kspace_coords = remove_padding_kpace(kSpace.uKCoords(surfel_cell), padding);
    CGAL_assertion(surfel_kspace_coords[0] < k_dim_x);
    CGAL_assertion(surfel_kspace_coords[1] < k_dim_y);
    CGAL_assertion(surfel_kspace_coords[2] < 2*kSpace.max(2) - 4*padding + 3);
    const std::size_t surfel_coordinate_index =
      get_Khalimsky_index_from_Khalimsky_coordinates(k_dim_x, k_dim_y, surfel_kspace_coords);
    put(sharpness_property_map, surfel_coordinate_index, Sharpness_type(value));
  }
}

// SharpnessPropertyMap assigns a sharpness value for each element of the image
//      It must define `put(SharpnessPropertyMap map, std::size_t element_index, SharpnesValue sharpness)`
// SurfelNormalPropertyMap assigns a normal for each surfel of the image
//      It must define `put(SurfelNormalPropertyMap map, std::size_t surfel_index, NormalVector normal)`
template <typename Image,
  typename SharpnessPropertyMap, typename Sharpness_type,
  typename SurfelNormalPropertyMap, typename NormalVector>
void compute_AmbrosioTortorelli_on_labelled_image(const Image& image,
  SharpnessPropertyMap sharpness_property_map,
  SurfelNormalPropertyMap surfel_normal_property_map,
  const double alpha = 0.05,
  const double lambda = 0.02,
  const double width_start = 2.0,
  const double width_end = 0.25,
  const double width_divide = 2.0,
  const float value_outside = 0.0)
{
  // make a DGtal surface for each volume of the labeled image
  using KSpace = DGtal::Z3i::KSpace;
  using SH = DGtal::Shortcuts<KSpace>;
  using SHG = DGtal::ShortcutsGeometry<KSpace>;
  using DigitalSurface = typename SH::DigitalSurface;
  using Integer_point = typename KSpace::Point;
  DGtal::Parameters params = SH::defaultParameters() | SHG::defaultParameters();
  // add voxel padding to kspace as DGtal surfaces do not include surface with outside voxels
  const std::size_t padding = 1;
  Integer_point lastPoint;
  lastPoint[0] = image.xdim() - 1 + 2*padding;
  lastPoint[1] = image.ydim() - 1 + 2*padding;
  lastPoint[2] = image.zdim() - 1 + 2*padding;
  KSpace kSpace = SH::getKSpace(Integer_point::zero, lastPoint, params);
  std::vector<DGtal::CountedPtr<DigitalSurface>> surfaces;
  std::vector<float> surfaces_domain;
  make_DGtal_surfaces_from_image<KSpace, Image>(kSpace, image, surfaces, surfaces_domain, value_outside);
  // compute sharpness and normals
  for (std::size_t surface_index = 0, number_of_surfaces = surfaces.size();
    surface_index < number_of_surfaces; surface_index++)
  {
    DGtal::CountedPtr<DigitalSurface> surface_pointer = surfaces[surface_index];
    const float& domain = surfaces_domain[surface_index];
    Labelled_image_to_binary_wrapper binary_image(image, domain, value_outside, padding);
    // compute initial normals
    typename SH::SurfelRange signed_surfels = SH::getSurfelRange(surface_pointer, params);
    typename SH::RealVectors normals =
      SHG::getIINormalVectors(binary_image, kSpace, signed_surfels, params);
    regularize_inversion_on_normals<KSpace>(*surface_pointer, signed_surfels, normals);
    // compute AmbrosioTortorelli
    typename SH::CellRange pointels = SH::getCellRange(surface_pointer, 0);
    typename SH::CellRange linels = SH::getCellRange(surface_pointer, 1);
    // typename SH::CellRange surfels = SH::getCellRange(surface_pointer, 2);
    typename SH::CellRange surfels;
    surfels.resize(signed_surfels.size());
    std::transform(signed_surfels.cbegin(), signed_surfels.cend(), surfels.begin(),
      [&] (const typename KSpace::SCell& c) { return kSpace.uCell( kSpace.sKCoords(c) ); } );
    compute_AT_normals_and_values_from_surface
      <KSpace, SharpnessPropertyMap, Sharpness_type, SurfelNormalPropertyMap, NormalVector>(
      /*In */ kSpace, *surface_pointer, pointels, linels, surfels, signed_surfels, normals,
      /*Out*/ sharpness_property_map, surfel_normal_property_map,
      /*Optional In*/ alpha, lambda, width_start, width_end, width_divide, padding);
    }
  }

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */

#endif // CGAL_FEATURE_GRAPH_INTERNAL_DGTAL_INTERFACE_H