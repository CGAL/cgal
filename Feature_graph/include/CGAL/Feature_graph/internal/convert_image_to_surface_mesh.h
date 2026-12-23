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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_CONVERT_IMAGE_TO_SURFACE_MESH_H
#define CGAL_FEATURE_GRAPH_INTERNAL_CONVERT_IMAGE_TO_SURFACE_MESH_H

#include <CGAL/license/Feature_graph.h>

#include <array>
#include <cstddef>
#include <iterator>
#include <map>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>

#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup_extension.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/assertions.h>
#include <CGAL/Surface_mesh.h>

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
#include <CGAL/Feature_graph/internal/debugging_methods.h>
#endif

namespace CGAL
{

namespace Feature_graph
{

namespace internal
{

template <typename Image>
float image_value_with_check(
  const Image& image, const int& i, const int&  j, const int&  k, const float& value_outside = 0)
{
  if ( i >= 0 && static_cast<std::size_t>(i) < image.xdim() &&
        j >= 0 && static_cast<std::size_t>(j) < image.ydim() &&
        k >= 0 && static_cast<std::size_t>(k) < image.zdim() )
    return image.value(i, j, k);
  else
    return value_outside;
}

template <typename Point_3>
struct Get_points_property_from_surface_mesh
{
  using Mesh = Surface_mesh<Point_3>;
  using vertex_descriptor = typename boost::graph_traits<Mesh>::vertex_descriptor;
  using Points_property = typename Mesh::template Property_map<vertex_descriptor, Point_3>;
  Points_property& operator()(const std::size_t mesh_index, Mesh& mesh) const
  {
    return mesh.points();
  }
};

// Creates a loop with its order determined by the surfel orientation
struct Boolean_orientation_swapper
{
  const bool orientation;
  Boolean_orientation_swapper(const Boolean_orientation_swapper& other) : orientation(other.orientation) {}
  Boolean_orientation_swapper(const bool orientation) : orientation(orientation) {}
  // input surfel points are ordered following the surfel normal axis
  // axis x --> first y then z : (0,0,0), (0,1,0), (0,0,1), (0,1,1)
  // axis y --> first z then x : (0,0,0), (0,0,1), (1,0,0), (1,0,1)
  // axis z --> first x then y : (0,0,0), (1,0,0), (0,1,0), (1,1,0)
  template <typename SurfelPoint>
  void operator()(std::array<SurfelPoint, 4>& surfel_points) const
  {
    if (orientation)
      std::swap(surfel_points[0], surfel_points[1]); // 0 1 2 3 --> 1 0 2 3
    else
      std::swap(surfel_points[2], surfel_points[3]); // 0 1 2 3 --> 0 1 3 2
  }
};

struct Get_surface_mesh_domains_and_orientations
{
  typedef std::array<float,2> Mesh_domain;
  typedef Boolean_orientation_swapper Orientation;
  template <typename DomainOutputIterator, typename OrientationOutputIterator>
  void operator()(
    const int& axis, const int& i, const int& j, const int& k,
    const float& base_value, const float& neighbor_value,
    DomainOutputIterator domain_out, OrientationOutputIterator orientation_out) const
  {
    const bool orientation = (base_value < neighbor_value);
    Mesh_domain surface_domain = {base_value, neighbor_value};
    if (!orientation)
      std::swap(surface_domain[0], surface_domain[1]);

    *domain_out++ = surface_domain;
    *orientation_out++ = Orientation(orientation);
  }
};

struct Get_volume_mesh_domains_and_orientations
{
  typedef float Mesh_domain;
  typedef Boolean_orientation_swapper Orientation;
  // outputs domain around a surfel with their orientation
  // `domain_out[i]` and `orientation_out[i]` refer to the same size.
  template <typename DomainOutputIterator, typename OrientationOutputIterator>
  void operator()(
    const int& axis, const int& i, const int& j, const int& k,
    const float& base_value, const float& neighbor_value,
    DomainOutputIterator domain_out, OrientationOutputIterator orientation_out) const
  {
    *domain_out++ = base_value;
    *orientation_out++ = Orientation(false);
    *domain_out++ = neighbor_value;
    *orientation_out++ = Orientation(true);
  }
};

template <typename Point, typename MeshDomain>
struct Image_polygon_soup
{
  std::vector<Point> points_;
  std::vector<std::array<std::size_t, 4>> polygons_;
  std::unordered_map<std::size_t, std::size_t> pointel_to_vertex_map_;
  MeshDomain domain_;

  MeshDomain& domain() { return domain_; }
  const MeshDomain& domain() const { return domain_; }
  std::unordered_map<std::size_t, std::size_t>& pointel_to_vertex_map()
  { return pointel_to_vertex_map_; }
  const std::unordered_map<std::size_t, std::size_t>& pointel_to_vertex_map() const
  { return pointel_to_vertex_map_; }
  std::vector<std::array<std::size_t, 4>>& polygons() { return polygons_; }
  const std::vector<std::array<std::size_t, 4>>& polygons() const { return polygons_; }
  std::vector<Point>& points() { return points_; }
  const std::vector<Point>& points() const { return points_; }

  std::size_t add_vertex(const Point& point)
  {
    const std::size_t index = points_.size();
    points_.push_back(point);
    return index;
  }

  std::size_t add_polygon(const std::array<std::size_t, 4>& polygon)
  {
    const std::size_t index = polygons_.size();
    polygons_.push_back(polygon);
    return index;
  }
};

// get the four points and image index of a surfel
template <typename Point_3>
struct Get_surfel_points_and_image_indices
{
  const double vx;
  const double vy;
  const double vz;
  const double tx;
  const double ty;
  const double tz;
  const int xdim;
  const int ydim;
  const int zdim;
  // on each dimension, add one to the image point index to represent the border
  const int xdim_p;
  const int ydim_p;
  const int xydim_p;

  template <typename Image>
  Get_surfel_points_and_image_indices(const Image& image)
    : xdim(static_cast<int>(image.xdim())),
      ydim(static_cast<int>(image.ydim())),
      zdim(static_cast<int>(image.zdim())),
      vx(image.vx()), vy(image.vy()), vz(image.vz()),
      tx(image.tx()), ty(image.ty()), tz(image.tz()),
      xdim_p(xdim+1), ydim_p(ydim+1), xydim_p(ydim_p*xdim_p)
  { }

  // output surfel points are ordered following the surfel normal axis
  // axis x --> first y then z : (0,0,0), (0,1,0), (0,0,1), (0,1,1)
  // axis y --> first z then x : (0,0,0), (0,0,1), (1,0,0), (1,0,1)
  // axis z --> first x then y : (0,0,0), (1,0,0), (0,1,0), (1,1,0)
  void operator()(
    const int& axis, const int& i, const int& j, const int& k,
    std::array<std::size_t, 4>& image_indices,
    std::array<Point_3, 4>& points) const
  {
    std::array<int, 3> base_image_point{0,0,0};
    std::array<int, 3> u_axis{0,0,0};
    std::array<int, 3> v_axis{0,0,0};
    base_image_point[axis] = 1;
    u_axis[(axis+1)%3] = 1;
    v_axis[(axis+2)%3] = 1;
    CGAL_assertion(i + base_image_point[0] >= 0);
    CGAL_assertion(j + base_image_point[1] >= 0);
    CGAL_assertion(k + base_image_point[2] >= 0);
    const std::size_t i_base = i + base_image_point[0];
    const std::size_t j_base = j + base_image_point[1];
    const std::size_t k_base = k + base_image_point[2];
    for (std::size_t v = 0; v < 2; v++)
      for (std::size_t u = 0; u < 2; u++)
      {
        const std::size_t surfel_vertices_index = v*2+u;
        const std::size_t i_vertex = i_base + u * u_axis[0] + v * v_axis[0];
        const std::size_t j_vertex = j_base + u * u_axis[1] + v * v_axis[1];
        const std::size_t k_vertex = k_base + u * u_axis[2] + v * v_axis[2];
        const std::size_t vertex_index = k_vertex*xydim_p + j_vertex *xdim_p + i_vertex;
        const Point_3 world_pointel(
          i_vertex * vx + tx,
          j_vertex * vy + ty,
          k_vertex * vz + tz
        );
        image_indices[surfel_vertices_index] = vertex_index;
        points[surfel_vertices_index] = world_pointel;
      }
  }
};

// Convert a labelled image to a polygon soup representation for each mesh domain.
// This method process the image coordinate as a grid with voxel shifted by (.5,.5,.5)*voxel_size
// to be consistent with the Khalimsky grid alignment.
// It does not shift the points by half a voxel like in other methods,
// nor does it clamp the points within the image bounds.
template <typename K, typename Image,
          typename GetMeshDomainsAndOrientationsFromSurfel>
void convert_labelled_image_to_polygon_soup(
  /*Input*/
  const Image& image,
  /*Output*/
  std::vector<Image_polygon_soup<typename K::Point_3,
    typename GetMeshDomainsAndOrientationsFromSurfel::Mesh_domain>>& image_polygon_soups,
  /*Operator*/
  GetMeshDomainsAndOrientationsFromSurfel get_mesh_domains_and_orientation_from_surfel =
    GetMeshDomainsAndOrientationsFromSurfel(),
  /*Optional input*/
  const float& value_outside = 0)
{
  using Point_3 = typename K::Point_3;
  using Mesh_domain = typename GetMeshDomainsAndOrientationsFromSurfel::Mesh_domain;
  using Surfel_orientator = typename GetMeshDomainsAndOrientationsFromSurfel::Orientation;
  using Polygon_soup = Image_polygon_soup<Point_3, Mesh_domain>;

  image_polygon_soups.clear();

  std::map<Mesh_domain, std::size_t> mesh_domain_to_mesh_index;
  const Get_surfel_points_and_image_indices<Point_3> get_surfel_points_and_image_indices(image);

  std::vector<Mesh_domain> current_surfel_mesh_domains;
  std::vector<Surfel_orientator> current_surfel_mesh_orientations;
  std::array<std::size_t, 4> current_surfel_image_indices;
  std::array<Point_3, 4> current_surfel_points;

  auto add_surfel_to_corresponding_mesh =
    [&](const int& axis, const int& i, const int& j, const int& k,
        const float& base_value, const float& neighbor_value)
  {
    // get image surfel vertices
    get_surfel_points_and_image_indices(
      axis, i, j, k, current_surfel_image_indices, current_surfel_points);

    // get mesh domains and orientations for the current surfel
    current_surfel_mesh_domains.clear();
    current_surfel_mesh_orientations.clear();
    get_mesh_domains_and_orientation_from_surfel(
      axis, i, j, k, base_value, neighbor_value,
      std::back_inserter(current_surfel_mesh_domains),
      std::back_inserter(current_surfel_mesh_orientations));

    for (std::size_t domain_id = 0; domain_id < current_surfel_mesh_domains.size(); ++domain_id)
    {
      // get or create mesh
      const auto& mesh_domain = current_surfel_mesh_domains[domain_id];
      const auto& surfel_orientator = current_surfel_mesh_orientations[domain_id];
      auto [it, inserted] =
        mesh_domain_to_mesh_index.try_emplace(mesh_domain, image_polygon_soups.size());
      if (inserted)
      {
        image_polygon_soups.emplace_back();
        image_polygon_soups.back().domain() = mesh_domain;
      }
      Polygon_soup& polygon_soup = image_polygon_soups[it->second];
      auto& pointel_to_vertex_map = polygon_soup.pointel_to_vertex_map();
      // get or create mesh vertices
      std::array<std::size_t, 4> surfel_mesh_vertices;
      for (std::size_t surfel_vertex_index = 0; surfel_vertex_index < 4; ++surfel_vertex_index)
      {
        const std::size_t& pointel = current_surfel_image_indices[surfel_vertex_index];
        const Point_3& world_point = current_surfel_points[surfel_vertex_index];
        std::size_t mesh_vertex;
        auto [pointel_vertex_it, inserted] = pointel_to_vertex_map.try_emplace(pointel, 0);
        if (inserted)
        {
          mesh_vertex = polygon_soup.add_vertex(world_point);
          pointel_vertex_it->second = mesh_vertex;
        }
        else
          mesh_vertex = pointel_vertex_it->second;
        surfel_mesh_vertices[surfel_vertex_index] = mesh_vertex;
      }
      // orient surfel
      surfel_orientator(surfel_mesh_vertices);
      // add surfel to the mesh as a face
      polygon_soup.add_polygon(surfel_mesh_vertices);
    }
  };

  const int xdim = static_cast<int>(image.xdim());
  const int ydim = static_cast<int>(image.ydim());
  const int zdim = static_cast<int>(image.zdim());

  for ( int k = -1 ; k < zdim ; k+=1 )
    for ( int j = -1 ; j < ydim ; j+=1 )
      for ( int i = -1 ; i < xdim ; i+=1 )
      {
        const float & value = image_value_with_check(image, i, j, k, value_outside);

        const float & value_x = image_value_with_check(image, i+1, j, k, value_outside);
        const float & value_y = image_value_with_check(image, i, j+1, k, value_outside);
        const float & value_z = image_value_with_check(image, i, j, k+1, value_outside);

        // x direction
        if (value != value_x)
          add_surfel_to_corresponding_mesh(0, i, j, k, value, value_x);
        // y direction
        if (value != value_y)
          add_surfel_to_corresponding_mesh(1, i, j, k, value, value_y);
        // z direction
        if (value != value_z)
          add_surfel_to_corresponding_mesh(2, i, j, k, value, value_z);
      }
}

// Collect non-manifold vertices and their duplicates
template <typename Polygons>
struct Collect_non_manifold_vertices_visitor : public CGAL::Polygon_mesh_processing::Default_orientation_visitor
{
  const Polygons& polygons;
  std::unordered_set<std::size_t>& nm_vertices;

  Collect_non_manifold_vertices_visitor(const Polygons& polygons,
          std::unordered_set<std::size_t>& nm_vertices)
    : polygons(polygons), nm_vertices(nm_vertices)
  {}

  // called for each non-manifold vertex (whether part of a non-manifold edge or not).
  void duplicated_vertex(std::size_t input_id, std::size_t new_id)
  {
    nm_vertices.insert(input_id);
    nm_vertices.insert(new_id);
  }
};

// constructs one or more surface mesh from the labelled image.
//   The parameters enable the user to create a mesh per surface,
//   a mesh per domain, or a more complex scenario
// PolygonMesh is model of MutableFaceGraph
// GetMeshDomainsAndOrientationsFromSurfel constructs one or more mesh domains from a surfel.
//   The surfel will be added to all the meshes with the same domain.
// The output meshes, domain and maps are constructed in `meshes`, `mesh_domains`
template <typename K, typename Image, typename PolygonMesh,
          typename GetMeshDomainsAndOrientationsFromSurfel>
void convert_labelled_image_to_face_graphs(
  /*Input*/
  const Image& image,
  /*Output*/
  std::vector<PolygonMesh>& meshes,
  std::vector<typename GetMeshDomainsAndOrientationsFromSurfel::Mesh_domain>& mesh_domains,
  std::vector<std::set<typename boost::graph_traits<PolygonMesh>::vertex_descriptor>>& non_manifold_vertices,
  /*Operators*/
  GetMeshDomainsAndOrientationsFromSurfel get_mesh_domains_and_orientation_from_surfel =
    GetMeshDomainsAndOrientationsFromSurfel(),
  /*Optional input*/
  const float& value_outside = 0)
{
  using Mesh_domain = typename GetMeshDomainsAndOrientationsFromSurfel::Mesh_domain;
  using Point_3 = typename K::Point_3;
  using Mesh_vertex = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  // using Fccmap = typename boost::property_map<PolygonMesh, CGAL::dynamic_face_property_t<std::size_t> >::type;

  namespace PMP = CGAL::Polygon_mesh_processing;

  std::vector<Image_polygon_soup<Point_3, Mesh_domain>> image_polygon_soups;
  convert_labelled_image_to_polygon_soup<K>(
    image, image_polygon_soups,
    get_mesh_domains_and_orientation_from_surfel,
    value_outside);

  meshes.reserve(image_polygon_soups.size());
  mesh_domains.reserve(image_polygon_soups.size());
  non_manifold_vertices.reserve(image_polygon_soups.size());

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  std::size_t debug_mesh_index = 0;
#endif
  for (auto& image_polygon_soup : image_polygon_soups)
  {
    auto& points = image_polygon_soup.points();
    auto& polygon_soup = image_polygon_soup.polygons();
    mesh_domains.push_back(image_polygon_soup.domain());

    std::unordered_set<std::size_t> nm_vertices;
    Collect_non_manifold_vertices_visitor visitor(polygon_soup, nm_vertices);
    PMP::orient_polygon_soup(points, polygon_soup, CGAL::parameters::visitor(visitor));

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    {
      std::ofstream nm_vertices_file(debug::debug_output_file_prefix + "mesh_" + std::to_string(debug_mesh_index) + "_nm_vertices.ply");
      nm_vertices_file << "ply\nformat ascii 1.0\n"
                       << "element vertex " << nm_vertices.size() << "\n"
                       << "property double x\nproperty double y\nproperty double z\n"
                       << "end_header\n";
      for (const auto& vertex : nm_vertices)
        nm_vertices_file << points[vertex].x() << " " << points[vertex].y() << " " << points[vertex].z() << "\n";
      nm_vertices_file.close();
      debug_mesh_index++;
    }
#endif
    // PMP::duplicate_non_manifold_edges_in_polygon_soup(points, polygon_soup);
    meshes.resize(meshes.size()+1);
    non_manifold_vertices.resize(non_manifold_vertices.size()+1);
    PolygonMesh& polygon_mesh = meshes.back();
    std::set<Mesh_vertex>& non_manifold_vertices_for_mesh = non_manifold_vertices.back();
    std::unordered_map<std::size_t, Mesh_vertex> point_to_vertex_map_pairs;
    PMP::polygon_soup_to_polygon_mesh(points, polygon_soup, polygon_mesh,
      CGAL::parameters::point_to_vertex_output_iterator(std::inserter(point_to_vertex_map_pairs, point_to_vertex_map_pairs.end())));
    // Fccmap fccmap = get(CGAL::dynamic_face_property_t<std::size_t>(), polygon_mesh);
    // PMP::merge_reversible_connected_components(polygon_mesh);
    for (const std::size_t& vertex : nm_vertices)
      non_manifold_vertices_for_mesh.insert(point_to_vertex_map_pairs.at(vertex));
  }
}

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */

#endif // CGAL_FEATURE_GRAPH_INTERNAL_CONVERT_IMAGE_TO_SURFACE_MESH_H