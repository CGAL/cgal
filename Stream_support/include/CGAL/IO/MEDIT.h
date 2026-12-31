// Copyright (c) 2015-2020  Geometry Factory
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Mael Rouxel-Labbé, Andreas Fabri

#ifndef CGAL_IO_MEDIT_H
#define CGAL_IO_MEDIT_H

#include <CGAL/assertions.h>
#include <CGAL/IO/helpers.h>
#include <CGAL/IO/io.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Container_helper.h>
#include <CGAL/Named_function_parameters.h>
#include <iostream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <array>
#include <map>
#include <boost/unordered_map.hpp>

namespace CGAL {

////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////
// Read

namespace IO {
namespace internal {

template<typename SurfacePatchIndex>
struct Facet_with_patch_index
{
  int v0, v1, v2;
  SurfacePatchIndex surface_patch_index;
};

template <class FWPI>
struct Get_surface_path_index_type
{
  using type = int;
};

template <typename SurfacePatchIndex>
struct Get_surface_path_index_type<Facet_with_patch_index<SurfacePatchIndex>>
{
  using type = SurfacePatchIndex;
};

template <typename I>
struct Get_surface_path_index_type<std::array<I,4>>
{
  using type = I;
};

template <typename A, typename I>
struct Get_surface_path_index_type<std::tuple<A,A,A,I>>
{
  using type = I;
};

template <class FacetRange>
using Surface_path_index_t =
  typename Get_surface_path_index_type<typename std::iterator_traits<typename FacetRange::iterator>::value_type>::type;

template<typename CurveIndex>
struct Edge_with_curve_index
{
  int v0, v1;
  CurveIndex curve_index;
};

template <class EWCI>
struct Get_curve_index_type
{
  using type = int;
};

template <typename CurveIndex>
struct Get_curve_index_type<Edge_with_curve_index<CurveIndex>>
{
  using type = CurveIndex;
};

template <typename I>
struct Get_curve_index_type<std::array<I,3>>
{
  using type = I;
};

template <typename A, typename I>
struct Get_curve_index_type<std::tuple<A,A,I>>
{
  using type = I;
};

template <class EdgeRange>
using Curve_index_t =
  typename Get_curve_index_type<typename std::iterator_traits<typename EdgeRange::iterator>::value_type>::type;

template<typename CornerIndex>
struct Vertex_with_corner_index
{
  int v;
  CornerIndex corner_index;

  bool operator==(const Vertex_with_corner_index& rhs) const
  {
    return (v == rhs.v) && (corner_index == rhs.corner_index);
  }
};

template <typename T>
int get_zero(const T& t)
{
  return std::get<0>(t);
}

template <typename T>
int get_one(const T& t)
{
  return std::get<1>(t);
}

template <typename T>
int get_two(const T& t)
{
  return std::get<2>(t);
}

template<typename CornerIndex>
int get_zero(const Vertex_with_corner_index<CornerIndex>& t)
{
  return t.v;
}

template<typename CornerIndex>
CornerIndex get_one(const Vertex_with_corner_index<CornerIndex>& t)
{
  return t.corner_index;
}

template<typename CurveIndex>
int get_zero(const Edge_with_curve_index<CurveIndex>& t)
{
  return t.v0;
}

template<typename CurveIndex>
int get_one(const Edge_with_curve_index<CurveIndex>& t)
{
  return t.v1;
}

template<typename CurveIndex>
CurveIndex get_two(const Edge_with_curve_index<CurveIndex>& t)
{
  return t.curve_index;
}

template<class PointRange,
         class HexahedronRange,
         class TetrahedronRange,
         class QuadrilateralRange,
         class FacetRange, // either Facet or a tuple/array
         class EdgeRange, // either Edge or a tuple/array
         class RidgeRange,
         class CornerRange,
         class PointRefRange,
         class HexahedronRefRange,
         class TetrahedronRefRange,
         class QuadrilateralRefRange,
         class FacetRefRange,
         class EdgeRefRange> // either Vertex_with_corner_index or a tuple/pair/array
bool read_MEDIT(std::istream& is,
                PointRange& points,
                HexahedronRange& hexahedra,
                TetrahedronRange& tetrahedra,
                QuadrilateralRange& quadrilaterals,
                bool read_quadrilaterals,
                FacetRange& facets,
                bool read_facets,
                EdgeRange& edges,
                bool read_edges,
                RidgeRange& ridges,
                bool read_ridges,
                CornerRange& corners,
                bool read_corners,
                PointRefRange& point_refs,
                bool read_point_refs,
                HexahedronRefRange& hexahedron_refs,
                bool read_hexahedron_refs,
                TetrahedronRefRange& tetrahedron_refs,
                bool read_tetrahedron_refs,
                QuadrilateralRefRange& quadrilateral_refs,
                bool read_quadrilateral_refs,
                FacetRefRange& facet_refs,
                bool read_facet_refs,
                EdgeRefRange& edge_refs,
                bool read_edge_refs,
                bool verbose,
                bool& is_CGAL_mesh)
{
  using Point_3 = typename PointRange::value_type;
  using FT      = typename Kernel_traits<Point_3>::Kernel::FT;
  using Quadrilateral = std::array<int, 4>;
  using Facet   = std::array<int, 3>;
  using Tetrahedron_with_ref = typename std::iterator_traits<typename TetrahedronRange::const_iterator>::value_type;
  using Hexahedron_with_ref = typename std::iterator_traits<typename HexahedronRange::const_iterator>::value_type;

  if(!is)
    return false;

  int dim;
  int nv, nf, nq, nhex, ntet, ref, nvertices, nedges, nridges;
  int offset = static_cast<int>(points.size());
  std::string word;

  is >> word >> dim; // MeshVersionFormatted 1
  is >> word >> dim; // Dimension 3

  CGAL_assertion(dim == 3);

  std::string line;
  while(std::getline(is, line) && line != "End")
  {
    // remove trailing whitespace, in particular a possible '\r' from Windows
    // end-of-line encoding
    while(!line.empty() && std::isspace(line.back())) {
      line.pop_back();
    }
    if(line.empty())
      continue;

    // remove whitespaces at the beginning of the line
    for (std::size_t i=0; i<line.size(); ++i)
    {
      if (!std::isspace(line[i]))
      {
        if (i!=0)
          line = line.substr(i);
        break;
      }
    }

    if (line.at(0) == '#' &&
        line.find("CGAL::Mesh_complex_3_in_triangulation_3") != std::string::npos)
    {
      is_CGAL_mesh = true; // with CGAL meshes, domain 0 should be kept
      continue;
    }

    // skip non-CGAL comments
    if (line.at(0)=='#') continue;

    if(line.find("Vertices") != std::string::npos)
    {
      is >> iformat(nv);
      if(verbose)
        std::cerr << "Reading "<< nv << " vertices" << std::endl;
      for(int i=0; i<nv; ++i)
      {
        FT x,y,z;
        if(!(is >> iformat(x) >> iformat(y) >> iformat(z) >> iformat(ref)))
        {
          if(verbose)
            std::cerr << "Issue while reading vertices" << std::endl;
          return false;
        }
        points.push_back(Point_3(x,y,z));
        if(read_point_refs)
          point_refs.emplace_back(ref);
      }
    }

    if(line.find("Triangles") != std::string::npos)
    {
      if(read_facets){
        is >> iformat(nf);
        CGAL::internal::reserve(facets, nf);

        if(verbose)
          std::cerr << "Reading "<< nf << " triangles" << std::endl;

        for(int i=0; i<nf; ++i)
        {
          int n[3];
          Surface_path_index_t<FacetRange> surface_patch_id;
          if(!(is >> iformat(n[0]) >> iformat(n[1]) >> iformat(n[2]) >> iformat(surface_patch_id)))
          {
            if(verbose)
              std::cerr << "Issue while reading triangles" << std::endl;
            return false;
          }
          Facet facet;
          facet[0] = offset + n[0] - 1;
          facet[1] = offset + n[1] - 1;
          facet[2] = offset + n[2] - 1;

          if(verbose)
            std::cout << "Looking at face #" << i << ": " << n[0] << " " << n[1] << " " << n[2] << std::endl;

          CGAL_warning_code(
          for(int j=0; j<3; ++j)
            for(int k=0; k<3; ++k)
              if(j != k)
                CGAL_warning(n[j] != n[k]);
          )

          // find the circular permutation that puts the smallest index in the first place.
          int n0 = (std::min)({facet[0],facet[1], facet[2]});
          while(facet[0] != n0)
          {
            std::rotate(std::begin(facet), std::next(std::begin(facet)), std::end(facet));
          }
          facets.emplace_back(facet); // AF: why does that not compile?? {facet[0], facet[1], facet[2]});
          if(read_facet_refs)
            facet_refs.emplace_back(surface_patch_id);
        }
      }else{
        is >> iformat(nf);
        std::string buffer;
        for(int i=0; i<nf; ++i)
          std::getline(is, buffer);
      }
    }

    if(line.find("Quadrilaterals") != std::string::npos)
    {
      if(read_quadrilaterals){
        is >> nq;
        CGAL::internal::reserve(quadrilaterals, nf);

        if(verbose)
          std::cerr << "Reading "<< nq << " quadrilaterals" << std::endl;

        for(int i=0; i<nq; ++i)
        {
          int n[4];
          Surface_path_index_t<QuadrilateralRange> surface_patch_id;
          if(!(is >> n[0] >> n[1] >> n[2]>> n[3] >> surface_patch_id))
          {
            if(verbose)
              std::cerr << "Issue while reading quadrilaterals" << std::endl;
            return false;
          }
          Quadrilateral facet;
          facet[0] = offset + n[0] - 1;
          facet[1] = offset + n[1] - 1;
          facet[2] = offset + n[2] - 1;
          facet[3] = offset + n[3] - 1;

          if(verbose)
            std::cout << "Looking at face #" << i << ": " << n[0] << " " << n[1] << " " << n[2] << " " << n[3] << std::endl;

          CGAL_warning_code(
          for(int j=0; j<4; ++j)
            for(int k=0; k<4; ++k)
              if(j != k)
                CGAL_warning(n[j] != n[k]);
          )

          // find the circular permutation that puts the smallest index in the first place.
          int n0 = (std::min)({facet[0],facet[1], facet[2], facet[3]});
          while(facet[0] != n0)
          {
            std::rotate(std::begin(facet), std::next(std::begin(facet)), std::end(facet));
          }
          quadrilaterals.emplace_back(facet); // AF: why does that not compile?? {facet[0], facet[1], facet[2]});
          if(read_quadrilateral_refs)
            quadrilateral_refs.emplace_back(surface_patch_id);
        }
      }else{
        is >> nq;
        std::string buffer;
        for(int i=0; i<nq; ++i)
          std::getline(is, buffer);
      }
    }

    if(line.find("Tetrahedra") != std::string::npos)
    {
      is >> iformat(ntet);

      if(verbose)
        std::cerr << "Reading "<< ntet << " tetrahedra" << std::endl;

      for(int i=0; i<ntet; ++i)
      {
        int n[4];
        int ref;

        if(!(is >> iformat(n[0]) >> iformat(n[1]) >> iformat(n[2]) >> iformat(n[3]) >> iformat(ref)))
        {
          if(verbose)
            std::cerr << "Issue while reading tetrahedra" << std::endl;
          return false;
        }

        if(verbose)
          std::cout << "Looking at tet #" << i << ": " << n[0] << " " << n[1] << " " << n[2] << " " << n[3] << std::endl;

        CGAL_warning_code(
        for(int j=0; j<4; ++j)
          for(int k=0; k<4; ++k)
            if(j != k)
              CGAL_warning(n[j] != n[k]);
        )

        Tetrahedron_with_ref t;
        t[0] = offset + n[0] - 1;
        t[1] = offset + n[1] - 1;
        t[2] = offset + n[2] - 1;
        t[3] = offset + n[3] - 1;

        tetrahedra.push_back(t);
        if(read_tetrahedron_refs)
          tetrahedron_refs.push_back(ref);
      }
    }


    if(line.find("Hexahedra") != std::string::npos) // Documented without 'h'
    {
      is >> nhex;

      if(verbose)
        std::cerr << "Reading "<< nhex << " hexahedra" << std::endl;

      for(int i=0; i<nhex; ++i)
      {
        int n[8];
        int ref;

        if(!(is >> n[0] >> n[1] >> n[2] >> n[3] >> n[4] >> n[5] >> n[6] >> n[7] >> ref))
        {
          if(verbose)
            std::cerr << "Issue while reading hexahedra" << std::endl;
          return false;
        }

        if(verbose)
          std::cout << "Looking at hex #" << i << ": " << n[0] << " " << n[1] << " " << n[2] << " " << n[3] << " " << n[4] << " " << n[5] << " " << n[6] << " " << n[7] << std::endl;

        CGAL_warning_code(
        for(int j=0; j<8; ++j)
          for(int k=0; k<8; ++k)
            if(j != k)
              CGAL_warning(n[j] != n[k]);
        )

        Hexahedron_with_ref t;
        t[0] = offset + n[0] - 1;
        t[1] = offset + n[1] - 1;
        t[2] = offset + n[2] - 1;
        t[3] = offset + n[3] - 1;
        t[4] = offset + n[4] - 1;
        t[5] = offset + n[5] - 1;
        t[6] = offset + n[6] - 1;
        t[7] = offset + n[7] - 1;

        hexahedra.push_back(t);
        if(read_hexahedron_refs)
          hexahedron_refs.push_back(ref);
      }
    }

    if(line.find("Edges") != std::string::npos)
    {
      if(read_edges){
        is >> iformat(nedges);
        CGAL::internal::reserve(edges, nedges);

        if(verbose)
          std::cerr << "Reading "<< nedges << " edges" << std::endl;

      if(verbose && nedges == 0)
        std::cerr << "Warning: Edges section is empty" << std::endl;

      for(int i = 0; i < nedges; ++i)
      {
        int n[2];
        Curve_index_t<EdgeRange> ref = 0;
        if(!(is >> iformat(n[0]) >> iformat(n[1]) >> iformat(ref)))
        {
          if(verbose)
            std::cerr << "Issue while reading edges" << std::endl;
          return false;
        }
        edges.push_back({offset + n[0] - 1, offset + n[1] - 1});
        if(read_edge_refs)
          edge_refs.push_back(ref);
        CGAL_assertion(edges.size() == static_cast<std::size_t>(i + 1));
      }
    }
    else
    {
      is >> iformat(nedges);
      std::string buffer;
      for(int i=0; i<nedges; ++i)
        std::getline(is, buffer);
    }
  }
    if(line.find("Ridges") != std::string::npos)
    {
      is >> iformat(nridges);
        int ci;
        for(int i=0; i<nridges; ++i){
          is >> iformat(ci);
          if(read_ridges){
            ridges.push_back(offset + i);
          }
        }
    }

    if(line.find("Corners") != std::string::npos)
    {
        is >> iformat(nvertices);
        int ci;
        for(int i=0; i<nvertices; ++i){
          is >> iformat(ci);
          if(read_corners){
            corners.push_back(offset + ci - 1);
          }
        }
    }
  }


  if (verbose)
  {
    std::cout << points.size() - std::size_t(offset) << " points" << std::endl;
    std::cout << tetrahedra.size() << " tetrahedra" << std::endl;
    std::cout << quadrilaterals.size() << " quadrilaterals" << std::endl;
    std::cout << facets.size() << " triangles" << std::endl;
    std::cout << edges.size() << " edges" << std::endl;
    std::cout << ridges.size() << " ridges" << std::endl;
    std::cout << corners.size() << " corners" << std::endl;
  }

  if(tetrahedra.empty())
    return false;

  return true;
}

} // namespace internal



/*!
 * \ingroup PkgStreamSupportIoFuncsMEDIT
 *
 * \brief reads the content of `is` into `points` and the named parameters using the \ref IOStreamMedit.
 *
 *
 * \note Currently, only tetrahedral cells are supported.
 * \note The cell soup is not cleared, and the data from the stream are appended.
 *
 * \tparam PointRange a model of `BackInsertionSequence` whose value type is the point type
 *
 * \param is the input stream
 * \param points points of the soup of cells
 *
 * \param np optional \ref bgl_namedparameters "Named Parameters" described below
 *
 * \cgalNamedParamsBegin
 *
 * \cgalParamNBegin{point_refs}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element in the container corresponds to an element in `points`.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible from an integer.}
 *     \cgalParamDefault{point references are ignored.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{tetrahedra}
 *     \cgalParamDescription{a non-const reference wrapper of a container of quadruples of integers that will be filled by this function.
 *                           Each element represents a tetrahedron with vertices corresponding to the four integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence` with a value type constructible using a braced initializer list of four integers.}
 *     \cgalParamDefault{tetrahedra are ignored.}
 *   \cgalParamNEnd
 *
 * \cgalParamNBegin{tetrahedron_refs}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element in the container corresponds to an element in `tetrahedra`.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible from an integer.}
 *     \cgalParamDefault{tetrahedron references are ignored.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{triangles}
 *     \cgalParamDescription{a non-const reference wrapper of a container of triples of integers that will be filled by this function.
 *                           Each element represents a triangle with vertices corresponding to the three integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence` with a value type constructible using a braced initializer list of three integers.}
 *     \cgalParamDefault{triangles are ignored.}
 *   \cgalParamNEnd
 *
 * \cgalParamNBegin{triangle_refs}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element in the container corresponds to an element in `triangles`.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible from an integer.}
 *     \cgalParamDefault{triangle references are ignored}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{edges}
 *     \cgalParamDescription{a non-const reference wrapper of a container of pairs of integers that will be filled by this function.
 *                           Each element represents an edge with vertices corresponding  to the two integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible using a braced initializer list of two integers.}
 *     \cgalParamDefault{edges are ignored.}
 *   \cgalParamNEnd
 *
 * \cgalParamNBegin{edge_refs}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element in the container corresponds to an element in `edges`.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible from an integer.}
 *     \cgalParamDefault{edge references are ignored}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{ridges}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element in the container is an index in the sequence of edges.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence` with a value type constructible from an integer.}
 *     \cgalParamDefault{ridges are ignored.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{corners}
 *     \cgalParamDescription{a non-const reference wrapper of a container of integers that will be filled by this function.
 *                           Each element  in the container is an index in the sequence of points.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `BackInsertionSequence`  with a value type constructible from an integer.}
 *     \cgalParamDefault{corners are ignored.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{verbose}
 *     \cgalParamDescription{if `true`, prints information about the reading process.}
 *     \cgalParamType{Boolean}
 *     \cgalParamDefault{`false`}
 *   \cgalParamNEnd
 *
 * \cgalNamedParamsEnd
 *
 * \returns `true` if the reading was successful, `false` otherwise.
 *
 *  \see \ref IOStreamMedit
 */

template<class PointRange, typename CGAL_NP_TEMPLATE_PARAMETERS>
bool read_MEDIT(std::istream& is,
                PointRange& points,
                const CGAL_NP_CLASS& np = parameters::default_values()
#ifndef DOXYGEN_RUNNING
                 , std::enable_if_t<internal::is_Range<PointRange>::value>* = nullptr
#endif
              )
{
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;

  const bool verbose = choose_parameter(get_parameter(np, internal_np::verbose), false);

  // hexahedra
  std::vector<std::array<int, 8>> default_hexahedra;
  using Hexahedra = typename internal_np::Lookup_named_param_def<internal_np::hexahedra_t, CGAL_NP_CLASS, std::vector<std::array<int,8>>>::reference;
  static_assert(std::is_reference_v<Hexahedra> || !"hexahedra named parameter must be a reference_wrapper");
  Hexahedra hexahedra = choose_parameter(get_parameter_reference(np, internal_np::hexahedra), default_hexahedra);

  // tetrahedra
  std::vector<std::array<int, 4>> default_tetrahedra;
  using Tetrahedra = typename internal_np::Lookup_named_param_def<internal_np::tetrahedra_t, CGAL_NP_CLASS, std::vector<std::array<int,4>>>::reference;
  static_assert(std::is_reference_v<Tetrahedra> || !"tetrahedra named parameter must be a reference_wrapper");
  Tetrahedra tetrahedra = choose_parameter(get_parameter_reference(np, internal_np::tetrahedra), default_tetrahedra);

  // quadrilaterals
  std::vector<std::array<int, 4>> default_quadrilaterals;
  using Quadrilaterals = typename internal_np::Lookup_named_param_def<internal_np::quadrilaterals_t, CGAL_NP_CLASS, std::vector<std::array<int,4>>>::reference;
  static_assert(std::is_reference_v<Quadrilaterals> || !"quadrilaterals named parameter must be a reference_wrapper");
  Quadrilaterals quadrilaterals = choose_parameter(get_parameter_reference(np, internal_np::quadrilaterals), default_quadrilaterals);

  // triangles
  std::vector<std::array<int, 3>> default_triangles;
  using Triangles = typename internal_np::Lookup_named_param_def<internal_np::triangles_t, CGAL_NP_CLASS, std::vector<std::array<int,3>>>::reference;
  static_assert(std::is_reference_v<Triangles> || !"triangles named parameter must be a reference_wrapper");
  Triangles triangles = choose_parameter(get_parameter_reference(np, internal_np::triangles), default_triangles);

  // edges
  std::vector<std::array<int, 2>> default_edges;
  using Edges = typename internal_np::Lookup_named_param_def<internal_np::edges_t, CGAL_NP_CLASS, std::vector<std::array<int,2>>>::reference;
  static_assert(std::is_reference_v<Edges> || !"edges named parameter must be a reference_wrapper");
  Edges edges = choose_parameter(get_parameter_reference(np, internal_np::edges), default_edges);

  // ridges
  std::vector<int> default_ridges;
  using Ridges = typename internal_np::Lookup_named_param_def<internal_np::ridges_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Ridges> || !"ridges named parameter must be a reference_wrapper");
  Ridges ridges = choose_parameter(get_parameter_reference(np, internal_np::ridges), default_ridges);

  // corners
  std::vector<int> default_corners;
  using Corners = typename internal_np::Lookup_named_param_def<internal_np::corners_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Corners> || !"corners named parameter must be a reference_wrapper");
  Corners corners = choose_parameter(get_parameter_reference(np, internal_np::corners), default_corners);

  // hexahedron_refs
  std::vector<int> default_hexahedron_refs;
  using Hexahedron_refs = typename internal_np::Lookup_named_param_def<internal_np::hexahedron_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Hexahedron_refs> || !"tetrahedron_refs named parameter must be a reference_wrapper");
  Hexahedron_refs  hexahedron_refs  = choose_parameter(get_parameter_reference(np, internal_np::hexahedron_refs), default_hexahedron_refs);

  // tetrahedron_refs
  std::vector<int> default_tetrahedron_refs;
  using Tetrahedron_refs = typename internal_np::Lookup_named_param_def<internal_np::tetrahedron_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Tetrahedron_refs> || !"tetrahedron_refs named parameter must be a reference_wrapper");
  Tetrahedron_refs  tetrahedron_refs  = choose_parameter(get_parameter_reference(np, internal_np::tetrahedron_refs), default_tetrahedron_refs);

  std::vector<int> default_quadrilateral_refs;
  using Quadrilateral_refs = typename internal_np::Lookup_named_param_def<internal_np::quadrilateral_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Quadrilateral_refs> || !"quadrilateral_refs named parameter must be a reference_wrapper");
  Quadrilateral_refs  quadrilateral_refs  = choose_parameter(get_parameter_reference(np, internal_np::quadrilateral_refs), default_quadrilateral_refs);

  std::vector<int> default_triangle_refs;
  using Triangle_refs = typename internal_np::Lookup_named_param_def<internal_np::triangle_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Triangle_refs> || !"triangle_refs named parameter must be a reference_wrapper");
  Triangle_refs  triangle_refs  = choose_parameter(get_parameter_reference(np, internal_np::triangle_refs), default_triangle_refs);

  std::vector<int> default_edge_refs;
  using Edge_refs = typename internal_np::Lookup_named_param_def<internal_np::edge_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Edge_refs> || !"edge_refs named parameter must be a reference_wrapper");
  Edge_refs  edge_refs  = choose_parameter(get_parameter_reference(np, internal_np::edge_refs), default_edge_refs);

  std::vector<int> default_point_refs;
  using Point_refs = typename internal_np::Lookup_named_param_def<internal_np::point_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  static_assert(std::is_reference_v<Point_refs> || !"point_refs named parameter must be a reference_wrapper");
  Point_refs  point_refs  = choose_parameter(get_parameter_reference(np, internal_np::point_refs), default_point_refs);

  constexpr bool is_quadrilaterals_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::quadrilaterals_t>::value;
  constexpr bool is_triangles_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::triangles_t>::value;
  constexpr bool is_edges_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::edges_t>::value;
  constexpr bool is_ridges_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::ridges_t>::value;
  constexpr bool is_corners_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::corners_t>::value;

  constexpr bool is_hexahedron_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::hexahedron_refs_t>::value;
  constexpr bool is_tetrahedron_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::tetrahedron_refs_t>::value;
  constexpr bool is_quadrilateral_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::quadrilateral_refs_t>::value;
  constexpr bool is_triangle_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::triangle_refs_t>::value;
  constexpr bool is_edge_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::edge_refs_t>::value;
  constexpr bool is_point_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::point_refs_t>::value;

  bool is_CGAL_mesh;

  return internal::read_MEDIT(is, points,
                              hexahedra, tetrahedra,
                              quadrilaterals, is_quadrilaterals_map,
                              triangles, is_triangles_map,
                              edges, is_edges_map,
                              ridges, is_ridges_map,
                              corners, is_corners_map,
                              point_refs, is_point_refs_map,
                              hexahedron_refs, is_hexahedron_refs_map,
                              tetrahedron_refs, is_tetrahedron_refs_map,
                              quadrilateral_refs, is_quadrilateral_refs_map,
                              triangle_refs, is_triangle_refs_map,
                              edge_refs, is_edge_refs_map,
                              verbose, is_CGAL_mesh);
}


/*!
 * \ingroup PkgStreamSupportIoFuncsMEDIT
 *
 * \brief writes a soup of indexed cells using the \ref IOStreamMedit.
 *

 * \note Currently, only tetrahedral cells are supported.
 *
 * \tparam PointRange a model of `ConstRange` whose value type is the point type
 *
 * \param os the output stream
 * \param points points of the soup of cells
 *
 * \param np optional \ref bgl_namedparameters "Named Parameters" described below
 *
 * \cgalNamedParamsBegin
 *
 *   \cgalParamNBegin{point_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `points`, and each element in the container is a value associated to the point at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{The value `0` is written for each point}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{hexahedra}
 *     \cgalParamDescription{a const reference wrapper of a container of octuples of integers that will be written by this function.
 *                           Each element corresponds to a hexahedron with vertices corresponding to the eight integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with a value type where the elements of the octuples can be accessed with `std::get<int>()`}
 *     \cgalParamDefault{hexahedra are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{tetrahedra}
 *     \cgalParamDescription{a const reference wrapper of a container of quadruples of integers that will be written by this function.
 *                           Each element corresponds to a tetrahedron with vertices corresponding to the four integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with a value type where the elements of the quadruples can be accessed with `std::get<int>()`}
 *     \cgalParamDefault{tetrahedra are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{hexahedron_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `hexahedra`, and each element in the container is a value associated to the hexahedron at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{The value `0` is written for each hexahedron}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{tetrahedron_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `tetrahedra`, and each element in the container is a value associated to the tetrahedron at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{The value `1` is written for each tetrahedron}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{triangles}
 *     \cgalParamDescription{a const reference wrapper of a container of triples of integers that will be written by this function.
 *                           Each element corresponds to a triangle with vertices corresponding to the three integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with a value type where the elements of the triples can be accessed with `std::get<int>()`}
 *     \cgalParamDefault{triangles are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{triangle_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `triangles`, and each element in the container is a value associated to the triangle at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as value type.}
 *     \cgalParamDefault{The value `1` is written for each triangle}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{quadrilaterals}
 *     \cgalParamDescription{a const reference wrapper of a container of quaduples of integers that will be written by this function.
 *                           Each element corresponds to a quadrilateral with vertices corresponding to the four integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with a value type where the elements of the triples can be accessed with `std::get<int>()`}
 *     \cgalParamDefault{quadrilaterals are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{quadrilateral_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `quadrilaterals`, and each element in the container is a value associated to the quadrilateral at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as value type.}
 *     \cgalParamDefault{The value `0` is written for each quadrilateral}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{edges}
 *     \cgalParamDescription{a const reference wrapper of a container of pairs of integers that will be written by this function.
 *                           Each element corresponds to an edge with vertices corresponding  to the two integers.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with a value type where the elements of the pairs can be accessed with `std::get<int>()`}
 *     \cgalParamDefault{edges are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{edge_refs}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           It must have the same size as `edges`, and each element in the container is a value associated to the edge at the same position.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{The value `1` is written for each edge}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{ridges}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           Each element in the container is an index in the sequence of edges.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{ridges are not written}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{corners}
 *     \cgalParamDescription{a const reference wrapper of a container of integers that will be written by this function.
 *                           Each element in the container is an index in the sequence of points.}
 *     \cgalParamType{a `std::reference_wrapper` to a model of `SequenceContainer` with an integer type as  value type.}
 *     \cgalParamDefault{corners are not written}
 *   \cgalParamNEnd
 *
 *
 * \cgalNamedParamsEnd
 *
 * \returns `true` if the writing was successful, `false` otherwise.
 *
 *  \see \ref IOStreamMedit
 */
template<class PointRange, typename CGAL_NP_TEMPLATE_PARAMETERS>
bool write_MEDIT(std::ostream& os,
                 const PointRange& points,
                 const CGAL_NP_CLASS& np = parameters::default_values()
#ifndef DOXYGEN_RUNNING
                 , std::enable_if_t<internal::is_Range<PointRange>::value>* = nullptr
#endif
                 )

{
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;
  using parameters::is_default_parameter;

  if(!os)
    return false;

  std::vector<int> default_ridges, default_corners;
  std::vector<int> default_hexahedron_refs, default_tetrahedron_refs, default_quadrilateral_refs, default_triangle_refs, default_edge_refs, default_point_refs;
  std::vector<std::array<int,2>> default_edges;
  std::vector<std::array<int,4>> default_quadrilaterals;
  std::vector<std::array<int,3>> default_facets;
  std::vector<std::array<int,4>> default_tetrahedra;
  std::vector<std::array<int,8>> default_hexahedra;

  using Hexahedra = typename internal_np::Lookup_named_param_def<internal_np::hexahedra_t, CGAL_NP_CLASS, std::vector<std::array<int,8>>>::reference;
  Hexahedra hexahedra = choose_parameter(get_parameter_reference(np, internal_np::hexahedra), default_hexahedra);

  using Tetrahedra = typename internal_np::Lookup_named_param_def<internal_np::tetrahedra_t, CGAL_NP_CLASS, std::vector<std::array<int,4>>>::reference;
  Tetrahedra tetrahedra = choose_parameter(get_parameter_reference(np, internal_np::tetrahedra), default_tetrahedra);

  using Quadrilaterals = typename internal_np::Lookup_named_param_def<internal_np::quadrilaterals_t, CGAL_NP_CLASS, std::vector<std::array<int,4>>>::reference;
  Quadrilaterals quadrilaterals = choose_parameter(get_parameter_reference(np, internal_np::quadrilaterals), default_quadrilaterals);

  using Facets = typename internal_np::Lookup_named_param_def<internal_np::triangles_t, CGAL_NP_CLASS, std::vector<std::array<int,3>>>::reference;
  Facets facets = choose_parameter(get_parameter_reference(np, internal_np::triangles), default_facets);

  using Edges = typename internal_np::Lookup_named_param_def<internal_np::edges_t, CGAL_NP_CLASS, std::vector<std::array<int,2>>>::reference;
  Edges edges = choose_parameter(get_parameter_reference(np, internal_np::edges), default_edges);

  using Ridges = typename internal_np::Lookup_named_param_def<internal_np::ridges_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Ridges ridges = choose_parameter(get_parameter_reference(np, internal_np::ridges), default_ridges);

  using Corners = typename internal_np::Lookup_named_param_def<internal_np::corners_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Corners corners = choose_parameter(get_parameter_reference(np, internal_np::corners), default_corners);

  using Hexahedron_refs = typename internal_np::Lookup_named_param_def<internal_np::hexahedron_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Hexahedron_refs hexahedron_refs = choose_parameter(get_parameter_reference(np, internal_np::hexahedron_refs), default_hexahedron_refs);

  using Tetrahedron_refs = typename internal_np::Lookup_named_param_def<internal_np::tetrahedron_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Tetrahedron_refs tetrahedron_refs = choose_parameter(get_parameter_reference(np, internal_np::tetrahedron_refs), default_tetrahedron_refs);

  using Quadrilateral_refs = typename internal_np::Lookup_named_param_def<internal_np::quadrilateral_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Quadrilateral_refs quadrilateral_refs = choose_parameter(get_parameter_reference(np, internal_np::quadrilateral_refs), default_quadrilateral_refs);

  using Triangle_refs = typename internal_np::Lookup_named_param_def<internal_np::triangle_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Triangle_refs triangle_refs = choose_parameter(get_parameter_reference(np, internal_np::triangle_refs), default_triangle_refs);

  using Edge_refs = typename internal_np::Lookup_named_param_def<internal_np::edge_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Edge_refs edge_refs = choose_parameter(get_parameter_reference(np, internal_np::edge_refs), default_edge_refs);

  using Point_refs = typename internal_np::Lookup_named_param_def<internal_np::point_refs_t, CGAL_NP_CLASS, std::vector<int>>::reference;
  Point_refs point_refs = choose_parameter(get_parameter_reference(np, internal_np::point_refs), default_point_refs);

  constexpr bool is_hexahedron_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::hexahedron_refs_t>::value;
  constexpr bool is_tetrahedron_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::tetrahedron_refs_t>::value;
  constexpr bool is_quadrilateral_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::quadrilateral_refs_t>::value;
  constexpr bool is_triangle_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::triangle_refs_t>::value;
  constexpr bool is_edge_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::edge_refs_t>::value;
  constexpr bool is_point_refs_map = !parameters::is_default_parameter<CGAL_NP_CLASS, internal_np::point_refs_t>::value;

  os << "MeshVersionFormatted 1\nDimension 3\n";

  os << "Vertices\n";
  os << points.size() << "\n";
  for (std::size_t k = 0; k < points.size(); ++k){
    const auto& p = points[k];
    int ref = is_point_refs_map ? point_refs[k] : 0;
    os << p << " " << ref  << "\n";
  }

  os << "Hexaedra\n";   // Documented without 'h'
  os << hexahedra.size() << "\n";
  for (std::size_t k=0; k < hexahedra.size(); ++k)
  {
    int ref = is_hexahedron_refs_map ? hexahedron_refs[k] : 0;
    os << hexahedra[k][0]+1 << " "
       << hexahedra[k][1]+1 << " "
       << hexahedra[k][2]+1 << " "
       << hexahedra[k][3]+1 << " "
       << hexahedra[k][4]+1 << " "
       << hexahedra[k][5]+1 << " "
       << hexahedra[k][6]+1 << " "
       << hexahedra[k][7]+1 << " "
       << ref << "\n";
  }

  os << "Tetrahedra\n";
  os << tetrahedra.size() << "\n";
  for (std::size_t k=0; k < tetrahedra.size(); ++k)
  {
    int ref = is_tetrahedron_refs_map ? tetrahedron_refs[k] : 1;
    os << tetrahedra[k][0]+1 << " "
       << tetrahedra[k][1]+1 << " "
       << tetrahedra[k][2]+1 << " "
       << tetrahedra[k][3]+1 << " "
       << ref << "\n";
  }

  if(!edges.empty()){
    os << "Edges\n" << edges.size() << "\n";
    for(std::size_t k = 0; k < edges.size(); ++k){
      const auto& e = edges[k];
      int ref = is_edge_refs_map ? edge_refs[k] : 1;
      os << internal::get_zero(e) +1 << " " << internal::get_one(e) + 1 << " " << ref  << "\n";
    }
  }

  if(!quadrilaterals.empty()){
    os << "Quadrilateral\n" << quadrilaterals.size() << "\n";
    for(std::size_t k = 0; k < quadrilaterals.size(); ++k){
      const auto& f =  quadrilaterals[k];
      int ref = is_quadrilateral_refs_map ? quadrilateral_refs[k]: 0;
      os << std::get<0>(f) +1 << " " << std::get<1>(f) + 1 << " " << std::get<2>(f) + 1  << " " << std::get<3>(f) + 1 << " " <<  ref << "\n";
    }
  }

  if(!facets.empty()){
    os << "Triangles\n" << facets.size() << "\n";
    for(std::size_t k = 0; k < facets.size(); ++k){
      const auto& f =  facets[k];
      int ref = is_triangle_refs_map ? triangle_refs[k] : 1;
      os << std::get<0>(f) +1 << " " << std::get<1>(f) + 1 << " " << std::get<2>(f) + 1 << " " <<  ref << "\n";
    }
  }

  if(!corners.empty()){
    os << "Corners\n" << corners.size() << "\n";
    for(const auto& c : corners)
      os << c + 1 << "\n";
  }

  if(!ridges.empty()){
    os << "Ridges\n" << ridges.size() << "\n";
    for(const auto& r : ridges)
      os << r + 1 << "\n";
  }

  os <<"End\n";
  return true;
}

} // namespace IO

} // namespace CGAL

#endif // CGAL_IO_MEDIT_H
