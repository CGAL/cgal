// Copyright (c) 2009 INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Mael Rouxel-Labbé, Maxime Gimeno
//
//******************************************************************************
//
//******************************************************************************

#ifndef CGAL_SMDS_3_TET_SOUP_TO_C3T3_H
#define CGAL_SMDS_3_TET_SOUP_TO_C3T3_H

#include <CGAL/license/SMDS_3.h>

#include <CGAL/assertions.h>
#include <CGAL/Default.h>
#include <CGAL/enum.h>
#include <CGAL/IO/MEDIT.h>
#include <CGAL/iterator.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/SMDS_3/utilities.h>
#include <CGAL/utility.h>
#include <CGAL/value_type_traits.h>

#include <boost/unordered/unordered_map_fwd.hpp>
#include <boost/unordered_map.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <iostream>
#include <istream>
#include <iterator>
#include <map>
#include <ostream>
#include <utility>
#include <vector>
#include <type_traits>

namespace CGAL {

namespace SMDS_3 {

template<typename Vh>
std::array<Vh, 3> make_ordered_vertex_array(const Vh vh0, const Vh vh1, const Vh vh2)
{
  std::array<Vh, 3> ft = { {vh0, vh1, vh2} };
  if (ft[1] < ft[0]) std::swap(ft[0], ft[1]);
  if (ft[2] < ft[1]) std::swap(ft[1], ft[2]);
  if (ft[1] < ft[0]) std::swap(ft[0], ft[1]);
  return ft;
}

template<class Tr, typename PointRange>
void build_vertices(Tr& tr,
                    const PointRange& points,
                    std::vector<typename Tr::Vertex_handle>& vertex_handle_vector)
{
  typedef typename Tr::Vertex_handle            Vertex_handle;
  typedef typename Tr::Point                    Point;

  vertex_handle_vector[0] = tr.tds().create_vertex(); // creates the infinite vertex
  tr.set_infinite_vertex(vertex_handle_vector[0]);

  // build vertices
  for(std::size_t i=0; i<points.size(); ++i)
  {
    Vertex_handle vh = tr.tds().create_vertex();
    vertex_handle_vector[i+1] = vh;
    vh->set_point(Point(points[i]));
  }
}

template <class Tr>
bool add_facet_to_incident_cells_map(const typename Tr::Cell_handle c, int i,
                                     boost::unordered_map<std::array<typename Tr::Vertex_handle, 3>,
                                                          std::vector<std::pair<typename Tr::Cell_handle, int> > >& incident_cells_map,
                                     const bool verbose,
                                     const bool allow_non_manifold)
{
  typedef typename Tr::Vertex_handle                                Vertex_handle;
  typedef typename Tr::Cell_handle                                  Cell_handle;
  typedef std::array<Vertex_handle, 3>                              Facet_vvv;
  typedef std::pair<Cell_handle, int>                               Incident_cell;
  typedef boost::unordered_map<Facet_vvv, std::vector<Incident_cell> > Incident_cells_map;

  bool success = true;

  // the opposite vertex of f in c is i
  Facet_vvv f = CGAL::SMDS_3::make_ordered_vertex_array(c->vertex((i + 1) % 4),
                                                        c->vertex((i + 2) % 4),
                                                        c->vertex((i + 3) % 4));
  CGAL_precondition(f[0] != f[1] && f[1] != f[2]);

  Incident_cell e = std::make_pair(c, i);
  std::vector<Incident_cell> vec;
  vec.push_back(e);
  std::pair<typename Incident_cells_map::iterator, bool> is_insert_successful =
      incident_cells_map.emplace(f, vec);
  if(!is_insert_successful.second) // the entry already exists in the map
  {
    // A finite facet must have exactly two incident cells
    //
    // If there is a non-manifold edge on the boundary, the infinite facet being
    // that edge + the infinite vertex has (strictly) more than 2 incident cells
    if(is_insert_successful.first->second.size() != 1)
    {
      if(!allow_non_manifold)
      {
        success = false;
        if(verbose)
          std::cerr << "Error: " << is_insert_successful.first->second.size() << " previous incidences" << std::endl;
      }
      else if(verbose)
      {
        std::cerr << "Warning: " << is_insert_successful.first->second.size() << " previous incidences" << std::endl;
      }
    }
    is_insert_successful.first->second.push_back(e);
  }
  return success;
}

template <class C3T3,
          typename CellRange,
          typename SubdomainsRange,
          typename FacetPatchMap>
bool build_finite_cells(C3T3& c3t3,
                        const CellRange& finite_cells,
                        const SubdomainsRange& subdomains,
                        const std::vector<typename C3T3::Triangulation::Vertex_handle>& vertex_handle_vector,
                        boost::unordered_map<std::array<typename C3T3::Triangulation::Vertex_handle, 3>,
                                             std::vector<std::pair<typename C3T3::Triangulation::Cell_handle, int> > >& incident_cells_map,
                        const FacetPatchMap& border_facets,
                        const bool verbose,
                        const bool replace_domain_0,
                        const bool allow_negative_orientation)
{
  typedef typename C3T3::Surface_patch_index                    Surface_patch_index;
  typedef typename C3T3::Triangulation                          Tr;
  typedef typename Tr::Vertex_handle                            Vertex_handle;
  typedef typename Tr::Cell_handle                              Cell_handle;

  bool success = true;

  Tr& tr = c3t3.triangulation();

  typename Tr::Geom_traits::Construct_point_3 cp = tr.geom_traits().construct_point_3_object();
  typename Tr::Geom_traits::Orientation_3 orientation = tr.geom_traits().orientation_3_object();

  typename SubdomainsRange::value_type max_domain = 0;
  if(replace_domain_0)
  {
    for(std::size_t i=0; i<finite_cells.size(); ++i)
    {
      if(subdomains[i] > max_domain)
        max_domain = subdomains[i];
    }
  }

  // build the finite cells
  for(std::size_t i=0; i<finite_cells.size(); ++i)
  {
    const auto& tet = finite_cells[i];
    std::array<Vertex_handle, 4> vs;

    for(int j=0; j<4; ++j)
    {
      CGAL_precondition(static_cast<std::size_t>(tet[j]) < tr.number_of_vertices() && tet[j] >= 0);
      vs[j] = vertex_handle_vector.at(tet[j] + 1);
      CGAL_postcondition(vs[j] != Vertex_handle());
      CGAL_postcondition(!tr.is_infinite(vs[j]));
      vs[j]->set_dimension(3);
    }

    // this assertion also tests for degeneracy
    if (allow_negative_orientation)
    {
      if(!tr.may_have_badly_oriented_cells())
      {
        auto o = orientation(cp(tr.point(vs[0])), cp(tr.point(vs[1])),
                             cp(tr.point(vs[2])), cp(tr.point(vs[3])));
        tr.may_have_badly_oriented_cells(o != CGAL::POSITIVE);
      }
    }
    else
      CGAL_assertion(orientation(cp(tr.point(vs[0])), cp(tr.point(vs[1])),
                                 cp(tr.point(vs[2])), cp(tr.point(vs[3]))) == POSITIVE);

    Cell_handle c = tr.tds().create_cell(vs[0], vs[1], vs[2], vs[3]);
    c3t3.set_subdomain_index(c, subdomains[i]); // the cell's info keeps the reference of the tetrahedron
    if(replace_domain_0 && subdomains[i] == 0)
      c3t3.set_subdomain_index(c, max_domain+1); // the cell's info keeps the reference of the tetrahedron

    // assign cells to vertices
    for(int j=0; j<4; ++j)
    {
      if(vs[j]->cell() == Cell_handle())
        vs[j]->set_cell(c);
    }

    // build the map used for adjacency later
    for(int j=0; j<4; ++j)
    {
      // do not allow non-manifoldness in the finite cells case
      if(!CGAL::SMDS_3::add_facet_to_incident_cells_map<Tr>(c, j, incident_cells_map, verbose, false))
        success = false;

      if(border_facets.size() != 0)
      {
        std::array<int,3> facet;
        facet[0] = tet[(j+1) % 4];
        facet[1] = tet[(j+2) % 4];
        facet[2] = tet[(j+3) % 4];

        // find the circular permutation that puts the smallest index in the first place.
        int n0 = (std::min)({facet[0], facet[1], facet[2]});
        do
        {
          std::rotate(std::begin(facet), std::next(std::begin(facet)), std::end(facet));
        }
        while(facet[0] != n0);

        typename FacetPatchMap::const_iterator it = border_facets.find(facet);
        if(it != border_facets.end())
        {
          c3t3.set_surface_patch_index(c, j, it->second);
        }
        else
        {
          std::swap(facet[1], facet[2]); // facet[0] is still the smallest, no need to rotate again

          it = border_facets.find(facet);
          if(it != border_facets.end())
            c3t3.set_surface_patch_index(c, j, it->second);
          else
            c3t3.set_surface_patch_index(c, j, Surface_patch_index());
        }
      }
    }
  }

  return success;
}

template<class Tr>
bool add_infinite_facets_to_incident_cells_map(typename Tr::Cell_handle c,
                                               int inf_vert_pos,
                                               boost::unordered_map<std::array<typename Tr::Vertex_handle, 3>,
                                                                    std::vector<std::pair<typename Tr::Cell_handle, int> > >& incident_cells_map,
                                               const bool verbose,
                                               const bool allow_non_manifold)
{
  int l = (inf_vert_pos + 1) % 4;
  bool b1 = CGAL::SMDS_3::add_facet_to_incident_cells_map<Tr>(c, l, incident_cells_map, verbose, allow_non_manifold);
  l = (inf_vert_pos + 2) % 4;
  bool b2 = CGAL::SMDS_3::add_facet_to_incident_cells_map<Tr>(c, l, incident_cells_map, verbose, allow_non_manifold);
  l = (inf_vert_pos + 3) % 4;
  bool b3 = CGAL::SMDS_3::add_facet_to_incident_cells_map<Tr>(c, l, incident_cells_map, verbose, allow_non_manifold);

  return b1 && b2 && b3;
}

template <class C3T3>
bool build_infinite_cells(C3T3& c3t3,
                          boost::unordered_map<std::array<typename C3T3::Triangulation::Vertex_handle, 3>,
                                               std::vector<std::pair<typename C3T3::Triangulation::Cell_handle, int> > >& incident_cells_map,
                          const bool verbose,
                          const bool allow_non_manifold)
{
  typedef typename C3T3::Triangulation                             Tr;
  typedef typename Tr::Vertex_handle                               Vertex_handle;
  typedef typename Tr::Cell_handle                                 Cell_handle;
  typedef std::array<Vertex_handle, 3>                             Facet_vvv;
  typedef std::pair<Cell_handle, int>                              Incident_cell;
  typedef boost::unordered_map<Facet_vvv, std::vector<Incident_cell> > Incident_cells_map;

  Tr& tr = c3t3.triangulation();

  bool success = true;

  std::vector<Cell_handle> infinite_cells;

  // check the incident cells map for facets who only have one incident cell
  // and build the infinite cell on the opposite side
  typename Incident_cells_map::iterator it = incident_cells_map.begin();
  typename Incident_cells_map::iterator end = incident_cells_map.end();
  for(; it != end; ++it)
  {
    if(it->second.size() == 2) // facet already has both its incident cells
      continue;

    CGAL_assertion(it->second.size() == 1);

    Cell_handle c = it->second[0].first;
    int i = it->second[0].second;

    // the infinite cell that we are creating needs to be well oriented...
    Cell_handle opp_c;
    if(i == 0 || i == 2)
      opp_c = tr.tds().create_cell(tr.infinite_vertex(),
                                   c->vertex((i + 2) % 4),
                                   c->vertex((i + 1) % 4),
                                   c->vertex((i + 3) % 4));
    else
      opp_c = tr.tds().create_cell(tr.infinite_vertex(),
                                   c->vertex((i + 3) % 4),
                                   c->vertex((i + 1) % 4),
                                   c->vertex((i + 2) % 4));

    infinite_cells.push_back(opp_c);

    // set the infinite_vertex's incident cell
    if(tr.infinite_vertex()->cell() == Cell_handle())
      tr.infinite_vertex()->set_cell(opp_c);

    // the only finite facet
    it->second.emplace_back(opp_c, 0);
    CGAL_assertion(it->second.size() == 2);

    c3t3.set_surface_patch_index(opp_c, 0, c3t3.surface_patch_index(c, i));
  }

#ifdef CGAL_TET_SOUP_TO_C3T3_DEBUG
  for (auto icit : incident_cells_map)
    CGAL_assertion(icit.second.size() == 2);

  std::map<Facet_vvv, int> facets;
  for (const Cell_handle c : infinite_cells)
  {
    for (int i = 1; i < 4; ++i)
    {
      std::array<Vertex_handle, 3> vs = CGAL::SMDS_3::make_ordered_vertex_array(c->vertex((i + 1) % 4),
                                                                                c->vertex((i + 2) % 4),
                                                                                c->vertex((i + 3) % 4));
      if (facets.find(vs) == facets.end())
        facets.emplace(vs, 1);
      else
        facets[vs]++;
    }
  }

  for (auto fp : facets)
  {
    if (fp.second != 2)
    {
      std::cout << "Warning: non manifold edge" << std::endl;
      std::cout << "fp.second = " << fp.second << std::endl;
      std::cout << tr.point(fp.first[0]) << " "
                << tr.point(fp.first[1]) << " "
                << tr.point(fp.first[2]) << std::endl;
      success = false;
    }
//    CGAL_assertion(fp.second == 2);
  }
#endif

  // add the facets to the incident cells map
  for (const Cell_handle& c : infinite_cells)
  {
    if(!CGAL::SMDS_3::add_infinite_facets_to_incident_cells_map<Tr>(c,
                                                                    c->index(tr.infinite_vertex()),
                                                                    incident_cells_map,
                                                                    verbose,
                                                                    allow_non_manifold))
      success = false;
  }

  return success;
}

template<typename Tr>
bool is_infinite(const std::array<typename Tr::Vertex_handle, 3>& f,
                 const Tr& tr)
{
  for (auto vh : f)
  {
    if (tr.infinite_vertex() == vh)
      return true;
  }
  return false;
}

template<class Tr>
bool assign_neighbors(Tr& tr,
                      const boost::unordered_map<std::array<typename Tr::Vertex_handle, 3>,
                                                 std::vector<std::pair<typename Tr::Cell_handle, int> > >& incident_cells_map,
                      const bool allow_non_manifold)
{
  typedef typename Tr::Cell_handle                                   Cell_handle;
  typedef std::pair<Cell_handle, int>                                Incident_cell;
  typedef boost::unordered_map<std::array<typename Tr::Vertex_handle, 3>,
                               std::vector<Incident_cell> >          Incident_cells_map;

  bool success = true;

  typename Incident_cells_map::const_iterator icit = incident_cells_map.begin();
  for(; icit!=incident_cells_map.end(); ++icit)
  {
    const std::vector<Incident_cell>& adjacent_cells = icit->second;
    if (adjacent_cells.size() == 2)
    {
      Cell_handle c0 = adjacent_cells[0].first;
      int i0 = adjacent_cells[0].second;
      Cell_handle c1 = adjacent_cells[1].first;
      int i1 = adjacent_cells[1].second;

      tr.tds().set_adjacency(c0, i0, c1, i1);
    }
    else if(!allow_non_manifold)
    {
      CGAL_assertion_code(const auto& f = icit->first);
      CGAL_assertion(is_infinite(f, tr));

      CGAL_assertion(adjacent_cells.size() % 2 == 0);
      success = false;
    }
  }
  return success;
}

template <typename Tds>
int euler_characteristic(const Tds& tds)
{
  const int cell_count = static_cast<int>(tds.number_of_cells());
  const int facet_count = static_cast<int>(tds.number_of_facets());
  const int edge_count = static_cast<int>(tds.number_of_edges());
  const int vertex_count = static_cast<int>(tds.number_of_vertices());
  return (cell_count - facet_count + edge_count - vertex_count);
}

template<class C3T3,
         typename PointRange,
         typename CellRange,
         typename FacetPatchMap,
         typename EdgesRange,
         typename CornersRange,
         typename ComplexEdgesOutputIterator>
bool build_mesh_complex_impl(C3T3& c3t3,
                              const PointRange& points,
                              const CellRange& finite_cells,
                              const std::vector<typename C3T3::Subdomain_index>& subdomains,
                              const FacetPatchMap& border_facets,
                              const EdgesRange& edges,
                              const CornersRange& corners,
                              std::vector<typename C3T3::Triangulation::Vertex_handle>& vertex_handle_vector,
                              ComplexEdgesOutputIterator cx_edges_out,
                              const bool verbose,// = false,
                              const bool replace_domain_0,// = false,
                              const bool allow_non_manifold, // = false
                              const bool allow_negative_orientation) // = false
{
  if (verbose)
    std::cout << "build_mesh_complex_impl()..." << std::endl;

  typedef typename C3T3::Triangulation          Tr;
  typedef typename Tr::Vertex_handle            Vertex_handle;
  typedef typename Tr::Cell_handle              Cell_handle;
  typedef std::array<Vertex_handle, 3>          Facet_vvv;

  // associate to a face the two (at most) incident tets and the id of the face in the cell
  typedef std::pair<Cell_handle, int>                   Incident_cell;
  typedef boost::unordered_map<Facet_vvv, std::vector<Incident_cell> >  Incident_cells_map;
  using CxEdgeAndId = value_type_traits_t<decltype(cx_edges_out)>;

  CGAL_precondition(!points.empty());

  Tr& tr = c3t3.triangulation();

  bool success = true;

  Incident_cells_map incident_cells_map;

  // id to vertex_handle
  // index 0 is for infinite vertex; 1 to n for points in `points`
  vertex_handle_vector.resize(points.size() + 1);

  if(finite_cells.empty())
  {
    if (verbose)
      std::cout << "WARNING: No finite cells were provided. Only the points will be loaded." << std::endl;
  }

  tr.tds().clear(); // not tr.clear() since it calls tr.init(), which we don't want

  build_vertices<Tr>(tr, points, vertex_handle_vector);
  for(Vertex_handle vh : vertex_handle_vector)
    vh->set_dimension(-1);

  if(verbose)
  {
    std::cout << "build vertices done (" << tr.tds().number_of_vertices() << " vertices)" << std::endl;
  }

  if (!finite_cells.empty())
  {
    if (!CGAL::SMDS_3::build_finite_cells(c3t3, finite_cells, subdomains, vertex_handle_vector,
                                          incident_cells_map, border_facets, verbose, replace_domain_0,
                                          allow_negative_orientation))
    {
      if (verbose)
        std::cerr << "Error: build_finite_cells went wrong!" << std::endl;
      success = false;
    }
    else if(verbose)
    {
      std::cout << "build finite cells done (" << tr.tds().cells().size() << " cells)" << std::endl;
    }

    if (!CGAL::SMDS_3::build_infinite_cells(c3t3, incident_cells_map, verbose, allow_non_manifold))
    {
      if(verbose)
        std::cerr << "Error: build_infinite_cells went wrong!" << std::endl;
      success = false;
    }
    else if(verbose)
    {
      std::cout << "build infinite cells done (" << tr.tds().cells().size() << " cells)" << std::endl;
    }

    // purge vertices which have no incident cell (unused points in the initial range)
    for (auto vit = tr.finite_vertices_begin(), end = tr.finite_vertices_end(); vit != end; ++vit)
    {
      if (vit->cell() == Cell_handle())
        tr.tds().delete_vertex(vit);
    }

    if(verbose)
    {
      std::cout << "vertices after purge: " << tr.tds().number_of_vertices() << std::endl;
    }

    tr.tds().set_dimension(3);

    if (!CGAL::SMDS_3::assign_neighbors(c3t3.triangulation(), incident_cells_map, allow_non_manifold))
    {
      if(verbose)
        std::cerr << "Error: assign_neighbors went wrong!" << std::endl;
      success = false;
    }
    else if(verbose)
    {
      std::cout << "assign neighbors done" << std::endl;
    }

    for (const auto& [vid,_]: corners)
    {
      Vertex_handle corner = vertex_handle_vector[vid + 1];
      corner->set_dimension(0);
    }
    if(verbose)
    {
      std::cout << "corners done (" << corners.size() << " corners)" << std::endl;
    }

    for(auto [iv0, iv1, curve_index] : edges)
    {
      Vertex_handle vh0 = vertex_handle_vector[iv0 + 1];
      Vertex_handle vh1 = vertex_handle_vector[iv1 + 1];
      if(!CGAL::SMDS_3_internal::is_corner(vh0, tr))
        vh0->set_dimension(1);
      if(!CGAL::SMDS_3_internal::is_corner(vh1, tr))
        vh1->set_dimension(1);

      if constexpr(!std::is_same_v<CxEdgeAndId, void>)
        *cx_edges_out++ = CxEdgeAndId{vh0, vh1, curve_index};
    }

    if(verbose) {
      std::cout << "complex edges done (" << edges.size() << " edges)" << std::endl;
    }

    if (verbose)
    {
      std::cout << "built triangulation!" << std::endl;
    }
  }

  const int euler_char = euler_characteristic(tr.tds());
  if(euler_char != 0)
  {
    tr.tds().set_initial_Euler_characteristic(euler_char);
  }

  // disabled because the TDS is not valid when cells do not cover the convex hull of vertices
  assert(tr.tds().is_valid());

  return success;
}

template<class C3T3,
         typename PointRange,
         typename CellRange,
         typename FacetPatchMap,
         typename EdgesRange,
         typename CornersRange,
         typename CxEdgesOutputIterator>
bool build_mesh_complex_one_subdomain(C3T3& c3t3,
                                      const PointRange& points,
                                      const CellRange& finite_cells,
                                      const typename C3T3::Subdomain_index& subdomain,
                                      const FacetPatchMap& border_facets,
                                      const EdgesRange& edges,
                                      const CornersRange& corners,
                                      std::vector<typename C3T3::Triangulation::Vertex_handle>& vertex_handle_vector,
                                      CxEdgesOutputIterator cx_edges_out,
                                      const bool verbose,// = false,
                                      const bool replace_domain_0,// = false
                                      const bool allow_non_manifold,// = false
                                      const bool allow_negative_orientation)// = false
{
  std::vector<typename C3T3::Subdomain_index> subdomains(finite_cells.size(), subdomain);
  return build_mesh_complex_impl(c3t3, points, finite_cells, subdomains,
                                 border_facets, edges, corners,
                                 vertex_handle_vector,
                                 cx_edges_out,
                                 verbose, replace_domain_0,
                                 allow_non_manifold,
                                 allow_negative_orientation);
}

template<class Tr,
         typename PointRange,
         typename CellRange,
         typename FacetPatchMap,
         typename EdgesRange,
         typename CornersRange,
         typename ComplexEdgesOutputIterator>
bool build_triangulation_one_subdomain(Tr& tr,
                                       const PointRange& points,
                                       const CellRange& finite_cells,
                                       const typename Tr::Cell::Subdomain_index& subdomain,
                                       const FacetPatchMap& border_facets,
                                       const EdgesRange& edges,
                                       const CornersRange& corners,
                                       ComplexEdgesOutputIterator cx_edges_out,
                                       const bool verbose,// = false,
                                       const bool replace_domain_0,// = false
                                       const bool allow_non_manifold,// = false
                                       const bool allow_negative_orientation)// = false
{
  using C3T3 = CGAL::Mesh_complex_3_in_triangulation_3<Tr, int, int>;
  C3T3 c3t3; // @fixme what if 'tr' wasn't empty...
  std::vector<typename Tr::Vertex_handle> vertex_handle_vector;
  bool res = build_mesh_complex_one_subdomain(c3t3, points, finite_cells, subdomain,
                                              border_facets, edges, corners,
                                              vertex_handle_vector, cx_edges_out,
                                              verbose, replace_domain_0,
                                              allow_non_manifold,
                                              allow_negative_orientation);
  tr = std::move(c3t3).triangulation();
  return res;
}

template<class C3T3,
         typename PointRange,
         typename CellRange,
         typename SubdomainsRange,
         typename FacetPatchMap,
         typename EdgesRange,
         typename CornersRange,
         typename CxEdgesOutputIterator>
bool build_mesh_complex_with_subdomains_range(C3T3& c3t3,
                                              const PointRange& points,
                                              const CellRange& finite_cells,
                                              const SubdomainsRange& subdomains,
                                              const FacetPatchMap& border_facets,
                                              const EdgesRange& edges,
                                              const CornersRange& corners,
                                              std::vector<typename C3T3::Triangulation::Vertex_handle>& vertex_handle_vector,
                                              CxEdgesOutputIterator cx_edges_out,
                                              const bool verbose,// = false
                                              const bool replace_domain_0,// = false,
                                              const bool allow_non_manifold,// = false,
                                              const bool allow_negative_orientation)// = false
{
  std::vector<typename C3T3::Subdomain_index> subdomains_vector(
      subdomains.begin(), subdomains.end());
  return build_mesh_complex_impl(c3t3, points, finite_cells, subdomains_vector, border_facets,
                                 edges, corners,
                                 vertex_handle_vector,
                                 cx_edges_out,
                                 verbose, replace_domain_0,
                                 allow_non_manifold,
                                 allow_negative_orientation);
}
template<class Tr,
         typename PointRange,
         typename CellRange,
         typename SubdomainsRange,
         typename FacetPatchMap,
         typename EdgesRange,
         typename CornersRange,
         typename ComplexEdgesOutputIterator>
bool build_triangulation_with_subdomains_range(Tr& tr,
                                               const PointRange& points,
                                               const CellRange& finite_cells,
                                               const SubdomainsRange& subdomains,
                                               const FacetPatchMap& border_facets,
                                               const EdgesRange& edges,
                                               const CornersRange& corners,
                                               ComplexEdgesOutputIterator cx_edges_oit,
                                               const bool verbose,// = false
                                               const bool replace_domain_0,// = false,
                                               const bool allow_non_manifold,// = false
                                               const bool allow_negative_orientation)// = false
{
  CGAL::Mesh_complex_3_in_triangulation_3<Tr, int, int> c3t3; // @fixme what if 'tr' wasn't empty...

  std::vector<typename Tr::Vertex_handle> vertex_handle_vector;
  std::vector<typename Tr::Cell::Subdomain_index> subdomains_vector(
      subdomains.begin(), subdomains.end());
  bool res = build_mesh_complex_with_subdomains_range(c3t3, points, finite_cells, subdomains_vector, border_facets,
                                                      edges, corners,
                                                      vertex_handle_vector,
                                                      cx_edges_oit,
                                                      verbose, replace_domain_0,
                                                      allow_non_manifold,
                                                      allow_negative_orientation);
  tr = std::move(c3t3).triangulation();
  return res;
}

template<class C3T3,
         class CxEdgesOutputIterator>
bool build_mesh_complex_from_file(std::istream& is,
                                  C3T3& c3t3,
                                  const bool verbose,
                                  const bool replace_domain_0,
                                  const bool allow_non_manifold,
                                  const bool allow_negative_orientation,
                                  CxEdgesOutputIterator cx_edges_oit)
{
  using Tr = typename C3T3::Triangulation;
  using Point_3 = typename Tr::Point;
  using Subdomain_index = typename C3T3::Subdomain_index;
  using Surface_patch_index = typename C3T3::Surface_patch_index;
  using Curve_index = typename C3T3::Curve_index;
  using Corner_index = typename C3T3::Corner_index;

  using Edge = std::array<int, 2>;
  using Facet        = std::array<int, 3>; // 3 = id
  using Quad         = std::array<int,4>;
  using Tet = std::array<int, 4>; // 4 = id
  using Hex = std::array<int,8>;

  using Edge_with_index = CGAL::IO::internal::Edge_with_curve_index<Curve_index>;
  using Corner_with_index = CGAL::IO::internal::Vertex_with_corner_index<Corner_index>;

  std::vector<Tet> finite_cells;
  std::vector<Hex> hexahedra;
  std::vector<Subdomain_index> subdomains;
  std::vector<Point_3> points;

  std::vector<Quad> quads;
  std::vector<Facet> facets;
  std::vector<Edge> edges;
  std::vector<int> corners, facet_refs, edge_refs, point_refs, quad_refs, hexahedra_refs;
  std::vector<int> ignored_ridges;

  bool is_CGAL_mesh = false;

  if(verbose)
  {
    std::cout << "Reading .mesh file..." << std::endl;
    std::cout << "Replace domain #0 = " << replace_domain_0 << std::endl;
    std::cout << "Allow non-manifoldness = " << allow_non_manifold << std::endl;
  }

  bool ok = CGAL::IO::internal::read_MEDIT(is, points, hexahedra, finite_cells,
                                           quads, false,
                                           facets, true,
                                           edges, true,
                                           ignored_ridges, false,
                                           corners, true,
                                           point_refs, true,
                                           hexahedra_refs, false,
                                           subdomains, true,
                                           quad_refs, false,
                                           facet_refs, true,
                                           edge_refs, true,
                                           verbose,
                                           is_CGAL_mesh);
  if(!ok)
    return false;

  std::vector<Edge_with_index> edge_indices;
  edge_indices.reserve(edges.size());
  for(std::size_t i = 0; i < edges.size(); ++i)
  {
    Edge_with_index edge;
    edge.v0 = edges[i][0];
    edge.v1 = edges[i][1];
    edge.curve_index = edge_refs[i];
    edge_indices.emplace_back(edge);
  }

  std::vector<Corner_with_index> corner_indices;
  corner_indices.reserve(corners.size());
  for(std::size_t i = 0; i < corners.size(); ++i)
  {
    Corner_with_index corner;
    corner.v = corners[i];
    corner.corner_index = point_refs[corners[i]];
    corner_indices.emplace_back(corner);
  }

  boost::unordered_map<Facet, Surface_patch_index> border_facets;
  border_facets.reserve(facets.size());

  bool has_negative_surface_patch_ids = false;
  int max_surface_patch_id = 0;
  for(std::size_t i = 0; i < facets.size(); ++i)
  {
    if(facet_refs[i] < 0)
      has_negative_surface_patch_ids = true;
    else if(facet_refs[i] > max_surface_patch_id)
      max_surface_patch_id = facet_refs[i];
    border_facets.emplace(facets[i], facet_refs[i]);
  }

  if(has_negative_surface_patch_ids)
  {
    if(verbose)
      std::cerr << "Warning: negative surface patch ids" << std::endl;
    for(auto& facet_and_patch_id : border_facets)
      if(facet_and_patch_id.second < 0)
        facet_and_patch_id.second = max_surface_patch_id - facet_and_patch_id.second;
  }

  if(!is_CGAL_mesh)
    c3t3.triangulation().may_have_badly_oriented_cells(true);

  std::vector<typename C3T3::Triangulation::Vertex_handle> no_vertices;
  return build_mesh_complex_with_subdomains_range(c3t3, points, finite_cells,
                                                  subdomains, border_facets,
                                                  edge_indices, corner_indices,
                                                  no_vertices, cx_edges_oit,
                                                  verbose,
                                                  replace_domain_0 && !is_CGAL_mesh,
                                                  allow_non_manifold,
                                                  allow_negative_orientation);
}


template<class Tr,
         class Curve_index,
         class Corner_index,
         class CxEdgesOutputIterator>
bool build_triangulation_from_file(std::istream& is,
                                   Tr& tr,
                                   const bool verbose,
                                   const bool replace_domain_0,
                                   const bool allow_non_manifold,
                                   const bool allow_negative_orientation,
                                   CxEdgesOutputIterator cx_edges_oit)
{
  using C3T3 = CGAL::Mesh_complex_3_in_triangulation_3<Tr, Corner_index, Curve_index>;
  C3T3 c3t3; // @fixme what if 'tr' wasn't empty...
  bool res = build_mesh_complex_from_file(is, c3t3, verbose, replace_domain_0,
                                          allow_non_manifold,
                                          allow_negative_orientation,
                                          cx_edges_oit);
  tr = std::move(c3t3).triangulation();
  return res;
}

} // namespace SMDS_3
} // namespace CGAL

#endif // CGAL_SMDS_3_TET_SOUP_TO_C3T3_H
