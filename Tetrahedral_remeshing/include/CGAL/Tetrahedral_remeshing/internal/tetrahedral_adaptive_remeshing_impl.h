// Copyright (c) 2020 GeometryFactory (France) and Telecom Paris (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Jane Tournois, Noura Faraj, Jean-Marc Thiery, Tamy Boubekeur

#ifndef CGAL_TETRAHEDRAL_REMESHING_IMPL_H
#define CGAL_TETRAHEDRAL_REMESHING_IMPL_H

#include <CGAL/license/Tetrahedral_remeshing.h>

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE_PROGRESS
#define CGAL_TETRAHEDRAL_REMESHING_VERBOSE
#endif

#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Triangulation_utils_3.h>

#include <CGAL/Tetrahedral_remeshing/internal/split_long_edges.h>
#include <CGAL/Tetrahedral_remeshing/internal/collapse_short_edges.h>
#include <CGAL/Tetrahedral_remeshing/internal/flip_edges.h>
#include <CGAL/Tetrahedral_remeshing/internal/smooth_vertices.h>
#include <CGAL/Tetrahedral_remeshing/internal/peel_slivers.h>
#include <CGAL/Tetrahedral_remeshing/internal/property_maps.h>
#include <CGAL/Tetrahedral_remeshing/internal/tetrahedral_remeshing_helpers.h>
#include <CGAL/Tetrahedral_remeshing/internal/compute_c3t3_statistics.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/Spatial_sort_traits_adapter_3.h>
#include <CGAL/property_map.h>
#include <CGAL/Has_timestamp.h>

#include <boost/container/small_vector.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <optional>
#include <unordered_map>
#include <utility>
#include <array>


namespace CGAL
{
namespace Tetrahedral_remeshing
{
namespace internal
{

class Default_remeshing_visitor
{
public:
  template<typename Tr>
  void before_split(const Tr& /* tr */, const typename Tr::Edge& /* e */) {}
  template<typename Tr>
  void after_split(const Tr& /* tr */, const typename Tr::Vertex_handle /* new_v */) {}

  template<typename CellHandleOld, typename CellHandleNew>
  void after_add_cell(CellHandleOld /* co */, CellHandleNew /* cn */) const {}

  template<typename CellHandle>
  void before_flip(const CellHandle /* c */) {}
  template<typename CellHandle>
  void after_flip(CellHandle /* c */) {}
};

struct Remeshing_steps
{
  bool do_split = true;
  bool do_collapse = true;
  bool do_flip = true;
  std::size_t nb_smoothing_iterations = 1;
  std::size_t nb_flip_smooth_iterations = 3;
};

template<typename NamedParameters>
Remeshing_steps get_remeshing_steps(const NamedParameters& np)
{
  using parameters::choose_parameter;
  using parameters::get_parameter;

  return Remeshing_steps{
    choose_parameter(get_parameter(np, internal_np::do_split), true),
    choose_parameter(get_parameter(np, internal_np::do_collapse), true),
    choose_parameter(get_parameter(np, internal_np::do_flip), true),
    static_cast<std::size_t>(choose_parameter(get_parameter(np, internal_np::nb_smoothing_iterations), 1)),
    static_cast<std::size_t>(choose_parameter(get_parameter(np, internal_np::nb_flip_smooth_iterations), 3))};
}

template<typename Triangulation
         , typename SizingFunction
         , typename VertexIsConstrainedMap
         , typename EdgeIsConstrainedMap
         , typename FacetIsConstrainedMap
         , typename CellSelector
         , typename Visitor
         , typename CornerIndex = int
         , typename CurveIndex = int
         >
class Adaptive_remesher
{
  typedef Triangulation Tr;
  typedef typename Tr::Geom_traits::FT FT;

  typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr, CornerIndex, CurveIndex> C3t3;

  typedef typename C3t3::Cell_handle         Cell_handle;
  typedef typename C3t3::Vertex_handle       Vertex_handle;
  typedef typename C3t3::Edge                Edge;
  typedef typename C3t3::Subdomain_index     Subdomain_index;
  typedef typename C3t3::Surface_patch_index Surface_patch_index;
  typedef typename C3t3::Curve_index         Curve_index;
  typedef typename C3t3::Corner_index        Corner_index;
  typedef typename C3t3::Index               Index;

  typedef Tetrahedral_remeshing_smoother<C3t3, SizingFunction, CellSelector> Smoother;

private:
  C3t3 m_c3t3;
  const SizingFunction& m_sizing;
  const bool m_protect_boundaries;
  CellSelector m_cell_selector;
  Visitor& m_visitor;
  Smoother m_vertex_smoother;//initialized with initial surface

  C3t3* m_c3t3_pbackup;
  std::vector<Vertex_handle> m_far_points;
  Triangulation* m_tr_pbackup; //backup to re-swap triangulations when done

public:
  Adaptive_remesher(Triangulation& tr
                    , const SizingFunction& sizing
                    , const bool protect_boundaries
                    , VertexIsConstrainedMap vcmap
                    , EdgeIsConstrainedMap ecmap
                    , FacetIsConstrainedMap fcmap
                    , bool smooth_constrained_edges
                    , CellSelector cell_selector
                    , Visitor& visitor
                   )
    : m_c3t3()
    , m_sizing(sizing)
    , m_protect_boundaries(protect_boundaries)
    , m_cell_selector(cell_selector)
    , m_visitor(visitor)
    , m_vertex_smoother(sizing, cell_selector, protect_boundaries, smooth_constrained_edges)
    , m_c3t3_pbackup(NULL)
    , m_tr_pbackup(&tr)
  {
    m_c3t3.triangulation().swap(tr);

    init_c3t3(vcmap, ecmap, fcmap);
    m_vertex_smoother.init(m_c3t3);

#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "00-init");
    CGAL::Tetrahedral_remeshing::debug::dump_facets_in_complex(m_c3t3,
      "00-facets_in_complex_after_init.off");
#endif
  }

  Adaptive_remesher(C3t3& c3t3
                    , const SizingFunction& sizing
                    , const bool protect_boundaries
                    , VertexIsConstrainedMap vcmap
                    , EdgeIsConstrainedMap ecmap
                    , FacetIsConstrainedMap fcmap
                    , bool smooth_constrained_edges
                    , CellSelector cell_selector
                    , Visitor& visitor
                   )
    : m_c3t3()
    , m_sizing(sizing)
    , m_protect_boundaries(protect_boundaries)
    , m_cell_selector(cell_selector)
    , m_visitor(visitor)
    , m_vertex_smoother(sizing, cell_selector, protect_boundaries, smooth_constrained_edges)
    , m_c3t3_pbackup(&c3t3)
    , m_tr_pbackup(NULL)
  {
    m_c3t3.swap(c3t3);

    init_c3t3(vcmap, ecmap, fcmap);
    m_vertex_smoother.init(m_c3t3);

#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "00-init");
    CGAL::Tetrahedral_remeshing::debug::dump_facets_in_complex(m_c3t3,
      "00-facets_in_complex_after_init.off");
#endif
  }

  bool input_is_c3t3() const
  {
    return m_c3t3_pbackup != NULL;
  }

  void split()
  {
    CGAL_assertion(check_vertex_dimensions());
    split_long_edges(m_c3t3, m_sizing, m_protect_boundaries,
                     m_cell_selector, m_visitor);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL_assertion(tr().tds().is_valid(true));
    CGAL_assertion(debug::are_cell_orientations_valid(tr()));
    CGAL::Tetrahedral_remeshing::debug::dump_facets_in_complex(m_c3t3,
      "1-facets_in_complex_after_split.off");
    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "1-c3t3_vertices_after_split");
    CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3,
      "1-edges_in_complex_after_split.polylines.txt");
    const double mdh = CGAL::Tetrahedral_remeshing::min_dihedral_angle(m_c3t3);
    std::cout << "Min dihedral angle = " << mdh << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "1-split");
#endif
  }

  void collapse()
  {
    CGAL_assertion(check_vertex_dimensions());
    collapse_short_edges(m_c3t3, m_sizing, m_protect_boundaries,
                         m_cell_selector, m_visitor);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL_assertion(tr().tds().is_valid(true));
    CGAL_assertion(debug::are_cell_orientations_valid(tr()));
    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "2-c3t3_vertices_after_collapse");
    CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3,
      "2-edges_in_complex_after_collapse.polylines.txt");
    const double mdh = CGAL::Tetrahedral_remeshing::min_dihedral_angle(m_c3t3);
    std::cout << "Min dihedral angle = " << mdh << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "2-collapse");
#endif
  }

  void flip()
  {
    flip_edges(m_c3t3, m_protect_boundaries,
               m_cell_selector, m_visitor);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL_assertion(tr().tds().is_valid(true));
    CGAL_assertion(debug::are_cell_orientations_valid(tr()));
    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "3-c3t3_vertices_after_flip");
    CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3,
      "3-edges_in_complex_after_flip.polylines.txt");
    const double mdh = CGAL::Tetrahedral_remeshing::min_dihedral_angle(m_c3t3);
    std::cout << "Min dihedral angle = " << mdh << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "3-flip");
#endif
  }

  void smooth()
  {
    m_vertex_smoother.smooth_vertices(m_c3t3);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL_assertion(tr().tds().is_valid(true));
    CGAL_assertion(debug::are_cell_orientations_valid(tr()));
    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "4-c3t3_vertices_after_smooth");
    CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3,
      "4-edges_in_complex_after_smoothing.polylines.txt");
    const double mdh = CGAL::Tetrahedral_remeshing::min_dihedral_angle(m_c3t3);
    std::cout << "Min dihedral angle = " << mdh << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "4-smooth");
#endif
  }

  bool resolution_reached()
  {
    for (const Edge& e : tr().finite_edges())
    {
      // skip protected edges
      const bool boundary =
        m_c3t3.is_in_complex(e) || is_boundary(m_c3t3, e, m_cell_selector);
      if (m_protect_boundaries && boundary)
        continue;

      if(  is_too_long(e, boundary, m_sizing, m_c3t3, m_cell_selector)
        || is_too_short(e, boundary, m_sizing, m_c3t3, m_cell_selector))
        return false;
    }

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
    std::cout << "Resolution reached" << std::endl;
#endif
    return true;
  }

  //peel off slivers
  std::size_t postprocess(const double sliver_angle = 2.)
  {
    if (m_protect_boundaries)
      return 0;

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
    std::cout << "Postprocess...";
    std::cout.flush();
#endif

    const std::size_t nb_peeled
      = CGAL::Tetrahedral_remeshing::peel_slivers(m_c3t3, sliver_angle, m_cell_selector);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL_assertion(tr().tds().is_valid(true));
    CGAL_assertion(debug::are_cell_orientations_valid(tr()));
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
    CGAL::Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, "99-postprocess");
#endif

    return nb_peeled;
  }

  void finalize()
  {
    if (input_is_c3t3())
    {
      //reset far points dimension
      for (Vertex_handle v : m_far_points)
        v->set_dimension(-1);
      m_c3t3_pbackup->swap(m_c3t3);
    }
    else
      m_tr_pbackup->swap(m_c3t3.triangulation());
  }

private:
  void init_c3t3(const VertexIsConstrainedMap& vcmap,
                 const EdgeIsConstrainedMap& ecmap,
                 const FacetIsConstrainedMap& fcmap)
  {
#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    debug_c3t3();
    std::size_t nbc = 0;
    std::size_t nbf = 0;
    std::size_t nbe = 0;
    std::size_t nbv = 0;
#endif
    // keep the corner indices of an input C3t3
    std::vector<std::pair<Vertex_handle, Corner_index>> input_corners;
    if (input_is_c3t3())
    {
      for (Vertex_handle v : m_c3t3.vertices_in_complex())
        input_corners.emplace_back(v, m_c3t3.corner_index(v));
    }

    //update number_of_cells and number_of_facets in c3t3
    m_c3t3.rescan_after_load_of_triangulation();

    // rescan_after_load() resets all corner indices to 1
    // so tag them back
    for(const auto& [v, corner] : input_corners)
    {
      if (m_c3t3.is_in_complex(v))
        m_c3t3.remove_from_complex(v);
      m_c3t3.add_to_complex(v, corner);
    }

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "00-c3t3_vertices_before_init_");
#endif

    if (input_is_c3t3())
      backup_far_points();

    const Subdomain_index default_subdomain = default_subdomain_index();

    //tag cells
    for (Cell_handle cit : tr().finite_cell_handles())
    {
      if (get(m_cell_selector, cit))
      {
        const Subdomain_index index = cit->subdomain_index();
        if (m_c3t3.is_in_complex(cit))
          m_c3t3.remove_from_complex(cit);

        const Subdomain_index new_index = (Subdomain_index() != index)
          ? index
          : default_subdomain;
        m_c3t3.add_to_complex(cit, new_index);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
        ++nbc;
#endif
      }

      for (Vertex_handle vi : tr().vertices(cit))
        set_dimension_and_index(vi, 3, m_c3t3.subdomain_index(cit));

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
      if (input_is_c3t3() && m_c3t3.is_in_complex(cit))
        ++nbc;
#endif
    }

    //tag facets
    typedef typename Tr::Facet Facet;
    for (const Facet& f : tr().finite_facets())
    {
      const Facet mf = tr().mirror_facet(f);
      const Subdomain_index s1 = f.first->subdomain_index();
      const Subdomain_index s2 = mf.first->subdomain_index();
      if (s1 != s2
          || get(fcmap, f)
          || get(fcmap, mf)
          || (input_is_c3t3() && m_c3t3.is_in_complex(f))
          || (!input_is_c3t3() && f.first->is_facet_on_surface(f.second)))
      {
        Surface_patch_index patch = f.first->surface_patch_index(f.second);
        if(patch == Surface_patch_index())
          make_surface_patch_index(s1, s2, patch);

        if(m_c3t3.is_in_complex(f))
          m_c3t3.remove_from_complex(f);
        m_c3t3.add_to_complex(f, patch);

        for (Vertex_handle vij : tr().vertices(f))
          set_dimension_and_index(vij, 2, patch);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
        ++nbf;
#endif
      }
    }
#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL::Tetrahedral_remeshing::debug::dump_facets_in_complex(m_c3t3, "facets_in_complex.off");
#endif

    //tag edges
    const Curve_index default_curve_id = default_curve_index();
    for (const Edge& e : tr().finite_edges())
    {
      if (get(ecmap, CGAL::Tetrahedral_remeshing::make_vertex_pair(e))
          || get(ecmap, CGAL::Tetrahedral_remeshing::make_inv_vertex_pair(e))
          || (input_is_c3t3() && m_c3t3.is_in_complex(e))
          || nb_incident_subdomains(e, m_c3t3) > 2
          || nb_incident_surface_patches(e, m_c3t3) > 1
          || nb_incident_complex_facets(e, m_c3t3) > 2)//non-manifold edges
      {
        const bool in_complex = m_c3t3.is_in_complex(e);
        typename C3t3::Curve_index curve_id = in_complex
          ? m_c3t3.curve_index(e)
          : default_curve_id;

        if (in_complex)
          m_c3t3.remove_from_complex(e);
        m_c3t3.add_to_complex(e, curve_id);

        for (Vertex_handle v : tr().vertices(e))
          set_dimension_and_index(v, 1, curve_id);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
        ++nbe;
#endif
      }
    }
#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3, "edges_in_complex.polylines.txt");
#endif

    //tag vertices
    //  new corners are numbered after the corners already in the complex,
    // so that they do not collide with input corner indices
    Corner_index corner_id = max_corner_index();
    for (Vertex_handle vit : tr().finite_vertex_handles())
    {
      boost::container::small_vector<Edge, 3> incident_edges;
      incident_complex_edges(vit, m_c3t3, std::back_inserter(incident_edges));
      if ( incident_edges.size() == 1 //tip or endpoint
        || incident_edges.size() > 2  //corner
        || get(vcmap, vit) // constrained vertex
        || (input_is_c3t3() && m_c3t3.is_in_complex(vit))
        || (incident_edges.size() == 2
            && edges_form_a_sharp_angle(incident_edges, 60, m_c3t3)))
      {
        if (!m_c3t3.is_in_complex(vit))
          m_c3t3.add_to_complex(vit, ++corner_id);

        // corner_id is only incremented for new corners:
        // read the index back from the complex
        set_dimension_and_index(vit, 0, m_c3t3.corner_index(vit));

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
        ++nbv;
#endif
      }
    }

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    std::cout << "C3t3 ready :" << std::endl;
    std::cout << "\t cells    = " << nbc << std::endl;
    std::cout << "\t facets   = " << nbf << std::endl;
    std::cout << "\t edges    = " << nbe << std::endl;
    std::cout << "\t vertices = " << nbv << std::endl;
    const double mdh = CGAL::Tetrahedral_remeshing::min_dihedral_angle(m_c3t3);
    std::cout << "\t Min dihedral angle = " << mdh << std::endl;

    CGAL::Tetrahedral_remeshing::debug::dump_vertices_by_dimension(
      m_c3t3.triangulation(), "0-c3t3_vertices_after_init_");
    CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::count_far_points(m_c3t3);
    CGAL::Tetrahedral_remeshing::debug::dump_edges_in_complex(m_c3t3,
      "0-edges_in_complex_after_init.polylines.txt");
#endif
  }

  void backup_far_points()
  {
    for (Vertex_handle v : tr().finite_vertex_handles())
    {
      if (v->in_dimension() == -1)
        m_far_points.push_back(v);
    }
  }

private:
  bool dimension_is_modifiable(const Vertex_handle& v, const int new_dim) const
  {
    const int vdim = v->in_dimension();
    // feature edges and tip/endpoints vertices are kept
    switch (vdim)
    {
    case -1: return (new_dim == 3);//far points
    case 3 : return true;
    case 2 : return true;//surface vertices may not be part of a triangulation surface
                        // in this case, we want to be able to set it
    case 1 : return new_dim == 0; //features can be modified to corners
    case 0 : return false;// corners remain corners
    default: break;
    }
    CGAL_assertion(false);
    return true;
  }

  void set_dimension(Vertex_handle v, const int new_dim)
  {
    if (dimension_is_modifiable(v, new_dim))
      v->set_dimension(new_dim);
  }

  // The index of a vertex must match its dimension
  // set_dimension() may refuse the change
  // (features and corners are kept), and in that case the index is kept too.
  void set_dimension_and_index(Vertex_handle v, const int new_dim, const Index& index)
  {
   set_dimension(v, new_dim);
   if (v->in_dimension() == new_dim)
     m_c3t3.set_index(v, index);
  }

  bool check_vertex_dimensions()
  {
    for (Vertex_handle vit : tr().finite_vertex_handles())
    {
      // dimension is -1 for Mesh_3 "far points"
      // for other vertices, it is in [0; 3]
      if (vit->in_dimension() < -1 || vit->in_dimension() > 3)
        return false;
    }
    return true;
  }
  void debug_c3t3()
  {
    CGAL_assertion_code(for (typename Tr::Facet f : tr().finite_facets()))
    {
      CGAL_assertion_code(typename Tr::Facet mf = tr().mirror_facet(f));
      CGAL_assertion(m_c3t3.is_in_complex(f) == m_c3t3.is_in_complex(mf));
    }
  }

  template<typename PatchIndex>
  void make_surface_patch_index(const Subdomain_index& s1,
                                const Subdomain_index& s2,
                                PatchIndex& patch)
  {
    patch = (s1 < s2) ? (s1 * 1000 + s2) : (s2 * 1000 + s1);
  }

  void make_surface_patch_index(const Subdomain_index& s1,
                                const Subdomain_index& s2,
                                std::pair<Subdomain_index, Subdomain_index>& patch)
  {
    patch = (s1 < s2) ? std::make_pair(s1, s2) : std::make_pair(s2, s1);
  }

  Subdomain_index max_subdomain_index() const
  {
    Subdomain_index max_index
      = (std::numeric_limits<Subdomain_index>::min)();
    for (Cell_handle cit : tr().finite_cell_handles())
    {
      const Subdomain_index cid = cit->subdomain_index();
      if (cid > max_index && !(cid == Subdomain_index()))
        max_index = cid;
    }
    return max_index;
  }

  Subdomain_index default_subdomain_index() const
  {
    return max_subdomain_index() + 1;
  }

  Curve_index max_curve_index() const
  {
    Curve_index max_index = (std::numeric_limits<Curve_index>::min)();
    for (const Edge& e : m_c3t3.edges_in_complex())
    {
      const Curve_index cid = m_c3t3.curve_index(e);
      if (cid > max_index)
        max_index = cid;
    }
    if (max_index == (std::numeric_limits<Curve_index>::min)())
      return 0;
    else
      return max_index + 1;
  }

  Curve_index default_curve_index() const
  {
    return max_curve_index() + 1;
  }

  Corner_index max_corner_index() const
  {
    Corner_index corner_id = 0;
    for (Vertex_handle vit : m_c3t3.vertices_in_complex())
    {
      corner_id = (std::max)(corner_id, m_c3t3.corner_index(vit));
    }
    return corner_id;
  }

public:
  Tr& tr()
  {
    return m_c3t3.triangulation();
  }
  const Tr& tr() const
  {
    return m_c3t3.triangulation();
  }

  // Maps the handles of the triangulation being replaced to a value.
  // With time stamps, a vector indexed by time stamp ; without, a hash map.
  template<typename Handle, typename Value>
  class Old_handle_map
  {
    using Element = std::remove_reference_t<decltype(*std::declval<Handle>())>;
    static constexpr bool has_ts = CGAL::internal::Has_timestamp<Element>::value;
    using Storage = std::conditional_t<has_ts,
                                       std::vector<Value>,
                                       std::unordered_map<Handle, Value>>;
  public:
    explicit Old_handle_map(const std::size_t n)
    {
      if constexpr (has_ts)
        m_storage.resize(n);
      else
        m_storage.reserve(n);
    }

    Value& operator[](const Handle h)
    {
      if constexpr (has_ts)
        return m_storage[h->time_stamp()];
      else
        return m_storage[h];
    }

  private:
    Storage m_storage;
  };

  // In a freshly built triangulation, renumber the time stamps 0..n-1 in
  // storage order, i.e. the order of creation.
  // The compact containers of the new TDS were cleared before any insertion,
  // so they already numbered the elements this way : this makes it explicit,
  // and checks the containers agree (time stamp == index in the container).
  template<typename Container>
  static void reset_time_stamps(Container& container)
  {
    using Element = typename Container::value_type;
    if constexpr (CGAL::internal::Has_timestamp<Element>::value)
    {
      std::size_t ts = 0;
      for (auto it = container.begin(); it != container.end(); ++it)
        it->set_time_stamp(ts++);
      // This assertion will fail because the internal data structure does
      // not "agree" with the reindexing. However, this is not a problem because
      // the TDS will no longer be modified and will be dropped after the copy.
      // CGAL_assertion(container.check_timestamps_are_valid());
    }
  }

  // Rebuilds the triangulation so that its vertices are stored in Hilbert
  // order, and its cells sorted by their lowest ranked vertex.
  // Time stamps (if present) of the new triangulation are 0..n-1, in storage order.
  // Edges of the 1D complex, with their curve index.
  // `m_c3t3.edges_in_complex()` filters *all* the finite edges of the
  // triangulation. The endpoints of a complex edge lie on curves,
  // so only the edges between vertices of dimension 0 or 1 are tested.
  void spatial_sort_triangulation()
  {
    if (tr().dimension() != 3)
      return;

    using Gt = typename Tr::Geom_traits;
    using Point_3 = typename Gt::Point_3;

    Tr& tr0 = tr();
    reset_time_stamps(tr0.tds().vertices());
    reset_time_stamps(tr0.tds().cells());

    // 1. Hilbert order of the finite vertices
    std::vector<Vertex_handle> vertices;
    std::vector<Point_3> points;
    for (Vertex_handle v : tr0.finite_vertex_handles())
    {
      vertices.push_back(v);
      points.push_back(point(v->point()));
    }
    std::vector<std::size_t> order(vertices.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    using Pmap = typename CGAL::Pointer_property_map<Point_3>::type;
    using Sort_traits = CGAL::Spatial_sort_traits_adapter_3<Gt, Pmap>;
    CGAL::hilbert_sort(order.begin(), order.end(),
                       Sort_traits(CGAL::make_property_map(points), tr0.geom_traits()));

    // old vertex -> (new vertex, rank in Hilbert order), rank 0 for the infinite vertex
    Old_handle_map<Vertex_handle, std::pair<Vertex_handle, std::uint32_t>>
      vmap(tr0.number_of_vertices() + 1);

    Tr tr1(tr0.geom_traits());
    auto& tds1 = tr1.tds();
    tds1.clear();
    tds1.set_dimension(3);
    // allocate all blocks upfront : reserve() puts them on the free list so that
    // creation order is iteration order, so time stamps are still 0..n-1
    tds1.vertices().reserve(tr0.number_of_vertices() + 1); // + infinite vertex
    tds1.cells().reserve(tr0.tds().number_of_cells());

    const Vertex_handle inf1 = tds1.create_vertex();
    vmap[tr0.infinite_vertex()] = { inf1, 0 };

    std::uint32_t r = 0;
    for (std::size_t i : order)
    {
      const Vertex_handle v0 = vertices[i];
      const Vertex_handle v1 = tds1.create_vertex();
      v1->set_point(v0->point());
      v1->set_dimension(v0->in_dimension());
      v1->set_index(v0->index());
      vmap[v0] = { v1, ++r };
    }
    auto new_vertex = [&vmap](const Vertex_handle v0) { return vmap[v0].first; };

    // 2. cells sorted by their lowest ranked finite vertex
    std::vector<std::pair<std::uint32_t, Cell_handle>> cells;
    cells.reserve(tr0.tds().number_of_cells());
    for (Cell_handle c : tr0.all_cell_handles())
    {
      std::uint32_t key = (std::numeric_limits<std::uint32_t>::max)();
      for (int i = 0; i < 4; ++i)
      {
        const std::uint32_t ri = vmap[c->vertex(i)].second;
        if (ri != 0 && ri < key)
          key = ri;
      }
      cells.emplace_back(key, c);
    }
    std::stable_sort(cells.begin(), cells.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });

    Old_handle_map<Cell_handle, Cell_handle> cmap(cells.size());
    std::vector<bool> selected;
    selected.reserve(cells.size());
    for (const auto& kc : cells)
    {
      const Cell_handle c0 = kc.second;
      const Cell_handle c1 = tds1.create_cell(new_vertex(c0->vertex(0)),
                                              new_vertex(c0->vertex(1)),
                                              new_vertex(c0->vertex(2)),
                                              new_vertex(c0->vertex(3)));
      c1->set_subdomain_index(c0->subdomain_index());
      for (int i = 0; i < 4; ++i)
        c1->set_surface_patch_index(i, c0->surface_patch_index(i));
      cmap[c0] = c1;
      selected.push_back(get(m_cell_selector, c0));
    }
    for (const auto& kc : cells)
    {
      const Cell_handle c0 = kc.second;
      const Cell_handle c1 = cmap[c0];
      for (int i = 0; i < 4; ++i)
      {
        c1->set_neighbor(i, cmap[c0->neighbor(i)]);
        c1->vertex(i)->set_cell(c1);
      }
    }
    tr1.set_infinite_vertex(inf1);

    // 3. complex edges and corners are stored by vertex handles
    std::vector<std::tuple<Vertex_handle, Vertex_handle, Curve_index>> complex_edges;
    complex_edges.reserve(m_c3t3.number_of_edges_in_complex());
    std::vector<Vertex_handle> adjacent;
    for (Vertex_handle v : tr().finite_vertex_handles())
    {
      if (v->in_dimension() > 1 || v->in_dimension() < 0)
        continue;
      adjacent.clear();
      tr().finite_adjacent_vertices(v, std::back_inserter(adjacent));
      for (Vertex_handle w : adjacent)
      {
        if (w->in_dimension() > 1 || w->in_dimension() < 0 || !(v < w))
          continue;
        if (m_c3t3.is_in_complex(v, w))
          complex_edges.emplace_back(v, w, m_c3t3.curve_index(v, w));
      }
    }
    CGAL_assertion(complex_edges.size() == m_c3t3.number_of_edges_in_complex());

    for (auto& [v1, v2, index] : complex_edges)
    {
      v1 = new_vertex(v1);
      v2 = new_vertex(v2);
    }
    std::vector<std::pair<Vertex_handle, Corner_index>> corners;
    for (Vertex_handle v : m_c3t3.vertices_in_complex())
      corners.emplace_back(new_vertex(v), m_c3t3.corner_index(v));

    for (Vertex_handle& v : m_far_points)
      v = new_vertex(v);

    // 4. cell selector and visitor : old cells are replaced by new cells
    std::size_t k = 0;
    for (const auto& kc : cells)
    {
      const Cell_handle c0 = kc.second;
      const Cell_handle c1 = cmap[c0];
      if (selected[k])
        put(m_cell_selector, c0, false);
      put(m_cell_selector, c1, bool(selected[k]));
      m_visitor.after_add_cell(c0, c1);
      ++k;
    }

    // 5. rebuild the complex on the new triangulation
    C3t3 c3t3;
    c3t3.triangulation().swap(tr1);
    c3t3.rescan_after_load_of_triangulation(); // counts cells and facets, adds corners
    for (const auto& [v, index] : corners)
    {
      c3t3.remove_from_complex(v);
      c3t3.add_to_complex(v, index);
    }
    for (const auto& [v1, v2, index] : complex_edges)
      c3t3.add_to_complex(v1, v2, index);

    m_c3t3.swap(c3t3);
    // c3t3 now holds the old triangulation, destroyed here
  }

  void remesh(const std::size_t& max_it,
              const Remeshing_steps& steps)
  {
    std::size_t it_nb = 0;
    while (it_nb < max_it)
    {
      ++it_nb;
#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
      std::cout << "# Iteration " << it_nb << " #" << std::endl;
#endif

      spatial_sort_triangulation();

      if (!resolution_reached())
      {
        if(steps.do_split)
        {
          split();
          spatial_sort_triangulation();
        }
        if(steps.do_collapse)
          collapse();
      }
      if(steps.do_flip)
        flip();

      std::size_t it_smoothing = 0;
      while (it_smoothing < steps.nb_smoothing_iterations)
      {
        smooth();
        ++it_smoothing;
      }

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
      std::cout << "# Iteration " << it_nb << " done : "
                << tr().number_of_vertices()
                << " vertices #" << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
      std::ostringstream ossi;
      ossi << "statistics_" << it_nb << ".txt";
      Tetrahedral_remeshing::internal::compute_statistics(
        tr(), m_cell_selector, ossi.str().c_str());
      std::ostringstream oss_it;
      oss_it << "iteration_" << it_nb;
      Tetrahedral_remeshing::debug::dump_c3t3(m_c3t3, oss_it.str().c_str());
#endif
#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
      CGAL::Tetrahedral_remeshing::debug::check_surface_patch_indices(m_c3t3);
#endif
    }

    m_vertex_smoother.start_flip_smooth_steps(m_c3t3);
    while (it_nb < max_it + steps.nb_flip_smooth_iterations)
    {
      ++it_nb;

      if(steps.do_flip)
        flip();
      if(steps.nb_smoothing_iterations > 0)
        smooth();

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
      std::cout << "# Iteration " << it_nb << " (flip and smooth only) done : "
                << tr().number_of_vertices()
                << " vertices #" << std::endl;
#endif
#ifdef CGAL_DUMP_REMESHING_STEPS
      std::ostringstream ossi;
      ossi << "statistics_" << it_nb << ".txt";
      Tetrahedral_remeshing::internal::compute_statistics(
        tr(),  m_cell_selector, ossi.str().c_str());
#endif
    }

    postprocess(); //peel off boundary slivers

    finalize();
    //Warning : triangulation() is now empty
  }

};//end class Adaptive_remesher


template<typename Triangulation,
         typename SizingFunction,
         typename NamedParameters,
         typename CornerIndex = int,
         typename CurveIndex = int>
struct Adaptive_remesher_type_generator
{
  using Tr = Triangulation;

  using Default_Selection_functor = All_cells_selected<Tr>;
  using SelectionFunctor = typename internal_np::Lookup_named_param_def<
    internal_np::cell_selector_t,
    NamedParameters,
    Default_Selection_functor//default
  >::type;

  using Vertex_handle = typename Tr::Vertex_handle;
  using Default_VCMap = Static_boolean_property_map<Vertex_handle, false>;
  using VCMap = typename internal_np::Lookup_named_param_def<
    internal_np::vertex_is_constrained_t,
    NamedParameters,
    Default_VCMap//default
  >::type;

  using Edge_vv = std::pair<Vertex_handle, Vertex_handle>;
  using Default_ECMap = Static_boolean_property_map<Edge_vv, false>;
  using ECMap = typename internal_np::Lookup_named_param_def<
    internal_np::edge_is_constrained_t,
    NamedParameters,
    Default_ECMap//default
  >::type;

  using Facet = typename Tr::Facet;
  using Default_FCMap = Static_boolean_property_map<Facet, false>;
  using FCMap = typename internal_np::Lookup_named_param_def<
    internal_np::facet_is_constrained_t,
    NamedParameters,
    Default_FCMap//default
  >::type;

  using Default_Visitor = Default_remeshing_visitor;
  using Visitor = typename internal_np::Lookup_named_param_def <
    internal_np::visitor_t,
    NamedParameters,
    Default_Visitor//default
  >::type;

  using type = Adaptive_remesher<
    Tr, SizingFunction, VCMap, ECMap, FCMap, SelectionFunctor, Visitor>;
};

}//end namespace internal
}//end namespace Tetrahedral_remeshing
}//end namespace CGAL

#endif //CGAL_TETRAHEDRAL_REMESHING_IMPL_H
