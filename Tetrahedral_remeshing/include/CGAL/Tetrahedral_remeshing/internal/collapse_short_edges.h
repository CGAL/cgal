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

#ifndef CGAL_INTERNAL_COLLAPSE_SHORT_EDGES_H
#define CGAL_INTERNAL_COLLAPSE_SHORT_EDGES_H

#include <CGAL/license/Tetrahedral_remeshing.h>

#include <boost/bimap.hpp>
#include <boost/bimap/set_of.hpp>
#include <boost/bimap/multiset_of.hpp>
#include <boost/bimap/unordered_set_of.hpp>
#include <boost/container/small_vector.hpp>
#include <boost/container/flat_set.hpp>
#include <boost/functional/hash.hpp>

#include <vector>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <type_traits>
#include <utility>
#include <unordered_set>

#include <CGAL/SMDS_3/tet_soup_to_c3t3.h>
#include <CGAL/utility.h>
#include <CGAL/iterator.h>
#include <CGAL/Tetrahedral_remeshing/internal/tetrahedral_remeshing_helpers.h>

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
#include <CGAL/Real_timer.h>
#endif

namespace CGAL
{
namespace Tetrahedral_remeshing
{
namespace internal
{
enum Edge_type     { FEATURE, BOUNDARY, INSIDE, MIXTE,
                     NO_COLLAPSE, INVALID, IMAGINARY, MIXTE_IMAGINARY, HULL_EDGE };
enum Collapse_type { TO_MIDPOINT, TO_V0, TO_V1, IMPOSSIBLE };
enum Result_type   { VALID,
                     ANGLE_PROBLEM,
                     TOPOLOGICAL_PROBLEM };

// A cell `c` incident to the edge being collapsed, with the two cells `n0`/`n1`
// that will take its place once it is removed, and the index of `c` in each of
// them. Collapsing the edge amounts to gluing `n0` and `n1` to each other
// across those indices.
template<typename Cell_handle>
struct Collapse_star_cell
{
  Cell_handle c;
  Cell_handle n0, n1;
  int c_in_n0, c_in_n1;

  // The two cells would end up pointing at the infinite vertex across from one
  // another, which is not a valid triangulation.
  template<typename Tr>
  bool has_infinite_adjacency(const Tr& tr) const
  {
    return tr.is_infinite(n0->vertex(c_in_n0))
        && tr.is_infinite(n1->vertex(c_in_n1));
  }
};

// `c` must be a cell incident to the edge (`v0`, `v1`) being collapsed, and
// this must be called before any neighbor around that edge is rewired:
// `index()` looks `c` up in the neighbor array of `n0`/`n1`, so it would no
// longer find it once `set_neighbor()` has run.
template<typename CellRef, typename Vertex_handle>
auto make_collapse_star_cell(CellRef c, Vertex_handle v0, Vertex_handle v1)
{
  using Cell_handle = std::decay_t<decltype(c->neighbor(0))>;

  const Cell_handle n0 = c->neighbor(c->index(v0));
  const Cell_handle n1 = c->neighbor(c->index(v1));

  return Collapse_star_cell<Cell_handle>{c, n0, n1, n0->index(c), n1->index(c)};
}

template<typename C3t3>
class CollapseTriangulation
{
  typedef typename C3t3::Triangulation                        Tr;
  typedef typename C3t3::Edge                                 Edge;
  typedef typename C3t3::Cell_handle                          Cell_handle;
  typedef typename C3t3::Vertex_handle                        Vertex_handle;
  typedef typename C3t3::Subdomain_index                      Subdomain_index;
  typedef typename C3t3::Surface_patch_index                  Surface_patch_index;
  typedef typename C3t3::Triangulation::Point                 Point_3;
  typedef typename C3t3::Triangulation::Geom_traits::Vector_3 Vector_3;

public:
  CollapseTriangulation(const Edge& e,
                        const std::unordered_set<Cell_handle>& cells_to_insert,
                        Collapse_type _collapse_type)
    : collapse_type(_collapse_type)
    , v0_init(e.first->vertex(e.second))
    , v1_init(e.first->vertex(e.third))
  {
    typedef std::array<int, 3> Facet;
    typedef std::array<int, 4> Tet;

    /*vertex of main tr - vertex of collapse tr*/
    // the star holds around twenty distinct vertices, so a linear scan over
    // handles compares cheaper than hashing them : hashing a compact-container
    // iterator goes through Time_stamper, and this runs on every attempt
    boost::container::small_vector<std::pair<Vertex_handle, int>, 32> v2i;
    const auto index_of = [&v2i](const Vertex_handle vh) -> int
    {
      for (const std::pair<Vertex_handle, int>& p : v2i)
        if (p.first == vh)
          return p.second;
      return -1;
    };

    std::vector<Point_3> points;
    std::vector<Tet> finite_cells;
    std::vector<int> subdomains;
    finite_cells.reserve(cells_to_insert.size());
    subdomains.reserve(cells_to_insert.size());

    for (Cell_handle ch : cells_to_insert)
    {
      Tet tet;
      for (int i = 0; i < 4; ++i)
      {
        const Vertex_handle vh = ch->vertex(i);
        int id = index_of(vh);
        if (id == -1)
        {
          id = static_cast<int>(points.size());
          v2i.emplace_back(vh, id);
          points.push_back(vh->point());
        }
        tet[i] = id;
      }
      finite_cells.push_back(tet);
      subdomains.push_back(ch->subdomain_index());
    }

    CGAL_expensive_assertion(index_of(v1_init) != -1);
    CGAL_expensive_assertion(index_of(v0_init) != -1);

    // finished
    std::vector<Vertex_handle> new_vertices;
    std::map<Facet, typename C3t3::Surface_patch_index> border_facets;//unused here
    std::vector<std::array<int, 3>> feature_edges_and_indices;//unused here
    std::vector<std::array<int, 2>> corners_and_indices;//unused here
    if (CGAL::SMDS_3::build_mesh_complex_impl(
            c3t3, points, finite_cells, subdomains, border_facets,
            feature_edges_and_indices,
            corners_and_indices,
            new_vertices,
            /*complex edges*/CGAL::Emptyset_iterator(),
            /*verbose*/ false,
            /*replace_domain_0*/ false,
            /*allow_non_manifold*/false,
            /*allow_negative_volumes*/true))
    {
      is_tr_valid = true;
      const Tr& triangulation = c3t3.triangulation();
      CGAL_expensive_assertion(triangulation.tds().is_valid());
      CGAL_assertion(triangulation.infinite_vertex() == new_vertices[0]);

      // update()
      vh0 = new_vertices[index_of(v0_init) + 1];
      vh1 = new_vertices[index_of(v1_init) + 1];

      Cell_handle ch;
      int i0, i1;
      CGAL_assertion(triangulation.tds().is_vertex(vh0));
      CGAL_assertion(triangulation.tds().is_vertex(vh1));
      if (triangulation.is_edge(vh0, vh1, ch, i0, i1))
      {
        edge = Edge(ch, i0, i1);
      }
    }
    else
    {
      is_tr_valid = false;
#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
      std::cout << "Warning : CollapseTriangulation is not valid!" << std::endl;
#endif
    }
  }

  Result_type collapse()
  {
    if(!is_tr_valid)
      return TOPOLOGICAL_PROBLEM;

    Tr& triangulation = c3t3.triangulation();

    Vector_3 v0_new_pos = vec(vh0->point());

    if (collapse_type == TO_MIDPOINT){
      v0_new_pos = v0_new_pos + 0.5 * Vector_3(point(vh0->point()), point(vh1->point()));
    }
    else if (collapse_type == TO_V1){
      v0_new_pos = vec(point(vh1->point()));
    }

    std::unordered_set<Cell_handle> invalid_cells;

    typedef typename Tr::Cell_circulator Cell_circulator;
    Cell_circulator circ = triangulation.incident_cells(edge);
    Cell_circulator done = circ;

    std::vector<Cell_handle> cells_to_remove;

    //Update the vertex before removing it
    std::vector<Cell_handle> find_incident;
    triangulation.incident_cells(vh0, std::back_inserter(find_incident));

    std::vector<Cell_handle> cells_to_update;
    triangulation.incident_cells(vh1, std::back_inserter(cells_to_update));

    do
    {
      const auto sc = make_collapse_star_cell(circ, vh0, vh1);

      //Update neighbors before removing cell
      sc.n0->set_neighbor(sc.c_in_n0, sc.n1);
      sc.n1->set_neighbor(sc.c_in_n1, sc.n0);

      Subdomain_index si_n0 = sc.n0->subdomain_index();
      Subdomain_index si_n1 = sc.n1->subdomain_index();
      Subdomain_index si = circ->subdomain_index();

      if (si_n0 != si && si_n1 != si)
        return TOPOLOGICAL_PROBLEM;

      cells_to_remove.push_back(sc.c);

      invalid_cells.insert(sc.c);

    } while (++circ != done);

    // compute and keep worst angle
    Dihedral_angle_cosine curr_max_cos
      = max_cos_dihedral_angle_in_range(triangulation, cells_to_update, false);

    vh0->set_point(Point_3(v0_new_pos.x(), v0_new_pos.y(), v0_new_pos.z()));
    vh1->set_point(Point_3(v0_new_pos.x(), v0_new_pos.y(), v0_new_pos.z()));

    Vertex_handle infinite_vertex = triangulation.infinite_vertex();

    bool v0_updated = false;
    for (const Cell_handle& ch : find_incident)
    {
      if (invalid_cells.find(ch) == invalid_cells.end()) //valid cell
      {
        if (triangulation.is_infinite(ch))
          infinite_vertex->set_cell(ch);
        else {
          vh0->set_cell(ch);
          v0_updated = true;
        }
      }
    }

    //Update the vertex before removing it
    for (Cell_handle ch : cells_to_update)
    {
      if (invalid_cells.find(ch) == invalid_cells.end()) //valid cell
      {
        ch->set_vertex(ch->index(vh1), vh0);

        if (triangulation.is_infinite(ch))
          infinite_vertex->set_cell(ch);
        else {
          if (!v0_updated) {
            vh0->set_cell(ch);
            v0_updated = true;
          }
        }
      }
    }

    triangulation.tds().delete_vertex(vh1);

    //Removing cells
    for (Cell_handle ch : cells_to_remove){
      triangulation.tds().delete_cell(ch);
    }

    // check angles
    for (Cell_handle cit : triangulation.finite_cell_handles())
    {
      auto max_cos_after_collapse = max_cos_dihedral_angle(triangulation, cit, false);
      if (      curr_max_cos < max_cos_after_collapse  // angles decreased
        && acceptable_max_cos < max_cos_after_collapse) // && angles go below acceptable bound
        return ANGLE_PROBLEM;
    }

    return VALID;
  }

protected:
  C3t3 c3t3;

  const Collapse_type collapse_type;

  const Vertex_handle v0_init;
  const Vertex_handle v1_init;

  Vertex_handle vh0;
  Vertex_handle vh1;

  Edge edge;

  bool is_tr_valid;

  const Dihedral_angle_cosine acceptable_max_cos{0.995}; // 0.995 cos <=> 5.7 degrees
};



template<typename C3t3, typename CellSelector>
Collapse_type get_collapse_type(const typename C3t3::Edge& edge,
                                const C3t3& c3t3,
                                CellSelector cell_selector)
{
  bool update_v0 = false;
  bool update_v1 = false;
  get_edge_info(edge, update_v0, update_v1, c3t3, cell_selector);

  if (update_v0 && update_v1) return TO_MIDPOINT;
  else if (update_v0)         return TO_V1;
  else if (update_v1)         return TO_V0;
  else                        return IMPOSSIBLE;
}

template <typename Tr>
bool is_cell(const typename Tr::Vertex_handle v0,
             const typename Tr::Vertex_handle v1,
             const typename Tr::Vertex_handle v2,
             const typename Tr::Vertex_handle v3,
             const Tr& tr)
{
  typename Tr::Cell_handle cell;
  return tr.is_cell(v0, v1, v2, v3, cell);
}

// Cheap necessary condition for the link condition
// For each cell `c` incident to `edge = [v0, v1]`,
// `n0 = [v1, x, y, z0]` and `n1 = [v0, x, y, z1]` with `[x, y]` an edge of Lk(edge).
// Returns `false` if the link condition is known to fail,
// and `true` if the full test `does_satisfy_link_condition()` is required.
template <typename Triangulation>
bool may_satisfy_link_condition(const typename Triangulation::Edge& edge,
                                const Triangulation& tr)
{
  using Vertex_handle = typename Triangulation::Vertex_handle;
  using Cell_handle = typename Triangulation::Cell_handle;

  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);

  auto circ = tr.incident_cells(edge);
  const auto done = circ;
  do
  {
    // If `n0` and `n1` are neighbors, then `z0 == z1 == w`
    // and `[x, y, w]` belongs
    // to Lk(v0) and to Lk(v1) but not to Lk(edge) : the link condition fails.
    const Cell_handle n0 = circ->neighbor(circ->index(v0));
    const Cell_handle n1 = circ->neighbor(circ->index(v1));
    if(n0->has_vertex(v0) || n1->has_vertex(v1) || n0->has_neighbor(n1))
      return false;
  }
  while(++circ != done);

  return true;
}

// check the link condition before collapsing `edge`
template <typename Triangulation, typename CellRange>
bool does_satisfy_link_condition(const typename Triangulation::Edge& edge,
                                 const Triangulation& tr,
                                 const CellRange& star_v0, //incident_cells(v0)
                                 const CellRange& star_v1) //incident_cells(v1)
{
  using Vertex_handle = typename Triangulation::Vertex_handle;
  using Cell_handle = typename Triangulation::Cell_handle;
  using Facet = typename Triangulation::Facet;
  using VPair = std::pair<Vertex_handle, Vertex_handle>;

  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);
  if(tr.is_infinite(v0) || tr.is_infinite(v1))
    return false;

  // Lk(edge) : the cells of star(v0) that contain v1 are the cells around edge
  boost::container::small_vector<VPair, 16> ring_edges;
  boost::container::small_vector<Vertex_handle, 16> ring_vertices;
  for(const Cell_handle c0 : star_v0)
  {
    if(!c0->has_vertex(v1))
      continue;

    const auto vp = opposite_edge(c0, v0, v1, tr); //already ordered
    ring_edges.push_back(vp);
    ring_vertices.push_back(vp.first);
    ring_vertices.push_back(vp.second);
  }
  std::sort(ring_vertices.begin(), ring_vertices.end());
  ring_vertices.erase(std::unique(ring_vertices.begin(), ring_vertices.end()),
                      ring_vertices.end());
  std::sort(ring_edges.begin(), ring_edges.end());
  const std::size_t ring_size = ring_vertices.size();
  const auto is_in_ring = [&](const Vertex_handle v)
  {
    return std::binary_search(ring_vertices.begin(), ring_vertices.end(), v);
  };
  const auto is_in_link = [&](const VPair& vp)
  {
    return std::binary_search(ring_edges.begin(), ring_edges.end(), vp);
  };

  // vertices : N(v0) \cap N(v1) must be exactly the ring
  // the ring is always included in this intersection
  // so it is enough to count
  const auto sorted_neighbors = [&](const CellRange& star, const Vertex_handle v)
  {
    boost::container::small_vector<Vertex_handle, 64> neighbors;
    for(const Cell_handle c : star)
    {
      const int index_v = c->index(v);
      for(int k = 1; k < 4; ++k)
        neighbors.push_back(c->vertex((index_v+k) % 4));
    }
    std::sort(neighbors.begin(), neighbors.end());
    neighbors.erase(std::unique(neighbors.begin(), neighbors.end()),
                    neighbors.end());
    return neighbors;
  };
  boost::container::small_vector<Vertex_handle, 64> neighbors_v0
    = sorted_neighbors(star_v0, v0);

  // if N(v0) or N(v1) is reduced to ring + {other endpoint}, there is nothing to count
  if(neighbors_v0.size() != ring_size + 1) // o.w. N(v0)\v1 is the ring
  {
    // so there must be a shared neighbor outside the link
    boost::container::small_vector<Vertex_handle, 64> neighbors_v1
      = sorted_neighbors(star_v1, v1); // contains v0
    if(neighbors_v1.size() != ring_size + 1)//o.w. N(v1)\v0 is the ring
    {
      // there must be a shared neighbor outside the link
      // (neighbors_v0 is already sorted)
      std::size_t count_common = 0;
      for(const Vertex_handle nv1 : neighbors_v1)
      {
        // if nv1 is a neighbor of v0
        if(std::binary_search(neighbors_v0.begin(), neighbors_v0.end(), nv1)
          && ++count_common > ring_size)
          return false;// there is a shared neighbor of v0 and v1 that is not in the link of edge
      }
    }
  }

  // Check the chords for the link condition
  // check the case where :
  // facets [v0, x, y] and [v1, x, y] exist with x and y in the link of edge
  // but the edge [x, y] is not in the link of edge, so it is a chord
  for(const Cell_handle c0 : star_v0)
  {
    if(c0->has_vertex(v1))
      continue;

    // c0 is incident to v0 but not to v1
    const std::array<Vertex_handle, 3> vc0 = tr.vertices(Facet(c0, c0->index(v0)));
    const std::array<bool, 3> in_ring = {is_in_ring(vc0[0]), is_in_ring(vc0[1]), is_in_ring(vc0[2])};

    // ring of 3 vertices: [v0, x, y, z] and [v1, x, y, z] must not both be cells
    if(  ring_size == 3
      && in_ring[0] && in_ring[1] && in_ring[2]
      && is_cell(v1, vc0[0], vc0[1], vc0[2], tr))
        return false;

    for(int a = 0; a < 3; ++a)
    {
      if(!in_ring[a])
        continue;
      for(int b = a + 1; b < 3; ++b)
      {
        if(!in_ring[b])
          continue;
        if(is_in_link(make_vertex_pair(vc0[a], vc0[b])))
          continue;
        if(tr.is_facet(v1, vc0[a], vc0[b])) // check is_facet as the last condition
          return false;
      }
    }
  }
  return true;
}

// The cells of `star` that are positively oriented
// keep a positive orientation once `v_moved` is at
// `new_pos`. Cells that also have `v_other` disappear with the collapse.
template<typename C3t3, typename CellRange>
bool collapse_keeps_orientations(const CellRange& star,
                                 const typename C3t3::Vertex_handle v_moved,
                                 const typename C3t3::Vertex_handle v_other,
                                 const typename C3t3::Triangulation::Geom_traits::Point_3& new_pos,
                                 const C3t3& c3t3)
{
  typedef typename C3t3::Triangulation::Geom_traits::Point_3 Point;

  for (const auto& ch : star)
  {
    if (ch->has_vertex(v_other))
      continue;

    std::array<Point, 4> pts = { point(ch->vertex(0)->point()),
                                 point(ch->vertex(1)->point()),
                                 point(ch->vertex(2)->point()),
                                 point(ch->vertex(3)->point()) };

    if(c3t3.triangulation().may_have_badly_oriented_cells() &&
       CGAL::orientation(pts[0], pts[1], pts[2], pts[3]) != CGAL::POSITIVE)
      continue; //in this case we don't care about orientation change, locally

    pts[ch->index(v_moved)] = new_pos;
    if (CGAL::orientation(pts[0], pts[1], pts[2], pts[3]) != CGAL::POSITIVE)
      return false;
  }
  return true;
}

template<typename Facet, typename Vh>
bool facet_has_edge(const Facet& f, const Vh v0, const Vh v1)
{
  std::array<std::array<int, 2>, 3> edges = {{ {{1,2}}, {{2,3}}, {{3,1}} }};

  for (int i = 0; i < 3; ++i)
  {
    const std::array<int, 2>& ei = edges[i];
    if ( f.first->vertex((f.second + ei[0]) % 4) == v0
      && f.first->vertex((f.second + ei[1]) % 4) == v1)
      return true;
    if ( f.first->vertex((f.second + ei[0]) % 4) == v1
      && f.first->vertex((f.second + ei[1]) % 4) == v0)
      return true;
  }
  return false;
}

template<typename C3t3, typename CellSelector, typename CellRange>
bool collapse_preserves_surface_star(const typename C3t3::Edge& edge,
                                     const C3t3& c3t3,
                                     const typename C3t3::Triangulation::Point& new_pos,
                                     const CellSelector& cell_selector,
                                     const CellRange& full_star_v0,//incident_cells(v0)
                                     const CellRange& full_star_v1)//incident_cells(v1)
{
  typedef typename C3t3::Triangulation       Tr;
  typedef typename C3t3::Vertex_handle       Vertex_handle;
  typedef typename C3t3::Facet               Facet;
  typedef typename Tr::Geom_traits::Vector_3 Vector_3;
  typedef typename Tr::Geom_traits::Point_3  Point_3;

  const Tr& tr = c3t3.triangulation();

  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);
  if (c3t3.in_dimension(v0) != 2 || c3t3.in_dimension(v1) != 2)
    return true;//other cases should not be treated here

  typename Tr::Geom_traits gt = c3t3.triangulation().geom_traits();
  typename Tr::Geom_traits::Construct_opposite_vector_3
    opp = gt.construct_opposite_vector_3_object();
  typename Tr::Geom_traits::Compute_scalar_product_3
    product = gt.compute_scalar_product_3_object();
  typename Tr::Geom_traits::Construct_normal_3
    normal = gt.construct_normal_3_object();

  // collect facets incident to v from its full_star
  boost::container::small_vector<Facet, 128> facets;
  const auto collect_facets = [&](const CellRange& full_star, const Vertex_handle v)
  {
    for(const auto c : full_star)
    {
      for(int i = 0; i < 4; ++i)
      {
        if(c->vertex(i) == v) // skip facets opposite to v
          continue;
        if(!(c < c->neighbor(i))) // collect each facet only once
          continue;
        const Facet f(c, i);
        if(!tr.is_infinite(f))
          facets.push_back(f);
      }
    }
  };
  collect_facets(full_star_v0, v0);
  collect_facets(full_star_v1, v1);

  // note : checking a 2nd ring of facets does not change the result

  Vector_3 reference_normal = CGAL::NULL_VECTOR;
  //Point_3 reference_c;
  for (const Facet& f : facets)
  {
    if (!is_boundary(c3t3, f, cell_selector))
      continue;
    if (facet_has_edge(f, v0, v1))
      continue; //this facet will collapse if collapse happens

    std::array<Point_3, 3> pts = {{ point(f.first->vertex((f.second + 1) % 4)->point()),
                                    point(f.first->vertex((f.second + 2) % 4)->point()),
                                    point(f.first->vertex((f.second + 3) % 4)->point()) }};
    if(f.second % 2 == 0)
      std::swap(pts[0], pts[1]);

    Vector_3 n_before_collapse = normal(pts[0], pts[1], pts[2]);

    const Facet& mf = tr.mirror_facet(f);
    bool do_opp = false;
    if (  c3t3.triangulation().is_infinite(mf.first)
      ||  c3t3.subdomain_index(mf.first) < c3t3.subdomain_index(f.first))
    {
      n_before_collapse = opp(n_before_collapse);
      do_opp = true;
    }

    if (reference_normal == CGAL::NULL_VECTOR)
    {
      //reference_c = CGAL::centroid(pts[0], pts[1], pts[2]);
      reference_normal = n_before_collapse;
    }

    // check after move
    for (int i = 0; i < 3; ++i)
    {
      const Vertex_handle vi = f.first->vertex((f.second + i + 1) % 4);
      if (vi == v0 || vi == v1)
      {
        if (f.second % 2 == 0)
        {
          if(i == 0)      pts[1] = point(new_pos);
          else if(i == 1) pts[0] = point(new_pos);
          else            pts[2] = point(new_pos);
        }
        else
          pts[i] = point(new_pos);
        break;
      }
    }

    Vector_3 n_after_collapse = normal(pts[0], pts[1], pts[2]);
    if(do_opp)
      n_after_collapse = opp(n_after_collapse);

    const double dotref = product(reference_normal, n_after_collapse);
    if(dotref < 0)
      return false;
    const double dot = product(n_before_collapse, n_after_collapse);
    if(dot < 0)
      return false;
  }

  return true;
}

template<typename C3t3, typename Sizing, typename CellSelector,
         typename StarOfV0_Op, typename StarOfV1_Op>
bool are_edge_lengths_valid(const typename C3t3::Edge& edge,
                            const C3t3& c3t3,
                            const Collapse_type& collapse_type,
                            const typename C3t3::Triangulation::Point& new_pos,
                            const Sizing& sizing,
                            const CellSelector& cell_selector,
                            const StarOfV0_Op& full_star_of_v0, //incident_cells(v0) operator
                            const StarOfV1_Op& full_star_of_v1) //incident_cells(v1) operator
{
  //SqLengthMap::key_type is Vertex_handle
  //SqLengthMap::value_type is double
  typedef typename C3t3::Triangulation::Geom_traits::FT FT;
  typedef typename C3t3::Vertex_handle                  Vertex_handle;
  typedef typename C3t3::Cell_handle                    Cell_handle;

  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);

  // collect neighbors of v0 and v1 that belong to the selection
  boost::container::small_vector<Vertex_handle, 64> neighbors;
  const auto collect_neighbors = [&](const auto& full_star)
  {
    const Vertex_handle inf = c3t3.triangulation().infinite_vertex();
    for (const Cell_handle c : full_star)
    {
      if (!get(cell_selector, c))
        continue;
      for (int i = 0; i < 4; ++i)
      {
        const Vertex_handle vh = c->vertex(i);
        if (vh != v0 && vh != v1 && vh != inf)
          neighbors.push_back(vh);
      }
    }
  };
  if (collapse_type == TO_V1 || collapse_type == TO_MIDPOINT)
    collect_neighbors(full_star_of_v0());
  if (collapse_type == TO_V0 || collapse_type == TO_MIDPOINT)
    collect_neighbors(full_star_of_v1());

  typename C3t3::Index new_index{};
  int new_dim = -1;
  FT sizing_at_new_pos = FT(0);
  if (collapse_type == TO_V0)
  {
    new_index = c3t3.index(v0);
    new_dim = c3t3.in_dimension(v0);
    sizing_at_new_pos = sizing_at_vertex(v0, sizing, c3t3, cell_selector);
  }
  else if (collapse_type == TO_V1)
  {
    new_index = c3t3.index(v1);
    new_dim = c3t3.in_dimension(v1);
    sizing_at_new_pos = sizing_at_vertex(v1, sizing, c3t3, cell_selector);
  }
  else if (collapse_type == TO_MIDPOINT)
  {
    new_index = max_dimension_index(v0, v1);
    new_dim = (std::max)(v0->in_dimension(), v1->in_dimension());
#ifdef CGAL_AVERAGE_SIZING_AFTER_COLLAPSE
    sizing_at_new_pos = sizing_at_midpoint(edge, new_dim, new_index, sizing, c3t3, cell_selector);
#else
    sizing_at_new_pos = sizing(point(new_pos), new_dim, new_index);
    if(new_dim < 3 && sizing_at_new_pos == FT(0))
      sizing_at_new_pos = max_sizing_in_incident_cells(edge, sizing, c3t3, cell_selector);
#endif
  }
  else
    CGAL_assertion(false);

  boost::container::flat_set<Vertex_handle,
    std::less<Vertex_handle>,
    boost::container::small_vector<Vertex_handle, 64> > examined;

  for (const Vertex_handle vh : neighbors)
  {
    // a vertex is met once per selected cell containing it, and the test
    // below reads nothing but `vh` : running it again cannot change its outcome
    if (!examined.insert(vh).second)
      continue;

    const FT sqlen = CGAL::squared_distance(point(new_pos), point(vh->point()));
    const FT sizing_at_vh = sizing_at_vertex(vh, sizing, c3t3, cell_selector);
    const FT sqhigh
        = CGAL::square(FT(4) / FT(3)) * (std::max)(CGAL::square(sizing_at_vh),
                                                   CGAL::square(sizing_at_new_pos));
    if (sqlen > sqhigh)
      return false;

      //if (adaptive){
      //  if (is_boundary_edge(ei) || is_hull_edge(ei)){
      //    if (sqlen_i > split_length)
      //      return false;
      //  }
      //  else if (sqlen_i > 4.*getAimedLength(ei, aimed_length) / 3.){// && is_in_complex(ei)  ){
      //    return false;
      //  }
      //}
      //else {
      //
      //}
  }

  return true;
}

template<typename C3t3>
void merge_surface_patch_indices(const typename C3t3::Facet& f1,
                                 const typename C3t3::Facet& f2,
                                 C3t3& c3t3)
{
  const bool in_cx_f1 = c3t3.is_in_complex(f1);
  const bool in_cx_f2 = c3t3.is_in_complex(f2);

  if (in_cx_f1 && !in_cx_f2)
  {
    typename C3t3::Surface_patch_index patch = c3t3.surface_patch_index(f1);
    c3t3.set_surface_patch_index(f2, patch);
  }
  else if (in_cx_f2 && !in_cx_f1)
  {
    typename C3t3::Surface_patch_index patch = c3t3.surface_patch_index(f2);
    c3t3.set_surface_patch_index(f1, patch);
  }
  else if(in_cx_f1 && in_cx_f2)
  {
    CGAL_assertion(c3t3.surface_patch_index(f1) == c3t3.surface_patch_index(f2));

    typename C3t3::Surface_patch_index patch = c3t3.surface_patch_index(f2);
    c3t3.remove_from_complex(f2);
    c3t3.set_surface_patch_index(f2, patch);
  }
}

template<typename C3t3, typename CellSelector, typename ShortEdgesBimap>
typename C3t3::Vertex_handle
collapse(const typename C3t3::Cell_handle ch,
         const int to, const int from,
         CellSelector& cell_selector,
         C3t3& c3t3,
         ShortEdgesBimap& short_edges)
{
  typedef typename C3t3::Triangulation Tr;
  typedef typename C3t3::Vertex_handle Vertex_handle;
  typedef typename C3t3::Cell_handle   Cell_handle;
  typedef typename C3t3::Facet         Facet;
  typedef typename Tr::Cell_circulator Cell_circulator;

  Tr& tr = c3t3.triangulation();

  Vertex_handle vkept = ch->vertex(to);
  const Vertex_handle vdeleted = ch->vertex(from);

  //Update the vertex before removing it
  std::vector<Cell_handle> incident_to_vkept;
  tr.incident_cells(vkept, std::back_inserter(incident_to_vkept));

  std::vector<Cell_handle> incident_to_vdeleted;
  tr.incident_cells(vdeleted, std::back_inserter(incident_to_vdeleted));

  // Resolve the whole star first, without modifying anything: rejecting the
  // collapse once some neighbors have been rewired would leave the
  // triangulation half-collapsed.
  boost::container::small_vector<Collapse_star_cell<Cell_handle>, 30> incident_to_edge;
  Cell_circulator circ = tr.incident_cells(ch, to, from);
  Cell_circulator done = circ;
  do
  {
    const auto sc = make_collapse_star_cell(circ, vkept, vdeleted);

    if (sc.has_infinite_adjacency(tr))
      return Vertex_handle();

    incident_to_edge.push_back(sc);
  }
  while (++circ != done);

  for (const auto& sc : incident_to_edge)
  {
    for (int i = 0; i < 4; ++i)
    {
      const Vertex_handle vi = sc.c->vertex(i);
      if (vi != vkept && vi != vdeleted)
      {
        const Facet fi(sc.c, i);
        if (c3t3.is_in_complex(fi))
          c3t3.remove_from_complex(fi);
      }
    }
  }

  if(c3t3.is_in_complex(ch->vertex(from), ch->vertex(to)))
    c3t3.remove_from_complex(ch->vertex(from), ch->vertex(to));

  std::vector<Cell_handle> cells_to_remove;
  std::unordered_set<Cell_handle> invalid_cells;

  for(const auto& sc : incident_to_edge)
  {
    //Merge surface patch indices
    merge_surface_patch_indices(Facet(sc.n0, sc.c_in_n0),
                                Facet(sc.n1, sc.c_in_n1),
                                c3t3);

    //Update neighbors before removing cell
    sc.n0->set_neighbor(sc.c_in_n0, sc.n1);
    sc.n1->set_neighbor(sc.c_in_n1, sc.n0);

    //Update vertices cell pointer
    for (int i = 0; i < 3; i++)
    {
      int vid = Tr::vertex_triple_index(sc.c_in_n0, i);
      sc.n0->vertex(vid)->set_cell(sc.n0);
    }
    for (int i = 0; i < 3; i++)
    {
      int vid = Tr::vertex_triple_index(sc.c_in_n1, i);
      sc.n1->vertex(vid)->set_cell(sc.n1);
    }

    cells_to_remove.push_back(sc.c);
    invalid_cells.insert(sc.c);
  }

  const Vertex_handle infinite_vertex = tr.infinite_vertex();

  bool v0_updated = false;
  for (const Cell_handle& c : incident_to_vkept)
  {
    if (invalid_cells.find(c) == invalid_cells.end())//valid cell
    {
      if (tr.is_infinite(c))
        infinite_vertex->set_cell(c);
      //else {
      vkept->set_cell(c);
      v0_updated = true;
      //}
    }
  }

  // update complex edges
  for (const Cell_handle& c : incident_to_vdeleted)
  {
    for (const auto& ei : cell_edges(c, tr))
    {
      remove_from_bimap(ei, short_edges);

      const Vertex_handle eiv0 = c->vertex(ei.second);
      const Vertex_handle eiv1 = c->vertex(ei.third);
      if (eiv1 == vdeleted && eiv0 != vkept) //replace eiv1 by vkept
      {
        if (c3t3.is_in_complex(eiv0, eiv1))
        {
          if (!c3t3.is_in_complex(eiv0, vkept))
            c3t3.add_to_complex(eiv0, vkept, c3t3.curve_index(eiv0, eiv1));
          c3t3.remove_from_complex(eiv0, eiv1);
        }
      }
      else if (eiv0 == vdeleted && eiv1 != vkept) //replace eiv0 by vkept
      {
        if (c3t3.is_in_complex(eiv0, eiv1))
        {
          if (!c3t3.is_in_complex(vkept, eiv1))
            c3t3.add_to_complex(vkept, eiv1, c3t3.curve_index(eiv0, eiv1));
          c3t3.remove_from_complex(eiv0, eiv1);
        }
      }
    }
  }

  //Update the vertex before removing it
  for (const Cell_handle& c : incident_to_vdeleted)
  {
    if (invalid_cells.find(c) == invalid_cells.end()) //valid cell
    {
      c->set_vertex(c->index(vdeleted), vkept);

      if (tr.is_infinite(c))
        infinite_vertex->set_cell(c);
      //else {
      if (!v0_updated) {
        vkept->set_cell(c);
        v0_updated = true;
      }
      //}
    }
  }

  if (!v0_updated)
    std::cout << "PB i cell not valid!!!" << std::endl;

  // Delete vertex
  c3t3.triangulation().tds().delete_vertex(vdeleted);

  // Delete cells
  for (Cell_handle cell_to_remove : cells_to_remove)
  {
    // remove cell
    treat_before_delete(cell_to_remove, cell_selector, c3t3);
    c3t3.triangulation().tds().delete_cell(cell_to_remove);
  }

  return vkept;
}


template<typename C3t3, typename CellSelector, typename ShortEdgesBimap>
typename C3t3::Vertex_handle collapse(typename C3t3::Edge& edge,
                                      const Collapse_type& collapse_type,
                                      CellSelector& cell_selector,
                                      C3t3& c3t3,
                                      ShortEdgesBimap& short_edges)
{
  typedef typename C3t3::Vertex_handle Vertex_handle;
  typedef typename C3t3::Triangulation::Point Point_3;

  Vertex_handle vh0 = edge.first->vertex(edge.second);
  Vertex_handle vh1 = edge.first->vertex(edge.third);

  const int dim_vh0 = c3t3.in_dimension(vh0);
  const int dim_vh1 = c3t3.in_dimension(vh1);

  Vertex_handle vh = Vertex_handle();

  const Point_3 p0 = vh0->point();
  const Point_3 p1 = vh1->point();

  //Collapse at mid point
  if (collapse_type == TO_MIDPOINT)
  {
    Point_3 new_position(CGAL::midpoint(point(vh0->point()), point(vh1->point())));
    vh0->set_point(new_position);
    vh1->set_point(new_position);

    vh = collapse(edge.first, edge.second, edge.third, cell_selector, c3t3, short_edges);
  }
  else //Collapse at vertex
  {
    if (collapse_type == TO_V1)
    {
      vh0->set_point(p1);
      vh = collapse(edge.first, edge.third, edge.second, cell_selector, c3t3, short_edges);
    }
    else //Collapse at v0
    {
      if (collapse_type == TO_V0)
      {
        vh1->set_point(p0);
        vh = collapse(edge.first, edge.second, edge.third, cell_selector, c3t3, short_edges);
      }
      else
        CGAL_assertion(false);
    }
  }

  // collapse() rejects an infinite adjacency before it rewires anything, so
  // the star is still the one we found. The two points are not : they were
  // moved above, in the expectation of a collapse that did not happen.
  if (vh == Vertex_handle())
  {
    vh0->set_point(p0);
    vh1->set_point(p1);
    return vh;
  }

  c3t3.set_dimension(vh, (std::min)(dim_vh0, dim_vh1));
  return vh;
}

template<typename C3t3>
bool is_cells_set_manifold(const C3t3&,
    std::unordered_set<typename C3t3::Cell_handle>& cells)
{
  typedef typename C3t3::Cell_handle Cell_handle;
  typedef typename C3t3::Vertex_handle Vh;
  typedef std::array<Vh, 3> FV;
  typedef std::pair<Vh, Vh> EV;

  // A facet is shared by exactly two cells, so it bounds the set when its
  // neighbor is outside : the triangulation already answers that, and asking
  // it costs one lookup of a cell handle where counting the facets of the set
  // meant hashing a triple of vertex handles for every facet of every cell.
  std::unordered_map<EV, int, boost::hash<EV>> edges;
  edges.reserve(4 * cells.size());

  for (Cell_handle c : cells)
  {
    for (int i = 0; i < 4; ++i)
    {
      if (cells.find(c->neighbor(i)) != cells.end())
        continue; // shared with another cell of the set

      const FV fvi = make_vertex_array(c->vertex((i + 1) % 4),
        c->vertex((i + 2) % 4),
        c->vertex((i + 3) % 4));

      for (int k = 0; k < 3; ++k)
      {
        const EV evi = make_vertex_pair(fvi[k], fvi[(k + 1) % 3]);
        typename std::unordered_map<EV, int, boost::hash<EV>>::iterator eit = edges.find(evi);
        if (eit == edges.end())
          edges.insert(std::make_pair(evi, 1));
        else
          eit->second++;
      }
    }
  }

  for (const auto& evv : edges)
    if (evv.second != 2)
      return false;

  return true;
}

enum Angle_verdict { ANGLES_REJECTED, ANGLES_ACCEPTED, ANGLES_UNDECIDED };

// `star` contains the finite cells of star(v0) U star(v1),
// and `full_star_v1` is incident_cells(v1), already collected by the caller
template<typename C3t3, typename CellRange, typename FullStarRange>
Angle_verdict collapse_keeps_angles_acceptable(const typename C3t3::Edge& edge,
                                      const C3t3& c3t3,
                                      const Collapse_type collapse_type,
                                      const CellRange& star,
                                      const FullStarRange& full_star_v1)
{
  using Tr = typename C3t3::Triangulation;
  using Cell_handle = typename Tr::Cell_handle;
  using Vertex_handle = typename Tr::Vertex_handle;
  using Point_3 = typename Tr::Point;
  using Vector_3 = typename Tr::Geom_traits::Vector_3;
  using Subdomain_index = typename C3t3::Subdomain_index;

  const Dihedral_angle_cosine acceptable_max_cos{0.995}; // 0.995 cos <=> 5.7 degrees

  const Tr& tr = c3t3.triangulation();
  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);

  Vector_3 new_pos = vec(v0->point());
  if (collapse_type == TO_MIDPOINT)
    new_pos = new_pos + 0.5 * Vector_3(point(v0->point()), point(v1->point()));
  else if (collapse_type == TO_V1)
    new_pos = vec(point(v1->point()));
  const auto p_new = point(Point_3(new_pos.x(), new_pos.y(), new_pos.z()));

  // the cells to be updated by the collapse are incident_cells(v1),
  // already collected by the caller
  const Dihedral_angle_cosine curr_max_cos
    = max_cos_dihedral_angle_in_range(tr, full_star_v1, false);

  const double angle_margin = 1e-9;
  const double acceptable_sq = acceptable_max_cos.signed_square_value();
  const double curr_max_sq = curr_max_cos.signed_square_value();
  bool undecided = false;

  const auto& gt = tr.geom_traits();
  for (const Cell_handle c : star)
  {
    // the cells incident to edge are removed by the collapse :
    // they are the cells of `star` that contain both v0 and v1
    if (c->has_vertex(v0) && c->has_vertex(v1))
      continue;
    if (tr.is_infinite(c) || c->subdomain_index() == Subdomain_index())
      continue;

    auto p_at = [&](const int i)
    {
      const Vertex_handle v = c->vertex(i);
      return (v == v0 || v == v1) ? p_new : point(v->point());
    };
    const Dihedral_angle_cosine after
      = max_cos_dihedral_angle(p_at(0), p_at(1), p_at(2), p_at(3), gt);
    const double after_sq = after.signed_square_value();

    if (CGAL::abs(after_sq - curr_max_sq) < angle_margin
     || CGAL::abs(after_sq - acceptable_sq) < angle_margin)
    {
      undecided = true;
      continue;
    }
    if (curr_max_cos < after && acceptable_max_cos < after)
      return ANGLES_REJECTED;
  }
  return undecided ? ANGLES_UNDECIDED : ANGLES_ACCEPTED;
}

template<typename C3t3,
         typename Sizing,
         typename CellSelector,
         typename ShortEdgesBimap,
         typename Visitor>
typename C3t3::Vertex_handle collapse_edge(typename C3t3::Edge& edge,
    C3t3& c3t3,
    const Sizing& sizing,
    const bool /* protect_boundaries */,
    CellSelector cell_selector,
    ShortEdgesBimap& short_edges,
    Visitor& )
{
  typedef typename C3t3::Triangulation   Tr;
  typedef typename Tr::Point             Point;
  typedef typename Tr::Vertex_handle     Vertex_handle;
  typedef typename Tr::Cell_handle       Cell_handle;

  const Vertex_handle v0 = edge.first->vertex(edge.second);
  const Vertex_handle v1 = edge.first->vertex(edge.third);

  Collapse_type collapse_type = get_collapse_type(edge, c3t3, cell_selector);
  if (collapse_type == IMPOSSIBLE)
    return Vertex_handle();

  const Tr& tr = c3t3.triangulation();

  // cheap rejection, before collecting the stars
  if(!may_satisfy_link_condition(edge, tr))
    return Vertex_handle();

  // The link condition, the orientation tests and the angle and manifold
  // tests all need the stars of v0 and/or v1.
  // The mesh is not modified before the actual collapse, so each star is
  // collected at most once, and only when a test needs it
  using Star = boost::container::small_vector<Cell_handle, 64>;
  Star full_star_v0, star_v0,    full_star_v1, star_v1;
  bool has_full_star_v0 = false, has_full_star_v1 = false;
  bool has_star_v0 = false,      has_star_v1 = false;

  const auto full_star_of_v0 = [&]() -> const Star&
  {
    if(!has_full_star_v0)
    {
      tr.incident_cells(v0, std::back_inserter(full_star_v0));
      has_full_star_v0 = true;
    }
    return full_star_v0;
  };
  const auto full_star_of_v1 = [&]() -> const Star&
  {
    if(!has_full_star_v1)
    {
      tr.incident_cells(v1, std::back_inserter(full_star_v1));
      has_full_star_v1 = true;
    }
    return full_star_v1;
  };

  const auto finite_cells = [&tr](const Star& full_star, Star& finite_star)
  {
    for(const Cell_handle c : full_star)
      if(!tr.is_infinite(c))
        finite_star.push_back(c);
  };
  const auto star_of_v0 = [&]() -> const Star&
  {
    if(!has_star_v0)
    {
      finite_cells(full_star_of_v0(), star_v0);
      has_star_v0 = true;
    }
    return star_v0;
  };
  const auto star_of_v1 = [&]() -> const Star&
  {
    if(!has_star_v1)
    {
      finite_cells(full_star_of_v1(), star_v1);
      has_star_v1 = true;
    }
    return star_v1;
  };

  // test orientation and edge length tests first
  // because they are cheaper than the link condition

  Point new_pos;
  switch(collapse_type)
  {
  case TO_V0:
    new_pos = v0->point(); break;
  case TO_V1:
    new_pos = v1->point(); break;
  default:
    CGAL_assertion(collapse_type == TO_MIDPOINT);
    new_pos = Point(CGAL::midpoint(point(v0->point()), point(v1->point())));
  }

  const auto orientations_ok = [&](const Collapse_type ct, const Point& pos)
  {
    if ((ct == TO_V1 || ct == TO_MIDPOINT)
        && !collapse_keeps_orientations(star_of_v0(), v0, v1, point(pos), c3t3))
      return false;
    if ((ct == TO_V0 || ct == TO_MIDPOINT)
        && !collapse_keeps_orientations(star_of_v1(), v1, v0, point(pos), c3t3))
      return false;
    return true;
  };

  if (!orientations_ok(collapse_type, new_pos))
  {
    if (collapse_type == TO_MIDPOINT)
    {
      // with TO_MIDPOINT, we are authorized to test TO_V0 and TO_V1
      if (orientations_ok(TO_V0, v0->point()))
      {
        collapse_type = TO_V0;
        new_pos = v0->point();
      }
      else if (orientations_ok(TO_V1, v1->point()))
      {
        collapse_type = TO_V1;
        new_pos = v1->point();
      }
      else
        return Vertex_handle();
    }
    else
      return Vertex_handle();
  }

  if (are_edge_lengths_valid(edge, c3t3, collapse_type, new_pos, sizing, cell_selector,
                             full_star_of_v0, full_star_of_v1)
    && does_satisfy_link_condition(edge, tr, full_star_of_v0(), full_star_of_v1())
    && collapse_preserves_surface_star(edge, c3t3, new_pos, cell_selector,
                                       full_star_of_v0(), full_star_of_v1()))
  {
    CGAL_expensive_assertion(c3t3.triangulation().tds().is_edge(
                       edge.first->vertex(edge.second),
                       edge.first->vertex(edge.third)));

    std::unordered_set<Cell_handle> cells_to_insert;
    for (const Cell_handle ch : star_of_v0())
      cells_to_insert.insert(ch);
    for (const Cell_handle ch : star_of_v1())
      cells_to_insert.insert(ch);

    // the angle test is the one that discards most candidates, and the cheaper
    // of the two : it walks the star once, where is_cells_set_manifold() walks
    // the star of each of its vertices
    const Angle_verdict angles
      = collapse_keeps_angles_acceptable(edge, c3t3, collapse_type, cells_to_insert,
                                         full_star_of_v1());
    if(angles == ANGLES_REJECTED)
      return Vertex_handle();

    if(!is_cells_set_manifold(c3t3, cells_to_insert))
      return Vertex_handle();

    if(angles == ANGLES_UNDECIDED)
    {
      CollapseTriangulation<C3t3> local_tri(edge, cells_to_insert, collapse_type);
      if(local_tri.collapse() != VALID)
        return Vertex_handle();
    }
    return collapse(edge, collapse_type, cell_selector, c3t3, short_edges);
  }
  return Vertex_handle();
}

template<typename C3T3>
using Vertex_patch_cache = std::unordered_map<
    typename C3T3::Vertex_handle,
    std::optional<typename C3T3::Surface_patch_index> >;

// surface_patch_index(v) walks v's whole incident-facet star. The initial
// scan over all finite edges in collapse_short_edges() reaches the same
// vertex once per incident edge, and the scan does not modify the mesh, so
// the first answer stays valid for the rest of it.
template<typename C3T3>
const std::optional<typename C3T3::Surface_patch_index>&
cached_surface_patch_index(const typename C3T3::Vertex_handle v,
                           const C3T3& c3t3,
                           Vertex_patch_cache<C3T3>& cache)
{
  const auto it = cache.find(v);
  if (it != cache.end())
    return it->second;

  return cache.emplace(v, surface_patch_index(v, c3t3)).first->second;
}

template<typename C3T3, typename CellSelector>
auto can_be_collapsed(const typename C3T3::Edge& e,
                      const C3T3& c3t3,
                      const bool protect_boundaries,
                      CellSelector cell_selector,
                      Vertex_patch_cache<C3T3>* patch_cache = nullptr)
{
  struct Collapsible
  {
    bool can_be_collapsed;
    bool on_boundary;
  };

  const bool in_cx = c3t3.is_in_complex(e);
  if(in_cx && protect_boundaries)
    return Collapsible{false, true /*boundary*/};

  const bool boundary = is_boundary(c3t3, e, cell_selector);
  if(boundary && protect_boundaries)
    return Collapsible{false, boundary};

  if(!is_selected(e, c3t3.triangulation(), cell_selector))
    return Collapsible{false, boundary};

  if(!boundary && !in_cx)
  {
    const auto v0 = e.first->vertex(e.second);
    const auto v1 = e.first->vertex(e.third);

    if(v0->in_dimension() != 3 && v1->in_dimension() != 3)
    {
      const auto patch_v0 = patch_cache
        ? cached_surface_patch_index(v0, c3t3, *patch_cache)
        : surface_patch_index(v0, c3t3);
      const auto patch_v1 = patch_cache
        ? cached_surface_patch_index(v1, c3t3, *patch_cache)
        : surface_patch_index(v1, c3t3);

      if(patch_v0 != std::nullopt && patch_v1 != std::nullopt && patch_v0 != patch_v1)
        return Collapsible{false, boundary};
    }
  }

//   if(!is_internal(e, c3t3, cell_selector))
  return Collapsible {true, boundary};
}

template<typename C3T3,
         typename Sizing,
         typename CellSelector,
         typename Visitor>
void collapse_short_edges(C3T3& c3t3,
                          const Sizing& sizing,
                          const bool protect_boundaries,
                          CellSelector cell_selector,
                          Visitor& visitor)
{
  typedef typename C3T3::Triangulation       T3;
  typedef typename T3::Edge                  Edge;
  typedef typename T3::Vertex_handle         Vertex_handle;
  typedef typename T3::Cell_handle           Cell_handle;

  typedef typename T3::Geom_traits::FT FT;
  // Priority of a short edge = [is not incident to a negative cell, squared length]
  // `false < true`, so the edges of negative cells are collapsed first,
  // and then edges are collapsed from the shortest to the longest.
  typedef std::pair<bool, FT> Edge_priority;
  // the element side is only ever searched, never walked in order, so it is
  // hashed : keeping it sorted meant comparing pairs of vertex handles
  // O(log n) times for every edge the last collapse touched. The priority
  // side keeps its order, which is what decides what runs next.
  typedef boost::bimap<
        boost::bimaps::unordered_set_of<Edge, Hash_edges<Edge>, Equal_edges<Edge> >,
        boost::bimaps::multiset_of<Edge_priority> >  Boost_bimap;
  typedef typename Boost_bimap::value_type            short_edge;

  T3& tr = c3t3.triangulation();

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
  std::cout << "Collapse short edges...";
  std::cout.flush();
  std::size_t nb_collapses = 0;
  CGAL::Real_timer timer;
  timer.start();
#endif

  //collect long edges
  Boost_bimap short_edges;
  Vertex_patch_cache<C3T3> patch_cache;
  for (const Edge& e : tr.finite_edges())
  {
    auto [collapsible, boundary]
      = can_be_collapsed(e, c3t3, protect_boundaries, cell_selector, &patch_cache);
    if (!collapsible)
      continue;

    const auto sqlen = is_too_short(e, boundary, sizing, c3t3, cell_selector);
    if(sqlen != std::nullopt)
    {
      Edge_priority priority{!is_incident_to_a_negative_cell(e, c3t3), sqlen.value()};
      short_edges.insert(short_edge(e, priority));
    }
  }

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
  const std::size_t nb_neg = debug::nb_negative_cells(tr);
  debug::dump_edges(short_edges, "short_edges.polylines.txt");

  std::ofstream short_success("short_collapse_success.polylines.txt");
  std::ofstream short_fail("short_collapse_fail.polylines.txt");
  std::ofstream short_cancel("short_collapse_canceled.polylines.txt");
#endif

  while(!short_edges.empty())
  {
    //the edge with highest priority :
    // incident to a negative cell first, and then shortest length
    typename Boost_bimap::right_map::iterator eit = short_edges.right.begin();
    Edge e = eit->second;

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE_PROGRESS
    FT sqlen = eit->first.second;
    std::cout << "\rCollapse... (" << short_edges.left.size() << " short edges, ";
    std::cout << std::sqrt(sqlen) << ", ";
    std::cout << nb_collapses << " collapses)";
    std::cout.flush();
#endif

    short_edges.right.erase(eit);

    CGAL_expensive_assertion_code(const bool bd = is_boundary(c3t3, e, cell_selector));
    CGAL_expensive_assertion(!!is_too_short(e, bd, sizing, c3t3, cell_selector));
    CGAL_expensive_assertion(
      can_be_collapsed(e, c3t3, protect_boundaries, cell_selector).can_be_collapsed);

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
    const auto p1 = e.first->vertex(e.second)->point();
    const auto p2 = e.first->vertex(e.third)->point();
#endif

    Vertex_handle vh = collapse_edge(e, c3t3, sizing,
                                     protect_boundaries, cell_selector,
                                     short_edges,
                                     visitor);
    if (vh != Vertex_handle())
    {
      std::vector<Edge> incident_short;
      c3t3.triangulation().finite_incident_edges(vh,
          std::back_inserter(incident_short));
      for (const Edge& eshort : incident_short)
      {
        const auto [collapsible, boundary]
          = can_be_collapsed(eshort, c3t3, protect_boundaries, cell_selector);
        if (!collapsible)
          continue;

        const auto sqlen = is_too_short(eshort, boundary, sizing, c3t3, cell_selector);
        std::optional<Edge_priority> priority;
        if(sqlen != std::nullopt)
          priority = Edge_priority{!is_incident_to_a_negative_cell(eshort, c3t3), sqlen.value()};
        update_bimap(eshort, short_edges, priority);
      }

      // the collapse may have removed negative cells, or changed their orientation.
      // The edges of the 1-ring of vh are the other edges of the modified cells :
      // update their priority if they are already queued (their length is unchanged)
      if (tr.may_have_badly_oriented_cells())
      {
        std::vector<Cell_handle> vh_cells;
        tr.finite_incident_cells(vh, std::back_inserter(vh_cells));

        for (const Cell_handle c : vh_cells)
        {
          for (const Edge& opp_e : facet_edges(c, c->index(vh), tr))
          {
            const auto short_eit = short_edges.left.find(opp_e);
            if (short_eit == short_edges.left.end())
              continue;

            // the edge is already known to be too short
            const auto& [old_inc_to_negative, sqlen] = short_eit->second;
            std::optional<Edge_priority> new_priority;
            if(is_incident_to_a_negative_cell(opp_e, c3t3) != old_inc_to_negative)
            {
              new_priority = Edge_priority{!old_inc_to_negative, sqlen};
              update_bimap(opp_e, short_edges, new_priority);
            }
          }
        }
      }

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
      ++nb_collapses;
#endif

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
      if (vh != Vertex_handle())
        short_success << "2 " << point(p1) << " " << point(p2) << std::endl;
      else
        short_fail << "2 " << point(p1) << " " << point(p2) << std::endl;
#endif
    }
  }//end loop on short_edges

#ifdef CGAL_TETRAHEDRAL_REMESHING_DEBUG
  CGAL_assertion(debug::nb_negative_cells(tr) <= nb_neg);
  short_success.close();
  short_fail.close();
#endif

#ifdef CGAL_TETRAHEDRAL_REMESHING_VERBOSE
  timer.stop();
  std::cout << " done (" << nb_collapses << " collapses, in "
            << timer.time() << " seconds)." << std::endl;
#endif
}
}
}
}

#endif // CGAL_INTERNAL_COLLAPSE_SHORT_EDGES_H
