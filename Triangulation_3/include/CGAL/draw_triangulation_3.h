// Copyright (c) 2018  INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Guillaume Damiand <guillaume.damiand@liris.cnrs.fr>
//                 Mostafa Ashraf <mostaphaashraf1996@gmail.com>

#ifndef CGAL_DRAW_T3_H
#define CGAL_DRAW_T3_H

#include <CGAL/license/Triangulation_3.h>
#include <CGAL/Basic_viewer.h>
#include <CGAL/Graphics_scene.h>
#include <CGAL/Graphics_scene_options.h>
#include <CGAL/iterator.h>
#include <CGAL/Random.h>
#include <CGAL/Triangulation_3.h>
#include <CGAL/unordered_flat_map.h>

#include <algorithm>
#include <array>
#include <cstddef>

namespace CGAL {

namespace draw_function_for_t3
{

// Whether a facet is drawn, and its own color if it has one, according to the options.
struct Facet_display
{
  bool is_drawn=false;
  bool is_colored=false;
  CGAL::IO::Color color;
};

// Facet i of cell ch (opposite vertex i). Without its own color, it inherits the color
// of the volume that is being built, if any.
template <class T3>
void compute_facet(typename T3::Cell_handle ch, int i,
                   const Facet_display& display,
                   CGAL::Graphics_scene& graphics_scene)
{
  if(display.is_colored)
  { graphics_scene.face_begin(display.color); }
  else
  { graphics_scene.face_begin(); }

  graphics_scene.add_point_in_face(ch->vertex((i + 1) % 4)->point());
  graphics_scene.add_point_in_face(ch->vertex((i + 2) % 4)->point());
  graphics_scene.add_point_in_face(ch->vertex((i + 3) % 4)->point());
  graphics_scene.face_end();
}

template <class T3, class GSOptions>
void compute_facets(const T3* t3,
                    CGAL::Graphics_scene& graphics_scene,
                    const GSOptions& gs_options)
{
  using Cell_handle = typename T3::Cell_handle;
  using Facet = typename T3::Facet;

  auto display_of = [&](typename T3::Finite_facets_iterator fh)
  {
    Facet_display display;
    display.is_drawn=gs_options.draw_face(*t3, fh);
    display.is_colored=display.is_drawn && gs_options.colored_face(*t3, fh);
    if (display.is_colored) {
      display.color=gs_options.face_color(*t3, fh);
    }
    return display;
  };

  // The options are functions of the iterators of the finite facets.
  const auto finite_facets=CGAL::make_prevent_deref_range(t3->finite_facets_begin(),
                                                          t3->finite_facets_end());

  // The facets are seen here from their cells.
  CGAL::unordered_flat_map<Cell_handle, std::array<Facet_display, 4>> displays;
  if (t3->dimension()==3)
  {
    for (typename T3::Finite_facets_iterator fh : finite_facets)
    {
      const Facet_display display=display_of(fh);
      if (display.is_drawn)
      {
        const Facet mirror=t3->mirror_facet(*fh);
        displays[fh->first][fh->second]=display;
        displays[mirror.first][mirror.second]=display;
      }
    }
  }

  auto is_volume = [&](Cell_handle ch)
  {
    if (t3->is_infinite(ch))
    { return false; }
    auto it=displays.find(ch);
    return it!=displays.end() &&
      std::all_of(it->second.begin(), it->second.end(),
                  [](const Facet_display& display) { return display.is_drawn; });
  };

  // One volume per finite cell whose four facets are drawn (so each caps in its own
  // color). The scene de-duplicates the facets shared by two volumes.
  for (Cell_handle ch : t3->finite_cell_handles())
  {
    if (is_volume(ch))
    {
      CGAL::Random random((unsigned int)(std::size_t)(&*ch));
      graphics_scene.volume_begin(get_random_color(random));
      const std::array<Facet_display, 4>& cell_displays=displays.find(ch)->second;
      for (int i=0; i<4; ++i)
      { compute_facet<T3>(ch, i, cell_displays[i], graphics_scene); }
      graphics_scene.volume_end();
    }
  }

  // The other facets are not in a volume.
  for (typename T3::Finite_facets_iterator fh : finite_facets)
  {
    const auto [ch, i]=*fh;
    if (t3->dimension()<3)
    {
      const Facet_display display=display_of(fh);
      if (display.is_drawn) {
        compute_facet<T3>(ch, i, display, graphics_scene);
      }
    }
    else
    {
      auto it=displays.find(ch);
      if (it!=displays.end() && it->second[i].is_drawn &&
          !is_volume(ch) && !is_volume(ch->neighbor(i)))
      {
        compute_facet<T3>(ch, i, it->second[i], graphics_scene);
      }
    }
  }
}

template <class T3, class GSOptions>
void compute_edge(typename T3::Finite_edges_iterator eh,
                  CGAL::Graphics_scene& graphics_scene,
                  const GSOptions& gs_options, const T3* t3)
{
  if(!gs_options.draw_edge(*t3, eh))
  { return; }

  if(gs_options.colored_edge(*t3, eh))
  {
    graphics_scene.add_segment(eh->first->vertex(eh->second)->point(),
                               eh->first->vertex(eh->third)->point(),
                               gs_options.edge_color(*t3, eh));
  }
  else
  {
    graphics_scene.add_segment(eh->first->vertex(eh->second)->point(),
                               eh->first->vertex(eh->third)->point());
  }
}

template <class T3, class GSOptions>
void compute_vertex(typename T3::Vertex_handle vh,
                    CGAL::Graphics_scene& graphics_scene,
                    const GSOptions& gs_options, const T3* t3)
{
  if(!gs_options.draw_vertex(*t3, vh))
  { return; }

  if(gs_options.colored_vertex(*t3, vh))
  {
    graphics_scene.add_point(vh->point(), gs_options.vertex_color(*t3, vh));
  }
  else
  { graphics_scene.add_point(vh->point()); }
}

template <class T3, class GSOptions>
void compute_elements(const T3* t3,
                      CGAL::Graphics_scene& graphics_scene,
                      const GSOptions& gs_options)
{
  if (gs_options.are_faces_enabled())
  { compute_facets(t3, graphics_scene, gs_options); }

  if (gs_options.are_edges_enabled())
  {
    for (typename T3::Finite_edges_iterator it=t3->finite_edges_begin();
         it!=t3->finite_edges_end(); ++it)
    { compute_edge(it, graphics_scene, gs_options, t3); }
  }

  if (gs_options.are_vertices_enabled())
  {
    for (typename T3::Finite_vertices_iterator it=t3->finite_vertices_begin();
         it!=t3->finite_vertices_end(); ++it)
    { compute_vertex(it, graphics_scene, gs_options, t3); }
  }
}

} // namespace draw_function_for_t3

#define CGAL_T3_TYPE CGAL::Triangulation_3<Gt, Tds, Lock_data_structure>

template <class Gt, class Tds, class Lock_data_structure,
          class GSOptions>
void add_to_graphics_scene(const CGAL_T3_TYPE& at3,
                           CGAL::Graphics_scene& graphics_scene,
                           const GSOptions& gs_options)
{
  draw_function_for_t3::compute_elements(&at3, graphics_scene, gs_options);
}

template <class Gt, class Tds, class Lock_data_structure>
void add_to_graphics_scene(const CGAL_T3_TYPE& at3,
                           CGAL::Graphics_scene& graphics_scene)
{
  // Faces are colored per cell in compute_facets; no per-face color needed.
  CGAL::Graphics_scene_options<CGAL_T3_TYPE,
                       typename CGAL_T3_TYPE::Vertex_handle,
                       typename CGAL_T3_TYPE::Finite_edges_iterator,
                       typename CGAL_T3_TYPE::Finite_facets_iterator>
    gs_options;

  add_to_graphics_scene(at3, graphics_scene, gs_options);
}

// Specialization of draw function.
template<class Gt, class Tds, class Lock_data_structure, class GSOptions>
void draw(const CGAL_T3_TYPE &at3, const GSOptions &gs_options,
          const char *title="T3 Basic Viewer")
{
  CGAL::Graphics_scene buffer;
  add_to_graphics_scene(at3, buffer, gs_options);
  draw_graphics_scene(buffer, title);
}

template <class Gt, class Tds, class Lock_data_structure>
void draw(const CGAL_T3_TYPE &at3, const char *title="T3 Basic Viewer")
{
  CGAL::Graphics_scene buffer;
  add_to_graphics_scene(at3, buffer);
  draw_graphics_scene(buffer, title);
}

#undef CGAL_T3_TYPE

} // End namespace CGAL

#endif // CGAL_DRAW_T3_H
