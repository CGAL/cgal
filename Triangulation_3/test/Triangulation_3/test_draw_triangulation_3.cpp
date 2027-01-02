// Check the content of the graphics scene of a 3D triangulation, without a window.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/draw_triangulation_3.h>
#include <CGAL/point_generators_3.h>
#include <CGAL/Random.h>

#include <cassert>
#include <cstddef>
#include <iostream>
#include <iterator>
#include <vector>

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using DT = CGAL::Delaunay_triangulation_3<K>;
using T3 = CGAL::Triangulation_3<K, DT::Triangulation_data_structure>;
using Point = K::Point_3;
using Facet_iterator = T3::Finite_facets_iterator;
using Options = CGAL::Graphics_scene_options<T3, T3::Vertex_handle, T3::Finite_edges_iterator, Facet_iterator>;

std::size_t number_of_facets(const CGAL::Graphics_scene& scene)
{
  // a facet is a triangle
  return scene.number_of_elements(CGAL::Graphics_scene::POS_FACES) / 3;
}

bool is_on_hull(const T3& tr, Facet_iterator f)
{
  return tr.is_infinite(f->first) || tr.is_infinite(f->first->neighbor(f->second));
}

int main()
{
  CGAL::Random random(0);
  CGAL::Random_points_in_sphere_3<Point> generator(1., random);
  std::vector<Point> points;
  std::copy_n(generator, 50, std::back_inserter(points));
  const DT dt(points.begin(), points.end());
  const T3& tr = dt;

  {
    // by default: all the facets, and a volume for each cell
    CGAL::Graphics_scene scene;
    add_to_graphics_scene(tr, scene);
    assert(number_of_facets(scene) == tr.number_of_finite_facets());
    assert(scene.get_volume_faces().size() == tr.number_of_finite_cells());
  }

  std::size_t number_of_hull_facets = 0;
  for(Facet_iterator f = tr.finite_facets_begin(); f != tr.finite_facets_end(); ++f)
    number_of_hull_facets += is_on_hull(tr, f);
  assert(number_of_hull_facets < tr.number_of_finite_facets());

  {
    // selected facets with a color
    Options options;
    const CGAL::IO::Color red(255, 0, 0);
    std::size_t number_of_colors = 0;
    options.draw_face = [](const T3& tr, Facet_iterator f) { return is_on_hull(tr, f); };
    options.colored_face = [](const T3&, Facet_iterator) { return true; };
    options.face_color = [&](const T3&, Facet_iterator) { ++number_of_colors; return red; };
    CGAL::Graphics_scene scene;
    add_to_graphics_scene(tr, scene, options);
    assert(number_of_facets(scene) == number_of_hull_facets);
    assert(number_of_colors == number_of_hull_facets);
    assert(scene.get_volume_faces().empty());
    const auto& colors = scene.get_array_of_index(CGAL::Graphics_scene::COLOR_FACES);
    assert(colors.size() == 9 * number_of_hull_facets);
    for(std::size_t i = 0; i < colors.size(); i += 3)
      assert(colors[i] == 1.f && colors[i + 1] == 0.f && colors[i + 2] == 0.f);
  }

  {
    // the four facets of one cell: they are a volume
    const T3::Cell_handle cell = tr.finite_cells_begin();
    Options options;
    options.draw_face = [cell](const T3&, Facet_iterator f) {
      return f->first == cell || f->first->neighbor(f->second) == cell;
    };
    CGAL::Graphics_scene scene;
    add_to_graphics_scene(tr, scene, options);
    assert(number_of_facets(scene) == 4);
    assert(scene.get_volume_faces().size() == 1);
  }

  {
    Options options;
    options.draw_face = [](const T3&, Facet_iterator) { return false; };
    CGAL::Graphics_scene scene;
    add_to_graphics_scene(tr, scene, options);
    assert(number_of_facets(scene) == 0);
  }

  {
    // dimension 2
    T3 tr2;
    for(const Point& p : {Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, 0), Point(0, 1, 0)})
      tr2.insert(p);
    assert(tr2.dimension() == 2);
    CGAL::Graphics_scene scene;
    add_to_graphics_scene(tr2, scene);
    assert(number_of_facets(scene) == 2);
  }

  std::cout << "OK\n";
  return 0;
}
