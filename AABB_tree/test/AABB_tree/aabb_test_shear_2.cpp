#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_2.h>
#include <CGAL/AABB_segment_primitive_2.h>
#include <CGAL/AABB_trees/intersection.h>
#include <CGAL/Intersections_2/Segment_2_Segment_2.h>

#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <utility>
#include <vector>

int main()
{
  using K = CGAL::Simple_cartesian<double>;
  using Segments = std::vector<K::Segment_2>;
  using Iterator = Segments::const_iterator;
  using Primitive = CGAL::AABB_segment_primitive_2<K, Iterator>;
  using Tree = CGAL::AABB_tree<CGAL::AABB_traits_2<K, Primitive>>;

  Segments source, target, sheared_source;
  for(double x : {0., 0.25, 0.5, 0.75})
    source.emplace_back(K::Point_2(x, 0), K::Point_2(2, 2));
  for(double x : {3.75, 3.875})
    target.emplace_back(K::Point_2(x, 1.5), K::Point_2(x, 2));

  const K::Aff_transformation_2 shear(1, 1, 0, 0, 1, 0);
  std::size_t direct_hits = 0;
  for(const auto& segment : source)
  {
    sheared_source.push_back(segment.transform(shear));
    for(const auto& other : target)
      if(CGAL::do_intersect(sheared_source.back(), other))
        ++direct_hits;
  }

  const Tree original(source.cbegin(), source.cend());
  const Tree sheared(sheared_source.cbegin(), sheared_source.cend());
  const Tree other(target.cbegin(), target.cend());
  const auto count_pairs = [](const Tree& first, const Tree& second,
                              const auto& first_np, const auto& second_np)
  {
    std::vector<std::pair<Iterator, Iterator>> hits;
    CGAL::AABB_trees::all_pairs_of_intersecting_primitives(
      first, second, std::back_inserter(hits), first_np, second_np);
    return hits.size();
  };

  const auto defaults = CGAL::parameters::default_values();
  const auto transform = CGAL::parameters::transformation(shear);
  const auto rebuilt_hits = count_pairs(sheared, other, defaults, defaults);
  const auto query_hits = count_pairs(original, other, transform, defaults);
  const auto reversed_hits = count_pairs(other, original, defaults, transform);

  if(direct_hits != 8 || rebuilt_hits != 8 || query_hits != 8 || reversed_hits != 8)
  {
    std::cerr << "Expected 8 intersections for the direct, rebuilt, and both query checks. Got "
              << direct_hits << ", " << rebuilt_hits << ", " << query_hits << ", " << reversed_hits << '\n';
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
