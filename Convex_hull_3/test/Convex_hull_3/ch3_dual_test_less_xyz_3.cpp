#include <cassert>
#include <iterator>
#include <vector>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/convex_hull_3.h>

#include <CGAL/Convex_hull_3/dual/Convex_hull_traits_dual_3.h>
#include <CGAL/Convex_hull_traits_3.h>

#include <CGAL/to_dual.h>

template <typename K>
void test(const typename K::Point_3& o)
{
    typedef typename K::Plane_3 Plane;
    typedef CGAL::Convex_hull_3::Convex_hull_traits_dual_3<K> Hull_traits_dual;
    typedef CGAL::Convex_hull_traits_3<K> Hull_traits;

    Hull_traits_dual traits_dual(o);
    typename Hull_traits_dual::Less_xyz_3 less_xyz_dual = traits_dual.less_xyz_3_object();
    typename Hull_traits::Less_xyz_3 less_xyz = Hull_traits().less_xyz_3_object();

    // a plane given in the coordinate system centered at `o`
    auto plane = [&](int a, int b, int c, int d)
    { return Plane(a, b, c, d - a * o.x() - b * o.y() - c * o.z()); };

    // d is a power of two so that `to_dual()` is exact; both signs are used
    std::vector<Plane> planes, centered;
    for (int d : {-4, -1, 1, 2})
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int c = -1; c <= 1; ++c)
                    if (a != 0 || b != 0 || c != 0) {
                        planes.push_back(plane(a, b, c, d));
                        centered.push_back(Plane(a, b, c, d));
                    }

    for (std::size_t i = 0; i < planes.size(); ++i)
        for (std::size_t j = 0; j < planes.size(); ++j)
            assert(less_xyz_dual(planes[i], planes[j]) ==
                   less_xyz(to_dual<K>(centered[i]), to_dual<K>(centered[j])));

    // the dual points (1,1,i) are collinear, the endpoints are neither first nor last
    std::vector<Plane> collinear, extreme;
    for (int i : {1, -2, 0, 3, 2, -1})
        collinear.push_back(plane(1, 1, i, -1));
    CGAL::extreme_points_3(collinear, std::back_inserter(extreme), traits_dual);
    assert(extreme.size() == 2);
    assert((extreme[0] == collinear[1] && extreme[1] == collinear[3]) ||
           (extreme[0] == collinear[3] && extreme[1] == collinear[1]));
}

int main () {
    typedef CGAL::Exact_predicates_inexact_constructions_kernel Epick;
    typedef CGAL::Exact_predicates_exact_constructions_kernel Epeck;

    test<Epick>(Epick::Point_3(0, 0, 0));
    test<Epick>(Epick::Point_3(3, -5, 7));
    test<Epeck>(Epeck::Point_3(0, 0, 0));
    test<Epeck>(Epeck::Point_3(3, -5, 7));

    return 0;
}
