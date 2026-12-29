// Property_array_pointer: a pointer to the values of a property that its
// container keeps up to date, in every operation that may move the values.

#include <CGAL/Property_container.h>

#include <cassert>
#include <iostream>
#include <string>
#include <utility>

using Container = CGAL::Property_container<std::size_t>;
using Pointer = CGAL::Property_array_pointer<std::size_t, int>;

// p reads the same values as the handle h, for all elements
template <class Handle>
bool agrees(const Container& c, const Pointer& p, const Handle& h)
{
  if(!p || p.data() != &h[0]) return false;
  for(std::size_t i = 0; i < c.num_indices(); ++i)
    if(p[i] != h[i]) return false;
  return true;
}

void test_growth()
{
  Container c;
  auto h = c.add_property<int>("ints", 7).value();
  c.emplace();                      // a first element, so that h[0] exists
  Pointer p;
  assert(!p);
  c.bind(h, p);
  assert(p && p.data() == &h[0] && p[0] == 7);
  for(int i = 1; i < 1000; ++i) {   // many reallocations
    const auto e = c.emplace();
    p[e] = i;                       // written through the pointer
    assert(agrees(c, p, h));
  }
  c.reserve(100000);
  assert(agrees(c, p, h));
  c.shrink_to_fit();
  assert(agrees(c, p, h));
  c.resize(5000);                   // grows
  assert(agrees(c, p, h));
  c.emplace_group(300);
  assert(agrees(c, p, h));
  Container other;
  auto o = other.add_property<int>("ints", 3).value();
  for(int i = 0; i < 2000; ++i) o[other.emplace()] = -i;
  c.append(other);
  assert(agrees(c, p, h) && p[c.num_indices() - 1] == -1999);
  c.assign_elements(other);
  assert(agrees(c, p, h));
  c.erase(std::size_t(3));
  c.collect_garbage();
  assert(agrees(c, p, h));
}

// The pointers belong to the owner of the container: after a swap, a copy or a
// move assignment, they point to the property of the same name in their own
// container.
void test_swap_copy_move()
{
  Container a, b;
  auto ha = a.add_property<int>("ints", 1).value();
  auto hb = b.add_property<int>("ints", 2).value();
  b.add_property<double>("other");
  for(int i = 0; i < 10; ++i) a.emplace();
  for(int i = 0; i < 20; ++i) b.emplace();
  Pointer pa, pb;
  a.bind(ha, pa);
  b.bind(hb, pb);

  a.swap(b);                        // the handles follow their arrays, the pointers stay
  assert(a.num_indices() == 20 && pa[0] == 2 && pa.data() == &hb[0]);
  assert(b.num_indices() == 10 && pb[0] == 1 && pb.data() == &ha[0]);

  Container c;
  auto hc = c.add_property<int>("ints", 9).value();
  c.emplace();
  Pointer pc;
  c.bind(hc, pc);
  c = a;                            // copy assignment: pc reads the copy of a's values
  assert(c.num_indices() == 20 && pc && pc[0] == 2 && pc.data() != pa.data());
  pc[0] = 42;
  assert(pa[0] == 2);

  Container d;
  auto hd = d.add_property<int>("ints", 5).value();
  Pointer pd;
  d.bind(hd, pd);
  d = std::move(c);                 // move assignment: pd reads the values of c
  assert(d.num_indices() == 20 && pd && pd[0] == 42);

  // a copy is not bound
  Container e(a);
  auto he = e.get_property<int>("ints").value();
  he[0] = -5;
  assert(pa[0] == 2);

  // no property of the same name after a swap: the pointer becomes null
  Container f, g;
  auto hf = f.add_property<int>("ints").value();
  g.add_property<int>("other ints");
  f.emplace();
  Pointer pf;
  f.bind(hf, pf);
  f.swap(g);
  assert(!pf);
}

void test_removal_and_unbind()
{
  Container c;
  auto h = c.add_property<int>("ints").value();
  auto k = c.add_property<int>("kept").value();
  c.emplace();
  Pointer p, q;
  c.bind(h, p);
  c.bind(k, q);
  assert(c.remove_property(h) && !p && q);
  c.emplace();                      // no stale binding is updated
  assert(q.data() == &k[0]);
  c.remove_all_properties_except({ "kept" });
  assert(q);
  c.unbind(q);
  assert(!q);
  c.reserve(10000);
  assert(!q);
  c.bind(k, q);                     // bound again
  c.remove_all_properties();
  assert(!q);
}

int main()
{
  test_growth();
  test_swap_copy_move();
  test_removal_and_unbind();
  std::cout << "done\n";
  return 0;
}
