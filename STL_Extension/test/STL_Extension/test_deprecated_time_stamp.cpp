// Check that the deprecated spelling `time_stamp` (instead of `timestamp`) still compiles.
#include <CGAL/Installation/internal/disable_deprecation_warnings_and_errors.h>

#include <CGAL/Time_stamper.h>
#include <CGAL/Triangulation_simplex_base_with_time_stamp.h>
#include <CGAL/Compact_container.h>

#include <cassert>
#include <type_traits>

struct Base
  : public CGAL::Compact_container_base
{};

using Old = CGAL::Triangulation_simplex_base_with_time_stamp<Base>;
using New = CGAL::Triangulation_simplex_base_with_timestamp<Base>;

static_assert(std::is_same_v<Old, New>);
static_assert(std::is_same_v<CGAL::Time_stamper<New>, CGAL::Timestamper<New>>);
static_assert(std::is_same_v<CGAL::No_time_stamp<New>, CGAL::No_timestamp<New>>);
static_assert(std::is_same_v<CGAL::Time_stamper_impl<New>, CGAL::Timestamper_impl<New>>);

using CC = CGAL::Compact_container<New>;
static_assert(std::is_same_v<CC::Time_stamper, CC::Timestamper>);
static_assert(std::is_same_v<CC::Time_stamper_impl, CC::Timestamper>);

int main()
{
  CC cc;
  auto a = cc.emplace();
  auto b = cc.emplace();
  assert(a->time_stamp() == a->timestamp());
  assert(b->time_stamp() == b->timestamp());
  assert(a->time_stamp() < b->time_stamp());

  b->set_time_stamp(42);
  assert(b->timestamp() == 42);

  return 0;
}
