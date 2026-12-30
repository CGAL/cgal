
namespace CGAL {

/*!
\ingroup PkgSpatialSortingUtils

`Median` is a tag class. It can be used to parameterize a strategy policy
in order to specify the strategy for spatial sorting.
`Hilbert_policy<Median>` can be passed to
as parameter to `hilbert_sort()` to choose the sorting policy.

\cgalModels{DefaultConstructible,CopyConstructible}

\sa `Middle`
\sa `Hilbert_policy`
\sa `Hilbert_sort_median_policy`
\sa `Hilbert_sort_middle_policy`
*/
struct Median { };

/*!
\ingroup PkgSpatialSortingUtils

`Middle` is a tag class. It can be used to parameterize a strategy policy
in order to specify the strategy for spatial sorting.
`Hilbert_policy<Middle>` can be passed to
as parameter to `hilbert_sort()` to choose the sorting policy.

\cgalModels{DefaultConstructible,CopyConstructible}

\sa `Median`
\sa `Guarded_middle`
\sa `Hilbert_policy`
\sa `Hilbert_sort_median_policy`
\sa `Hilbert_sort_middle_policy`
*/
struct Middle { };

/*!
\ingroup PkgSpatialSortingUtils

`Guarded_middle` is a tag class. It can be used to parameterize a strategy policy
in order to specify the strategy for spatial sorting.
`Hilbert_policy<Guarded_middle>` can be passed
as parameter to `hilbert_sort()` to choose the sorting policy.
It is available for 2D and 3D points.

\cgalModels{DefaultConstructible,CopyConstructible}

\sa `Middle`
\sa `Median`
\sa `Hilbert_policy`
\sa `Hilbert_sort_guarded_middle_policy`
*/
struct Guarded_middle { };

/*!
\ingroup PkgSpatialSortingUtils

`Hilbert_policy` is a policy class which can be used to parameterize a strategy policy
in order to specify the strategy for spatial sorting.
`Hilbert_policy<Median>`, `Hilbert_policy<Middle>`, or `Hilbert_policy<Guarded_middle>`
can be passed  as parameter to `hilbert_sort()` to choose the sorting policy.

\tparam Tag must be `Median`, `Middle`, or `Guarded_middle`.

\cgalModels{DefaultConstructible,CopyConstructible}

\sa `Median`
\sa `Middle`
\sa `Hilbert_sort_median_policy`
\sa `Hilbert_sort_middle_policy`
*/
template< typename Tag >
struct Hilbert_policy { };

/*!
\ingroup PkgSpatialSortingUtils

A typedef to `Hilbert_policy<Median>`.
*/
typedef Hilbert_policy<Median>  Hilbert_sort_median_policy;

/*!
\ingroup PkgSpatialSortingUtils

A typedef to `Hilbert_policy<Middle>`.
*/
typedef Hilbert_policy<Middle>  Hilbert_sort_middle_policy;

/*!
\ingroup PkgSpatialSortingUtils

A typedef to `Hilbert_policy<Guarded_middle>`.

The middle policy, with a bound on the depth of the subdivision: a cell that is
reached after \f$ \lfloor \log_2 n \rfloor + 8\f$ levels, for \f$ n\f$ points,
is sorted with the median policy, as introsort switches to heapsort.
On well distributed points the result is the same as with the middle policy;
on point sets that make the subdivision at the middle very unbalanced at many
levels, the running time stays close to that of the median policy.
Available for 2D and 3D points.
*/
typedef Hilbert_policy<Guarded_middle>  Hilbert_sort_guarded_middle_policy;

} /* end namespace CGAL */
