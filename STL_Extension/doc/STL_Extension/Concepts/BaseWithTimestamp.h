
/*!
\ingroup PkgSTLExtensionConcepts
\cgalConcept

The concept `BaseWithTimestamp` describes the functionalities
an object must provide so that its timestamp is updated by
a `CGAL::Compact_container` or a `CGAL::Concurrent_compact_container`.

\cgalHasModelsBegin
\cgalHasModels{CGAL::Triangulation_simplex_base_with_timestamp}
\cgalHasModelsEnd

\sa `CGAL::Compact_container`
\sa `CGAL::Concurrent_compact_container`
*/
class BaseWithTimestamp {
public:
  /// Tag type to indicate that the class has a timestamp.
  /// Must be `CGAL::Tag_true`.
  using Has_timestamp = CGAL::Tag_true;

  /// @name Access Functions
  ///
  /// Member functions to read and set the timestamp.
  /// @{
  std::size_t timestamp() const{
  }
  void set_timestamp(const std::size_t&) {
  }
  ///@}
};
