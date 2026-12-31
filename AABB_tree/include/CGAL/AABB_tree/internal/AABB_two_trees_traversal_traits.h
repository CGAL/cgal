// Copyright (c) 2026  Geometry Factory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s) : Léo Valque

#ifndef CGAL_AABB_TWO_TREES_TRAVERSAL_TRAITS_H
#define CGAL_AABB_TWO_TREES_TRAVERSAL_TRAITS_H

#include <CGAL/license/AABB_tree.h>

#include <CGAL/FPU.h>
#include <CGAL/AABB_tree/internal/Primitive_helper.h>
#include <CGAL/AABB_tree/internal/AABB_node.h>
#include <CGAL/AABB_tree/internal/AABB_traversal_traits.h>
#include <optional>

namespace CGAL {

namespace internal { namespace AABB_tree {

template<bool in_order, typename Value1, typename Value2, typename OutputIterator>
class Wrap_output_iterator
{
  Value1 first;
  OutputIterator& out;
public:
  Wrap_output_iterator(Value1 first_, OutputIterator& out_): first(first_), out(out_){}

  Wrap_output_iterator& operator=(Value2 second){
    if constexpr(in_order)
      *out++ = std::make_pair(first, second);
    else
      *out++ = std::make_pair(second, first);
    return *this;
  }
  Wrap_output_iterator& operator*(){ return *this; }
  Wrap_output_iterator& operator++(){ return *this; }
  Wrap_output_iterator& operator++(int){ return *this;}
};

template<typename AABBTraits1, typename AABBTraits2, typename OutputIterator>
class Two_trees_listing_intersecting_primitives_traits
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_listing_intersecting_primitives_traits(const AABBTraits1& traits1, const AABBTraits2& traits2, OutputIterator& out_)
    : m_traits1(traits1), m_traits2(traits2), out(out_)
  {}

  bool go_further() const {
    return true;
  }

  // If true, the next step of traversal continue on A, if false, the next step of traversal is on B
  template<typename Node_A, typename Node_B>
  bool prefer_A_for_next_step(const Node_A& node_a, const Node_B& node_b, const std::size_t&, const std::size_t&) const {
    return node_a.bbox().squared_diagonal_length() > node_b.bbox().squared_diagonal_length();
  }

  void intersection(const Primitive1& primitive1, const Primitive2& primitive2)
  {
    using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive1.id(), out);
    Listing_primitive_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum, Wrap_iterator> traits(wrap_out, m_traits2);
    traits.intersection(internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1), primitive2);
  }

  void intersection(const Primitive1& primitive1, const Node2& node2, std::size_t nb_primitives_2)
  {
    using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive1.id(), out);
    Listing_primitive_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum, Wrap_iterator> traits(wrap_out, m_traits2);
    node2.traversal( internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1), traits, nb_primitives_2);
  }

  void intersection(const Node1& node1, std::size_t nb_primitives_1, const Primitive2& primitive2)
  {
    using Wrap_iterator= Wrap_output_iterator<false, typename Primitive2::Id, typename Primitive1::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive2.id(), out);
    Listing_primitive_traits<AABBTraits1, typename AABBTraits2::Primitive::Datum, Wrap_iterator> traits(wrap_out, m_traits1);
    node1.traversal( internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2), traits, nb_primitives_1);
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    return do_overlap(node1.bbox(), node2.bbox());
  }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  OutputIterator& out;
};

template<typename AABBTraits1, typename AABBTraits2, typename OutputIterator, typename AffTransformation, bool Protected=true, class Use_inverse_transformation=Tag_false>
class Two_trees_listing_intersecting_primitives_traits_with_transformation
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_listing_intersecting_primitives_traits_with_transformation(const AABBTraits1& traits1, const AABBTraits2& traits2,
                                                                       OutputIterator& out_,
                                                                       const AffTransformation &tr1, const AffTransformation &tr2)
          : Two_trees_listing_intersecting_primitives_traits_with_transformation(traits1, traits2, out_, tr1, tr2, tr1.has_rotation(), tr2.has_rotation())
  {}
  Two_trees_listing_intersecting_primitives_traits_with_transformation(const AABBTraits1& traits1, const AABBTraits2& traits2,
                                                                       OutputIterator& out_,
                                                                       const AffTransformation &tr1, const AffTransformation &tr2,
                                                                       bool tr1_has_rotation, bool tr2_has_rotation)
    : m_traits1(traits1), m_traits2(traits2),
      out(out_),
      m_tr1(tr1), m_tr2(tr2),
      m_tr1_has_rotation(tr1_has_rotation), m_tr2_has_rotation(tr2_has_rotation)
  {
    if constexpr(Use_inverse_transformation::value)
    {
      m_tr1_inverse = tr1.inverse();
      m_tr2_inverse = tr2.inverse();
    }
  }

  bool go_further() const {
    return true;
  }

  // If true, the next step of traversal continue on A, if false, the next step of traversal is on B
  template<typename Node_A, typename Node_B>
  bool prefer_A_for_next_step(const Node_A& node_a, const Node_B& node_b, const std::size_t&, const std::size_t&) const {
    return node_a.bbox().squared_diagonal_length() > node_b.bbox().squared_diagonal_length();
  }

  void intersection(const Primitive1& primitive1, const Primitive2& primitive2)
  {
    using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive1.id(), out);
    Listing_primitive_traits_with_transformation<AABBTraits2, typename AABBTraits1::Primitive::Datum, Wrap_iterator, AffTransformation> traits(wrap_out, m_traits2, m_tr2);
    auto datum1 = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1));
    traits.intersection( datum1, primitive2);
  }

  void intersection(const Primitive1& primitive1, const Node2& node2, std::size_t nb_primitives_2)
  {
    // Use inverse transformation is faster but less numerically stable.
    if constexpr(Use_inverse_transformation::value)
    {
      using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
      Wrap_iterator wrap_out(primitive1.id(), out);
      Listing_primitive_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum, Wrap_iterator> traits(wrap_out, m_traits2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1)).transform(m_tr2_inverse);
      node2.traversal( datum, traits, nb_primitives_2);
    }
    else
    {
      using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
      Wrap_iterator wrap_out(primitive1.id(), out);
      Listing_primitive_traits_with_transformation<AABBTraits2, typename AABBTraits1::Primitive::Datum, Wrap_iterator, AffTransformation> traits(wrap_out, m_traits2, m_tr2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1));
      node2.traversal( datum, traits, nb_primitives_2);
    }
  }

  void intersection(const Node1& node1, std::size_t nb_primitives_1, const Primitive2& primitive2)
  {
    // Use inverse transformation is faster but less numerically stable.
    if constexpr(Use_inverse_transformation::value)
    {
      using Wrap_iterator = Wrap_output_iterator<false, typename Primitive2::Id, typename Primitive1::Id, OutputIterator>;
      Wrap_iterator wrap_out(primitive2.id(), out);
      Listing_primitive_traits<AABBTraits1, typename AABBTraits2::Primitive::Datum, Wrap_iterator> traits(wrap_out, m_traits1);
      auto datum = (internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2).transform(m_tr2)).transform(m_tr1_inverse);
      node1.traversal( datum, traits, nb_primitives_1);
    }
    else
    {
      using Wrap_iterator = Wrap_output_iterator<false, typename Primitive2::Id, typename Primitive1::Id, OutputIterator>;
      Wrap_iterator wrap_out(primitive2.id(), out);
      Listing_primitive_traits_with_transformation<AABBTraits1, typename AABBTraits2::Primitive::Datum, Wrap_iterator, AffTransformation> traits(wrap_out, m_traits1, m_tr1);
      auto datum = (internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2).transform(m_tr2));
      node1.traversal( datum, traits, nb_primitives_1);
    }
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    if(m_tr1_has_rotation || m_tr2_has_rotation)
      return do_intersect_OBB(node1.bbox(), node2.bbox(), m_tr1, m_tr2);
    else
      return do_intersect_transformed_BB(node1.bbox(), node2.bbox(), m_tr1, m_tr2);
  }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  OutputIterator& out;
  const AffTransformation& m_tr1;
  const AffTransformation& m_tr2;
  AffTransformation m_tr1_inverse;
  AffTransformation m_tr2_inverse;
  bool m_tr1_has_rotation, m_tr2_has_rotation;
};

template<typename AABBTraits1, typename AABBTraits2, typename OutputIterator>
class Two_trees_listing_primitives_with_overlapping_bbox_traits
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_listing_primitives_with_overlapping_bbox_traits(const AABBTraits1& traits1, const AABBTraits2& traits2, OutputIterator out_)
    : m_traits1(traits1), m_traits2(traits2), out(out_)
  {}

  bool go_further() const {
    return true;
  }

  // If true, the next step of traversal continue on A, if false, the next step of traversal is on B
  template<typename Node_A, typename Node_B>
  bool prefer_A_for_next_step(const Node_A& node_a, const Node_B& node_b, const std::size_t&, const std::size_t&) const {
    return node_a.bbox().squared_diagonal_length() > node_b.bbox().squared_diagonal_length();
  }

  void intersection(const Primitive1& primitive1, const Primitive2& primitive2)
  {
    using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive1.id(), out);
    Listing_bbox_primitive_traits<AABBTraits2, typename AABBTraits1::Bounding_box, Wrap_iterator> traits(wrap_out, m_traits2);
    traits.intersection(internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).bbox(), primitive2);
  }

  void intersection(const Primitive1& primitive1, const Node2& node2, std::size_t nb_primitives_2)
  {
    using Wrap_iterator = Wrap_output_iterator<true, typename Primitive1::Id, typename Primitive2::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive1.id(), out);
    Listing_bbox_primitive_traits<AABBTraits2, typename AABBTraits1::Bounding_box, Wrap_iterator> traits(wrap_out, m_traits2);
    node2.traversal( internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).bbox(), traits, nb_primitives_2);
  }

  void intersection(const Node1& node1, std::size_t nb_primitives_1, const Primitive2& primitive2)
  {
    using Wrap_iterator= Wrap_output_iterator<false, typename Primitive2::Id, typename Primitive1::Id, OutputIterator>;
    Wrap_iterator wrap_out(primitive2.id(), out);
    Listing_bbox_primitive_traits<AABBTraits1, typename AABBTraits2::Bounding_box, Wrap_iterator> traits(wrap_out, m_traits1);
    node1.traversal( internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2).bbox(), traits, nb_primitives_1);
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    return do_overlap(node1.bbox(), node2.bbox());
  }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  OutputIterator out;
};

template<typename AABBTraits1, typename AABBTraits2>
class Two_trees_do_intersect_traits
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_do_intersect_traits(const AABBTraits1& traits1, const AABBTraits2& traits2)
    : m_traits1(traits1), m_traits2(traits2), m_is_found(false)
  {}

  bool go_further() const {
    return !m_is_found;
  }

  // If true, the next step of traversal continues on A, if false, the next step of traversal is on B
  template<typename Node_A, typename Node_B>
  bool prefer_A_for_next_step(const Node_A& node_a, const Node_B& node_b, const std::size_t&, const std::size_t&) const {
    return node_a.bbox().squared_diagonal_length() > node_b.bbox().squared_diagonal_length();
  }

  void intersection(const Primitive1& primitive1, const Primitive2& primitive2)
  {
    Do_intersect_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum> traits(m_traits2);
    traits.intersection(internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1), primitive2);
    if(traits.is_intersection_found())
      m_is_found = true;
  }

  void intersection(const Primitive1& primitive1, const Node2& node2, std::size_t nb_primitives_2)
  {
    Do_intersect_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum> traits(m_traits2);
    node2.traversal( internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1), traits, nb_primitives_2);
    if(traits.is_intersection_found())
      m_is_found = true;
  }

  void intersection(const Node1& node1, std::size_t nb_primitives_1, const Primitive2& primitive2)
  {
    Do_intersect_traits<AABBTraits1, typename AABBTraits2::Primitive::Datum> traits(m_traits1);
    node1.traversal( internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2), traits, nb_primitives_1);
    if(traits.is_intersection_found())
      m_is_found = true;
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    return do_overlap(node1.bbox(), node2.bbox());
  }

  bool is_intersection_found() const { return m_is_found; }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  bool m_is_found;
};

template<typename AABBTraits1, typename AABBTraits2, typename AffTransformation, bool Protected=true, class Use_inverse_transformation=Tag_false>
class Two_trees_do_intersect_traits_with_transformation
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_do_intersect_traits_with_transformation(const AABBTraits1& traits1, const AABBTraits2& traits2,
                                                    const AffTransformation &tr1, const AffTransformation &tr2)
    : Two_trees_do_intersect_traits_with_transformation(traits1, traits2, tr1, tr2, tr1.has_rotation(), tr2.has_rotation())
  {}
  Two_trees_do_intersect_traits_with_transformation(const AABBTraits1& traits1, const AABBTraits2& traits2,
                                                    const AffTransformation &tr1, const AffTransformation &tr2,
                                                    bool tr1_has_rotation, bool tr2_has_rotation)
    : m_traits1(traits1), m_traits2(traits2),
      m_tr1(tr1), m_tr2(tr2),
      m_tr1_has_rotation(tr1_has_rotation), m_tr2_has_rotation(tr2_has_rotation),
      m_is_found(false)
  {
    if constexpr(Use_inverse_transformation::value)
    {
      m_tr1_inverse = tr1.inverse();
      m_tr2_inverse = tr2.inverse();
    }
  }

  bool go_further() const {
    return !m_is_found;
  }

  // If true, the next step of traversal continues on A, if false, the next step of traversal is on B
  template<typename Node_A, typename Node_B>
  bool prefer_A_for_next_step(const Node_A& node_a, const Node_B& node_b, const std::size_t&, const std::size_t&) const {
    return node_a.bbox().squared_diagonal_length() > node_b.bbox().squared_diagonal_length();
  }

  void intersection(const Primitive1& primitive1, const Primitive2& primitive2)
  {
    if constexpr(Use_inverse_transformation::value)
    {
      Do_intersect_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum> traits(m_traits2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1)).transform(m_tr2_inverse);
      traits.intersection(datum, primitive2);
      if(traits.is_intersection_found())
        m_is_found = true;
    }
    else
    {
      Do_intersect_traits_with_transformation<AABBTraits2, typename AABBTraits1::Primitive::Datum, AffTransformation> traits(m_traits2, m_tr2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1));
      traits.intersection(datum, primitive2);
      if(traits.is_intersection_found())
        m_is_found = true;
    }
  }

  void intersection(const Primitive1& primitive1, const Node2& node2, std::size_t nb_primitives_2)
  {
    // It is more efficient to apply the inverse transformation to the query and then use the original traits,
    // but except if the constructions are exact, the result may differ from applying the original transformation to the tree.
    if constexpr(Use_inverse_transformation::value)
    {
      Do_intersect_traits<AABBTraits2, typename AABBTraits1::Primitive::Datum> traits(m_traits2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1)).transform(m_tr2_inverse);
      node2.traversal( datum, traits, nb_primitives_2);

      if(traits.is_intersection_found())
        m_is_found = true;
    }
    else
    {
      Do_intersect_traits_with_transformation<AABBTraits2, typename AABBTraits1::Primitive::Datum, AffTransformation> traits(m_traits2, m_tr2);
      auto datum = (internal::Primitive_helper<AABBTraits1>::get_datum(primitive1, m_traits1).transform(m_tr1));
      node2.traversal( datum, traits, nb_primitives_2);

      if(traits.is_intersection_found())
        m_is_found = true;
    }
  }

  void intersection(const Node1& node1, std::size_t nb_primitives_1, const Primitive2& primitive2)
  {
    if constexpr(Use_inverse_transformation::value)
    {
      Do_intersect_traits<AABBTraits1, typename AABBTraits2::Primitive::Datum> traits(m_traits1);
      auto datum = (internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2).transform(m_tr2)).transform(m_tr1_inverse);
      node1.traversal( datum, traits, nb_primitives_1);

      if(traits.is_intersection_found())
        m_is_found = true;
    }
    else
    {
      Do_intersect_traits_with_transformation<AABBTraits1, typename AABBTraits2::Primitive::Datum, AffTransformation> traits(m_traits1, m_tr1);
      auto datum = (internal::Primitive_helper<AABBTraits2>::get_datum(primitive2, m_traits2).transform(m_tr2));
      node1.traversal( datum, traits, nb_primitives_1);

      if(traits.is_intersection_found())
        m_is_found = true;
    }
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    if(m_tr1_has_rotation || m_tr2_has_rotation)
      return do_intersect_OBB(node1.bbox(), node2.bbox(), m_tr1, m_tr2);
    else
      return do_intersect_transformed_BB(node1.bbox(), node2.bbox(), m_tr1, m_tr2);
  }

  bool is_intersection_found() const { return m_is_found; }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  const AffTransformation& m_tr1;
  const AffTransformation& m_tr2;
  AffTransformation m_tr1_inverse;
  AffTransformation m_tr2_inverse;
  bool m_tr1_has_rotation, m_tr2_has_rotation;
  bool m_is_found;
};

namespace experimental{

template<typename AABBTraits1, typename AABBTraits2, typename OutputIterator>
class Two_trees_intersecting_nodes_traits
{
  typedef typename AABBTraits1::Primitive Primitive1;
  typedef typename AABBTraits2::Primitive Primitive2;
  typedef ::CGAL::AABB_node<AABBTraits1> Node1;
  typedef ::CGAL::AABB_node<AABBTraits2> Node2;

public:
  Two_trees_intersecting_nodes_traits(const AABBTraits1& traits1, const AABBTraits2& traits2, OutputIterator out_)
    : m_traits1(traits1), m_traits2(traits2), out(out_)
  {}

  bool go_further() const {
    return true;
  }

  void intersection(const Node1& node1, const Node2& node2)
  {
    *out++ = std::make_pair(&node1, &node2);
  }

  bool do_intersect(const Node1& node1, const Node2& node2) const
  {
    return do_overlap(node1.bbox(), node2.bbox());
  }

private:
  const AABBTraits1& m_traits1;
  const AABBTraits2& m_traits2;
  OutputIterator out;
};

}


}}} // end namespace CGAL::internal::AABB_tree

#endif // CGAL_AABB_TRAVERSAL_TRAITS_H
