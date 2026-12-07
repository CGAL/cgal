// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Sven Oesau

#ifndef CGAL_IO_PLY_PLY_COMPOUND_PROPERTIES_H
#define CGAL_IO_PLY_PLY_COMPOUND_PROPERTIES_H

#include <CGAL/IO/PLY.h>
#include <CGAL/number_utils.h>

#include <array>
#include <cstddef>
#include <map>
#include <ostream>
#include <set>
#include <string>
#include <type_traits>
#include <vector>

namespace CGAL {
namespace IO {
namespace internal {

// Compound property types that are written as, and read from, several scalar PLY properties
// (see the named parameter `compound_properties` of `read_PLY()` and `write_PLY()` of `Point_set_3` and `Surface_mesh`):
// - a vector `[name]` with type `Vector`:                `[name]_x`, `[name]_y`, `[name]_z`;
// - an array `[name]` with type `std::array<T, N>`:      `[name]_0`, ..., `[name]_{N-1}`, with `T` = `float` or `double`;
// - an array `[name]` with type `std::array<Vector, N>`: `[name]_0_x`, `[name]_0_y`, `[name]_0_z`, ..., `[name]_{N-1}_z`;
// with `N` in [ply_compound_min_array_size, ply_compound_max_array_size].
// Each `*_components` class describes the components of one compound type: their number, the suffix
// of their names, and the conversion from and to `double`.
constexpr std::size_t ply_compound_min_array_size = 2;
constexpr std::size_t ply_compound_max_array_size = 4;

template <typename T>
struct PLY_type_tag { typedef T type; };

template <typename Vector>
struct PLY_vector_components
{
  typedef Vector type;
  static constexpr std::size_t size = 3;
  static std::string suffix(std::size_t k) { return std::string("_") + "xyz"[k]; }
  static double get(const type& v, std::size_t k) { return CGAL::to_double(v[int(k)]); }
  static type make(const double* c) { return type(c[0], c[1], c[2]); }
};

template <typename Scalar, std::size_t N>
struct PLY_array_components
{
  typedef std::array<Scalar, N> type;
  static constexpr std::size_t size = N;
  static std::string suffix(std::size_t k) { return "_" + std::to_string(k); }
  static double get(const type& a, std::size_t k) { return double(a[k]); }
  static type make(const double* c)
  {
    type a;
    for(std::size_t k=0; k<N; ++k)
      a[k] = Scalar(c[k]);
    return a;
  }
};

template <typename Vector, std::size_t N>
struct PLY_vector_array_components
{
  typedef std::array<Vector, N> type;
  static constexpr std::size_t size = 3 * N;
  static std::string suffix(std::size_t k) { return "_" + std::to_string(k / 3) + "_" + "xyz"[k % 3]; }
  static double get(const type& a, std::size_t k) { return CGAL::to_double(a[k / 3][int(k % 3)]); }
  static type make(const double* c)
  {
    type a;
    for(std::size_t i=0; i<N; ++i)
      a[i] = Vector(c[3 * i], c[3 * i + 1], c[3 * i + 2]);
    return a;
  }
};

////////////////////////////////////////////////////////////////////////////////////////////////////
// Writing

// writes the components of a compound property, each as a `Scalar`
template <typename Index, typename PropertyMap, typename Components, typename Scalar>
class Compound_property_printer
  : public Abstract_property_printer<Index>
{
  PropertyMap m_pmap;
public:
  Compound_property_printer(const PropertyMap& pmap) : m_pmap(pmap) { }

  virtual void print(std::ostream& stream, const Index& index)
  {
    const typename Components::type& value = get(m_pmap, index);
    for(std::size_t k=0; k<Components::size; ++k)
    {
      Scalar s = Scalar(Components::get(value, k));
      if(get_mode(stream) == CGAL::IO::ASCII)
      {
        if(k != 0)
          stream << " ";
        stream << s;
      }
      else
        stream.write(reinterpret_cast<char*>(&s), sizeof(s));
    }
  }
};

// writes the header lines of the components of the compound property `name`
template <typename Components, typename Scalar>
void write_PLY_compound_property_header(std::ostream& os, const std::string& name)
{
  const char* scalar_name = std::is_same<Scalar, float>::value ? "float" : "double";
  for(std::size_t k=0; k<Components::size; ++k)
    os << "property " << scalar_name << " " << name << Components::suffix(k) << std::endl;
}

template <typename Vector, typename VectorScalar, std::size_t N, typename F>
bool for_each_PLY_compound_array_type(F& f)
{
  if(f(PLY_type_tag<PLY_array_components<float, N> >(), PLY_type_tag<float>()) ||
     f(PLY_type_tag<PLY_array_components<double, N> >(), PLY_type_tag<double>()) ||
     f(PLY_type_tag<PLY_vector_array_components<Vector, N> >(), PLY_type_tag<VectorScalar>()))
    return true;

  if constexpr(N < ply_compound_max_array_size)
    return for_each_PLY_compound_array_type<Vector, VectorScalar, N + 1>(f);
  else
    return false;
}

// calls `f(PLY_type_tag<Components>(), PLY_type_tag<Scalar>())` for each compound type, `Scalar` being the type
// with which its components are written, until `f` returns `true`. Returns `true` if `f` returned `true`.
// The components of vectors are written with the type `VectorScalar`.
template <typename Vector, typename VectorScalar, typename F>
bool for_each_PLY_compound_type(F f)
{
  if(f(PLY_type_tag<PLY_vector_components<Vector> >(), PLY_type_tag<VectorScalar>()))
    return true;
  return for_each_PLY_compound_array_type<Vector, VectorScalar, ply_compound_min_array_size>(f);
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Reading

// a group of PLY properties of an element forming a compound property
struct PLY_compound_group
{
  enum Kind { VECTOR, VECTOR_ARRAY, ARRAY };

  std::string name;           // name of the compound property
  Kind kind;
  std::size_t size;           // number of elements of an array
  bool is_double;             // type of the elements of an array of numbers: double or float
};

// Finds the groups of PLY properties of `element` with type float or double that form compound properties.
// A group is only combined if it is complete and no further element follows (e.g., `[name]_N`), if `[name]` is not
// the name of a PLY property itself, and if `is_valid_name([name])` is true. Arrays of vectors are searched first,
// then vectors, then arrays of numbers, whose elements must all have the same type. The PLY properties of the
// groups are added to `combined`.
template <typename IsValidName>
std::vector<PLY_compound_group> find_PLY_compound_groups(PLY_element& element,
                                                         const IsValidName& is_valid_name,
                                                         std::set<std::string>& combined)
{
  std::vector<PLY_compound_group> groups;

  std::set<std::string> all_names;            // all PLY properties
  std::map<std::string, bool> floating_point; // PLY properties with type float (false) or double (true)
  std::vector<std::string> names;             // the latter, in the order of the file
  for(std::size_t j=0; j<element.number_of_properties(); ++j)
  {
    PLY_read_number* property = element.property(j);
    const std::string& name = property->name();
    all_names.insert(name);
    if(dynamic_cast<PLY_read_typed_number<float>*>(property))
      floating_point[name] = false;
    else if(dynamic_cast<PLY_read_typed_number<double>*>(property))
      floating_point[name] = true;
    else
      continue;
    names.push_back(name);
  }

  auto exists = [&](const std::string& name) { return all_names.count(name) != 0; };
  auto available = [&](const std::string& name) { return floating_point.count(name) != 0 && combined.count(name) == 0; };
  auto ends_with = [](const std::string& s, const std::string& suffix)
                   { return s.size() > suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0; };
  auto valid_name = [&](const std::string& name) { return !name.empty() && !exists(name) && is_valid_name(name); };
  auto element_name = [](const std::string& name, std::size_t i) { return name + "_" + std::to_string(i); };
  auto in_range = [](std::size_t size) { return size >= ply_compound_min_array_size && size <= ply_compound_max_array_size; };

  // arrays of vectors: [name]_0_x, [name]_0_y, [name]_0_z, ..., [name]_{N-1}_z
  for(const std::string& n : names)
  {
    if(!ends_with(n, "_0_x") || !available(n))
      continue;
    const std::string name = n.substr(0, n.size() - 4);
    if(!valid_name(name))
      continue;
    std::size_t size = 0;
    while(available(element_name(name, size) + "_x") && available(element_name(name, size) + "_y") &&
          available(element_name(name, size) + "_z"))
      ++size;
    if(exists(element_name(name, size) + "_x") || exists(element_name(name, size) + "_y") ||
       exists(element_name(name, size) + "_z") || !in_range(size))
      continue; // incomplete group, more elements, or unsupported size
    groups.push_back({ name, PLY_compound_group::VECTOR_ARRAY, size, true });
    for(std::size_t i=0; i<size; ++i)
      for(const char* c : { "_x", "_y", "_z" })
        combined.insert(element_name(name, i) + c);
  }

  // vectors: [name]_x, [name]_y, [name]_z
  for(const std::string& n : names)
  {
    if(!ends_with(n, "_x") || !available(n))
      continue;
    const std::string name = n.substr(0, n.size() - 2);
    if(!valid_name(name) || !available(name + "_y") || !available(name + "_z") || exists(name + "_w"))
      continue;
    groups.push_back({ name, PLY_compound_group::VECTOR, 3, true });
    for(const char* c : { "_x", "_y", "_z" })
      combined.insert(name + c);
  }

  // arrays of numbers: [name]_0, ..., [name]_{N-1}, all float or all double
  for(const std::string& n : names)
  {
    if(!ends_with(n, "_0") || !available(n))
      continue;
    const std::string name = n.substr(0, n.size() - 2);
    if(!valid_name(name))
      continue;
    const bool is_double = floating_point[n];
    std::size_t size = 0;
    while(available(element_name(name, size)) && floating_point[element_name(name, size)] == is_double)
      ++size;
    if(exists(element_name(name, size)) || !in_range(size))
      continue; // more elements, elements of another type, or unsupported size
    groups.push_back({ name, PLY_compound_group::ARRAY, size, is_double });
    for(std::size_t i=0; i<size; ++i)
      combined.insert(element_name(name, i));
  }

  return groups;
}

template <typename Vector, std::size_t N, typename F>
void dispatch_PLY_compound_vector_array(std::size_t size, F& f)
{
  if(size == N)
    f(PLY_type_tag<PLY_vector_array_components<Vector, N> >());
  else if constexpr(N < ply_compound_max_array_size)
    dispatch_PLY_compound_vector_array<Vector, N + 1>(size, f);
}

template <typename Scalar, std::size_t N, typename F>
void dispatch_PLY_compound_array(std::size_t size, F& f)
{
  if(size == N)
    f(PLY_type_tag<PLY_array_components<Scalar, N> >());
  else if constexpr(N < ply_compound_max_array_size)
    dispatch_PLY_compound_array<Scalar, N + 1>(size, f);
}

// calls `f(PLY_type_tag<Components>())` with the components type of the group `g`
template <typename Vector, typename F>
void dispatch_PLY_compound_group(const PLY_compound_group& g, F f)
{
  switch(g.kind)
  {
  case PLY_compound_group::VECTOR:
    f(PLY_type_tag<PLY_vector_components<Vector> >());
    break;
  case PLY_compound_group::VECTOR_ARRAY:
    dispatch_PLY_compound_vector_array<Vector, ply_compound_min_array_size>(g.size, f);
    break;
  case PLY_compound_group::ARRAY:
    if(g.is_double)
      dispatch_PLY_compound_array<double, ply_compound_min_array_size>(g.size, f);
    else
      dispatch_PLY_compound_array<float, ply_compound_min_array_size>(g.size, f);
    break;
  }
}

// reads the components of a compound property of an element as doubles
template <typename Components>
typename Components::type read_PLY_compound_value(PLY_element& element, const std::vector<std::string>& component_names)
{
  std::array<double, Components::size> c;
  for(std::size_t k=0; k<Components::size; ++k)
    element.assign(c[k], component_names[k].c_str());
  return Components::make(c.data());
}

template <typename Components>
std::vector<std::string> PLY_compound_component_names(const std::string& name)
{
  std::vector<std::string> names;
  for(std::size_t k=0; k<Components::size; ++k)
    names.push_back(name + Components::suffix(k));
  return names;
}

} // namespace internal
} // namespace IO
} // namespace CGAL

#endif // CGAL_IO_PLY_PLY_COMPOUND_PROPERTIES_H
