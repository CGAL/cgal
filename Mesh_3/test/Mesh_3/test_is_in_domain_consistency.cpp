// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Jane Tournois
//
//******************************************************************************
// File Description : checks that, after meshing, the subdomain index of each
// cell and the restricted facets are consistent with the oracle
//******************************************************************************

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Polyhedral_mesh_domain_3.h>
#include <CGAL/IO/Polyhedron_iostream.h>

#include <CGAL/disable_warnings.h>

#include "test_meshing_utilities.h"

#include <string>
#include <vector>

using GT = CGAL::Exact_predicates_inexact_constructions_kernel;
using Polyhedron  = CGAL::Polyhedron_3<GT>;
using Mesh_domain = CGAL::Polyhedral_mesh_domain_3<Polyhedron, GT>;

using Tr            = CGAL::Mesh_triangulation_3<Mesh_domain>::type;
using C3t3          = CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using Mesh_criteria = CGAL::Mesh_criteria_3<Tr>;

// returns {nb cell errors, nb facet errors}
std::pair<int, int> check(const C3t3& c3t3, const Mesh_domain& domain)
{
  auto in_domain = domain.is_in_domain_object();
  auto do_intersect = domain.do_intersect_surface_object();
  const Tr& tr = c3t3.triangulation();

  int cell_errors = 0;
  for(auto c : tr.finite_cell_handles())
  {
    const auto si = in_domain(tr.dual(c));
    const int expected = (si == std::nullopt) ? 0 : *si;
    if(c->subdomain_index() != expected)
      ++cell_errors;
  }

  int facet_errors = 0;
  for(auto f : tr.finite_facets())
  {
    const Tr::Facet mf = tr.mirror_facet(f);
    if(tr.is_infinite(f.first) || tr.is_infinite(mf.first))
      continue;
    const auto p = tr.dual(f.first);
    const auto q = tr.dual(mf.first);
    const bool inter = (p != q) &&
      (std::nullopt != do_intersect(GT::Segment_3(p, q)));
    if(inter != c3t3.is_in_complex(f))
      ++facet_errors;
  }
  return {cell_errors, facet_errors};
}

bool run(const std::string& fname,
         const double facet_distance,
         const double cell_size,
         const std::vector<unsigned>& seeds)
{
  Polyhedron polyhedron;
  std::ifstream input(fname);
  input >> polyhedron;
  if(input.fail())
  {
    std::cerr << "Cannot read " << fname << std::endl;
    return false;
  }
  input.close();

  const Mesh_criteria criteria(CGAL::parameters::facet_distance(facet_distance)
                                                .cell_size(cell_size));

  for(unsigned seed : seeds)
  {
    CGAL::get_default_random() = CGAL::Random(seed);
    Mesh_domain domain(polyhedron, &CGAL::get_default_random());
    C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria,
                  CGAL::parameters::no_exude().no_perturb());

    const auto [cell_errors, facet_errors] = check(c3t3, domain);
    std::cout << fname << " seed " << seed
              << " | vertices " << c3t3.triangulation().number_of_vertices()
              << " | cell errors " << cell_errors
              << " | facet errors " << facet_errors << std::endl;
    assert(cell_errors == 0);
    assert(facet_errors == 0);
    if(cell_errors != 0 || facet_errors != 0)
      return false;
  }
  return true;
}

int main()
{
  // Both cases fail with the update of CGAL 6.2
  bool success =
    run("data/cube-minus-sphere.off", 0.1, 1., {1790837676});
  success &=
    run("data/thepart-simplified.off", 0.057131, 0.0114262, {1790837676, 12, 23});

  if(!success)
  {
    std::cerr << "Test failed" << std::endl;
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
