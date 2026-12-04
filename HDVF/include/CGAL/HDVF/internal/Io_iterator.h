// Copyright (c) 2025 LIS Marseille (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Alexandra Bac <alexandra.bac@univ-amu.fr>

#ifndef CGAL_HDVF_IO_ITERATOR_H
#define CGAL_HDVF_IO_ITERATOR_H

#include <CGAL/license/HDVF.h>

#include <iostream>
#include <cassert>
#include <vector>
#include <map>
#include <cmath>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/HDVF/Mesh_object_io.h>
#include <CGAL/HDVF/Abstract_simplicial_chain_complex.h>
#include <CGAL/HDVF/Hdvf.h>

namespace CGAL {
namespace Homological_discrete_vector_field {

template <typename HDVFType, typename MeshObjectIO, int HDVFId>
class Hole_information_type {};

template <typename HDVFType, typename MeshObjectIO>
class Hole_information_type<HDVFType, MeshObjectIO, 0> {
public:
    typedef typename MeshObjectIO::template Hole_information<typename HDVFType::Coefficient_ring> Hole_information;
    static Hole_information adapt_hole_information(const MeshObjectIO& mo_io, const HDVFType& hdvf, const HDVFType::Hole_information& hole) {
        Hole_information res;
        const int q(hole.dimension);
        res.critical_cell = mo_io.cell_index_to_cgal_cell(hole.cell_index, q, hdvf.complex());

        res.homology_chain = mo_io.chain_to_simplex_chain(hole.homology_chain, q, hdvf.complex());
        res.cohomology_chain = mo_io.chain_to_simplex_chain(hole.cohomology_chain, q, hdvf.complex());
        return res;
    }
};

template <typename HDVFType, typename MeshObjectIO>
class Hole_information_type<HDVFType, MeshObjectIO, 1> {
public:
    typedef typename MeshObjectIO::template Hole_information_persistence<typename HDVFType::Coefficient_ring, HDVFType::Degree> Hole_information;
    static Hole_information adapt_hole_information(const MeshObjectIO& mo_io, const HDVFType& hdvf, const HDVFType::Hole_information& hole) {
        Hole_information res;
        const int q1(hole.hole.cell_birth.second), q2(hole.hole.cell_death.second);
        const size_t index1(hole.hole.cell_birth.first), index2(hole.hole.cell_death.first);
        res.critical_cell_birth = mo_io.cell_index_to_cgal_cell(index1, q1, hdvf.complex());
        res.critical_cell_death = mo_io.cell_index_to_cgal_cell(index2, q2, hdvf.complex());
        res.time_birth = hole.hole.time_birth;
        res.time_death = hole.hole.time_death;
        res.degree_birth = hole.hole.degree_birth;
        res.degree_death = hole.hole.degree_death;

        res.homology_chain_birth = mo_io.chain_to_simplex_chain(hole.homology_chain_birth, q1, hdvf.complex());
        res.homology_chain_death = mo_io.chain_to_simplex_chain(hole.homology_chain_death, q2, hdvf.complex());

        res.cohomology_chain_birth = mo_io.chain_to_simplex_chain(hole.cohomology_chain_birth, q1, hdvf.complex());
        res.cohomology_chain_death = mo_io.chain_to_simplex_chain(hole.cohomology_chain_death, q2, hdvf.complex());
        return res;
    }
};

/*! \brief Iterator over homology/cohomology generators of an `Hdvf` computed over a complex built from the initial surface mesh.
 *
 * Given a perfect HDVF, iterates over critical cells and associated homology/cohomlogy generators encoded as `Simplex_chain`.
 */
template <typename MeshObjectIO, typename HDVFType>
struct io_iterator
{
    using Coefficient_ring = typename HDVFType::Coefficient_ring;

//    typedef typename MeshObjectIO::template Hole_information<typename HDVFType::Coefficient_ring> Hole_information;
//    typedef Hole_information_type<HDVFType, MeshObjectIO, HDVFType::hdvf_id> Hole_information_type;
    typedef Hole_information_type<HDVFType, MeshObjectIO, HDVFType::hdvf_id>::Hole_information Hole_information;

    // Iterator tags
    using iterator_category = std::forward_iterator_tag;
    using difference_type   = std::ptrdiff_t;
    using value_type        = Hole_information;


    /** \brief Iterator constructor
     *
     * \param mo_io `Surface_mesh_io` built from an initial surface mesh
     * \param hdvf Constant reference over the HDVF iterated (computed over a complex built from `sm_io`).
     * \param dimension Dimension of iteration (if positive, iterate over a single dimension, if -1, iterate over all dimensions computed).
     * \param mode Iteration mode (iterate homology and/or cohomology generators). Default deduces the iteration mode from `hdvf` computation options.
     *
     * \exception Invalid_hdvf_options If computation options of the underlying `hdvf` are incompatible (no homology/cohomology generators computed), raises a `%std::runtime_error`
     */
    io_iterator(const MeshObjectIO& mo_io, const HDVFType& hdvf, int dimension = -1, Iterator_mode mode = IT_NONE) : _mo_io(mo_io), _hdvf(hdvf), _it(hdvf.begin(dimension, mode)) {}

    // Operators
    /*! \brief Iterator dereference
     *
     * \returns A `Hole_information` structure containing all information related to the current  hole.
     */
    value_type operator*() const
    {
        typename HDVFType::Hole_information hdvf_it_value(*_it);
        Hole_information res(Hole_information_type<HDVFType, MeshObjectIO, HDVFType::hdvf_id>::adapt_hole_information(_mo_io, _hdvf, hdvf_it_value)) ;

        return res ;
    }

    /**
     * \brief Prefix increment.
     *
     * \returns The reference to the current iterator.
     */
    io_iterator& operator++()
    {
        ++_it;
        return *this;
    }

    /**
     * \brief Postfix increment.
     * \returns The pre-increment iterator.
     */
    io_iterator operator++(int) { io_iterator tmp = *this; ++(*this); return tmp; }

    /**
     * \brief Equality check.
     * \returns `true` if  current critical cells are equal.
     */
    friend bool operator== (const io_iterator& a, const io_iterator& b) { return (a._it == b._it); };

    /**
     * \brief Inequality check.
     * \returns `true` if  current critical cells are different.
     */
    friend bool operator!= (const io_iterator& a, const io_iterator& b) { return (a._it != b._it); };

private:
    const HDVFType& _hdvf; // HDVF iterated
    const MeshObjectIO& _mo_io; // Corresponding Mesh_object_io
    typename HDVFType::iterator _it;
};


} /* end namespace Homological_discrete_vector_field */
} /* end namespace CGAL */


#endif // CGAL_HDVF_IO_ITERATOR_H
