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

/*! \brief Iterator over homology/cohomology generators of an `Hdvf` computed over a complex built from the initial surface mesh.
 *
 * Given a perfect HDVF, iterates over critical cells and associated homology/cohomlogy generators encoded as `Simplex_chain`.
 */
template <typename MeshObjectIO, typename HDVFType>
struct io_iterator
{
    // Iterator tags
    using iterator_category = std::forward_iterator_tag;
    using difference_type   = std::ptrdiff_t;
    using value_type        = typename MeshObjectIO::template Hole_information<typename HDVFType::Coefficient_ring>;

    using Coefficient_ring = typename HDVFType::Coefficient_ring;

    typedef typename MeshObjectIO::template Hole_information<typename HDVFType::Coefficient_ring> Hole_information;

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
        Hole_information res ;
        const int q(hdvf_it_value.dimension);
        res.critical_cell = _mo_io.cell_index_to_cgal_cell(hdvf_it_value.cell_index, q, _hdvf.complex());

        if (_it.mode() & HOMOLOGY)
        {
            res.homology_chain = _mo_io.chain_to_simplex_chain(hdvf_it_value.homology_chain, q, _hdvf.complex());
        }
        if (_it.mode() & COHOMOLOGY)
        {
            res.cohomology_chain = _mo_io.chain_to_simplex_chain(hdvf_it_value.cohomology_chain, q, _hdvf.complex());
        }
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
