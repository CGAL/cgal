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

#ifndef CGAL_HDVF_TRIANGULATION_3_IO_H
#define CGAL_HDVF_TRIANGULATION_3_IO_H

#include <CGAL/license/HDVF.h>

#include <iostream>
#include <cassert>
#include <vector>
#include <map>
#include <cmath>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/HDVF/Mesh_object_io.h>

namespace CGAL {
namespace Homological_discrete_vector_field {


/*!
 \ingroup PkgHDVFIOClasses

 The class `Triangulation_3_io` is an intermediate %IO class, used to load the collection of simplices of a `Triangulation_3` mesh.  These collections are then used as input to produce `Abstract_simplicial_chain_complex`.

 The class loads the vertices, edges, facets and the cells (i.e. tetrahedra) of the `Triangulation_3` into a `Mesh_object_io` and provides tools to map homology/cohomology generators computed with HDVFs (as sparse chains) back into the `Triangulation_3`data structure. 

 \tparam Triangulation3 a model of  `CGAL::Triangulation_3`.
 \tparam Traits a geometric traits class model of the `HDVFTraits` concept.
 */

template <typename Triangulation3, typename Traits>
class Triangulation_3_io : public Mesh_object_io<Traits>
{
public:
    /** \brief Type of `Triangulation_3`. */
    typedef Triangulation3 Triangulation_3;

    /** \brief Type encoding cells of a `TriangleMesh`surface mesh.
     *
     * All cells are identified by their dimension together with their associated halfedge.
     */
    struct Cgal_cell {
    private:
        Triangulation_3::Simplex _cell;
    public:
        /** \brief Default constructor. */
        Cgal_cell() {}
        /** \brief Constructor from a `Triangulation_3::Simplex` `s`. */
        Cgal_cell(const Triangulation_3::Simplex& s) : _cell(s) { }
        /** \brief Returns the associated `Triangulation_3::Simplex`. */
        Triangulation_3::Simplex cell() const { return _cell; }
        /** \brief Returns the dimension. */
        int dimension() const { return _cell.dimension(); }
        /** \brief Comparison operator. */
        bool operator==(const Cgal_cell& other) const { return (_cell == other._cell); }
    };

    struct Cgal_cell_hash {
        size_t operator() (const Cgal_cell& cell) const {
            size_t hash_val(0);
            boost::hash_combine(hash_val, cell.cell());
            return hash_val;
        }
    };

protected:
    typedef typename Triangulation3::Vertex_handle vertex_descriptor ;
    typedef typename Triangulation3::Cell_handle cell_descriptor ;
    typedef typename Triangulation3::Point Point;
    typedef typename Triangulation3::Simplex Simplex;

public:
    /** \brief Type encoding chains on a `Triangulation_3`.
     *
     * A chain over a surface mesh is a formal linear combination \f$\lambda_1\sigma_1+\cdots+\lambda_k\sigma_k\f$ of cells \f$\sigma_i\f$ of the surface mesh (all of the same dimension), with coefficients \f$\lambda_i\f$ in `CoefficientRing` (a model of `EuclideanRingWithoutDivision`).
     *
     * A `Simplex_chain` encodes such a chain as an unordered map between `Cgal_cell`s (representing simplices \f$\sigma_i\f$) and coefficients (\f$\lambda_i\f$).
     */
    template <typename CoefficientRing>
    using Simplex_chain = std::unordered_map<Cgal_cell, CoefficientRing, Cgal_cell_hash>;

private:
    /* \brief Storage of vertices Io_cell_type <-> index permutation. */
    std::map<size_t, vertex_descriptor> _io_cell_to_vertex_handle;
    std::map<vertex_descriptor, size_t> _vertex_handle_to_io_cell;

    /* \brief Storage of all cells Io_cell_type <-> Simplex permutation. */
    std::map<Io_cell_type, Simplex> _io_cell_to_simplex;
    std::map<Simplex, Io_cell_type> _simplex_to_io_cell;

public:
    /** \brief Constructor from a `Triangulation_3`.
     */
    Triangulation_3_io(const Triangulation_3& triangulation) : Mesh_object_io<Traits>(3) {
        typedef typename Traits::Point Point;

        this->_nvertices = triangulation.number_of_vertices();
        this->_ncells = triangulation.number_of_vertices() + triangulation.number_of_finite_cells();

        // Load nodes
        for (Point p : triangulation.points()) {
            this->_nodes.push_back(p);
        }
        // Load vertices
        size_t tmp_index(0);
        for (vertex_descriptor v : triangulation.finite_vertex_handles()) {
            // Corresponding Io_cell_type
            Io_cell_type tmp_io_cell({tmp_index});
            // Add to cells
            this->_cells.push_back(tmp_io_cell);
            // Store the permutation (vertex index)
            _io_cell_to_vertex_handle[tmp_index] = v;
            _vertex_handle_to_io_cell[v] = tmp_index;
            // Store the permutation (Io_cell_type <-> Simplex)
            _io_cell_to_simplex[tmp_io_cell] = Simplex(v);
            _simplex_to_io_cell[Simplex(v)] = tmp_io_cell;
            ++tmp_index;
        }

        // Load edges
        for (auto e : triangulation.edges()) {
            // Compute corresponding Io_cell
            std::vector<size_t> tmp_cell;
            // Visit vertices around the face to get the indices of vertices
            std::array<vertex_descriptor, 2> verts(triangulation.vertices(e));
            for (int i=0; i<2; ++i){
                tmp_cell.push_back(_vertex_handle_to_io_cell[verts[i]]);
            }
            // Sort this vector
            std::sort(tmp_cell.begin(), tmp_cell.end());
            // Add to cells
            this->_cells.push_back(tmp_cell);
            // Set the permutation
            _io_cell_to_simplex[tmp_cell] = e;
            _simplex_to_io_cell[e] = tmp_cell;
        }

        // Load facets
        for (auto f : triangulation.facets()) {
            // Compute corresponding Io_cell
            std::vector<size_t> tmp_cell;
            // Visit vertices around the face to get the indices of vertices
            std::array<vertex_descriptor, 3> verts(triangulation.vertices(f));
            for (int i=0; i<3; ++i){
                tmp_cell.push_back(_vertex_handle_to_io_cell[verts[i]]);
            }
            // Sort this vector
            std::sort(tmp_cell.begin(), tmp_cell.end());
            // Add to cells
            this->_cells.push_back(tmp_cell);
            // Set the permutation
            _io_cell_to_simplex[tmp_cell] = f;
            _simplex_to_io_cell[f] = tmp_cell;
        }

        // Load cells
        for (cell_descriptor c : triangulation.finite_cell_handles()) {
            // Compute corresponding Io_cell
            std::vector<size_t> tmp_cell;
            // Visit vertices around the face to get the indices of vertices
            std::array<vertex_descriptor, 4> verts(triangulation.vertices(c));
            for (int i=0; i<4; ++i){
                tmp_cell.push_back(_vertex_handle_to_io_cell[verts[i]]);
            }
            // Sort this vector
            std::sort(tmp_cell.begin(), tmp_cell.end());
            // Add to cells
            this->_cells.push_back(tmp_cell);
            // Set the permutation
            _io_cell_to_simplex[tmp_cell] = Simplex(c);
            _simplex_to_io_cell[Simplex(c)] = tmp_cell;
        }
    }

protected:
    /* Returns the IO_cell associated to a given CGAL cell of dimension q. */
    Io_cell_type cgal_cell_to_io_cell (Cgal_cell cell) const {
        const int q(cell.dimension());
        return _simplex_to_io_cell.at(q).at(cell.cell());
    }

    /** \brief Returns a constant reference over the underlying triangle mesh. */
    Cgal_cell io_cell_to_cgal_cell (Io_cell_type io_cell) const {
        return Cgal_cell(_io_cell_to_simplex.at(io_cell));
    }

public:
    /** \brief Maps the `Cgal_cell` `cell` of the underlying `Triangulation_3` mesh to its index in `K`, an abstract simplicial chain complex.
     *
     * Given a complex `K`, built from the `Triangulation_3_io`, returns the index of `cell` (a cell of the underlying surface mesh)  in `K`.
     *
     * \tparam _CT type of the complex `K` (a model of `AbstractSimplicialChainComplex`).
     *
     * \param cell `Cgal_cell` considered.
     * \param K Abstract simplicial chain complex built from the `Triangulation_3_io`.
     */
    template <typename _CT>
    size_t cgal_cell_to_cell_index (Cgal_cell cell, const _CT& K) const {
        // Get the io_cell associated by SM to cell
        Io_cell_type io_cell(cgal_cell_to_io_cell(cell));
        // Build the corresponding simplex
        Simplex s(io_cell);
        // Get the index of s in K
        return K.cell_to_index(s);
    }

    /** \brief Returns the `Cgal_cell` of the underlying `Triangulation_3` mesh associated to the cell of index `i` and dimension `q` (in an `AbstractSimplicialChainComplex` `K` built from the `Triangulation_3_io`).
     *
     * \tparam _CT type of the complex `K` (a model of `AbstractSimplicialChainComplex`).
     *
     * \param i Index of the cell of `K`
     * \param q Dimension of the cell of `K`
     * \param K Abstract simplicial chain complex built from the `Triangulation_3_io`
     */
    template <typename _CT>
    Cgal_cell cell_index_to_cgal_cell (size_t i, int q, const _CT& K) const {
        // Get the cell associated to the index i in K
        Simplex simplex(K.index_to_cell(i,q));
        // Build the corresponding io_cell
        Io_cell_type io_cell(simplex.vertices());
        // Get the halfedge associated by SM to he in dimension q
        return io_cell_to_cgal_cell(io_cell);
    }

    /** \brief Returns the `Simplex_chain` associated to a given `Sparse_chain`.
     *
     * \tparam _SCT Type of the the sparse chain `chain` (a model of `SparseChain`).
     * \tparam _CT Type of the complex `K` (a model of `AbstractSimplicialChainComplex`).
     *
     * \param chain Chain of `K`.
     * \param q Dimension of the chain
     * \param K Abstract simplicial chain complex built from the `Triangulation_3_io`
     */
    template <typename _SCT, typename _CT>
    Simplex_chain<typename _CT::Coefficient_ring> chain_to_simplex_chain (const _SCT& chain, int q, const _CT& K) const {
        typedef typename _CT::Coefficient_ring Coefficient_ring;
        typedef Simplex_chain<Coefficient_ring> SC;
        SC res;
        // Visit chain and insert corresponding simplices/coefficients in res
        for (typename _SCT::const_iterator it = chain.cbegin(); it != chain.cend(); ++it) {
            const Cgal_cell cell(cell_index_to_cgal_cell(it->first, q, K));
            res[cell] = it->second;
        }
        return res;
    }

    /*! \brief Iterator over homology/cohomology generators of an `Hdvf` computed over a complex built from the initial surface mesh.
     *
     * Given a perfect HDVF, iterates over critical cells and associated homology/cohomlogy generators encoded as `Simplex_chain`.
     */
    template <typename HDVFType>
    using iterator = io_iterator<Triangulation_3_io<Triangulation_3,Traits>, HDVFType>;

    /**
     * \brief Iterator to the beginning of homology/cohomology generators.
     *
     * \param hdvf Constant reference over the HDVF iterated (computed over a complex built from the `Triangulation_3_io`).
     * \param q If positive, the iterator visits only holes of dimension q, if negative (default), visits holes in any dimension computed (depending on dimension restriction)
     * \param mode Defines which information is returned by the iterator (HOMOLOGY, COHOMOLOGY or BOTH). This argument must be coherent with the HDVF option chosen for computation. By default, copies the current HDVF options.
     *
     * \returns The iterator to the first hole visited.
     */
    template <typename HDVFType>
    iterator<HDVFType> begin(const HDVFType& hdvf, int q = -1, Iterator_mode mode = Iterator_mode(0)) const {
        return iterator<HDVFType>(*this, hdvf, q, mode) ;
    }

    /**
     * \brief Iterator past-the-end of homology/cohomology generators.
     *
     * \param hdvf Constant reference over the HDVF iterated (computed over a complex built from the `Triangulation_3_io`).
     */
    template <typename HDVFType>
    iterator<HDVFType> end(const HDVFType& hdvf) const { return iterator<HDVFType>(*this, hdvf, hdvf.complex().dimension()+1, Iterator_mode(0)) ;
    }
} ;

} /* end namespace Homological_discrete_vector_field */
} /* end namespace CGAL */


#endif // CGAL_HDVF_TRIANGULATION_3_IO_H
