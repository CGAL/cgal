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

#ifndef CGAL_HDVF_SURFACE_MESH_IO_H
#define CGAL_HDVF_SURFACE_MESH_IO_H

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
#include <CGAL/HDVF/internal/Io_iterator.h>

namespace CGAL {
namespace Homological_discrete_vector_field {

/*!
 \ingroup PkgHDVFIOClasses

 The class `Surface_mesh_io` is an intermediate %IO class, used to load the collection of simplices of a triangle mesh.  These collections are then used as input to produce `Abstract_simplicial_chain_complex`.

 The class loads the vertices, edges and triangles of the surface mesh into a `Mesh_object_io` and provides tools to map homology/cohomology generators computed with HDVFs (as sparse chains) back into the surface mesh data structure.

 \tparam TriangleMesh a model of `FaceGraph` and `HalfedgeGraph` concepts, e.g., a `CGAL::Surface_mesh`.
 \tparam Traits a geometric traits class model of the `HDVFTraits` concept.
 */

template <typename TriangleMesh, typename Traits>
class Surface_mesh_io : public Mesh_object_io<Traits>
{
public:
    /** \brief Type of the surface mesh. */
    typedef TriangleMesh Surface_mesh;

    /** \brief Type encoding cells of a `TriangleMesh`surface mesh.
     *
     * All cells are identified by their dimension together with their associated halfedge.
     */
    struct Cgal_cell {
    private:
        boost::graph_traits<Surface_mesh>::halfedge_descriptor _cell;
        int _dimension;
    public:
        /** \brief Default constructor. */
        Cgal_cell() {}
        /** \brief Constructor from an halfedge `he` and a dimension `q`. */
        Cgal_cell(boost::graph_traits<Surface_mesh>::halfedge_descriptor he, int q) : _cell(he), _dimension(q) { }
        /** \brief Returns the associated halfedge. */
        boost::graph_traits<Surface_mesh>::halfedge_descriptor cell() const { return _cell; }
        /** \brief Returns the dimension. */
        int dimension() const { return _dimension; }
        /** \brief Comparison operator. */
        bool operator==(const Cgal_cell& other) const { return ((_dimension == other._dimension) && (_cell == other._cell)); }
    };

    struct Cgal_cell_hash {
        size_t operator() (const Cgal_cell& cell) const {
            size_t hash_val(0);
            boost::hash_combine(hash_val, cell.cell());
            boost::hash_combine(hash_val, cell.dimension());
            return hash_val;
        }
    };

protected:
    typedef typename boost::graph_traits<Surface_mesh>::halfedge_descriptor halfedge_descriptor ;

public:

    /** \brief Type encoding chains on a surface mesh.
     *
     * A chain over a surface mesh is a formal linear combination \f$\lambda_1\sigma_1+\cdots+\lambda_k\sigma_k\f$ of cells \f$\sigma_i\f$ of the surface mesh (all of the same dimension), with coefficients \f$\lambda_i\f$ in `CoefficientRing` (a model of `EuclideanRingWithoutDivision`).
     *
     * A `Simplex_chain` encodes such a chain as an unordered map between `Cgal_cell`s (representing simplices \f$\sigma_i\f$) and coefficients (\f$\lambda_i\f$).
     */
    template <typename CoefficientRing>
    using Simplex_chain = std::unordered_map<Cgal_cell, CoefficientRing, Cgal_cell_hash>;

    /*! \brief Hole information returned by the  iterator.
     *
     * Information comprises:
     * - `critical_cell` halfedge associated to the critical cell.
     * - `dimension` dimension of the critical cell.
     * - `homology_chain`, `cohomology_chain` associated `Simplex_chain` encoding homology and/or cohomolgy generators.
     */
    template <typename CoefficientRing>
    struct Hole_information {
        Cgal_cell critical_cell; // CGAL_cell representing the critical cell
        Simplex_chain<CoefficientRing> homology_chain, cohomology_chain; // Homology and cohomology generators
    };

    /*! \brief Hole information returned by the  iterator.
     *
     * Information comprises:
     * - `critical_cell` halfedge associated to the critical cell.
     * - `dimension` dimension of the critical cell.
     * - `homology_chain`, `cohomology_chain` associated `Simplex_chain` encoding homology and/or cohomolgy generators.
     */
    template <typename CoefficientRing, typename Degree>
    struct Hole_information_persistence {
        Cgal_cell critical_cell_birth, critical_cell_death; // CGAL_cell representing the birth/death critical cells
        size_t time_birth, time_death;
        Degree degree_birth, degree_death;
        Simplex_chain<CoefficientRing> homology_chain_birth, homology_chain_death, cohomology_chain_birth, cohomology_chain_death; // Homology and cohomology generators
    };

protected:
    typedef typename boost::graph_traits<Surface_mesh>::vertex_descriptor vertex_descriptor ;
    typedef typename boost::graph_traits<Surface_mesh>::edge_descriptor edge_descriptor ;
    typedef typename boost::graph_traits<Surface_mesh>::face_descriptor face_descriptor ;


    /* \brief Storage of vertices Io_cell_type <-> Vertex_index permutation.
     *
     * `_io_cell_to_he_index` maps a Io_cell_type to its associated Halfedge_index in the mesh
     *
     * `_he_index_to_io_cell.at(q)` stores, for each dimension `q`,  the map between Halfedge_index and Io_cell_type of cells of dimension `q`
     *
     * All cells, whatever their dimension, are identified by halfedges:
     * - a vertex is the `target` of the halfedge
     * - an edge is the `edge` of the halfedge
     * - a face is the `face` of the halfedge
     */
    std::map<Io_cell_type, halfedge_descriptor> _io_cell_to_he_index;
    std::vector<std::map<halfedge_descriptor, Io_cell_type> > _he_index_to_io_cell;

    // Underlying (triangular) surface mesh
    const TriangleMesh& _sm;

public:
    /** \brief Constructor from a triangular mesh.
     *
     * Loads vertices, edges and triangles of a surface mesh `mesh` (called the underlying triangle mesh). Vertices and simplices are identified by their index together with their dimension. In a given a dimension, indices coincide with the enumeration order of corresponding surface mesh iterators.
     *
     * As vertices are identified by their index, vertices with similar underlying points and different vertex indices will be considered as different.
     */
    Surface_mesh_io(const TriangleMesh& mesh) : Mesh_object_io<Traits>(2), _sm(mesh) {
        typedef typename Traits::Point Point;

        this->_nvertices = num_vertices(mesh);
        this->_ncells = num_vertices(mesh) + num_edges(mesh) + num_faces(mesh) ;
        _he_index_to_io_cell.resize(3);

        auto vpm = get(CGAL::vertex_point, mesh);
        // Load nodes
        for (vertex_descriptor v : vertices(mesh)) {
            Point p(get(vpm,v));
            this->_nodes.push_back(p);
        }
        // Load vertices
        size_t tmp_index(0);
        for (vertex_descriptor v : vertices(mesh)) {
            // Corresponding Io_cell_type
            Io_cell_type tmp_io_cell({tmp_index});
            // Add to cells
            this->_cells.push_back(tmp_io_cell);
            // Associated he
            halfedge_descriptor vertex_he(halfedge(v,mesh));
            // Store the permutation
            _io_cell_to_he_index[tmp_io_cell] = vertex_he;
            _he_index_to_io_cell.at(0)[vertex_he] = tmp_io_cell;
            ++tmp_index;
        }
        // Load edges
        for (edge_descriptor e : edges(mesh)) {
            // Associated he
            halfedge_descriptor edge_he(mesh.halfedge(e));
            // Compute corresponding Io_cell
            std::vector<size_t> tmp_cell;
            // Vertex1
            {
                // Get the halfedge "encoding" the target vertex
                halfedge_descriptor vert_he_ind(halfedge(target(edge_he, mesh), mesh));
                // Get corresponding io_cell
                Io_cell_type vert(_he_index_to_io_cell.at(0).at(vert_he_ind));
                assert(vert.size()==1); // vertex
                // Push_back the index
                tmp_cell.push_back(vert.at(0));
            }
            // Vertex2
            {
                // Get the halfedge "encoding" the source vertex
                halfedge_descriptor vert_he_ind(halfedge(target(opposite(edge_he, mesh), mesh), mesh));
                // Get the corresponding io_cell
                Io_cell_type vert(_he_index_to_io_cell.at(0).at(vert_he_ind));
                assert(vert.size()==1); // vertex
                // Push_back the index
                tmp_cell.push_back(vert.at(0));
            }
            std::sort(tmp_cell.begin(), tmp_cell.end());
            // Add to cells
            this->_cells.push_back(tmp_cell);
            // Set the permutation
            _io_cell_to_he_index[tmp_cell] = edge_he;
            _he_index_to_io_cell.at(1)[edge_he] = tmp_cell;
        }
        // Load faces
        for (face_descriptor f : faces(mesh)) {
            // Associated he
            halfedge_descriptor face_he(halfedge(f,mesh));
            // Compute corresponding Io_cell
            std::vector<size_t> tmp_cell;
            // Visit vertices around the face
            size_t cpt_verts(0);
            for(vertex_descriptor v : vertices_around_face(halfedge(f,mesh), mesh)){
                ++cpt_verts;
                // Get the halfedge stored in the vertex
                halfedge_descriptor vert_he_ind(halfedge(v,mesh));
                // Get the corresponding io_cell
                Io_cell_type vert(_he_index_to_io_cell.at(0).at(vert_he_ind));
                assert(vert.size()==1); // vertex
                // Push_back the index
                tmp_cell.push_back(vert.at(0));
            }
            // Faces must be triangles
            assert(cpt_verts == 3);
            std::sort(tmp_cell.begin(), tmp_cell.end());
            // Add to cells
            this->_cells.push_back(tmp_cell);
            // Set the permutation
            _io_cell_to_he_index[tmp_cell] = face_he;
            _he_index_to_io_cell.at(2)[face_he] = tmp_cell;
        }
    }

    /** \brief Returns a constant reference over the underlying triangle mesh. */
    const TriangleMesh& triangle_mesh () const { return _sm; }

protected:
    /* Returns the IO_cell associated to a given Cgal_cell. */
    Io_cell_type cgal_cell_to_io_cell (Cgal_cell cell) const {
        const int q(cell.dimension());
        return _he_index_to_io_cell.at(q).at(cell.cell());
    }

    /** \brief Returns a constant reference over the underlying triangle mesh. */
    Cgal_cell io_cell_to_cgal_cell (Io_cell_type io_cell) const {
        const int q(io_cell.size()-1);
        Cgal_cell res(_io_cell_to_he_index.at(io_cell),q);
        return res;
    }

public:
    /** \brief Maps the `Cgal_cell` `cell` of the underlying surface mesh to its index in `K`, an abstract simplicial chain complex.
     *
     * Given a complex `K`, built from the `Surface_mesh_io`, returns the index of `cell` (a cell of the underlying surface mesh)  in `K`.
     *
     * \tparam _CT type of the complex `K` (a model of `AbstractSimplicialChainComplex`).
     *
     * \param cell `Cgal_cell` considered.
     * \param K Abstract simplicial chain complex built from the `Surface_mesh_io`.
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

    /** \brief Maps the cell of index `i`and dimension `q` in `K` (an abstract simplicial chain complex), to the corresponding `Cgal_cell` of the underlying surface mesh.
     *
     * Returns the `Cgal_cell` of the underlying `TriangleMesh` surface mesh,  associated to the cell of index `i` and dimension `q` (in an `AbstractSimplicialChainComplex` `K` built from the `Surface_mesh_io`).
     *
     * \tparam _CT type of the complex `K` (a model of `AbstractSimplicialChainComplex`).
     *
     * \param i Index of the cell of `K`
     * \param q Dimension of the cell of `K`
     * \param K Abstract simplicial chain complex built from the `Surface_mesh_io`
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
     * \param K Abstract simplicial chain complex built from the `Surface_mesh_io`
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
    using iterator = io_iterator<Surface_mesh_io<Surface_mesh,Traits>, HDVFType>;

    /**
     * \brief Iterator to the beginning of homology/cohomology generators.
     *
     * \param hdvf Constant reference over the HDVF iterated (computed over a complex built from the `Surface_mesh_io`).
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
     * \param hdvf Constant reference over the HDVF iterated (computed over a complex built from the `Surface_mesh_io`).
     */
    template <typename HDVFType>
    iterator<HDVFType> end(const HDVFType& hdvf) const { return iterator<HDVFType>(*this, hdvf, hdvf.complex().dimension()+1, Iterator_mode(0)) ;
    }
} ;

} /* end namespace Homological_discrete_vector_field */
} /* end namespace CGAL */

#endif // CGAL_HDVF_SURFACE_MESH_IO_H
