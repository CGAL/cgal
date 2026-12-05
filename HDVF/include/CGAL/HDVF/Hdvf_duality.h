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

#ifndef CGAL_HDVF_HDVF_DUALITY_H
#define CGAL_HDVF_HDVF_DUALITY_H

#include <CGAL/license/HDVF.h>

#include <vector>
#include <cassert>
#include <iostream>
#include <CGAL/OSM/OSM.h>
#include <CGAL/OSM/Bitboard.h>
#include <CGAL/HDVF/Hdvf_core.h>
#include <CGAL/HDVF/Sub_chain_complex_mask.h>
#include <CGAL/HDVF/Sub_sparse_matrix.h>

//#define DEBUG_HDVF_DUALITY

namespace CGAL {
namespace Homological_discrete_vector_field {

/*!
 \ingroup PkgHDVFHDVFClasses

 The class `Hdvf_duality` is the implementation of homological discrete vector fields (HDVF for short) for Alexander duality computation.

 \warning The ring of coefficients provided should be a **field**.

 In dimension \f$n\f$, given a complex \f$L\f$ homeomorphic to \f$\mathscr S^n\f$ and a sub-complex \f$K\subseteq L\f$, Alexander duality states that for all \f$q\leqslant n\f$:
 \f\[\overset{\thicksim}{H}_q(K) \simeq \overset{\thicksim}{H}^{n-q-1}(L-K)\f\]
 where \f$\overset{\thicksim}{H}_q\f$ and \f$\overset{\thicksim}{H}^q\f$ denote reduced homology and cohomology groups.

 Combinatorial Alexander duality (see \ref secHDVFAlexander_package "user manual" and [Gonzalez and al. 2025]) is actually based on the following isomorphism for the co-complex \f$L-K\f$, for  all \f$q\leqslant n\f$:
 \f\[\overset{\thicksim}{H}_q(K) \simeq \overset{\thicksim}{H}^{q+1}(L-K)\f\]

 HDVFs provide a fast and convenient mean to compute this isomorphism. In this context, the complex \f$L\f$  must be homeomorphic to a ball of dimension \f$n\f$ (thus \f$\mathscr S^n\f$ is actually homeomorphic to \f$L\f$ plus an infinite \f$n\f$-cell closing its boundary).

 Perfect HDVFs are first computed over \f$K\f$ and \f$L-K\f$ (providing corresponding relative homology) respectively and Alexander isomorphism gives rise to a pairing between critical cells in \f$K\f$ and \f$L-K\f$, that is a pairing between homology/cohomology generators in \f$K\f$ and \f$L-K\f$.

 In order to compute relative homology, a sub chain complex mask is used to partially screen the complex `L` and thus restrict HDVF computation. This mask is called "current mask" (and can be set over `K` or `L-K`) and the corresponding sub chain complex is called the "current sub chain complex".

 The class provides HDVF constuction operations: `compute_perfect_hdvf()` and `compute_rand_perfect_hdvf()`, which build perfect HDVFs over \f$K\f$ and \f$L-K\f$ respectively (actually, the package computes relative homology).
 Then, `compute_alexander_pairing()` computes Alexander isomorphism (and provides a pairing between homology/cohomology generators in \f$K\f$ and \f$L-K\f$).

 \cgalModels{HDVF}

 \tparam ChainComplex a model of the `AbstractChainComplex` concept, providing the type of abstract chain complex used. The sparse matrix structure provided by `ChainComplex` must be an instance of the `Sub_sparse_matrix_structure` template.

 \warning The sparse matrix provided by `ChainComplex` must be an instance of the `Sub_sparse_matrix_structure` template.

 [Gonzalez and al. 2025] Gonzalez-Lorenzo, A., Bac, A. & Gazull, YS. A constructive approach of Alexander duality. J Appl. and Comput. Topology 9, 2 (2025).
 */

//
//In [Gonzalez and al. 2025], the authors prove that, even if \f$L-K\f$ is not a sub-complex, it produces a valid chain complex (we call "co-complex" such a complementary of sub-complex). Hence, its homology/cohomology can be computed and for all \f$q\leqslant n\f$:
//\f\[\tilde H_q(K) \simeq \tilde H^{q+1}(L-K)\f\]
//
//HDVFs provide a fast and convenient mean to compute this isomorphism. In order to work with convenient finite complexes, the complex \f$L\f$ must be homeomorphic to a ball of dimension \f$n\f$ (thus \f$\mathcal S^n\f$ is actually homeomorphic to \f$L\f$ plus an infinite \f$n\f$-cell closing its boundary).
//
//Perfect HDVFs are first computed over \f$K\f$ and \f$L-K\f$ (providing corresponding relative homology) respectively and Alexander isomorphism gives rise to a pairing between critical cells in \f$K\f$ and \f$L-K\f$, that is a pairing between homology/cohomology generators in \f$K\f$ and \f$L-K\f$.
//<img src="HDVF_twirl_view1.png" align="center" width=35%/>
//<img src="HDVF_twirl_view2.png" align="center" width=30%/>
//
//Example of Alexander duality isomorphism. The twirl mesh is a subcomplex `K` of a larger complex `L` depicted in yellow, homeomorphic to the ball of dimension 3 (right - sectional view).
//
//\cgalFigureBegin{Duality_quartet,HDVF_twirl_quartet.png}
//Example of "homological quartet for the twirl model". <B>1:</B> Homology generators of the twirl \f$H_1(K)\f$, <B>2:</B> Cohomology generators of the twirl \f$H^1(K)\f$, <B>3:</B> Homology generators of the complementary of the twirl \f$H_1(L-K)\f$, <B>4:</B> Cohomology generators of the complementary of the twirl \f$H^1(L-K)\f$. Alexander isomorphism is represented through colours (paired generators have similar colours).
//\cgalFigureEnd
//
//Hence, each hole in \f$K\f$ gives rise to four generators (called its "homological quarted": its homology and cohomology generators in \f$K_q\f$ and the homology and cohomology generators paired with them in \f$(L-K)_{q+1}\f$).

template<typename ChainComplex>
class Hdvf_duality : public Hdvf_core<ChainComplex> {
public:
    /*! \brief Chain complex type.  */
    typedef ChainComplex Chain_complex;

    /*! \brief Type of coefficients used to compute homology. */
    typedef typename Chain_complex::Coefficient_ring Coefficient_ring;

    /*!
     Type of parent Hdvf_core class.
     */
    typedef Hdvf_core<ChainComplex> Base ;

    // Inherited types
    using Column_chain = typename Base::Column_chain;
    using Row_chain = typename Base::Row_chain;

private:
    // Complex L
    const ChainComplex& _L ;
    // Subcomplex K
    // _KCC is the Sub_chain_complex_mask describing the subcomplex K
    // _subCC is the Sub_chain_complex_mask describing the current subcomplex (K, L-K or remaining critical cells for pairing)
    Sub_chain_complex_mask<ChainComplex> _KCC, _subCC ;

    // Critical cells of perfect HDVFs (over K / L-K respectively)
    std::vector<std::vector<size_t> > _critical_K, _critical_L_K ;

public:
    const static int hdvf_id = 0;

    /**
     * \brief Hdvf_duality constructor ( from a complex `L` and a sub-complex `K`)
     *
     * `L` is a complex of a given dimension \f$n\f$ homeomorphic to \f$\mathcal B^n\f$ and `K` is a sub-complex of `L` described by a bitboard (cells of `K` have a bit set to 1, cells of `K` have a bit set to 0).
     *
     * Initially, the sub chain complex mask is set to `K`.
     *
     * \param L A complex of a given dimension \f$n\f$ homeomorphic to \f$\mathcal B^n\f$.
     * \param K A sub complex of `L` encoded through a bitboard.
     * \param hdvf_opt Option for HDVF computation (`OPT_BND`, `OPT_F`, `OPT_G` or `OPT_FULL`).
     *
     * \exception Empty_complex If the complex `L` is empty, raises a `%std::runtime_error`.
     */
    Hdvf_duality(const Chain_complex& L, Sub_chain_complex_mask<Chain_complex>& K, int hdvf_opt = OPT_FULL) ;

protected:
    /*
     * \brief Hdvf_duality copy constructor
     *
     * \param other `Hdvf_duality` to copy.
     */
    Hdvf_duality(const Hdvf_duality& other) : Base(other), _L(other._L), _KCC(other._KCC), _subCC(other._subCC), _critical_K(other._critical_K), _critical_L_K(other._critical_L_K) {}

public:
    /**
     * \brief Finds a valid cell pair of dimension q / q+1 for A *in the current sub chain complex*.
     *
     * The function searches a pair of critical cells, *in the current sub chain complex*, \f$(\gamma_1, \gamma2)\f$ of dimension q / q+1, valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ invertible). It returns the first valid pair found by iterators.
     *
     * \param q Lower dimension of the pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    Cell_pair find_pair_A(int q, bool &found) const;

    /**
     * \brief Finds a valid cell pair for A containing `gamma` *in the current sub chain complex* (a cell of dimension `q`)
     *
     * The function searches a cell \f$\gamma'\f$ *in the current sub chain complex* such that one of the following conditions holds:
     * - \f$\gamma'\f$ has dimension q+1 and \f$(\gamma, \gamma')\f$ is valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma'), \gamma \rangle\f$ invertible),
     * - \f$\gamma'\f$ has dimension q-1 and \f$(\gamma', \gamma)\f$ is valid for A (ie.\ such that \f$\langle \partial_{q}(\gamma), \gamma' \rangle\f$ invertible).
     *
     * \param q Dimension of the cell `gamma`.
     * \param gamma Index of a cell to pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    Cell_pair find_pair_A(int q, size_t gamma, bool &found) const;

    /**
     * \brief Finds *all* valid cell pairs of dimension q / q+1 *in the current sub chain complex* for A.
     *
     * The function searches all pairs of critical cells \f$(\gamma_1, \gamma2)\f$ *in the current sub chain complex* of dimension q / q+1, valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ invertible).
     * It returns a vector of such pairs.
     *
     * \param q Lower dimension of the pairs.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    std::vector<Cell_pair> find_pairs_A(int q, bool &found) const;

    /**
     * \brief Finds *all* valid cell pairs for `A`containing `gamma` *in the current sub chain complex* (a cell of dimension `q`)
     *
     * The function searches all `CRITICAL` cells \f$\gamma'\f$ *in the current sub chain complex* such that one of the following conditions holds:
     * - \f$\gamma'\f$ has dimension q+1 and \f$(\gamma, \gamma')\f$ is valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma'), \gamma \rangle\f$ invertible),
     * - \f$\gamma'\f$ has dimension q-1 and \f$(\gamma', \gamma)\f$ is valid for A (ie.\ such that \f$\langle \partial_{q}(\gamma), \gamma' \rangle\f$ invertible).
     * It returns a vector of such pairs.
     *
     * \param q Dimension of the cell `gamma`.
     * \param gamma Index of a cell to pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    std::vector<Cell_pair> find_pairs_A(int q, size_t gamma, bool &found) const;

    /** \brief Sets the current sub chain complex masks over `K`.
     *
     * Further HDVF computations will be restricted to `K` (ie.\ computation of reduced homology).
     */
    inline void set_mask_K ()
    {
        _subCC = _KCC ;
        _subCC.screen_matrices(this->_DD_col);
    }

    /** \brief Sets the current sub chain complex masks over `L-K`.
     *
     * Further HDVF computations will be restricted to `L-K` (ie.\ computation of reduced homology).
     */
    inline void set_mask_L_K ()
    {
        _subCC = _KCC.complement() ;
        _subCC.screen_matrices(this->_DD_col);
    }

    /** \brief Returns the value of the current sub chain complex mask.
     */
    Sub_chain_complex_mask<ChainComplex> get_current_mask() const
    {
        return _subCC;
    }

    /**
     * \brief Computes a perfect HDVF over the current sub chain complex.
     *
     * As long as valid pairs for `A` exist in the current sub chain complex, the function selects the first available pair (returned by `find_pair_A()`) and applies the corresponding `A()` operation.
     * If the coefficient ring of coefficients is a field, this operation always produces a perfect HDVF (ie.\ the reduced boundary is null and the reduction provides homology and cohomology information).
     * Otherwise the operation produces a maximal HDVF with a residual boundary matrix over critical cells.
     *
     * If the HDVF is initially not trivial (some cells have already been paired), the function completes it into a perfect HDVF.
     *
     * \param verbose If this parameter is `true`, all intermediate reductions are printed out.
     *
     * \return The vector of all `Cell_pair` paired with A.
     */
    std::vector<Cell_pair> compute_perfect_hdvf(bool verbose = false);

    /**
     * \brief Computes a random perfect HDVF over the current sub chain complex.
     *
     * As long as valid pairs for A exist in the current sub chain complex, the function selects a random pair (among pairs returned by `find_pairs_A()`) and applies the corresponding `A()` operation.
     * If the coefficient ring is a field, this operation always produces a perfect HDVF (that  is the reduced boundary is null and the reduction provides homology and cohomology information).
     *
     * If the HDVF is initially not trivial (some cells have already been paired), the function randomly completes it into a perfect HDVF.
     *
     * \warning This method is slower that `compute_perfect_hdvf()` (finding out all possible valid pairs requires additional time).
     *
     * \param verbose If this  parameter is `true`, all intermediate reductions are printed out.
     *
     * \return The vector of all pairs of cells used for apply A.
     */
    std::vector<Cell_pair> compute_rand_perfect_hdvf(bool verbose = false);

    /**
     * \brief Tests if HDVFs over `K` and `L-K` are perfect.
     *
     * The function returns `true` if the HDVFs over `K` and `L-K`are perfect, that is, if the reduced boundary matrix is null and `false` otherwise. The functions tests all dimensions if `dimension_restriction` is -1 (default value) and tests only dimension `dimension_restriction` otherwise.
     *
     *\param dimension_restriction If positive, restricts the test to a single dimension , if -1 is provided, all dimensions are tested, if -2 is provided (default) test is carried out according to the HDVF dimension restriction value.
     */
    bool is_perfect_hdvf(int dimension_restriction = -2) {
        bool res = true ;

        if (dimension_restriction == -2)
            dimension_restriction = this->_dimension_restriction;

        int q = (dimension_restriction==-1)?0:this->_min_dimension, max_dim = (dimension_restriction==-1)?this->_K.dimension():this->_max_dimension ;
        while ((q<=max_dim) && res) {
            set_mask_K();
            res = res && this->_DD_col.at(q).is_null(_subCC.get_bitboard(q-1)) ;
            set_mask_L_K();
            res = res && this->_DD_col.at(q).is_null(_subCC.get_bitboard(q-1)) ;
            ++q;
        }
        set_mask_K();
        return res ;
    }

    /**
     * \brief Computes a "pairing" HDVF between K and L-K.
     *
     * \warning Run `compute_perfect_hdvf()` first (to build perfect HDVFs over `K` and `L-K` respectively).
     *
     * The function computes a perfect HDVF over remaining critical cells. Each pair of cells inserted with the `A()` operation maps corresponding homology/cohomology generators in the Alexander isomorphism.
     *
     * \return The vector of paired critical cells (encoding Alexander isomorphism).
     *
     * \exception Non_perfect_hdvfs If the HDVFs over `K` and `L-K` are not perfect, raises a `%std::runtime_error`.
     */
    std::vector<Cell_pair> compute_pairing_hdvf() ;

    /**
     * \brief Computes a random "pairing" HDVF between K and L-K
     *
     * \warning Run `compute_perfect_hdvf()` first (to build perfect HDVFs over `K` and `L-K` respectively).
     *
     * The function computes a random perfect HDVF over remaining critical cells. Each pair of cells inserted with the `A()` operation maps corresponding homology/cohomology generators in the Alexander isomorphism.
     *
     * \return The vector of paired critical cells (encoding Alexander isomorphism).
     *
     * \exception Non_perfect_hdvfs If the HDVFs over `K` and `L-K` are not perfect, raises a `%std::runtime_error`.
     */
    std::vector<Cell_pair> compute_rand_pairing_hdvf() ;

    // Hdvf_duality getters
    /**
     * \brief Gets cells with a given `PSC_flag` in any dimension *in the current sub chain complex*.
     *
     * The function returns a vector containing, for each dimension, the vector of cells of the current sub chain complex with a given `PSC_flag`.
     *
     * \param flag PSC_flag to select.
     */
    std::vector<std::vector<size_t> > psc_flag (PSC_flag flag) const ;

    /**
     * \brief Gets cells with a given `PSC_flag` in dimension `q` *in the current sub chain complex*.
     *
     * The function returns the vector of cells of dimension `q` of the current sub chain complex  with a given `PSC_flag`.
     *
     * \param flag PSC_flag to select.
     * \param q Dimension visited.
     */
    std::vector<size_t> psc_flag (PSC_flag flag, int q) const ;

    // Hdvf_duality I/O

    /**
     * \brief Prints the homology and cohomology reduction information for `K` and `L-K`.
     *
     * Prints \f$f^*\f$, \f$g\f$ \f$\partial'\f$ the reduced boundary over each critical cell.
     *
     * By default, outputs the complex to `std::cout`.
    */
    std::ostream& write_reduction(std::ostream& out = std::cout)
    {
        // Print K
        out << "----> K" << std::endl ;
        _subCC = _KCC ;
        _subCC.screen_matrices(this->_DD_col);
        write_reduction_sub(out) ;

        // Print L-K
        out << "----> L-K" << std::endl ;
        _subCC = _KCC.complement() ;
        _subCC.screen_matrices(this->_DD_col);
        write_reduction_sub(out) ;

        // Set back _subCC to K
        _subCC = _KCC ;

        return out ;
    }

    /**
     * \brief Prints the homology and cohomology reduction information for the current sub chain complex.
     *
     * Writes \f$f^*\f$, \f$g\f$ \f$\partial'\f$ the reduced boundary over each critical cell.
     *
     * By default, outputs the complex to `std::cout`.
    */
    std::ostream& write_reduction_sub(std::ostream& out = std::cout) // const;
    {
        // Print critical cells
        out << "----- critical cells:" << std::endl;
        for (int q = 0; q <= _L.dimension(); ++q) {
            out << "--- dim " << q << std::endl;
            for (size_t i = 0; i < _L.number_of_cells(q); ++i)
            {
                if ((this->_flag[q][i] == CRITICAL) && (_subCC.get_bit(q, i))) {
                    out << i << " ";
                }
            }
            out << std::endl;
        }

        if (this->_hdvf_opt & (OPT_FULL | OPT_G))
        {
            // Print matrices g
            out << "----- g:" << std::endl;
            for (int q = 0; q <= _L.dimension(); ++q) {
                out << "--- dim " << q << std::endl;
                for (size_t i = 0; i < _L.number_of_cells(q); ++i) {
                    if ((this->_flag[q][i] == CRITICAL) && (_subCC.get_bit(q, i))) {
                        out << "g(" << i << ") = (" << i << ")";
                        // Iterate over the ith column of _G_col
                        typename Base::Column_chain col(OSM::get_column(this->_G_col.at(q), i)) ; // TODO cget
                        for (typename Base::Column_chain::const_iterator it_col = col.cbegin(); it_col != col.cend(); ++it_col) {
                            out << " + " << it_col->second << ".(" << it_col->first << ") + ";
                        }
                        out << std::endl;
                    }
                }
            }
        }

        if (this->_hdvf_opt & (OPT_FULL | OPT_F))
        {
            // Print matrices f*
            out << "----- f*:" << std::endl;
            for (int q = 0; q <= _L.dimension(); ++q) {
                out << "--- dim " << q << std::endl;
                for (size_t i = 0; i < _L.number_of_cells(q); ++i) {
                    if ((this->_flag[q][i] == CRITICAL) && (_subCC.get_bit(q, i))) {
                        out << "f*(" << i << ") = (" << i << ")";
                        // Iterate over the ith row of _F_row
                        typename Base::Row_chain row(OSM::get_row(this->_F_row.at(q), i)) ; // TODO cget
                        for (typename Base::Row_chain::const_iterator it_row = row.cbegin(); it_row != row.cend(); ++it_row) {
                            out << " + " << it_row->second << ".(" << it_row->first << ") + ";
                        }
                        out << std::endl;
                    }
                }
            }
        }
        return out ;
    }

    /*
     * \brief Writes a `Hdvf_duality` together with the associated reduction (f, g, h, d matrices)
     *
     * Exports a `HDVF_duality` to a stream in `hdvf` file format (a simple text file format, see for a specification).
     *
     * \param out Output stream.
     */
    std::ostream& write_hdvf_reduction(std::ostream& out) const ;

    /*
     * \brief Writes a `Hdvf_duality` together with the associated reduction to a file (f, g, h, d matrices).
     *
     * Exports a `Hdvf_duality` to a file in `hdvf` file format (a simple text file format, see for a specification).
     *
     * \param filename Output file name.
     *
     * \exception File_not_found If the file `filename` cannot be opened, raises a `%std::runtime_error`.
     */
    void write_hdvf_reduction(std::string filename) const {
        std::ofstream out_file ( filename, std::ios::out | std::ios::trunc);
        if ( ! out_file . good () ) {
            std::cerr << "Out fatal Error:\n  " << filename << " not found.\n";
            throw std::runtime_error("File Parsing Error: File not found");
        }

        write_hdvf_reduction(out_file) ;

        out_file.close();
    }

    /*
     * \brief Reads a `Hdvf_duality` together with the associated reduction (f, g, h, d matrices)
     *
     * Imports a `Hdvf_duality` from a stream in `hdvf` file format (a simple text file format, see for a specification).
     *
     * \param in Input stream.
     */
    std::istream& read_hdvf_reduction(std::istream& in) ;

    /*
     * \brief Loads a `Hdvf_duality` together with the associated reduction from a file (f, g, h, d matrices)
     *
     * Imports a `Hdvf_duality` and its reduction from a file in `hdvf` file format, a simple text file format (see for a specification).
     * \warning The underlying complex is not stored in the file!
     *
     * \param filename Input file name.
     *
     * \exception File_not_found If the file `filename` cannot be opened, raises a `%std::runtime_error`.
     */
    void read_hdvf_reduction(std::string filename) {
        std::ifstream in_file (filename);
        if ( ! in_file . good () ) {
            std::cerr << "Out fatal Error:\n  " << filename << " not found.\n";
            throw std::runtime_error("File Parsing Error: File not found");
        }

        read_hdvf_reduction(in_file);

        in_file.close();
    }



    /**
     * \brief Prints the reduced boundary over critical cells of `K` and `L-K`.
     *
     * The method prints out the reduced boundary matrix in each dimension, restricted to critical cells of `K` and `L-K` (ie.\ the matrix used to compute Alexander pairing).
     *
     * \warning Call this method after `compute_perfect_hdvf()`.
     *
     * By default, outputs the complex to `std::cout`.
    */
    std::ostream& print_bnd_pairing(std::ostream& out = std::cout)
    {
        Sub_chain_complex_mask<ChainComplex> subPair(_L, false) ;
        for (int q=0; q<=_L.dimension(); ++q)
        {
            for (size_t i=0; i<_critical_K.at(q).size(); ++i)
                subPair.set_bit_on(q, _critical_K.at(q).at(i)) ;
            for (size_t i=0; i<_critical_L_K.at(q).size(); ++i)
                subPair.set_bit_on(q, _critical_L_K.at(q).at(i)) ;
        }
        // Print corresponding submatrices _DD_col
        for (int q=1; q<=_L.dimension(); ++q)
        {
            out << "--> dim " << q << " : q / q-1 cells" << std::endl ;
            out << "id " << q << " : " ;
            for (typename OSM::Bitboard::iterator it = subPair.get_bitboard(q).begin(); it != subPair.get_bitboard(q).end(); ++it)
                out << *it << " " ;
            out << std::endl ;
            out << "id " << q-1 << " : " ;
            for (typename OSM::Bitboard::iterator it = subPair.get_bitboard(q-1).begin(); it != subPair.get_bitboard(q-1).end(); ++it)
                out << *it << " " ;
            out << std::endl ;
            for (typename OSM::Bitboard::iterator it = subPair.get_bitboard(q).begin(); it != subPair.get_bitboard(q).end(); ++it)
            {
                for (typename OSM::Bitboard::iterator it2 = subPair.get_bitboard(q-1).begin(); it2 != subPair.get_bitboard(q-1).end(); ++it2)
                {
                    if (this->_DD_col.at(q).get_coefficient(*it2, *it) == 0)
                        out << ".\t" ;
                    else
                        out << this->_DD_col.at(q).get_coefficient(*it2, *it) << "\t" ;
                }
                out << std::endl ;
            }
        }
        return out ;
    }

    /**
     * \brief Exports primary/secondary/critical labels *of the current sub chain complex* for vtk export.
     *
     * The method exports the labels of every cells in each dimension. Exports the label 2 (ie. NONE) for cells out of the current sub chain complex.
     *
     * \return A vector containing, for each dimension, the vector of labels by cell index.
     */
    std::vector<std::vector<int> > psc_labels () const
    {
        std::vector<std::vector<int> > labels(this->_K.dimension()+1) ;
        for (int q=0; q<=this->_K.dimension(); ++q)
        {
            for (size_t i = 0; i<this->_K.number_of_cells(q); ++i)
            {
                if (_subCC.get_bit(q, i)) // i belongs to _subCC
                {
                    if (this->_flag.at(q).at(i) == PRIMARY)
                        labels.at(q).push_back(-1) ;
                    else if (this->_flag.at(q).at(i) == SECONDARY)
                        labels.at(q).push_back(1) ;
                    else
                        labels.at(q).push_back(0) ;
                }
                else // i does not belongs to _subCC
                    labels.at(q).push_back(2) ;
            }
        }
        return labels ;
    }

    /**
     * \brief Exports the homology generator *of the current sub chain complex* associated to `cell_index` (critical cell) of dimension  `q`.
     *
     * The method exports the chain \f$g(\sigma)\f$ for \f$\sigma\f$ the cell of index `cell_index` and dimension `q`.
     *
     * \return A column-major chain.
     */
    Column_chain homology_chain (size_t cell_index, int dim) const
    {
        if ((dim<0) || (dim>this->_K.dimension()))
            throw "Error : homology_chain with dim out of range" ;
        if (!_subCC.get_bit(dim, cell_index))
            throw "Error : homology_chain for a cell out of current sub chain complex" ;

        if (this->_hdvf_opt & (OPT_FULL | OPT_G))
        {
            // Get g(cell, dim) with per indices
            Column_chain g_cell(OSM::get_column(this->_G_col.at(dim), cell_index)) ;
            // Add 1 to the cell
            g_cell.set_coefficient(cell_index, 1) ;
            // Keep cells of the chain belonging to _subCC
            Column_chain g_cell_sub(g_cell.dimension()) ;
            for (typename Column_chain::const_iterator it = g_cell.begin(); it != g_cell.end(); ++it)
            {

                if (_subCC.get_bit(dim, it->first))
                {
                    g_cell_sub.set_coefficient(it->first, it->second) ;
                }
            }
            return g_cell_sub ;
        }
        else
            throw "Error : trying to export g_chain without proper HDVF option" ;
    }

    /**
     * \brief Exports the cohomology generator *of the current sub chain complex* associated to `cell_index` (critical cell) of dimension  `q`.
     *
     * The method exports the chain \f$f^\star(\sigma)\f$ for \f$\sigma\f$ the cell of index `cell_index` and dimension `q`.
     *
     * \return A column-major chain.
     */
    Column_chain cohomology_chain (size_t cell_index, int dim) const
    {
        if ((dim<0) || (dim>this->_K.dimension()))
            throw "Error : cohomology_chain with dim out of range" ;
        if (!_subCC.get_bit(dim, cell_index))
            throw "Error : cohomology_chain for a cell out of current sub chain complex" ;

        if (this->_hdvf_opt & (OPT_FULL | OPT_F))
        {
            Row_chain fstar_cell(OSM::get_row(this->_F_row.at(dim), cell_index)) ;
            // Add 1 to the cell
            fstar_cell.set_coefficient(cell_index, 1) ;

            // Keep cells of the chain belonging to _subCC
            Column_chain fstar_cell_sub(fstar_cell.dimension()) ;
            for (typename Column_chain::const_iterator it = fstar_cell.begin(); it != fstar_cell.end(); ++it)
            {

                if (_subCC.get_bit(dim, it->first))
                {
                    fstar_cell_sub.set_coefficient(it->first, it->second) ;
                }
            }
            return fstar_cell_sub ;
        }
    }

    /* \brief Compares the `HDVF_duality` with another `HDVF_duality` over the same underlying complex and sub-complex.
     *
     * \param other Other `HDVF_duality` to compare.
     * \param full_compare Turns on "in depth" HDVF comparison (reduction matrices).
     */

    bool compare(const Hdvf_duality& other, bool full_compare = false) const {
        // Compare Hdvf_core structure of *this and other
        bool res(Base::compare(other, full_compare));
        if (!res)
            return res;
        // Compare duality data
        res = (_KCC == other._KCC);
        res = res && (_critical_K == other._critical_K);
        res = res && (_critical_L_K == other._critical_L_K);
        return res;
    }
} ;

// Constructor
template<typename ChainComplex>
Hdvf_duality<ChainComplex>::Hdvf_duality(const ChainComplex& L, Sub_chain_complex_mask<ChainComplex>& K, int hdvf_opt) :
Hdvf_core<ChainComplex>(L,hdvf_opt), _L(L), _KCC(K), _subCC(K) {
    // Check if the complex is non empty
    size_t acc(L.number_of_cells(0));
    for (int q=1; q<L.dimension(); ++q)
        acc += L.number_of_cells(q);
    if (acc == 0) {
        std::cerr << "Empty complex, cannot compute HDVF_duality" << std::endl;
        throw(std::runtime_error("Empty complex, cannot compute HDVF_duality"));
    }
}

// find a valid Cell_pair for A in dimension q
template<typename ChainComplex>
Cell_pair Hdvf_duality<ChainComplex>::find_pair_A(int q, bool &found) const
{
    found = false;
    Cell_pair p;

    // Iterate through columns of _DD_col[q+1]
    for (OSM::Bitboard::iterator it_col = this->_DD_col[q+1].begin(); (it_col != this->_DD_col[q+1].end() && !found); ++it_col)
    {
        const typename Base::Column_chain& col(OSM::cget_column(this->_DD_col[q+1], *it_col)) ;

        // Iterate through the entries of the column
        // Check that the row belongs to the subchaincomplex
        for (typename Base::Column_chain::const_iterator it = col.begin(); (it != col.end() && !found); ++it) {
            if (_subCC.get_bit(q, it->first) && (is_invertible(it->second))) {
                // If an entry with coefficient 1 or -1 is found, set the pair and mark as found
                p.sigma = it->first;
                p.tau = *it_col;
                p.dim = q;
                found = true;
            }
        }
    }
    return p;
}

// find a valid Cell_pair containing tau for A in dimension q
template<typename ChainComplex>
Cell_pair Hdvf_duality<ChainComplex>::find_pair_A(int q, size_t tau, bool &found) const
{
    found = false;
    Cell_pair p ;
    // Check tau belongs to _subCC
    if (!_subCC.get_bit(q, tau))
        throw("Hdvf_duality: searching for a cell tau outside _subCC") ;

    // Search for a q-1 cell tau' such that <_d(tau),tau'> invertible
    // and tau' belongs to _subCC
    const typename Base::Column_chain& tmp2(OSM::cget_column(this->_DD_col.at(q), tau)) ;
    for (typename Base::Column_chain::const_iterator it = tmp2.cbegin(); (it != tmp2.cend() && !found); ++it)
    {
        if (_subCC.get_bit(q-1, it->first) && is_invertible(it->second))
        {
            found = true ;
            p.sigma = it->first ;
            p.tau = tau ;
            p.dim = q-1 ;
        }
    }

    // Search for a q+1 cell tau' such that <_d(tau'),tau> invertible, ie <_cod(tau),tau'> invertible
    // and tau' belongs to _subCC
    typename Base::Row_chain tmp(OSM::get_row(this->_DD_col.at(q+1), tau)) ;
    for (typename Base::Row_chain::const_iterator it = tmp.cbegin(); (it != tmp.cend() && !found); ++it)
    {
        if (_subCC.get_bit(q+1, it->first) && (abs(it->second) == 1))
        {
            found = true ;
            Cell_pair p ;
            p.sigma = tau ;
            p.tau = it->first ;
            p.dim = q ;
        }
    }
    return p;
}

// find all the valid Cell_pair for A in dimension q
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::find_pairs_A(int q, bool &found) const
{
    std::vector<Cell_pair> pairs;
    found = false ;

    // Iterate through columns of _DD_col[q+1]
    for (OSM::Bitboard::iterator it_col = this->_DD_col[q+1].begin(); it_col != this->_DD_col[q+1].end(); ++it_col)
    {
        const typename Base::Column_chain& col(OSM::cget_column(this->_DD_col[q+1], *it_col)) ;

        // Iterate through the entries of the column
        for (typename Base::Column_chain::const_iterator it = col.begin(); it != col.end(); ++it) {
            if (_subCC.get_bit(q, it->first) && (is_invertible(it->second))) {
                // If an entry of _subCC with coefficient 1 or -1 is found, set the pair and mark as found
                Cell_pair p;
                p.sigma = it->first;
                p.tau = *it_col;
                p.dim = q;
                pairs.push_back(p) ;
                found = true;
            }
        }
    }
    return pairs;
}

// find all the valid Cell_pair containing tau for A in dimension q
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::find_pairs_A(int q, size_t tau, bool &found) const
{
    found = false;
    std::vector<Cell_pair> pairs;
    // Check if tau belongs to _subCC
    if (!_subCC.get_bit(q, tau))
        throw("Hdvf_duality: searching for a cell tau outside _subCC") ;

    // Search for a q+1 cell tau' such that <_d(tau'),tau> invertible, ie <_cod(tau),tau'> invertible
    // and tau' belongs to _subCC
    typename Base::Row_chain tmp(OSM::get_row(this->_DD_col.at(q+1), tau)) ;
    for (typename Base::Row_chain::const_iterator it = tmp.cbegin(); it != tmp.cend(); ++it)
    {
        if (_subCC.get_bit(q+1, it->first) && (is_invertible(it->second)))
        {
            found = true ;
            Cell_pair p ;
            p.sigma = tau ;
            p.tau = it->first ;
            p.dim = q ;
            pairs.push_back(p) ;
        }
    }
    // Search for a q-1 cell tau' such that <_d(tau),tau'> invertible
    // and tau' belongs to _subCC
    const typename Base::Column_chain& tmp2(OSM::cget_column(this->_DD_col.at(q), tau)) ;
    for (typename Base::Column_chain::const_iterator it = tmp2.cbegin(); it != tmp2.cend(); ++it)
    {
        if (_subCC.get_bit(q-1, it->first) && (abs(it->second) == 1))
        {
            found = true ;
            Cell_pair p ;
            p.sigma = it->first ;
            p.tau = tau ;
            p.dim = q-1 ;
            pairs.push_back(p) ;
        }
    }
    return pairs;
}

// Compute dual perfect HDVFs (over K and L-K)
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::compute_perfect_hdvf(bool verbose)
{
#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute perfect HDVF over K" << std::endl ;
#endif
    // Set _subCC to K
    _subCC = _KCC ;
    // Restrict _DD_col accordingly
    _subCC.screen_matrices(this->_DD_col);
    // Compute perfect HDVF over K
    std::vector<Cell_pair> tmp = Base::compute_perfect_hdvf(verbose) ;
#ifdef DEBUG_HDVF_DUALITY
    std::cout << tmp.size() << " cells paired" << std::endl ;
#endif
    _critical_K = psc_flag(CRITICAL) ;

#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute perfect HDVF over L-K" << std::endl ;
#endif
    // set _subCC to L-K
    _subCC = _KCC.complement() ;
    // Restrict _DD_col accordingly
    _subCC.screen_matrices(this->_DD_col);
    // Compute perfect HDVF over L-K
    std::vector<Cell_pair> tmp2 = Base::compute_perfect_hdvf(verbose) ;
#ifdef DEBUG_HDVF_DUALITY
    std::cout << tmp2.size() << " cells paired" << std::endl ;
#endif
    _critical_L_K = psc_flag(CRITICAL) ;

    // Return the vector of paired cells
    tmp.insert(tmp.end(), tmp2.begin(), tmp2.end());
    return tmp;
}

// Compute random dual perfect HDVFs (over K and L-K)
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::compute_rand_perfect_hdvf(bool verbose)
{
#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute perfect HDVF over K" << std::endl ;
#endif
    // Set _subCC to K
    _subCC = _KCC ;
    // Restrict _DD_col accordingly
    _subCC.screen_matrices(this->_DD_col);
    // Compute perfect HDVF over K
    std::vector<Cell_pair> tmp = Base::compute_rand_perfect_hdvf(verbose) ;
#ifdef DEBUG_HDVF_DUALITY
    std::cout << tmp.size() << " cells paired" << std::endl ;
#endif
    _critical_K = psc_flag(CRITICAL) ;

#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute perfect HDVF over L-K" << std::endl ;
#endif
    // set _subCC to L-K
    _subCC = _KCC.complement() ;
    // Restrict _DD_col accordingly
    _subCC.screen_matrices(this->_DD_col);
    // Compute perfect HDVF over L-K
    std::vector<Cell_pair> tmp2 = Base::compute_rand_perfect_hdvf(verbose) ;
#ifdef DEBUG_HDVF_DUALITY
    std::cout << tmp2.size() << " cells paired" << std::endl ;
#endif
    _critical_L_K = psc_flag(CRITICAL) ;

    // Return the vector of paired cells
    tmp.insert(tmp.end(), tmp2.begin(), tmp2.end());
    return tmp;
}

// Compute Alexander isomorphism (A pairing between critical cells of K / L-K)
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::compute_pairing_hdvf()
{
#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute pairing" << std::endl ;
#endif

    // Copy the HDVF before computing the pairing -> otherwise we loose it...
    Hdvf_duality<ChainComplex> hdvf_tmp(*this);

    if (!is_perfect_hdvf()) {
        std::cerr << "Cannot compute duality pairing: HDVFs over K or L-K not perfect" << std::endl;
        throw(std::runtime_error("Cannot compute duality pairing: HDVFs over K or L-K not perfect"));
    }

    // Create a full Sub_chain_complex_mask
    hdvf_tmp._subCC = Sub_chain_complex_mask<ChainComplex>(hdvf_tmp._L) ;
    hdvf_tmp._subCC.screen_matrices(this->_DD_col);

    std::vector<Cell_pair> pairing = hdvf_tmp.Base::compute_perfect_hdvf() ;
    for (Cell_pair p : pairing) {
        std::cout << p.sigma << " : " << _KCC.get_bit(p.dim, p.sigma) << " / " << p.tau << " : " << _KCC.get_bit(p.dim+1, p.tau) << std::endl;
    }
    return pairing ;
}

// Compute random Alexander isomorphism (A pairing between critical cells of K / L-K)
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_duality<ChainComplex>::compute_rand_pairing_hdvf()
{
    // Copy the HDVF before computing the pairing -> otherwise we loose it...
    Hdvf_duality<ChainComplex> hdvf_tmp(*this);

    if (!is_perfect_hdvf()) {
        std::cerr << "Cannot compute duality pairing: HDVFs over K or L-K not perfect" << std::endl;
        throw(std::runtime_error("Cannot compute duality pairing: HDVFs over K or L-K not perfect"));
    }

#ifdef DEBUG_HDVF_DUALITY
    std::cout << std::endl << "==== Compute pairing" << std::endl ;
#endif

    // Create a full Sub_chain_complex_mask
    hdvf_tmp._subCC = Sub_chain_complex_mask<ChainComplex>(hdvf_tmp._L) ;
    hdvf_tmp._subCC.screen_matrices(this->_DD_col);
    // If necessary, copy the HDVF before computing the pairing -> otherwise we loose it...
    std::vector<Cell_pair> pairing = hdvf_tmp.Base::compute_rand_perfect_hdvf() ;
    return pairing ;
}

// Method to get cells of _subCC with a given PSC_flag for each dimension
template<typename ChainComplex>
std::vector<std::vector<size_t> > Hdvf_duality<ChainComplex>::psc_flag (PSC_flag flag) const
{
    std::vector<std::vector<size_t> > res(_L.dimension()+1) ;
    for (int q=0; q<=_L.dimension(); ++q)
    {
        for (size_t i=0; i<_L.number_of_cells(q); ++i)
        {
            if (_subCC.get_bit(q, i) && (this->_flag.at(q).at(i) == flag))
                res.at(q).push_back(i) ;
        }
    }
    return res ;
}

// Method to get cells of _subCC with a given PSC_flag for a given dimension
template<typename ChainComplex>
std::vector<size_t> Hdvf_duality<ChainComplex>::psc_flag (PSC_flag flag, int q) const
{
    std::vector<size_t> res ;
    for (size_t i=0; i<this->_K.number_of_cells(q); ++i)
    {
        if (_subCC.get_bit(q, i) && (this->_flag.at(q).at(i) == flag))
            res.push_back(i) ;
    }
    return res ;
}

// Save HDVF and reduction
template<typename ChainComplex>
std::ostream& Hdvf_duality<ChainComplex>::write_hdvf_reduction(std::ostream& out) const {
    // Write HDVF prefix type
    out << "#HDVF_duality" << std::endl;
    // Call parent method main code
    Base::write_hdvf_reduction_main(out);
    // Write duality data
    // ---- _KCC
    for (int q=0; q<=this->_K.dimension(); ++q) {
        out << _KCC.get_bitboard(q) << std::endl;
    }
    return out;
}

// Save HDVF and reduction
template<typename ChainComplex>
std::istream& Hdvf_duality<ChainComplex>::read_hdvf_reduction(std::istream& in) {
    // Load and check HDVF prefix
    // For Hdvf_core:       #HDVF_core
    // For Hdvf_persistence:       #HDVF_persistence
    // For Hdvf_duality:       #HDVF_duality
    std::string prefix;
    in >> prefix;
    if (prefix.compare("#HDVF_duality")) {
        std::cerr << "try to load a HDVF with incompatible prefix" << std::endl ;
        throw (std::runtime_error("try to load a HDVF with incompatible prefix"));
    }

    // Call parent method
    Hdvf_core<ChainComplex>::read_hdvf_reduction_main(in);
    // Read duality data
    // ---- _KCC
    // Init bitboards _KCC
    for (int q=0; q<=this->_K.dimension(); ++q) {
        OSM::Bitboard bb(this->_K.number_of_cells(q));
        in >> bb;
        _KCC.set_bitboard(bb,q);
    }
    // Restore _critical_K and _critical_L_K
    _subCC.set_full();
    _critical_K.clear();
    _critical_L_K.clear();
    _critical_K.resize(this->_K.dimension()+1);
    _critical_L_K.resize(this->_K.dimension()+1);
    for (int q=0; q<=this->_K.dimension(); ++q) {
        std::vector<size_t> criticals = this->psc_flaghd(CRITICAL,q);
        for (size_t cell : criticals) {
            if (_KCC.get_bit(q,cell)) // cell is critical in _K
                _critical_K.at(q).push_back(cell);
            else
                _critical_L_K.at(q).push_back(cell);
        }
    }
    _subCC = _KCC;
    return in;
}

} /* end namespace Homological_discrete_vector_field */
} /* end namespace CGAL */

#endif // CGAL_HDVF_HDVF_DUALITY_H
