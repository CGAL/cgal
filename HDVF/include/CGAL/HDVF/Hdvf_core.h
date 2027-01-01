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

#ifndef CGAL_HDVF_HDVF_CORE_H
#define CGAL_HDVF_HDVF_CORE_H

#include <CGAL/license/HDVF.h>

#include <vector>
#include <cassert>
#include <iostream>
#include <random>
#include <CGAL/OSM/OSM.h>
#include <CGAL/OSM/Bitboard.h>
#include <CGAL/OSM/Full_lu.h>
#include <CGAL/number_utils.h>

//#define DEBUG

namespace CGAL {
namespace Homological_discrete_vector_field {

/* \brief HDVF Enum for the label of cells. */
enum PSC_flag {
    PRIMARY,
    SECONDARY,
    CRITICAL,
    NONE // For duality and persistence
};

/* \brief HDVF option (compute only reduced boundary). */
const int OPT_BND = 0b0001;
/* \brief HDVF option (compute only reduced boundary and f). */
const int OPT_F = 0b0010;
/* \brief HDVF option (compute only reduced boundary and g). */
const int OPT_G = 0b0100;
/* \brief HDVF option (compute full reduction). */
const int OPT_FULL = 0b1000;


/* \brief Structure to represent data for HDVF operations (pairs of cells).
 *
 * Cells are always sorted so that the dimension of `sigma` is lesser than the dimension of `tau`.
 */
struct Cell_pair {
    // Index of the first cell
    size_t sigma;
    // Index of the second cell
    size_t tau;
    // Dimension of cells: `dim`/`dim`+1 for A and R, `dim`/`dim` for other operations
    int dim;

    // Comparison operator
    inline bool operator==(const Cell_pair& pair2) const {
        return ((sigma==pair2.sigma) && (tau==pair2.tau) && (dim==pair2.dim));
    }
};

/** \brief HDVF iterator mode (determines if `iterator` enumerates homology/cohomology generators or both).
 *
 * `Iterator mode` must be coherent with the HDVF computation option.
 */
enum Iterator_mode {
    IT_NONE = 0,
    HOMOLOGY = 0b0010,
    COHOMOLOGY = 0b0001,
    BOTH = 0b0011
};

/* \brief Overload of operator<< for Cell_pair type. */
inline std::ostream& operator<<(std::ostream &out, const std::vector<Cell_pair>& pairs) {
    for (const auto& pair : pairs) {
        out << "Sigma: " << pair.sigma << ", Tau: " << pair.tau << ", Dim: " << pair.dim << std::endl;
    }
    return out ;
}

/*!
 \ingroup PkgHDVFHDVFClasses

 The class `Hdvf_core` is the core implementation of homological discrete vector fields (HDVF for short). The ring of coefficients for homology computation must be a model of `IntegralDomainWithoutDivision`.

 An enumeration `PSC_flag` is defined in the `Homological_discrete_vector_field` namespace and the `Hdvf_core` class maps each cell to one of the flags (namely `PRIMARY`, `SECONDARY`, `CRITICAL`). The NONE `PSC_flag` is used in child classes (such as `Hdvf_duality`) when computing relative homology on a sub-complex.
 The `PSC_flag` of each cell is stored in an appropriate structure and getters are provided to access to this information.

 The `Hdvf_core` class stores the associated reduction in sparse matrices: row-major for \f$f\f$, and column-major for \f$g\f$, \f$h\f$ and \f$\partial'\f$. Getters are provided to access this information. However, according to the chosen HDVF computation option (`OPT_BND`, `OPT_F`, `OPT_G`, `OPT_FULL`) the reduction can be computed only partially (and thus faster).

 The class provides perfect HDVF construction operations: `compute_perfect_hdvf()` and `compute_rand_perfect_hdvf()`, which build perfect HDVFs by pairing iteratively critical cells through the `A()` operation.

 If the user wishes to build an HDVF using other criteria, several `find_pair_A()` functions are provided (searching for valid pairs of cells for `A`respecting various constraints). The `A` operation can be applied to any pair returned by these functions.

 Homology/cohomology generators are actually algebraic objects, namely chains. Methods `homology_chain()` and `cohomology_chain()` return the homology and cohomology generator chain associated to a given critical cell. VTK export functions output all the cells of such chains with non zero coefficients.


 \cgalModels{HDVF}

 \tparam ChainComplex a model of the `AbstractChainComplex` concept, providing the type of abstract chain complex used.
 */


template<typename ChainComplex>
class Hdvf_core {
public:
    /*! \brief Type of the underlying chain complex. */
    typedef ChainComplex Chain_complex;

    /*! \brief Type of coefficients used to compute homology. */
    typedef typename ChainComplex::Coefficient_ring Coefficient_ring;

    /*! \brief Type of sparse matrix structure used to compute homology. */
    typedef typename ChainComplex::Sparse_matrix_structure Sparse_matrix_structure;

/** \brief Template type of underlying sparse chains. */
    template <typename CR, int SF>
    using Sparse_chain_base = typename Sparse_matrix_structure::template Sparse_chain_type<CR, SF>;

    /** \brief Template type of underlying sparse matrices. */
    template <typename CR, int SF>
    using Sparse_matrix_base = typename Sparse_matrix_structure::template Sparse_matrix_type<CR, SF>;

    /*!
     Type of column-major chains
     */
    typedef Sparse_chain_base<Coefficient_ring, CGAL::OSM::COLUMN> Column_chain;

    /*!
     Type of row-major chains
     */
    typedef Sparse_chain_base<Coefficient_ring, CGAL::OSM::ROW> Row_chain;

    /*!
     Type of column-major sparse matrices
     */
    typedef Sparse_matrix_base<Coefficient_ring, CGAL::OSM::COLUMN> Column_matrix;

    /*!
     Type of row-major sparse matrices
     */
    typedef Sparse_matrix_base<Coefficient_ring, CGAL::OSM::ROW> Row_matrix;

    /*! \brief Hole information returned by  iterator.
     *
     * Information comprises:
     * - `cell_index` index of the critical cell.
     * - `dimension` dimension of the critical cell.
     * - `homology_chain`, `cohomology_chain` associated homology and/or cohomolgy generators.
     */
    struct Hole_information{
        size_t cell_index; // Index of the critical cell
        int dimension; // Dimension of the critical cell
        Column_chain homology_chain, cohomology_chain; // Homology and cohomology generators
    };

protected:
    /* \brief Flags of the cells.
     * _flag.at(q) contains the flags of cells of dimension q
     */
    std::vector<std::vector<PSC_flag>> _flag;
    /* \brief Number of `PRIMARY` cells. */
    std::vector<size_t> _nb_P;
    /* \brief Number of `SECONDARY` cells. */
    std::vector<size_t> _nb_S;
    /* \brief Number of `CRITICAL` cells. */
    std::vector<size_t> _nb_C;
    /* \brief Row matrices for f. */
    std::vector<Row_matrix> _F_row;
    /* \brief Column matrices for g. */
    std::vector<Column_matrix> _G_col;
    /* \brief Column matrices for h. */
    std::vector<Column_matrix> _H_col;
    /* \brief Column matrices for reduced boundary. */
    std::vector<Column_matrix> _DD_col;

    /* \brief Reference to the underlying complex. */
    const ChainComplex& _K;

    /* \brief Hdvf_core options for computation (computation of partial reduction). */
    int _hdvf_opt;

    /* \brief Restriction of HDVF computation to a single dimension. */
    int _dimension_restriction;
    int _min_dimension;
    int _max_dimension;

public:
    const static int hdvf_id = 0;

    /* \brief Returns the dimension of Hdvf computation.
     *
     * If HDVF computation is full, returns -1; otherwise, returns the dimension along which the HDVF is computed.
     */
    inline int dimension_restriction() const { return _dimension_restriction; }

    /* \brief Changes the dimension of Hdvf computation.
     *
     * Set -1 for full computation, and a positive value lower than the complex dimension for a computation restricted to dimension `dimension`.
     *
     * \param dimension Dimension along which the computation is restricted (-1 for full computation).
     */
    inline void dimension_restriction(int dimension) {
        if ((dimension>=-1) && (dimension <= _K.dimension())) {
            // Update dimension restriction
            _dimension_restriction = dimension;
            // Update _min_dimension and _max_dimension accordingly
            if (_dimension_restriction == -1) {
                _min_dimension = 0;
                _max_dimension = _K.dimension();
            }
            else
                _min_dimension = _max_dimension = _dimension_restriction;
            // Get necessary boundary matrices
            int _min_dim, _max_dim;
            if (_dimension_restriction==-1) {
                _min_dim = 0;
                _max_dim = _K.dimension();
            }
            else {
                if (_min_dimension > 0)
                    _min_dim =  _min_dimension-1;
                else
                    _min_dim = 0;

                if (_max_dimension < _K.dimension())
                    _max_dim = _max_dimension+1;
                else
                    _max_dim = _K.dimension();
            };

            for (int q = _min_dim; q <= _max_dim; ++q) {
                if (_DD_col.at(q).is_empty())
                    _DD_col.at(q) = _K.boundary_matrix(q);
            }
        }
        else {
            std::cerr << "dimension_restriction () error, provided incoherent argument " << dimension << std::endl;
        }
    }

public:
    /**
     * \brief Constructor from a chain complex.
     *
     * Builds an "empty" HDVF_core associated to K (with all cells critical). By default, the HDVF option is set to OPT_FULL (full reduction computed).
     *
     * \param K A chain complex (a model of `AbstractChainComplex`)
     * \param hdvf_opt Option for HDVF computation (`OPT_BND`, `OPT_F`, `OPT_G` or `OPT_FULL`)
     * \param dimension_restriction Determines if perfect HDVFs are computed along any dimensions (if `dimension_restriction` is -1) or a single dimension (specified by `dimension_restrictions`)
     *
     * \exception Empty_complex If the complex `K` is empty, raises a `%std::runtime_error`.
     */
    Hdvf_core(const ChainComplex& K, int hdvf_opt = OPT_FULL, int dimension_restriction = -1) ;

    /**
     * \brief Copy constructor.
     */
    Hdvf_core(const Hdvf_core& hdvf) : _flag(hdvf._flag), _nb_P(hdvf._nb_P), _nb_S(hdvf._nb_S), _nb_C(hdvf._nb_C), _F_row(hdvf._F_row), _G_col(hdvf._G_col), _H_col(hdvf._H_col), _DD_col(hdvf._DD_col), _K(hdvf._K), _hdvf_opt(hdvf._hdvf_opt), _dimension_restriction(hdvf._dimension_restriction), _min_dimension(hdvf._min_dimension), _max_dimension(hdvf._max_dimension) { }

    /**
     * \brief Affectation operator.
     *
     * \exception Invalid_underlying_complex If `hdvf` does not share the same underlying complex, raises a `%std::runtime_error`.
     */
    Hdvf_core& operator=(const Hdvf_core& hdvf) {
        if (_K.id() != hdvf._K.id()) {
            throw std::runtime_error("Affectation of Hdvf_core only over the same complex");
        }
        _flag = hdvf._flag;
        _nb_P = hdvf._nb_P;
        _nb_S = hdvf._nb_S;
        _nb_C = hdvf._nb_C;
        _F_row = hdvf._F_row;
        _G_col = hdvf._G_col;
        _H_col = hdvf._H_col;
        _DD_col = hdvf._DD_col;
        _hdvf_opt = hdvf._hdvf_opt;
        _dimension_restriction = hdvf._dimension_restriction;
        _min_dimension = hdvf._min_dimension;
        _max_dimension = hdvf._max_dimension;
        return *this;
    }

    /** \brief Constructor from the PRIMARY/SECONDARY/CRITICAL labels.
     *
     * If `with_build_reduction` is `false` check the combinatorial coherence of labels. If `with_build_reduction` is `true` checks that labels describe a valid HDVF (ie. \f$\partial(S)\_P\f$ is invertible).
     *
     * \param K A chain complex (a model of `AbstractChainComplex`)
     * \param flags Vector of PSC labels along each dimensions.
     * \param with_build_reduction If `false`, loads labels without building the reduction, if `true` builds the reduction (\f$\mathscr O(n^3)\f$).
     * \param hdvf_opt Option for HDVF computation (`OPT_BND`, `OPT_F`, `OPT_G` or `OPT_FULL`)
     * \param dimension_restriction Determines if perfect HDVFs are computed along any dimensions (if `dimension_restriction` is -1) or a single dimension (specified by `dimension_restrictions`)
     *
     *  \exception If the flags provided are incoherent (or do not define an HDVF), raises a `%std::invalid_argument`.
     */
    Hdvf_core(const ChainComplex& K, const std::vector<std::vector<PSC_flag> >& flags, bool with_build_reduction = false, int hdvf_opt = OPT_FULL, int dimension_restriction = -1) : _flag(flags), _K(K), _hdvf_opt(hdvf_opt), _dimension_restriction(dimension_restriction) {
        _nb_P.resize(_K.dimension()+1);
        _nb_S.resize(_K.dimension()+1);
        _nb_C.resize(_K.dimension()+1);
        // Compute the number of cells of each flag in any dimension
        for (int q=0; q<=_K.dimension(); ++q) {
            for (PSC_flag flag : _flag.at(q)) {
                if (flag == PRIMARY) ++_nb_P.at(q);
                else if (flag == SECONDARY) ++_nb_S.at(q);
                else ++_nb_C.at(q);
            }
        }
        // Check the combinatorial coherence of flags
        if (!combinatorially_coherent()) {
            std::cerr << "flags provided are not combinatorially coherent" << std::endl;
            throw std::invalid_argument("flags provided are not combinatorially coherent");
        }

        // Build the reduction
        if (with_build_reduction) {
            build_reduction();
        }
    }

    /*
     * \brief Destructor. */
    ~Hdvf_core() { }

protected:
    template<typename MatrixType>
    struct Sub_matrix_data {
        MatrixType matrix;
        std::vector<size_t> basis_rows, basis_cols;
        std::unordered_map<size_t, size_t> map_rows, map_cols;
        void print() {
            std::cout << "rows basis: " << std::endl;
            for (size_t i=0; i<basis_rows.size(); ++i)
                std::cout << i << " -> " << basis_rows.at(i) << " -> " << map_rows.at(basis_rows.at(i)) << std::endl;
            std::cout << "cols basis: " << std::endl;
            for (size_t i=0; i<basis_cols.size(); ++i)
                std::cout << i << " -> " << basis_cols.at(i) << " -> " << map_cols.at(basis_cols.at(i)) << std::endl;
        }
    };

    // Extract M(flag_cols)|flag_rows (dimension q_row, q_col for rows and cols respectively)
    // Row version
    Sub_matrix_data<Sparse_matrix_base<Coefficient_ring, OSM::ROW> > extract_sub(const Sparse_matrix_base<Coefficient_ring, OSM::ROW>& M, int q_rows, int q_cols, PSC_flag flag_rows, PSC_flag flag_cols) {
        using Matrix_type = Sparse_matrix_base<Coefficient_ring, OSM::ROW>;
        using Chain_type = Sparse_chain_base<Coefficient_ring, OSM::ROW>;
        using Sub_data_type = Sub_matrix_data<Matrix_type>;
        // Create the sub matrix
        Matrix_type res(number_of_cells_by_flag(flag_rows, q_rows), number_of_cells_by_flag(flag_cols, q_cols));
        Sub_data_type sub;
        sub.basis_rows.resize(number_of_cells_by_flag(flag_rows, q_rows));
        sub.basis_cols.resize(number_of_cells_by_flag(flag_cols, q_cols));
        sub.matrix = Matrix_type(number_of_cells_by_flag(flag_rows, q_rows), number_of_cells_by_flag(flag_cols, q_cols));
        // Extract the bases
        size_t i(0), j(0);
        for (size_t k=0; k<_flag.at(q_rows).size(); ++k) {
            if (_flag.at(q_rows).at(k) == flag_rows) {
                sub.basis_rows.at(i) = k;
                sub.map_rows[k]=i++;
            }
        }
        assert(i == number_of_cells_by_flag(flag_rows, q_rows));
        for (size_t k=0; k<_flag.at(q_cols).size(); ++k) {
            if (_flag.at(q_cols).at(k) == flag_cols) {
                sub.basis_cols.at(j) = k;
                sub.map_cols[k]=j++;
            }
        }
        assert(j == number_of_cells_by_flag(flag_cols, q_cols));
        // extract sub matrix
        for (typename OSM::Bitboard::iterator it = M.begin(); it != M.end(); ++it) {
            if (_flag.at(q_rows).at(*it) == flag_rows) { // the row has the right flag
                const size_t i(sub.map_rows(*it));
                // Add the sub_row (with flag flag_cols) to the sub matrix at row i
                const Chain_type& row(OSM::cget_row(M, *it));
                for (typename Chain_type::const_iterator it_row = row.cbegin(); it_row != row.end(); ++it_row) {
                    const size_t k(it_row->first);
                    if (_flag.at(q_cols).at(k) == flag_cols) { // extract the element
                        const size_t j(sub.map_cols.at(k));
                        OSM::set_coefficient(sub.matrix, i, j, it_row->second);
                    }
                }
            }
        }
        return sub;
    }
    // Column version
    Sub_matrix_data<Sparse_matrix_base<Coefficient_ring, OSM::COLUMN> > extract_sub(const Sparse_matrix_base<Coefficient_ring, OSM::COLUMN>& M, int q_rows, int q_cols, PSC_flag flag_rows, PSC_flag flag_cols) {
        using Matrix_type = Sparse_matrix_base<Coefficient_ring, OSM::COLUMN>;
        using Chain_type = Sparse_chain_base<Coefficient_ring, OSM::COLUMN>;
        using Sub_data_type = Sub_matrix_data<Matrix_type>;
        // Create the sub matrix
        Matrix_type res(number_of_cells_by_flag(flag_rows, q_rows), number_of_cells_by_flag(flag_cols, q_cols));
        Sub_data_type sub;
        sub.basis_rows.resize(number_of_cells_by_flag(flag_rows, q_rows));
        sub.basis_cols.resize(number_of_cells_by_flag(flag_cols, q_cols));
        sub.matrix = Matrix_type(number_of_cells_by_flag(flag_rows, q_rows), number_of_cells_by_flag(flag_cols, q_cols));
        // Extract the bases
        size_t i(0), j(0);
        for (size_t k=0; k<_flag.at(q_rows).size(); ++k) {
            if (_flag.at(q_rows).at(k) == flag_rows) {
                sub.basis_rows.at(i) = k;
                sub.map_rows[k]=i++;
            }
        }
        assert(i == number_of_cells_by_flag(flag_rows, q_rows));
        for (size_t k=0; k<_flag.at(q_cols).size(); ++k) {
            if (_flag.at(q_cols).at(k) == flag_cols) {
                sub.basis_cols.at(j) = k;
                sub.map_cols[k]=j++;
            }
        }
        assert(j == number_of_cells_by_flag(flag_cols, q_cols));
        // extract sub matrix
        for (typename OSM::Bitboard::iterator it = M.begin(); it != M.end(); ++it) {
            if (_flag.at(q_cols).at(*it) == flag_cols) { // the column has the right flag
                const size_t j(sub.map_cols.at(*it));
                // Add the sub_cols (with flag flag_rows) to the sub matrix at column j
                const Chain_type& col(OSM::cget_column(M, *it));
                for (typename Chain_type::const_iterator it_col = col.cbegin(); it_col != col.end(); ++it_col) {
                    const size_t k(it_col->first);
                    if (_flag.at(q_rows).at(k) == flag_rows) { // extract the element
                        const size_t i(sub.map_rows.at(k));
                        OSM::set_coefficient(sub.matrix, i, j, it_col->second);
                    }
                }
            }
        }
        return sub;
    }

    // Fill a submatrix of M
    template <typename MatrixType>
    void fill_sub(MatrixType& M, const Sub_matrix_data<MatrixType>& sub) {
        // visit the sub matrix and copy corresponding coefficients (to the right indices)
        // set all coefficients (to empty required coefficients)
        for (size_t i=0; i<sub.matrix.dimensions().first; ++i) {
            for (size_t j=0; j<sub.matrix.dimensions().second; ++j) {
                OSM::set_coefficient(M, sub.basis_rows.at(i), sub.basis_cols.at(j), OSM::get_coefficient(sub.matrix, i, j));
            }
        }
    }

    template <typename MatrixType>
    void restrict_matrix(MatrixType& M, int q_rows, int q_cols, PSC_flag flag_rows, PSC_flag flag_cols) {
        using Matrix_type = MatrixType;
        using Chain_type = typename Matrix_type::Matrix_chain;
        PSC_flag flag1(flag_cols), flag2(flag_rows);
        int q1(q_cols), q2(q_rows);
        if (M.storage_format() == OSM::ROW) {
            flag1 = flag_rows;
            flag2 = flag_cols;
            q1 = q_rows;
            q2 = q_cols;
        }

        // Visit first dimension, remove chains with the wrong flag and visit others
        for(typename OSM::Bitboard::iterator it1 = M.begin(); it1 != M.end(); ++it1) {
            if (_flag.at(q1).at(*it1) == flag1) { // Visit
                const Chain_type chain(M.chain(*it1));
                for(typename Chain_type::const_iterator it2 = chain.cbegin(); it2 != chain.cend(); ++it2) {
                    if (_flag.at(q2).at(it2->first) != flag2) { // Delete coefficient
                        if (M.storage_format() == OSM::COLUMN)
                            OSM::remove_coefficient(M, it2->first, *it1);
                        else
                            OSM::remove_coefficient(M, *it1, it2->first);
                    }
                }
            }
            else { // Delete chain
                if (M.storage_format() == OSM::COLUMN)
                    OSM::remove_column(M, *it1);
                else
                    OSM::remove_row(M, *it1);
            }
        }
    }


    void build_reduction() {
        // Clean the reduction if exists
        init_internals();
        // Compute H_q
        for (int q=1; q<=_K.dimension(); ++q) {
            Sub_matrix_data<Column_matrix> sub(extract_sub(_K.boundary_matrix(q), q-1, q, PRIMARY, SECONDARY));
            OSM::Full_lu<Coefficient_ring, OSM::COLUMN, Sparse_matrix_structure> lu(sub.matrix);
            lu.compute();
            Sub_matrix_data<Column_matrix> sub2;
            sub2.matrix = lu.inverse();
            sub2.basis_rows = sub.basis_cols;
            sub2.basis_cols = sub.basis_rows;
            sub2.map_rows = sub.map_cols;
            sub2.map_cols = sub.map_rows;
            fill_sub(_H_col.at(q-1), sub2);
        }
        // Compute F_q
        for (int q=0; q<_K.dimension(); ++q) {
            if (_hdvf_opt & (OPT_FULL | OPT_F)) {
                Column_matrix dSC(_K.boundary_matrix(q+1));
                restrict_matrix(dSC, q, q+1, CRITICAL, SECONDARY);
                _F_row.at(q) = -dSC*_H_col.at(q);
            }
        }
        // Compute G_q, DD_q
        for (int q=1; q<=_K.dimension(); ++q) {
            Column_matrix dCP(_K.boundary_matrix(q));
            restrict_matrix(dCP, q-1, q, PRIMARY, CRITICAL);
            if (_hdvf_opt & (OPT_FULL | OPT_G))
                _G_col.at(q) = -_H_col.at(q-1)*dCP;

            Column_matrix dCC(_K.boundary_matrix(q));
            restrict_matrix(dCC, q-1, q, CRITICAL, CRITICAL);
            _DD_col.at(q) = dCC + _F_row.at(q-1)*dCP;
        }

    }

protected:
    /* \brief Check the "combinatorial" coherence of a HDVF \f$X(P,S,C)\f$.
     *
     * Checks if for any dimension, \f$|S_q| = |P_{q-1}|\f$.
     */
    bool combinatorially_coherent() {
        bool res((_nb_S.at(0) == 0) && (_nb_P.at(_K.dimension()) == 0));
        int q=1;
        while (res && (q<=_K.dimension())) {
            if (_nb_S.at(q) != _nb_P.at(q-1))
                res = false;
            ++q;
        }
        return res;
    }

public:
    /* \brief Checks if the pair of cells \f$(\gamma, \gamma')\f$, of dimensions q / q+1, is valid for A.
     *
     * The pair is valid if \f$\langle \mathrm d(\gamma),\gamma' \rangle\f$ is invertible.
     *
     * \param gamma Index of the first cell (dimension `q`).
     * \param gamma_prime Index of the second cell (dimension `q+1`).
     * \param q Lower dimension of cells.
     */

    bool is_valid_pair_for_A(size_t gamma, size_t gamma_prime, int q) {
        Coefficient_ring coef(OSM::get_coefficient(_DD_col.at(q+1),gamma, gamma_prime));
        return CGAL::is_invertible(coef);
    }

    /*
     * \brief Finds a valid Cell_pair of dimension q / q+1 for A.
     *
     * The function searches a pair of critical cells \f$(\gamma_1, \gamma2)\f$ of dimension q / q+1, valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ invertible). It returns the first valid pair found by iterators.
     *
     * If the dimension is incorrect (negative or larger than the dimension of the underlying complex), `found` is set to `false`.
     *
     * \param q Lower dimension of the pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    virtual Cell_pair find_pair_A(int q, bool &found) const;

    /*
     * \brief Finds a valid Cell_pair for A containing `gamma` (a cell of dimension `q`)
     *
     * The function searches a cell \f$\gamma'\f$ such that one of the following conditions holds:
     * - \f$\gamma'\f$ has dimension q+1 and \f$(\gamma, \gamma')\f$ is valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma'), \gamma \rangle\f$ invertible),
     * - \f$\gamma'\f$ has dimension q-1 and \f$(\gamma', \gamma)\f$ is valid for A (ie.\ such that \f$\langle \partial_{q}(\gamma), \gamma' \rangle\f$ invertible).
     *
     * If the dimension is incorrect (negative or larger than the dimension of the underlying complex), `found` is set to `false`. If the cell index is incorrect (larger than the number of cells in the dimension), `found` is set to `false`.
     *
     * \param q Dimension of the cell `gamma`.
     * \param gamma Index of a cell to pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    virtual Cell_pair find_pair_A(int q, size_t gamma, bool &found) const;

    /*
     * \brief Finds *all* valid Cell_pair of dimension q / q+1 for A.
     *
     * The function searches all pairs of critical cells \f$(\gamma_1, \gamma2)\f$ of dimension q / q+1, valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ invertible).
     * It returns a vector of such pairs.
     *
     * If the dimension is incorrect (negative or larger than the dimension of the underlying complex), `found` is set to `false` and the function returns an empty vector.
     *
     * \param q Lower dimension of the pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    virtual std::vector<Cell_pair> find_pairs_A(int q, bool &found) const;

    /*
     * \brief Finds *all* valid Cell_pair for A containing `gamma` (a cell of dimension `q`)
     *
     * The function searches all `CRITICAL` cells \f$\gamma'\f$ such that one of the following conditions holds:
     * - \f$\gamma'\f$ has dimension q+1 and \f$(\gamma, \gamma')\f$ is valid for A (ie.\ such that \f$\langle \partial_{q+1}(\gamma'), \gamma \rangle\f$ invertible),
     * - \f$\gamma'\f$ has dimension q-1 and \f$(\gamma', \gamma)\f$ is valid for A (ie.\ such that \f$\langle \partial_{q}(\gamma), \gamma' \rangle\f$ invertible).
     * It returns a vector of such pairs.
     *
     * If the dimension is incorrect (negative or larger than the dimension of the underlying complex), `found` is set to `false`. If the cell index is incorrect (larger than the number of cells in the dimension), `found` is set to `false`. In both cases, the function returns an empty vector.
     *
     * \param q Dimension of the cell `gamma`.
     * \param gamma Index of a cell to pair.
     * \param found Reference to a %Boolean variable. The method sets `found` to `true` if a valid pair is found, `false` otherwise.
     */
    virtual std::vector<Cell_pair> find_pairs_A(int q, size_t gamma, bool &found) const;

    /*
     * \brief A operation: pairs critical cells.
     *
     * A pair of critical cells \f$(\gamma_1, \gamma_2)\f$ of respective dimension q and q+1 is valid for A if \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ is invertible. After the `A()` operation, \f$\gamma_1\f$ becomes `PRIMARY`, \f$\gamma_2\f$ becomes `SECONDARY`. The A method updates the reduction accordingly (in time \f$\mathcal O(n^2)\f$).
     *
     * \param gamma1 First cell of the pair (dimension `q`)
     * \param gamma2 Second cell of the pair (dimension `q+1`)
     * \param q Dimension of the pair
     */
    void A(size_t gamma1, size_t gamma2, int q);

    /*
     * \brief A operation (pairs critical cells).
     *
     * A pair of critical cells \f$(\gamma_1, \gamma_2)\f$ of respective dimension q and q+1 is valid for A if \f$\langle \partial_{q+1}(\gamma_2), \gamma_1 \rangle\f$ is invertible. After the `A()` operation, \f$\gamma_1\f$ becomes `PRIMARY`, \f$\gamma_2\f$ becomes `SECONDARY`. The A method updates the reduction accordingly (in time \f$\mathcal O(n^2)\f$).
     *
     * \param p Argument `Cell_pair` containing \f$\gamma_1\f$, \f$\gamma_2\f$ and the dimension of the pair.
     */
    void A(const Cell_pair& p) { A(p.sigma, p.tau, p.dim); }

    /*
     * \brief Computes a perfect HDVF.
     *
     * As long as valid pairs for A exist, the function selects the first available pair (returned by `find_pair_A`()) and applies the corresponding `A()` operation.
     * If the `IntegralDomainWithoutDivision` of coefficients is a field, this operation always produces a perfect HDVF (ie.\ the reduced boundary is null and the reduction provides homology and cohomology information).
     * Otherwise the operation produces a maximal HDVF with a residual boundary matrix over critical cells.
     *
     * If the HDVF is initially not trivial (some cells have already been paired), the function completes it into a perfect HDVF.
     *
     * \param verbose If this parameter is `true`, all intermediate reductions are printed out.
     *
     * \return The vector of all `Cell_pair` paired with A.
     */
    std::vector<Cell_pair> compute_perfect_hdvf(bool verbose = false);

    /*
     * \brief Computes a random perfect HDVF.
     *
     * As long as valid pairs for A exist, the function selects a random pair (among pairs returned by `find_pairs_A()`) and applies the corresponding `A()` operation.
     * If the `IntegralDomainWithoutDivision` of coefficients is a field, this operation always produces a perfect HDVF (that  is the reduced boundary is null and the reduction provides homology and cohomology information).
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

    /*
     * \brief Tests if a HDVF is perfect.
     *
     * The function returns `true` if the HDVF is perfect, that is, if the reduced boundary matrix is null and `false` otherwise. The functions tests all dimensions if `dimension_restriction` is -1 (default value) and tests only dimension `dimension_restriction` otherwise.
     *
     *\param dimension_restriction If positive, restricts the test to a single dimension , if -1 is provided, all dimensions are tested, if -2 is provided (default) test is carried out according to the HDVF dimension restriction value.
     */
    bool is_perfect_hdvf(int dimension_restriction = -2) {
        bool res = true ;

        if (dimension_restriction == -2)
            dimension_restriction = _dimension_restriction;

        int q = (dimension_restriction==-1)?0:_min_dimension, max_dim = (dimension_restriction==-1)?_K.dimension():_max_dimension ;
        while ((q<=max_dim) && res) {
            res = res && _DD_col.at(q).is_null() ;
            ++q;
        }
        return res ;
    }

    // Hdvf_core getters

    /* \brief Gets the number of cells with a given flag in dimension `q`.
     *
     * \param flag `PSC_flag` tested.
     * \param q Dimension along which the number of cells is returned.
     */
    size_t number_of_cells_by_flag(PSC_flag flag, int q) const {
        if (flag == PRIMARY) return _nb_P.at(q);
        else if (flag == SECONDARY) return _nb_S.at(q);
        else return _nb_C.at(q);
    }

    // !!! Why should it be virtual for duality?????
    /*
     * \brief Gets cells with a given `PSC_flag` in any dimension.
     *
     * The function returns a vector containing, for each dimension, the vector of cells with a given `PSC_flag`. Indices are sorted by increasing value.
     *
     * \param flag PSC_flag to select.
     */
    virtual std::vector<std::vector<size_t> > psc_flag (PSC_flag flag) const ;

    /*
     * \brief Gets cells with a given `PSC_flag` in dimension `q`.
     *
     * The function returns the vector of cells of dimension `q` with a given `PSC_flag`. Indices are sorted by increasing value.
     *
     * \param flag PSC_flag to select.
     * \param q Dimension visited.
     */
    virtual std::vector<size_t> psc_flag (PSC_flag flag, int q) const ;

    /*
     * \brief Gets the`PSC_flag` of all cells in dimension `q`.
     *
     * The function returns the vector of `PSC_flag` of cells of dimension `q`.
     *
     * \param q Dimension visited.
     */
    virtual const std::vector<PSC_flag>& psc_flags (int q) const { return _flag.at(q); }

    /*
     * \brief Gets the`PSC_flag` of all cells.
     *
     * The function returns a vector which qth element contains the vector of `PSC_flag` of cells of dimension `q`.
     */
    virtual const std::vector<std::vector<PSC_flag> >& psc_flags () const { return _flag; }

    /*!
     * \brief Gets the PSC_flag of the cell `tau` in dimension `q`.
     *
     * \param tau Index of the cell.
     * \param q Dimension of the cell.
     */
    PSC_flag psc_flag (size_t tau, int q) const { return _flag.at(q).at(tau); }

    /*
     * \brief Gets HDVF computation option.
     */
    int hdvf_opts () const { return _hdvf_opt ; }

    /*
     * \brief Gets the row-major matrix of \f$f\f$ (from the reduction associated to the HDVF).
     */
    const Row_matrix& matrix_f (int q) const { return _F_row.at(q); }

    /*
     * \brief Gets the column-major matrix of \f$g\f$ (from the reduction associated to the HDVF).
     */
    const Column_matrix& matrix_g (int q) const { return _G_col.at(q); }

    /*
     * \brief Gets the column-major matrix of \f$h\f$ (from the reduction associated to the HDVF).
     */
    const Column_matrix& matrix_h (int q) const { return _H_col.at(q); }

    /*
     * \brief Gets the column-major matrix of \f$\partial'\f$, reduced boundary operator (from the reduction associated to the HDVF).
     */
    const Column_matrix& matrix_dd (int q) const { return _DD_col.at(q); }

    /*
     \brief Gets a constant reference over the underlying chain complex.
     */
    const Chain_complex& complex () const { return _K; }

    /*
     * \brief Writes the PSC flags of cells along each dimension.
     *
     * If `dimension_restriction` is -1, writes flags in any dimensions. If `dimension_restriction` is positive, restricts output to `dimension_restriction`. If `dimension_restriction` is -2 (default value), uses the HDVF dimension restriction value.
     *
     * \param out Output stream (by default, writes the complex to `std::cout`).
     * \param dimension_restriction If positive, restricts the output to a single dimension, if -1, outputs reductions in any dimensions, if -2 (default value) uses the HDVF dimension restriction value.
     */
    std::ostream& write_flags(std::ostream &out = std::cout, int dimension_restriction = -2) const {
        if (dimension_restriction == -2)
            dimension_restriction = _dimension_restriction;

        int min_dim = (dimension_restriction==-1)?0:_min_dimension;
        int max_dim = (dimension_restriction==-1)?_K.dimension():_max_dimension;
        // Print PSC
        out << "----- flags of cells:" << std::endl;
        for (int q = min_dim; q <= max_dim; ++q) {
            out << "--- dim " << q << std::endl;
            for (size_t i = 0; i < _K.number_of_cells(q); ++i) {
                const int flag(_flag.at(q).at(i)) ;
                if (flag == PRIMARY)
                    out << i << " -> P" << std::endl ;
                else if (flag == SECONDARY)
                    out << i << " -> S" << std::endl ;
                else
                    out << i << " -> C" << std::endl ;
            }
            out << std::endl;
        }
        return out;
    }

    /*
     * \brief Writes the matrices of the reduction.
     *
     * Writes the matrices of the reduction (that is \f$f\f$, \f$g\f$, \f$h\f$, \f$\partial'\f$ the reduced boundary).
     *
     * If `dimension_restriction` is -1, writes matrices in any dimensions. If `dimension_restriction` is positive, restricts output to `dimension_restriction`. If `dimension_restriction` is -2 (default value), uses the HDVF dimension restriction value.
     *
     * \param out Output stream (by default, writes the complex to `std::cout`).
     * \param dimension_restriction If positive, restricts the output to a single dimension, if -1, outputs matrices in any dimensions, if -2 (default value) uses the HDVF dimension restriction value.
     */
    std::ostream& write_matrices(std::ostream &out = std::cout, int dimension_restriction = -2) const;

    /*
     * \brief Writes the homology and cohomology reduction information.
     *
     * Writes \f$f^*\f$, \f$g\f$ \f$\partial'\f$ the reduced boundary over each critical cell.
     *
     * If `dimension_restriction` is -1, writes the reduction in any dimensions. If `dimension_restriction` is positive, restricts output to `dimension_restriction`. If `dimension_restriction` is -2 (default value), uses the HDVF dimension restriction value.
     *
     * \param out Output stream (by default, writes the complex to `std::cout`).
     * \param dimension_restriction If positive, restricts the output to a single dimension, if -1, outputs reductions in any dimensions, if -2 (default value) uses the HDVF dimension restriction value.
     */
    std::ostream& write_reduction(std::ostream &out = std::cout, int dimension_restriction = -2) const;


    /*
     * \brief Exports primary/secondary/critical integers encoding labels (in particular for vtk export)
     *
     * The method exports the labels of cells.
     *
     * If `dimension_restriction` is -1, exports the labels of cells in any dimensions. If `dimension_restriction` is positive, exports only flags of dimension `dimension_restriction` (cells of other dimensions are labeled as 2 for`NONE`  flag). If `dimension_restriction` is -2 (default value), uses the HDVF dimension restriction value.
     *
     * \return A vector containing, for each dimension, the vector of labels by cell index.
     *
     * \param dimension_restriction If positive, restricts the output to a single dimension, if -1, outputs labels in any dimensions, if -2 (default value) uses the HDVF dimension restriction value.
     */
    virtual std::vector<std::vector<int> > psc_labels (int dimension_restriction = -2) const {
        if (dimension_restriction == -2)
            dimension_restriction = _dimension_restriction;

        std::vector<std::vector<int> > labels(_K.dimension()+1) ;
        for (int q=0; q<=_K.dimension(); ++q) {
            for (size_t i = 0; i<_K.number_of_cells(q); ++i) {
                if ((dimension_restriction==-1) || (q==dimension_restriction)) {
                    if (_flag.at(q).at(i) == PRIMARY)
                        labels.at(q).push_back(-1) ;
                    else if (_flag.at(q).at(i) == SECONDARY)
                        labels.at(q).push_back(1) ;
                    else if (_flag.at(q).at(i) == CRITICAL)
                        labels.at(q).push_back(0) ;
                    else // NONE
                        labels.at(q).push_back(2) ;
                }
                else
                    labels.at(q).push_back(2) ;
            }
        }
        return labels ;
    }

    /*
     * \brief Gets homology generators associated to `cell` (critical cell) of dimension  `q` (used by vtk export).
     *
     * The method exports the chain \f$g(\sigma)\f$ for \f$\sigma\f$ the cell of index `cell_index` and dimension `q`.
     *
     * \return A column-major chain.
     */
    virtual Column_chain homology_chain (size_t cell_index, int q) const {
        if ((q<0) || (q>_K.dimension()))
            throw "Error : homology_chain with dim out of range" ;
        if (_hdvf_opt & (OPT_FULL | OPT_G)) {
            Column_chain g_cell(OSM::get_column(_G_col.at(q), cell_index)) ;
            // Add 1 to the cell
            g_cell.set_coefficient(cell_index, 1) ;
            return g_cell ;
        }
        else
            throw "Error : trying to export g_chain without proper Hdvf_core option" ;
    }

    /*
     * \brief Gets cohomology generators associated to `cell_index` (critical cell) of dimension  `q` (used by vtk export).
     *
     * The method exports the chain \f$f^\star(\sigma)\f$ for \f$\sigma\f$ the cell of index `cell_index` and dimension `q`.
     *
     * \param cell_index Index of the (critical) cell.
     * \param dim Dimension of the (critical) cell.
     *
     * \return A column-major chain.
     */
    virtual Column_chain cohomology_chain (size_t cell_index, int dim) const {
        if ((dim<0) || (dim>_K.dimension()))
            throw "Error : cohomology_chain with dim out of range" ;
        if (_hdvf_opt & (OPT_FULL | OPT_F)) {
            Row_chain fstar_cell(OSM::get_row(_F_row.at(dim), cell_index)) ;
            // Add 1 to the cell
            fstar_cell.set_coefficient(cell_index, 1) ;

            return fstar_cell.transpose() ;

        }
        else
            throw "Error : trying to export fstar_chain without proper Hdvf_core option" ;
    }

protected:
    /* \brief Main code for saving a HDVF_core (except prefix)
     */
    std::ostream& write_hdvf_reduction_main(std::ostream& out) const ;

public:

    /*
     * \brief Writes a HDVF together with the associated reduction (f, g, h, d matrices)
     *
     * Exports a HDVF to a stream in `hdvf` file format (a simple text file format, see for a specification).
     *
     * \param out Output stream.
     */
    std::ostream& write_hdvf_reduction(std::ostream& out) const ;

    /*
     * \brief Writes a HDVF together with the associated reduction to a file (f, g, h, d matrices).
     *
     * Exports a HDVF to a file in `hdvf` file format (a simple text file format, see for a specification).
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

protected:
    /* \brief Main code for reading a HDVF_core (except prefix)
     */
    std::istream& read_hdvf_reduction_main(std::istream& in_stream);

public:

    /*
     * \brief Reads a HDVF together with the associated reduction (f, g, h, d matrices)
     *
     * Loads a HDVF and its reduction from a stream in `hdvf` file format, a simple text file format (see for a specification).
     * \warning The underlying complex is not stored in the file!
     *
     * \param in_stream Input stream.
     *
     * \exception Incompatible_prefix If the prefix of the stored HDVF is not 'HDVF_core' raises a `%std::runtime_error`.
     *
     * \exception Incompatible_type If the type of the stored HDVF is not 0 (HDVF and reduction storage) raises a `%std::runtime_error`.
     *
     * \exception Incompatible_dimension If the dimension of the HDVF stored does not match the dimension of the underlying complex, raises a `%std::runtime_error`.
     *
     * \exception Incoherent_number_of_cells If the number of cells loaded in a given dimension does not match that of the underlying complex, raises a `%std::runtime_error`.
     */
    std::istream& read_hdvf_reduction(std::istream& in_stream) ;

    /*
     * \brief Reads a HDVF together with the associated reduction from a file (f, g, h, d matrices)
     *
     * Loads a HDVF and its reduction from a file in `hdvf` file format, a simple text file format (see for a specification).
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

    /* \brief Compares the HDVF with another HDVF over the same underlying complex.
     *
     * \param other Other HDVF to compare.
     * \param full_compare Turns on "in depth" HDVF comparison (reduction matrices).
     */

    virtual bool compare(const Hdvf_core& other, bool full_compare = false) const {
        bool res;
        int d = _flag.size(), d_other = other._flag.size();
        res = (d == d_other);
        if (!res) {
            std::cerr <<"HDVF compare: dimensions differ" << std::endl;
            return false;
        }
        // Compare flags in each dimension
        for (int q=0; res && (q<_K.dimension()); ++q)
            res = res && (_flag.at(q) == other._flag.at(q)) ;
        if (!res) {
            std::cerr <<"HDVF compare: flags differ" << std::endl;
            return false;
        }

        // Check if full_compare is required
        if (!full_compare)
            return res;

        // ----- Only for full_compare
        // F
        if (_hdvf_opt & (OPT_FULL | OPT_F)) {
            for (int q=0; res && (q<_K.dimension()); ++q)
                res = res && (_F_row.at(q) == other._F_row.at(q));
            if (!res) {
                std::cerr <<"HDVF compare: F matrices differ" << std::endl;
                return false;
            }
        }
        // G
        if (_hdvf_opt & (OPT_FULL | OPT_G)) {
            for (int q=0; res && (q<_K.dimension()); ++q)
                res = res && (_G_col.at(q) == other._G_col.at(q));
            if (!res) {
                std::cerr <<"HDVF compare: G matrices differ" << std::endl;
                return false;
            }
        }
        // H
        for (int q=0; res && (q<_K.dimension()); ++q)
            res = res && (_H_col.at(q) == other._H_col.at(q));
        if (!res) {
            std::cerr <<"HDVF compare: H matrices differ" << std::endl;
            return false;
        }
        // DD
        for (int q=0; res && (q<_K.dimension()); ++q)
            res = res && (_DD_col.at(q) == other._DD_col.at(q));
        if (!res) {
            std::cerr <<"HDVF compare: DD matrices differ" << std::endl;
            return false;
        }
        return res;
    }

    /* \brief Comparison operator.
     *
     * Compares the HDVF with `other` HDVF (fast comparison testing only HDVF flags).
     */
    bool operator==(const Hdvf_core& other) {
        return compare(other, true);
    }

protected:
    /* \brief Project a chain onto a given PSC_flag
     * The methods cancels all the coefficients of the chain of dimension `q` that do not correspond to`PSC_flag`. This is actually an implementation of the projection operator onto the sub A-module generated by cells of PSC_flag `flag`.
     *
     * \param chain The chain projected.
     * \param flag The PSC_flag onto which the chain is projected.
     * \param q Dimension of the chain
     *
     * \result Returns a copy of `chain` where only coefficients of cells of PSC_flag `flag` are kept (all other coefficients are cancelled).
     */
    template<int StorageFormat>
    Sparse_chain_base<Coefficient_ring, StorageFormat> projection(const Sparse_chain_base<Coefficient_ring, StorageFormat>& chain, PSC_flag flag, int q) const {
        // Create a new chain to store the result
        // Better to initialize 'result' directly with the correct size and iterate over it
        Sparse_chain_base<Coefficient_ring, StorageFormat> result(chain);

        // Iterate over each element of the chain
        std::vector<size_t> tmp ;
        for (typename Sparse_chain_base<Coefficient_ring, StorageFormat>::const_iterator it = result.cbegin(); it != result.cend(); ++it) {
            size_t cell_index = it->first;
            Coefficient_ring value = it->second;

            // Check the PSC_flag of the corresponding cell
            if (_flag[q][cell_index] != flag) {
                // Mark for cancellation
                tmp.push_back(cell_index) ;

            }
        }
        // Cancel all coefficients of tmp
        result /= tmp ;
        return result;
    }

    /* \brief Display a text progress bar. */
    void progress_bar(size_t i, size_t n) {
        const size_t step(n>10?n/10:1) ; // TODO
        if ((i%step)==0) {
            const float percentage(float(i)/(n-1)) ;
            const char PBSTR[] = "||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||" ;
            const size_t PBWIDTH(60) ;
            size_t val = (size_t) (percentage * 100);
            size_t lpad = (size_t) (percentage * PBWIDTH);
            size_t rpad = PBWIDTH - lpad;
            printf("\r%3d%% [%.*s%*s]", val, lpad, PBSTR, rpad, "");
            fflush(stdout);
        }
        if (i==(n-1))
            std::cout << std::endl ;
    }

private:
    void init_internals() {
        int dim(_K.dimension());

        // Compute mminimum and maximum dimensions of computation according to the value of `_dimension_restriction`
        if ((_dimension_restriction < 0) || (_dimension_restriction > dim))
            _dimension_restriction = -1;
        if (_dimension_restriction == -1) {
            _min_dimension = 0;
            _max_dimension = dim;
        }
        else
            _min_dimension = _max_dimension = _dimension_restriction;

        // Resize the _DD_col vector to hold dim+1 elements
        _DD_col.resize(dim + 1);

        // Resize the _F_row vector to hold dim+1 elements
        if (_hdvf_opt & (OPT_FULL | OPT_F))
            _F_row.resize(dim + 1);

        // Resize the _G_col vector to hold dim+1 elements
        if (_hdvf_opt & (OPT_FULL | OPT_G))
            _G_col.resize(dim + 1);

        // Resize the _H_col vector to hold dim+1 elements
        if (_hdvf_opt & OPT_FULL)
            _H_col.resize(dim + 1);

        // Initialize matrices and counters

        for (int q = 0; q <= dim; q++) {
            // Initialize _F_row[q] as a row matrix with dimensions (dim(q) x dim(q))
            if (_hdvf_opt & (OPT_FULL | OPT_F))
                _F_row[q] = Row_matrix(_K.number_of_cells(q), _K.number_of_cells(q));

            // Initialize _G_col[q] as a column matrix with dimensions (dim(q) x dim(q))
            if (_hdvf_opt & (OPT_FULL | OPT_G))
                _G_col[q] = Column_matrix(_K.number_of_cells(q), _K.number_of_cells(q));

            // Initialize _H_col[q] as a column matrix with dimensions (dim(q+1) x dim(q))
            if (_hdvf_opt & OPT_FULL)
                _H_col[q] = Column_matrix(_K.number_of_cells(q + 1), _K.number_of_cells(q));
        }

        // Populate the DD matrices
        int tmp_min, tmp_max;
        if (_dimension_restriction==-1) {
            tmp_min = 0 ;
            tmp_max = dim;
        }
        else {
            if (_dimension_restriction > 0)
                tmp_min = _dimension_restriction-1 ;
            else
                tmp_min = 0;

            if (_dimension_restriction<dim)
                tmp_max = _dimension_restriction+1;
            else
                tmp_max = dim;
        }

        _DD_col.resize(_K.dimension()+1) ;
        for (int q=tmp_min; q<=tmp_max; ++q)
            _DD_col.at(q) = _K.boundary_matrix(q) ;
    }

private:
    static bool compatible_flags(const Iterator_mode& mode, int hdvf_opt) {
        if (mode == HOMOLOGY)
            return ((hdvf_opt == OPT_FULL) || (hdvf_opt == OPT_G));
        if (mode == COHOMOLOGY)
            return ((hdvf_opt == OPT_FULL) || (hdvf_opt == OPT_F));
        if (mode == BOTH)
            return (hdvf_opt == OPT_FULL);
        else
            return true;
    }
    
public:
    /*! \brief Iterator over homology/cohomology generators.
     *
     * Given a perfect HDVF, iterates over critical cells and associated homology/cohomlogy generators.
     */
    struct iterator
    {
        // Iterator tags
        using iterator_category = std::forward_iterator_tag;
        using difference_type   = std::ptrdiff_t;
        using value_type        = Hole_information;

        /*! \brief Iterator constructor
         *
         * \param hdvf Constant reference over the HDVF iterated.
         * \param dimension Dimension of iteration (if positive, iterate over a single dimension, if -1, iterate over all dimensions computed).
         * \param mode Iteration mode (iterate homology and/or cohomology generators). Default deduces the iteration mode from `hdvf` computation options.
         *
         * \exception Invalid_hdvf_options If computation options of the underlying `hdvf` are incompatible (no homology/cohomology generators computed), raises a `%std::runtime_error`
         */
        iterator(const Hdvf_core& hdvf, int dimension = -1, Iterator_mode mode = IT_NONE) : _i(0), _mode(mode), _hdvf(hdvf)
        {
            // Iteration mode
            if (_mode == 0) // Get mode from hdvf_opts
            {
                if (hdvf.hdvf_opts() == OPT_G)
                    _mode = HOMOLOGY;
                else if (hdvf.hdvf_opts() == OPT_F)
                    _mode = COHOMOLOGY;
                else if (hdvf.hdvf_opts() == OPT_FULL)
                    _mode = BOTH;
                else {
                    std::cerr << "Cannot iterate homology/cohomolgy generators: incompatible hdvf options" << std::endl;
                    throw std::runtime_error("Cannot iterate homology/cohomolgy generators: incompatible hdvf options");
                }
            }
            else { // Check the compatibility with HDVF options
                std::cout << "=== " << compatible_flags(_mode, hdvf.hdvf_opts()) << std::endl;
                if (!(compatible_flags(_mode, hdvf.hdvf_opts()))) { // _mode is incompatible with computed pieces of the reduction
                    std::cerr << "Cannot iterate homology/cohomolgy generators: incompatible hdvf options" << std::endl;
                    throw std::runtime_error("Cannot iterate homology/cohomolgy generators: incompatible hdvf options");
                }
            }

            // Dimension(s) and initialisation of criticals visited
            _criticals.resize(hdvf.complex().dimension()+1);
            if (dimension < 0)
            {
                for (int q = hdvf._min_dimension; q <= hdvf._max_dimension; ++q) {
                    _criticals[q] = hdvf.psc_flag(CRITICAL, q);
                }
                _dim = hdvf._min_dimension;
            }
            else {
                if ((dimension >= hdvf._min_dimension) && (dimension <= hdvf._max_dimension)) {
                    _criticals[dimension] = hdvf.psc_flag(CRITICAL, dimension);
                    _dim = dimension;
                }
                else
                    _dim = hdvf.complex().dimension()+1; // Past the end iterator
            }
        }

        // Operators
        /*! \brief Iterator dereference
         *
         * \returns A `Hole_information` structure containing all information related to the current  hole.
         */
        value_type operator*() const
        {
            value_type res ;
            const size_t sigma(_criticals.at(_dim).at(_i));
            res.cell_index = sigma;
            res.dimension = _dim;

            if (_mode & HOMOLOGY)
            {
                res.homology_chain = _hdvf.homology_chain(sigma, _dim);
            }
            if (_mode & COHOMOLOGY)
            {
                res.cohomology_chain = _hdvf.cohomology_chain(sigma, _dim);
            }
            return res ;
        }

        /**
         * \brief Prefix increment.
         *
         * \returns The reference to the current iterator.
         */
        iterator& operator++()
        {
            if (_dim <= _hdvf.complex().dimension()) {
                ++_i;
                if (_i >= _criticals.at(_dim).size()) {
                    _i = 0;
                    ++_dim;
                    // Skip dimensions without critical cells
                    while ((_dim <= _hdvf.complex().dimension()) && (_criticals.at(_dim).size() == 0))
                        ++_dim;
                }
            }
            return *this;
        }

        /**
         * \brief Postfix increment.
         * \returns The pre-increment iterator.
         */
        iterator operator++(int) { iterator tmp = *this; ++(*this); return tmp; }

        /**
         * \brief Equality check.
         * \returns `true` if  current critical cells are equal.
         */
        friend bool operator== (const iterator& a, const iterator& b) { return ((a._i == b._i) && (a._dim == b._dim)); };

        /**
         * \brief Inequality check.
         * \returns `true` if  current critical cells are different.
         */
        friend bool operator!= (const iterator& a, const iterator& b) { return ((a._i != b._i) || (a._dim != b._dim)); };

        /** \brief Returns iterator mode. */
        Iterator_mode mode () const { return _mode; }

    private:
        std::vector<std::vector<size_t>> _criticals; // Criticals to visit
        size_t _i; // Current index along _criticals in dimension _dim
        int _dim; // Current dimension visited
        Iterator_mode _mode; // HDVF_opt considered
        const Hdvf_core& _hdvf; // HDVF iterated
    };

    /**
     * \brief Iterator to the beginning of homology/cohomology generators.
     *
     * \param q If positive, the iterator visits only holes of dimension q, if negative (default), visits holes in any dimension computed (depending on dimension restriction)
     * \param mode Defines which information is returned by the iterator (HOMOLOGY, COHOMOLOGY or BOTH). This argument must be coherent with the HDVF option chosen for computation. By default, copies the current HDVF options.
     *
     * \returns The iterator to the first hole visited.
     */
    iterator begin(int q = -1, Iterator_mode mode = Iterator_mode(0)) const { return iterator(*this, q, mode) ; }

    /**
     * \brief Iterator past-the-end of homology/cohomology generators.
     *
     * \returns The past-the-end iterator of  persistent intervals.
     */
    iterator end() const { return iterator(*this, this->complex().dimension()+1, Iterator_mode(0)) ; }
};


// Constructor for the Hdvf_core class
template<typename ChainComplex>
Hdvf_core<ChainComplex>::Hdvf_core(const ChainComplex& K, int hdvf_opt, int dimension_restriction) : _K(K), _hdvf_opt(hdvf_opt), _dimension_restriction(dimension_restriction) {
    // Check if the complex is non empty
    size_t acc(K.number_of_cells(0));
    for (int q=1; q<K.dimension(); ++q)
        acc += K.number_of_cells(q);
    if (acc == 0) {
        std::cerr << "Empty complex, cannot compute HDVF_duality" << std::endl;
        throw(std::runtime_error("Empty complex, cannot compute HDVF_duality"));
    }

    // Get the dimension of the simplicial complex
    int dim = _K.dimension();

    init_internals();

    // Resize _flag and count vectors to hold dim+1 elements
    _flag.resize(dim + 1);
    _nb_P.resize(dim + 1);
    _nb_S.resize(dim + 1);
    _nb_C.resize(dim + 1);

    // Initialize the flags for each dimension to CRITICAL
    for (int q = 0; q <= dim; q++) {
        // Initialize the counters for PRIMARY, SECONDARY, and CRITICAL cells
        _nb_P[q] = 0;
        _nb_S[q] = 0;
        _nb_C[q] = _K.number_of_cells(q);
        _flag[q] = std::vector<PSC_flag>(_K.number_of_cells(q), CRITICAL);
    }
    //    std::cout << "------> End Hdvf_core creation" << std::endl ;
}

// Method to print the matrices
template<typename ChainComplex>
std::ostream& Hdvf_core<ChainComplex>::write_matrices(std::ostream& out, int dimension_restriction) const {
    if (dimension_restriction == -2)
        dimension_restriction = _dimension_restriction;

    int min_dim = (dimension_restriction==-1)?0:_min_dimension;
    int max_dim = (dimension_restriction==-1)?_K.dimension():_max_dimension;
    // Iterate through each dimension and print the corresponding matrices
    for (int q = min_dim; q <= max_dim; ++q) {
        out << "------- Dimension " << q << std::endl;

        out << "Matrices _DD_col:" << std::endl;
        out << _DD_col[q] << std::endl;

        if (_hdvf_opt & (OPT_FULL | OPT_F)) {
            out << "Matrices _F_row:" << std::endl;
            out << _F_row[q] << std::endl;
        }

        if (_hdvf_opt & (OPT_FULL | OPT_G)) {
            out << "Matrices _G_col:" << std::endl;
            out << _G_col[q] << std::endl;
        }

        if (_hdvf_opt & OPT_FULL) {
            out << "Matrices _H_col:" << std::endl;
            out << _H_col[q] << std::endl;
        }
    }
    return out ;
}


// Methods to find a pair of cells for A in dimension q
//  -> <d(cell2),cell1> = +- 1 with cell1, cell2 critical
// First version: returns a pair of dimensions q / q+1
// Second version: returns all the pairs containing sigma

// find a valid Cell_pair for A in dimension q
template<typename ChainComplex>
Cell_pair Hdvf_core<ChainComplex>::find_pair_A(int q, bool &found) const {
    found = false;
    Cell_pair p;

    if (! _K.is_valid_cell_dimension(q)) {
        std::cerr << "find_pair_A called with incoherent dimension " << q << std::endl;
        return p;
    }

    // Iterate through columns of _DD_col[q+1]
    for (OSM::Bitboard::iterator it_col = _DD_col[q+1].begin(); (it_col != _DD_col[q+1].end() && !found); ++it_col) {
        const Column_chain& col(OSM::cget_column(_DD_col[q+1], *it_col)) ;

        // Iterate through the entries of the column
        for (typename Column_chain::const_iterator it = col.begin(); (it != col.end() && !found); ++it) {
            if (CGAL::is_invertible(it->second)) {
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
Cell_pair Hdvf_core<ChainComplex>::find_pair_A(int q, size_t gamma, bool &found) const {
    found = false;
    Cell_pair p ;

    if (! _K.is_valid_cell(gamma, q)) {
        std::cerr << "find_pair_A called with incoherent cell " << std::endl;
        return p;
    }

    if (q>0) {
        // Search for a q-1 cell tau' such that <_d(tau),tau'> invertible
        const Column_chain& tmp2(OSM::cget_column(_DD_col.at(q), gamma)) ;
        for (typename Column_chain::const_iterator it = tmp2.cbegin(); (it != tmp2.cend() && !found); ++it) {
            if (CGAL::is_invertible(it->second)) {
                found = true ;
                p.sigma = it->first ;
                p.tau = gamma ;
                p.dim = q-1 ;
            }
        }
    }

    if (q < _K.dimension()) {
        // Search for a q+1 cell tau' such that <_d(tau'),tau> invertible, ie <_cod(tau),tau'> invertible
        Row_chain tmp(OSM::get_row(_DD_col.at(q+1), gamma)) ;
        for (typename Row_chain::const_iterator it = tmp.cbegin(); (it != tmp.cend() && !found); ++it) {
            if (CGAL::is_invertible(it->second)) {
                found = true ;
                p.sigma = gamma ;
                p.tau = it->first ;
                p.dim = q ;
            }
        }
    }
    return p;
}

// find all the valid PairCells for A in dimension q
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_core<ChainComplex>::find_pairs_A(int q, bool &found) const {
    std::vector<Cell_pair> pairs;
    found = false ;

    if (! _K.is_valid_cell_dimension(q)) {
        std::cerr << "find_pairs_A called with incoherent dimension " << q << std::endl;
        return pairs;
    }

    // Iterate through columns of _DD_col[q+1]
    for (OSM::Bitboard::iterator it_col = this->_DD_col[q+1].begin(); it_col != this->_DD_col[q+1].end(); ++it_col)
    {
        const Column_chain& col(OSM::cget_column(this->_DD_col[q+1], *it_col)) ;

        // Iterate through the entries of the column
        for (typename Column_chain::const_iterator it = col.begin(); it != col.end(); ++it) {
            if (CGAL::is_invertible(it->second)) {
                // If an entry with an invertible coefficient is found, set the pair and mark as found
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

// find all the valid Cell_pair containing gamma for A in dimension q
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_core<ChainComplex>::find_pairs_A(int q, size_t gamma, bool &found) const {
    found = false;
    std::vector<Cell_pair> pairs;

    if (! _K.is_valid_cell(gamma, q)) {
        std::cerr << "find_pairs_A called with incoherent cell " << std::endl;
        return pairs;
    }

    // Search for a q+1 cell tau' such that <_d(tau'),tau> invertible, ie <_cod(tau),tau'> invertible
    if (q < _K.dimension()) {
        Row_chain tmp(OSM::get_row(_DD_col.at(q+1), gamma)) ;
        for (typename Row_chain::const_iterator it = tmp.cbegin(); it != tmp.cend(); ++it) {
            if (CGAL::is_invertible(it->second)) {
                found = true ;
                Cell_pair p ;
                p.sigma = gamma ;
                p.tau = it->first ;
                p.dim = q ;
                pairs.push_back(p) ;
            }
        }
    }
    // Search for a q-1 cell tau' such that <_d(tau),tau'> invertible
    if (q>0) {
        const Column_chain& tmp2(OSM::cget_column(_DD_col.at(q), gamma)) ;
        for (typename Column_chain::const_iterator it = tmp2.cbegin(); it != tmp2.cend(); ++it) {
            //        if (abs(it->second) == 1)
            if (CGAL::is_invertible(it->second)) {
                found = true ;
                Cell_pair p ;
                p.sigma = it->first ;
                p.tau = gamma ;
                p.dim = q-1 ;
                pairs.push_back(p) ;
            }
        }
    }
    return pairs;
}


// Method to perform operation A
// tau1 is in dimension q, tau2 is in dimension q+1
template<typename ChainComplex>
void Hdvf_core<ChainComplex>::A(size_t tau1, size_t tau2, int q) {
    //----------------------------------------------- Submatrices of D ----------------------------------------------------

    // Output operation details to the console
#ifdef DEBUG
    std::cout << "A of " << tau1 << "(dim " << q << ") / " << tau2 << "(dim " << q + 1 << ")" << std::endl;
#endif

    // Extract submatrices from _DD_col
    Row_chain D12(OSM::get_row(_DD_col.at(q+1),tau1)); // D12 is a row chain from _DD_col[q+1] at index tau1
    Column_chain D21(OSM::get_column(_DD_col.at(q + 1),tau2)); // D21 is a column chain from _DD_col[q+1] at index tau2
    const Coefficient_ring D11 = D12.get_coefficient(tau2); // D11 is the coefficient at the intersection of tau2 in D12

    // Assert that D11 is either 1 or -1 (check invertibility)
    if (! CGAL::is_invertible(D11))
        throw(std::invalid_argument("Invalid arguments for A - cells do not meet the required condition"));

    // Compute the inverse of D11
    Coefficient_ring D11_inv = CGAL::inverse(D11);

    // Perform operations to remove the row and column contributions
    D12 /= std::vector<size_t>({tau2}); // Remove tau2 column from D12
    D21 /= std::vector<size_t>({tau1}); // Remove tau1 row from D21

    // Delete rows and columns from _DD_col
    remove_row(_DD_col[q + 1], tau1); // Remove row tau1 from _DD_col[q+1]
    remove_column(_DD_col[q + 1], tau2); // Remove column tau2 from _DD_col[q+1]

    //---------------------------------------------- Submatrices of F -----------------------------------------------------

    Row_chain F11 ;
    Column_chain G11 ;
    if (_hdvf_opt & (OPT_FULL | OPT_F)) {
        // Extract the relevant submatrix from _F_row
        F11 = OSM::get_row(_F_row.at(q),tau1); // F11 is a row chain from _F_row[q] at index tau1

        // Delete the row tau1 from _F_row
        remove_row(_F_row[q], tau1);
    }

    //--------------------------------------------- Submatrices of G ------------------------------------------------------

    if (_hdvf_opt & (OPT_FULL | OPT_G)) {
        // Extract the relevant submatrix from _G_col
        G11 = OSM::get_column(_G_col.at(q + 1),tau2); // G11 is a column chain from _G_col[q+1] at index tau2

        // Delete the column tau2 from _G_col
        remove_column(_G_col[q + 1], tau2);
    }

    //--------------------------------------------- Update matrices -------------------------------------------------------

    // ---- Update _F_row

    if (_hdvf_opt & (OPT_FULL | OPT_F)) {
        // Update _F_row[q]
        // Subtract the product of (D21 * D11_inv) and F11 from _F_row[q]
        // Note: % operator returns a row matrix, so be careful with operations
        _F_row[q] -= (D21 * D11_inv) % F11;

        // Set the column tau1 of _F_row[q] to (D21 * (-D11_inv))
        OSM::set_column(_F_row[q], tau1, D21 * (-D11_inv));

        // Remove the row tau2 from _F_row[q+1]
        remove_row(_F_row[q + 1], tau2);
    }

    // ---- Update _G_col

    if (_hdvf_opt & (OPT_FULL | OPT_G)) {
        // Update _G_col[q + 1]
        // Subtract the product of (G11 * D11_inv) and D12 from _G_col[q+1]
        _G_col[q + 1] -= (G11 * D11_inv) * D12;

        // Set the row tau2 of _G_col[q + 1] to (D12 * (-D11_inv))
        OSM::set_row(_G_col[q + 1], tau2, D12 * (-D11_inv));

        // Remove the column tau1 from _G_col[q]
        remove_column(_G_col[q], tau1);
    }

    // ---- Update _H_col

    if (_hdvf_opt & OPT_FULL) {
        // Update _H_col[q]
        // Compute the temporary matrix product G11 * F11
        Column_matrix tmp = G11 * F11;

        // Add the product of tmp and D11_inv to _H_col[q]
        _H_col[q] += (tmp) * D11_inv;

        // Set the row tau2 of _H_col[q] to (F11 * D11_inv)
        OSM::set_row(_H_col[q], tau2, F11 * D11_inv);

        // Set the column tau1 of _H_col[q] to (G11 * D11_inv)
        OSM::set_column(_H_col[q], tau1, G11 * D11_inv);

        // Set the coefficient at (tau2, tau1) in _H_col[q] to D11_inv
        set_coefficient(_H_col[q], tau2, tau1, D11_inv);
    }

    // ---- Update _DD_col

    // Update _DD_col
    _DD_col[q + 1] -= (D21 * D12) * D11_inv;

    // Remove columns and rows from _DD_col as necessary
    if (q > 0) {
        remove_column(_DD_col[q], tau1); // Remove column tau1 from _DD_col[q]
    }
    if (q + 2 <= _K.dimension()) {
        remove_row(_DD_col[q + 2], tau2); // Remove row tau2 from _DD_col[q+2]
    }

    // Update flags
    _flag[q][tau1] = PRIMARY; // Set the PSC_flag of tau1 in dimension q to PRIMARY
    --_nb_C.at(q) ;
    ++_nb_P.at(q) ;
    _flag[q + 1][tau2] = SECONDARY; // Set the PSC_flag of tau2 in dimension q+1 to SECONDARY
    --_nb_C.at(q+1) ;
    ++_nb_S.at(q+1) ;

    // -----------------------------------------------------------------------------------------------------------------------
}


// Method to compute a perfect Hdvf_core
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_core<ChainComplex>::compute_perfect_hdvf(bool verbose) {
    std::vector<Cell_pair> pair_list; // Vector to store the list of pairs
    bool trouve = false; // Flag to indicate whether a pair was found
    int dim = _K.dimension(); // Get the dimension of the complex K

    int min_dim, max_dim;

    // Compute min and max dimensions of find_pair_A
    if (_dimension_restriction == -1) {
        min_dim = 0;
        max_dim = dim-1;
    }
    else {
        if (_dimension_restriction > 0)
            min_dim = _dimension_restriction-1;
        else
            min_dim = 0;

        if (_dimension_restriction < dim-1)
            max_dim = _dimension_restriction;
        else
            max_dim = dim-1;
    }

    // Loop through decreasing dimensions
    for (int q = max_dim; q >= min_dim; --q) {
        std::cout << std::endl << "-> pairing cells of dimension " << q  << " / " << q+1 << std::endl ;

        // Find a pair of cells in dimension q
        Cell_pair pair = find_pair_A(q, trouve);

        // While a pair is found
        while (trouve) {
            progress_bar(_K.number_of_cells(q)-_nb_C.at(q), _K.number_of_cells(q)) ;
            // Add the found pair to the list
            pair_list.push_back(pair);

            // Perform operation A with the found pair
            A(pair.sigma, pair.tau, q);
            if (verbose) {
                std::cout << "A : " << pair.sigma << " - " << pair.tau << " (dim " << pair.dim << ")" << std::endl ;
                write_matrices(std::cout) ;
            }

            // Find another pair of cells in dimension q
            pair = find_pair_A(q, trouve);
        }
        std::cout << std::endl;
    }

    // Return the list of pairs found
    return pair_list;
}

// Method to compute a random perfect Hdvf_core
// Returns a vector of Cell_pair objects representing the pairs found
template<typename ChainComplex>
std::vector<Cell_pair> Hdvf_core<ChainComplex>::compute_rand_perfect_hdvf(bool verbose) {
    std::vector<Cell_pair> pair_list; // Vector to store the list of pairs
    bool trouve = false; // Flag to indicate whether a pair was found
    int dim = _K.dimension(); // Get the dimension of the complex K

    // Init random generator
    std::random_device dev;
    std::mt19937 rng(dev()); // Random

    int min_dim, max_dim;

    // Compute min and max dimensions of find_pair_A
    if (_dimension_restriction == -1) {
        min_dim = 0;
        max_dim = dim-1;
    }
    else {
        if (_dimension_restriction > 0)
            min_dim = _dimension_restriction-1;
        else
            min_dim = 0;

        if (_dimension_restriction < dim-1)
            max_dim = _dimension_restriction;
        else
            max_dim = dim-1;
    }

    // Loop through decreasing dimensions
    for (int q = max_dim; q >= min_dim; --q) {
        std::cout << "-> pairing cells of dimension " << q << std::endl ;
        // Incorrect: the number of cells is the number of cols in _DD_col ... (duality)

        std::vector<Cell_pair> pairs = find_pairs_A(q, trouve);

        Cell_pair pair ;

        // While a pair is found
        while (trouve) {
            // Add one of the pairs (randomly) to the list
            {
                // Pickup a random cell sigma
                std::uniform_int_distribution<unsigned long long> rand_dist(0,pairs.size()-1);
                size_t i(rand_dist(rng)) ;
                pair = pairs.at(i) ;
            }
            pair_list.push_back(pair);

            // Perform operation A with the chosen pair
            A(pair.sigma, pair.tau, pair.dim);
            if (verbose) {
                std::cout << "A : " << pair.sigma << " - " << pair.tau << " (dim " << pair.dim << ")" << std::endl ;
                write_matrices(std::cout) ;
            }

            // Compute possible pairings
            pairs = find_pairs_A(q, trouve);
        }
        std::cout << std::endl;
    }
    // Return the list of pairs found
    return pair_list;
}

// Method to get cells if with a given psc_flag (P,S,C) for each dimension
template<typename ChainComplex>
std::vector<std::vector<size_t> > Hdvf_core<ChainComplex>::psc_flag (PSC_flag flag) const {
    std::vector<std::vector<size_t> > res(_K.dimension()+1) ;
    for (int q=0; q<=_K.dimension(); ++q) {
        for (size_t i=0; i<_K.number_of_cells(q); ++i) {
            if (_flag.at(q).at(i) == flag)
                res.at(q).push_back(i) ;
        }
    }
    return res ;
}

// Method to get cells with a given PSC_flag (P,S,C) for a given dimension
template<typename ChainComplex>
std::vector<size_t> Hdvf_core<ChainComplex>::psc_flag (PSC_flag flag, int q) const {
    std::vector<size_t> res ;
    if ((q>=0) && (q<=_K.dimension())) {
        for (size_t i=0; i<_K.number_of_cells(q); ++i) {
            if (_flag.at(q).at(i) == flag)
                res.push_back(i) ;
        }
    }
    return res ;
}

// Method to print the current state of the reduction
template<typename ChainComplex>
std::ostream& Hdvf_core<ChainComplex>::write_reduction(std::ostream& out, int dimension_restriction) const {
    if (dimension_restriction == -2)
        dimension_restriction = _dimension_restriction;

    int min_dim = (dimension_restriction==-1)?0:_min_dimension;
    int max_dim = (dimension_restriction==-1)?_K.dimension():_max_dimension;

    // Print critical cells
    out << "----- critical cells:" << std::endl;
    std::vector<std::vector<size_t> > critical(psc_flag(CRITICAL)) ;
    for (int q = min_dim; q <= max_dim; ++q) {
        out << "--- dim " << q << std::endl;
        for (size_t i = 0; i < critical.at(q).size(); ++i) {
            out << critical.at(q).at(i) << " ";
        }
        out << std::endl;
    }

    if (_hdvf_opt & (OPT_FULL | OPT_G)) {
        // Print matrices g
        out << "----- g:" << std::endl;
        for (int q = min_dim; q <= max_dim; ++q) {
            out << "--- dim " << q << std::endl;
            for (size_t i = 0; i < critical.at(q).size(); ++i) {
                const size_t id(critical.at(q).at(i)) ;
                out << "g(" << id << ") = (" << id << ")";
                // Iterate over the ith column of _G_col
                Column_chain col(OSM::get_column(_G_col.at(q), id)) ; // TODO cget
                for (typename Column_chain::const_iterator it_col = col.cbegin(); it_col != col.cend(); ++it_col) {
                    out << " + " << it_col->second << ".(" << it_col->first << ") + ";
                }
                out << std::endl;
            }
        }
    }

    if (_hdvf_opt & (OPT_FULL | OPT_F)) {
        // Print matrices f*
        out << "----- f*:" << std::endl;
        for (int q = min_dim; q <= max_dim; ++q) {
            out << "--- dim " << q << std::endl;
            for (size_t i = 0; i < critical.at(q).size(); ++i) {
                const size_t id(critical.at(q).at(i)) ;
                out << "f*(" << id << ") = (" << id << ")";
                // Iterate over the ith row of _F_row
                Row_chain row(OSM::get_row(_F_row.at(q), id)) ; // TODO cget
                for (typename Row_chain::const_iterator it_row = row.cbegin(); it_row != row.cend(); ++it_row) {
                    out << " + " << it_row->second << ".(" << it_row->first << ") + ";
                }
                out << std::endl;
            }
        }
    }
    return out ;
}

// Save HDVF and reduction: save prefix and run main code
template<typename ChainComplex>
std::ostream& Hdvf_core<ChainComplex>::write_hdvf_reduction(std::ostream& out) const {
    // HDVF prefix
    // For Hdvf_core:       #HDVF_core
    // For Hdvf_persistence:       #HDVF_persistence
    // For Hdvf_duality:       #HDVF_duality
    out << "#HDVF_core" << std::endl;
    return write_hdvf_reduction_main(out);
}

// Save HDVF and reduction main code
template<typename ChainComplex>
std::ostream& Hdvf_core<ChainComplex>::write_hdvf_reduction_main(std::ostream& out) const {
    // HDVF save type
    // 0: HDVF and reduction
    // 1: HDVF only
    out << 0 << std::endl ;
    // Dimension
    out << _K.dimension() << std::endl ;
    // Number of cells in each dimension
    for (int q=0; q<=_K.dimension(); ++q)
        out << _K.number_of_cells(q) << " " ;
    out << std::endl ;
    // HDVF option
    //
    out << _hdvf_opt << std::endl;
    // Flags
    // P : -1 / S : 1 / C : 0
    // Each dimension written on a row
    for (int q=0; q<=_K.dimension(); ++q) {
        for (int i=0; i<_K.number_of_cells(q); ++i) {
            if (_flag.at(q).at(i) == PRIMARY)
                out << -1 << " " ;
            else if (_flag.at(q).at(i) == SECONDARY)
                out << 1 << " " ;
            else // CRITICAL
                out << 0 << " " ;
        }
        out << std::endl ;
    }
    // F
    if (_hdvf_opt & (OPT_FULL | OPT_F)) {
        for (int q=0; q<=_K.dimension(); ++q)
            OSM::write_matrix(_F_row.at(q), out) ;
    }
    // G
    if (_hdvf_opt & (OPT_FULL | OPT_G)) {
        for (int q=0; q<=_K.dimension(); ++q)
            OSM::write_matrix(_G_col.at(q), out) ;
    }
    // H
    for (int q=0; q<=_K.dimension(); ++q)
        OSM::write_matrix(_H_col.at(q), out) ;
    // DD
    for (int q=0; q<=_K.dimension(); ++q)
        OSM::write_matrix(_DD_col.at(q), out) ;
    return out;
}

// Read HDVF and reduction: check prefix and call main code
template<typename ChainComplex>
std::istream& Hdvf_core<ChainComplex>::read_hdvf_reduction(std::istream& in_stream) {
    // Load and check HDVF prefix
    // For Hdvf_core:       #HDVF_core
    // For Hdvf_persistence:       #HDVF_persistence
    // For Hdvf_duality:       #HDVF_duality
    std::string prefix;
    in_stream >> prefix;
    if (prefix.compare("#HDVF_core")) {
        std::cerr << "try to load a HDVF with incompatible prefix" << std::endl ;
        throw (std::runtime_error("try to load a HDVF with incompatible prefix"));
    }

    return read_hdvf_reduction_main(in_stream);
}

// Read HDVF and reduction main code
template<typename ChainComplex>
std::istream& Hdvf_core<ChainComplex>::read_hdvf_reduction_main(std::istream& in_stream) {
    // Load and check HDVF save type
    int type ;
    in_stream >> type ;
    if (type != 0) {
        std::cerr << "try to load a pure HDVF file" << std::endl ;
        throw (std::runtime_error("try to load a pure HDVF file"));
    }

    // Load and check dimension
    int d ;
    in_stream >> d ;
    if (d != _K.dimension()) {
        std::cerr << "dimension loaded incompatible with the dimension of the underlying complex" << std::endl ;
        throw (std::runtime_error("dimension loaded incompatible with the dimension of the underlying complex"));
    }
    // Load and check number of cells
    int nb ;
    for (int q=0; q<=_K.dimension(); ++q) {
        in_stream >> nb ;
        if (nb != _K.number_of_cells(q)) {
            std::string mess("incoherent number of cells in dimension ");
            mess += std::to_string(q);
            std::cerr << mess << std::endl ;
            throw (std::runtime_error(mess));
        }
    }
    // Load HDVF opt
    in_stream >> _hdvf_opt ;
    // Load flags
    int flag ;
    for (int q=0; q<=_K.dimension(); ++q) {
        for (int i=0; i<_K.number_of_cells(q); ++i) {
            in_stream >> flag ;
            if (flag == -1) {
                _flag.at(q).at(i) = PRIMARY ;
                ++_nb_P.at(q);
            }
            else if (flag == 1) {
                _flag.at(q).at(i) = SECONDARY ;
                ++_nb_S.at(q);
            }
            else {
                _flag.at(q).at(i) = CRITICAL ;
                ++_nb_C.at(q);
            }
        }
    }
    // Load reduction matrices
    // F
    if (_hdvf_opt & (OPT_FULL | OPT_F)) {
        for (int q=0; q<=_K.dimension(); ++q)
            OSM::read_matrix(_F_row.at(q), in_stream) ;
    }
    // G
    if (_hdvf_opt & (OPT_FULL | OPT_G)) {
        for (int q=0; q<=_K.dimension(); ++q)
            OSM::read_matrix(_G_col.at(q), in_stream) ;
    }
    // H
    for (int q=0; q<=_K.dimension(); ++q) {
        OSM::read_matrix(_H_col.at(q), in_stream) ;
    }
    // DD
    for (int q=0; q<=_K.dimension(); ++q) {
        OSM::read_matrix(_DD_col.at(q), in_stream) ;
    }
    return in_stream ;
}


} /* end namespace Homological_discrete_vector_field */
} /* end namespace CGAL */

#endif // CGAL_HDVF_HDVF_CORE_H
