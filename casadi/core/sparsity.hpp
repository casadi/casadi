/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
 *    Copyright (C) 2005-2013 Timothy A. Davis
 *
 *    CasADi is free software; you can redistribute it and/or
 *    modify it under the terms of the GNU Lesser General Public
 *    License as published by the Free Software Foundation; either
 *    version 3 of the License, or (at your option) any later version.
 *
 *    CasADi is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *    Lesser General Public License for more details.
 *
 *    You should have received a copy of the GNU Lesser General Public
 *    License along with CasADi; if not, write to the Free Software
 *    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 */


#ifndef CASADI_SPARSITY_HPP
#define CASADI_SPARSITY_HPP

#include "shared_object.hpp"
#include "printable.hpp"
#include "casadi_common.hpp"
#include "sparsity_interface.hpp"
#include "generic_type.hpp"
#include <vector>
#include <list>
#include <limits>
#include <unordered_map>
#ifdef CASADI_WITH_THREAD
#ifdef CASADI_WITH_THREAD_MINGW
#include <mingw.mutex.h>
#else // CASADI_WITH_THREAD_MINGW
#include <mutex>
#endif // CASADI_WITH_THREAD_MINGW
#endif //CASADI_WITH_THREAD

namespace casadi {
  // Forward declaration
  class SparsityInternal;
  class SerializingStream;
  class DeserializingStream;

  #ifndef SWIG
    /** \brief Compact representation of a sparsity pattern

        \identifier{b8} */
    struct CASADI_EXPORT SparsityStruct {
      casadi_int nrow;
      casadi_int ncol;
      const casadi_int* colind;
      const casadi_int* row;
    };
  #endif // SWIG

  /** \brief General sparsity class
   *
   * The storage format is a compressed column storage (CCS) format.\n
   *
   In this format, the structural non-zero elements are stored in column-major order, starting from
   the upper left corner of the matrix and ending in the lower right corner.

   In addition to the dimension (size1(), size2()), (i.e. the number of rows and the number of
   columns respectively), there are also two vectors of integers:

   1. "colind" [length size2()+1], which contains the index to the first non-zero element on or
   after the corresponding column. All the non-zero elements of a particular column i are thus
   the elements with index el that fulfills: colind[i] <= el < colind[i+1].

   2. "row" [same length as the number of non-zero elements, nnz()] The rows for each of the
   structural non-zeros.

   Note that with this format, it is cheap to loop over all the non-zero elements of a particular
   column, at constant time per element, but expensive to jump to access a location (i, j).

   If the matrix is dense, i.e. length(row) == size1()*size2(), the format reduces to standard dense
   column major format, which allows access to an arbitrary element in constant time.

   Since the object is reference counted (it inherits from SharedObject), several matrices are
   allowed to share the same sparsity pattern.

   The implementations of methods marked as such in this class has been taken from the
   CSparse package and modified to fit CasADi data structures and separation of
   sparsity pattern calculation and numerical evaluation.
   These functions are Copyright(c) Timothy A. Davis, 2006-2009
   and licensed as a derivative work under the GNU LGPL

   Every DM, SX and MX carries a pattern, obtained with sparsity(), and a symbolic or numeric
   matrix can be created from one, e.g. SX.sym("x", sp) or DM(sp, 1). Entries outside the
   pattern are structural zeros: they are never stored and never computed with. The row indices
   within a column are strictly increasing.

   Patterns are immutable and cached: constructing a pattern that already exists returns a
   reference to the cached object, so equal patterns are cheap to compare. The in-place methods
   (resize, enlarge, erase, append, add_nz, ...) rebind the object to a new pattern rather than
   modify the shared one. Use is_equal or the == operator to compare patterns; object identity
   is not meaningful in the target languages.

   A default-constructed Sparsity is a null object (is_null() is true): it carries no pattern
   and most methods raise an error on it. It is used as "no pattern" sentinel, e.g. as the
   result of a coloring that exceeds its cutoff. Empty patterns are allowed: a 0-by-n or
   n-by-0 pattern has no nonzeros, is dense, and is_empty() is true for it.

   \snippetdoc sparsity.dox L_b9

   * \see Matrix
   *
   * \author Joel Andersson
   * \date 2010-2015

      \identifier{b9} */
  class CASADI_EXPORT Sparsity
    : public SharedObject,
      public SWIG_IF_ELSE(SparsityInterfaceCommon, SparsityInterface<Sparsity>),
      public SWIG_IF_ELSE(PrintableCommon, Printable<Sparsity>) {
  public:

    /** \brief Default constructor: a null object that holds no pattern

        is_null() is true for the result and most other methods raise an error on it.
        A null Sparsity is the "no pattern" sentinel used by e.g. uni_coloring (as default
        for \p AT) and returned by the colorings when the cutoff is exceeded.

        \param dummy Must be 0 (any other value raises an error)

        \snippetdoc sparsity.dox L_2nj

        \identifier{2nj} */
    explicit Sparsity(casadi_int dummy=0);

    /** \brief Pattern of the given shape with all structural zeros

        \param nrow Number of rows, nonnegative
        \param ncol Number of columns, nonnegative

        \snippetdoc sparsity.dox L_ba

        \sa dense, is_empty

        \identifier{ba} */
    Sparsity(casadi_int nrow, casadi_int ncol);

    /** \brief Construct from compressed column storage vectors

        \param nrow Number of rows
        \param ncol Number of columns
        \param colind Column offsets, length \p ncol+1, colind[0] == 0, nondecreasing
        \param row Row index of each nonzero, length colind[ncol], each in [0, nrow),
               strictly increasing within a column
        \param order_rows If true, row indices that are not sorted within a column are
               sorted (duplicates merged) instead of raising an error

        An invalid colind or an out-of-range row index raises an error. A pattern
        with colind[ncol] == nrow*ncol is the dense pattern.

        \snippetdoc sparsity.dox L_2nk

        \sa compressed, triplet, get_ccs

        \identifier{2nk} */
    Sparsity(casadi_int nrow, casadi_int ncol,
             const std::vector<casadi_int>& colind, const std::vector<casadi_int>& row,
             bool order_rows=false);

    /** \brief Pattern with all structural zeros, shape given as a pair (nrow, ncol)

    \snippetdoc sparsity.dox L_bb

        \identifier{bb} */
    explicit Sparsity(const std::pair<casadi_int, casadi_int>& rc);

#ifndef SWIG
    /// Construct from sparsity pattern vectors given in compressed column storage format
    Sparsity(casadi_int nrow, casadi_int ncol, const casadi_int* colind, const casadi_int* row,
            bool order_rows=false);

    /** \brief  Create from node

    \snippetdoc sparsity.dox L_bc

        \identifier{bc} */
    static Sparsity create(SparsityInternal *node);

    /// Base class
    typedef SparsityInterface<Sparsity> B;

    /// Expose base class functions
    using B::horzsplit;
    using B::diagsplit;
    using B::vertsplit;
    using B::mtimes;

    SparsityInternal* get() const;
#endif

    /** \brief Create a 1-by-1 sparsity pattern

        \param dense_scalar If true (default), the single entry is a nonzero; if false,
               the pattern is 1-by-1 with zero nonzeros (a structurally zero scalar)

        \snippetdoc sparsity.dox L_bd

        \sa dense, is_scalar

        \contract
        ensures { result.nrow ≡ 1 }
        ensures { result.ncol ≡ 1 }
        ensures { (dense_scalar ≡ true) → (length result.row ≡ 1) }
        ensures { (dense_scalar ≡ false) → (length result.row ≡ 0) }
        \endcontract

        \identifier{bd} */
    ///@{
    static Sparsity scalar(bool dense_scalar=true)
    { return dense_scalar ? dense(1, 1) : Sparsity(1, 1); }
    ///@}

    /** \brief Create a dense rectangular sparsity pattern

        All nrow*ncol entries are nonzeros, stored column by column. This is the pattern
        of every matrix created without an explicit sparsity, e.g. SX.sym("x", 2, 3).

        \param nrow Number of rows, nonnegative
        \param ncol Number of columns, nonnegative; default 1 (a dense column vector)

        The shape can also be given as a single pair (nrow, ncol).

        \snippetdoc sparsity.dox L_be

        \sa Sparsity(nrow, ncol), scalar, is_dense

        \contract
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ ncol }
        ensures { length result.row ≡ nrow * ncol }
        \endcontract

        \identifier{be} */
    ///@{
    static Sparsity dense(casadi_int nrow, casadi_int ncol=1);
    static Sparsity dense(const std::pair<casadi_int, casadi_int> &rc) {
      return dense(rc.first, rc.second);
    }
    ///@}

    /** \brief Create the pattern of a unit vector: a column of length n with one nonzero

        \param n Length of the column vector
        \param el Row of the nonzero, in [0, n); an index outside this range raises an error

        \snippetdoc sparsity.dox L_bf

        \sa nonzeros, triplet

        \contract
        ensures { result.nrow ≡ n }
        ensures { result.ncol ≡ 1 }
        ensures { length result.row ≡ 1 }
        \endcontract

        \identifier{bf} */
    ///@{
    static Sparsity unit(casadi_int n, casadi_int el);
    ///@}

    /** \brief Create an upper triangular square sparsity pattern

        Column j contains the rows 0, ..., j, so the diagonal is included and the pattern
        has n*(n+1)/2 nonzeros.

        \param n Size of the square pattern, nonnegative

        \snippetdoc sparsity.dox L_bg

        \sa lower, triu, is_triu

        \contract
        ensures { result.nrow ≡ n }
        ensures { result.ncol ≡ n }
        ensures { 2 * length result.row ≡ n * (n + 1) }
        ensures { specs.UpperPattern n result.colind result.row }
        \endcontract

        \identifier{bg} */
    static Sparsity upper(casadi_int n);

    /** \brief Create a lower triangular square sparsity pattern

        Column j contains the rows j, ..., n-1, so the diagonal is included and the pattern
        has n*(n+1)/2 nonzeros.

        \param n Size of the square pattern, nonnegative

        \snippetdoc sparsity.dox L_bh

        \sa upper, tril, is_tril

        \contract
        ensures { result.nrow ≡ n }
        ensures { result.ncol ≡ n }
        ensures { 2 * length result.row ≡ n * (n + 1) }
        ensures { specs.LowerPattern n result.colind result.row }
        \endcontract

        \identifier{bh} */
    static Sparsity lower(casadi_int n);

    /** \brief Create a diagonal sparsity pattern

        The nonzeros are the entries (i, i) for i < min(nrow, ncol); a rectangular
        diagonal pattern is allowed. The shape can be given as one integer (square),
        as two integers or as a pair.

        \snippetdoc sparsity.dox L_bi

        \sa band, is_diag, get_diag

        \contract
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ nrow }
        ensures { length result.row ≡ nrow }
        ensures { specs.DiagPattern nrow result.colind result.row }
        \endcontract

        \identifier{bi} */
    ///@{
    static Sparsity diag(casadi_int nrow) { return diag(nrow, nrow);}
    static Sparsity diag(casadi_int nrow, casadi_int ncol);
    static Sparsity diag(const std::pair<casadi_int, casadi_int> &rc) {
      return diag(rc.first, rc.second);
    }
    ///@}

    /** \brief Create a single band in a square sparsity pattern

        The nonzeros are the entries (i+p, i): band(n, 0) equals diag(n), band(n, 1) is the
        first subdiagonal and band(n, -1) the first superdiagonal.

        \param n Size of the square pattern
        \param p Offset of the band from the diagonal, positive below the diagonal and
               negative above it; |p| must be smaller than \p n, otherwise an error is raised

        \snippetdoc sparsity.dox L_bj

        \sa banded, diag

        \contract
        ensures { result.nrow ≡ n }
        ensures { result.ncol ≡ n }
        ensures { length result.row ≤ n }
        \endcontract

        \identifier{bj} */
    static Sparsity band(casadi_int n, casadi_int p);

    /** \brief Create a banded square sparsity pattern

        Union of band(n, k) for all k in [-p, p]: banded(n, 0) equals diag(n) and banded(n, 1)
        is tridiagonal.

        \param n Size of the square pattern
        \param p Half-bandwidth; \p p >= n gives a dense pattern and a negative \p p an
               all-zero pattern

        \snippetdoc sparsity.dox L_bk

        \sa band, bw_upper, bw_lower

        \contract
        ensures { result.nrow ≡ n }
        ensures { result.ncol ≡ n }
        \endcontract

        \identifier{bk} */
    static Sparsity banded(casadi_int n, casadi_int p);

    /** \brief Create the pattern of a block: all entries (i, j) with i in \p row and j in \p col

        Every combination of a row index and a column index becomes a nonzero; the block
        need not be contiguous. Duplicate indices are merged.

        \param row Row indices, each in [0, nrow)
        \param col Column indices, each in [0, ncol)
        \param nrow Number of rows of the pattern
        \param ncol Number of columns of the pattern

        \snippetdoc sparsity.dox L_bl

        \sa triplet

        \contract
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ ncol }
        ensures { length result.row ≤ length row * length col }
        \endcontract

        \identifier{bl} */
    static Sparsity rowcol(const std::vector<casadi_int>& row,
                           const std::vector<casadi_int>& col,
                           casadi_int nrow, casadi_int ncol);

    ///@{
    /** \brief Create a sparsity pattern from the (row, col) index of every nonzero

        The entries may be given in any order; duplicates are merged. An index out of
        range or vectors of different length raise an error.

        \param nrow Number of rows
        \param ncol Number of columns
        \param row Row index of each entry, in [0, nrow)
        \param col Column index of each entry, in [0, ncol), same length as \p row
        \param invert_mapping Selects the direction of the returned mapping (see below)

        The overload with \p invert_mapping additionally returns a mapping between the
        given entries and the nonzeros of the result (which are in column-major order).
        With \p invert_mapping false, mapping[k] is the position in the input of nonzero k
        (length nnz(); for duplicates the first occurrence). With \p invert_mapping true,
        mapping[i] is the nonzero index of input entry i (length of the input).

        \snippetdoc sparsity.dox L_bm

        \sa get_triplet, rowcol, nonzeros, Sparsity(nrow, ncol, colind, row)

        \identifier{bm} */
    static Sparsity triplet(casadi_int nrow, casadi_int ncol,
                            const std::vector<casadi_int>& row, const std::vector<casadi_int>& col,
                            std::vector<casadi_int>& SWIG_OUTPUT(mapping), bool invert_mapping);
    /** \brief Create a sparsity pattern from the (row, col) index of every nonzero

        \contract
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ ncol }
        ensures { length row ≡ length col }
        ensures { length result.row ≤ length row }
        ensures { specs.TripletOf row col result.colind result.row }
        checks { specs.RoundTrips result.nrow result.ncol result.colind result.row }
        \endcontract
    */
    static Sparsity triplet(casadi_int nrow, casadi_int ncol, const std::vector<casadi_int>& row,
                            const std::vector<casadi_int>& col);
    ///@}

    /** \brief Create a sparsity pattern from the flat (column-major) index of every nonzero

        Inverse of find(): Sparsity.nonzeros(sp.size1(), sp.size2(), sp.find()) equals sp.
        Duplicates are merged.

        \param nrow Number of rows, must be positive
        \param ncol Number of columns
        \param nz Flat indices, each in [0, nrow*ncol); an index out of range raises an error
        \param ind1 If true, the indices are one-based

        \snippetdoc sparsity.dox L_23g

        \sa find, triplet

        \contract
        ensures { 0 < nrow }
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ ncol }
        ensures { length result.row ≤ length nz }
        ensures { specs.NonzerosOf nrow ind1 nz result.colind result.row }
        \endcontract

        \identifier{23g} */
    static Sparsity nonzeros(casadi_int nrow, casadi_int ncol, const std::vector<casadi_int>& nz,
                              bool ind1=SWIG_IND1);

    /** \brief Create from the compact single-vector representation of a pattern

        The vector is laid out as [nrow, ncol, colind (ncol+1 entries), row (colind[ncol]
        entries)]. This is the format returned by compress() and used by generated C code
        (casadi_int arrays). When colind[ncol] equals nrow*ncol the row entries may be omitted
        (a dense pattern). An inconsistent vector raises an error.

        \param v Compact representation
        \param order_rows If true, unsorted row indices within a column are sorted instead
               of raising an error

        \snippetdoc sparsity.dox L_2nl

        \sa compress, Sparsity(nrow, ncol, colind, row)

        \contract
        ensures { result.nrow ≡ get_or v 0 0 }
        ensures { result.ncol ≡ get_or v 1 0 }
        checks { specs.CompressedFrom v order_rows result.nrow result.ncol result.colind result.row }
        \endcontract

        \identifier{2nl} */
    ///@{
    static Sparsity compressed(const std::vector<casadi_int>& v, bool order_rows=false);
#ifndef SWIG
    static Sparsity compressed(const casadi_int* v, bool order_rows=false);
#endif // SWIG
    ///@}

    /** \brief Construct the pattern of a permutation matrix P from a permutation vector p

        P is square with one nonzero per row and column, placed such that multiplying a
        column vector v from the left gives the same result as indexing it: P @ v == v[p].
        The inverse of a permutation matrix is its transpose, so \p invert true returns
        the transpose pattern, for which P @ v puts v[i] at position p[i].

        \param p Permutation vector: every integer in [0, len(p)) exactly once;
               anything else raises an error
        \param invert If true, build the inverse (transposed) permutation

        \snippetdoc sparsity.dox L_244

        \sa permutation_vector, is_permutation, pmult

        \contract
        ensures { result.nrow ≡ length p }
        ensures { result.ncol ≡ length p }
        ensures { length result.row ≡ length p }
        \endcontract

        \identifier{244} */
    static Sparsity permutation(const std::vector<casadi_int>& p, bool invert=false);

    /** \brief Recover the permutation vector p from the pattern of a permutation matrix

        Inverse of permutation(): Sparsity.permutation(p).permutation_vector() returns p.
        Raises an error if is_permutation() is false.

        \param invert If true, return the inverse permutation instead

        \snippetdoc sparsity.dox L_245

        \sa permutation, is_permutation

        \contract
        ensures { self.nrow ≡ self.ncol }
        ensures { length result ≡ self.ncol }
        ensures { specs.IsPerm result }
        ensures { specs.PermVector invert self.colind self.row result }
        \endcontract

        \identifier{245} */
    const std::vector<casadi_int> permutation_vector(bool invert=false) const;

    /** \brief Pattern of the diagonal of a matrix, or of the diagonal matrix built from a vector

        If the pattern is not a vector, the result is the min(nrow, ncol)-by-1 pattern of the
        main diagonal: it has a nonzero for every diagonal entry (i, i) present in the pattern.
        If the pattern is a row or column vector of length n, the result is the n-by-n pattern
        with the vector entries on the diagonal.

        \return The pattern and a mapping: mapping[k] is the nonzero index in the original
                pattern of nonzero k of the result

        \snippetdoc sparsity.dox L_2nm

        \sa diag, nnz_diag

        \identifier{2nm} */
    Sparsity get_diag(std::vector<casadi_int>& SWIG_OUTPUT(mapping)) const;

    /** \brief Compact single-vector representation of the pattern

        Returns [nrow, ncol, colind..., row...], the layout accepted by compressed() and used
        for sparsity patterns in generated C code. With \p canonical false, a dense pattern
        is abbreviated to [nrow, ncol, 1] (an abbreviation that compressed() given a
        vector does not accept).

        \snippetdoc sparsity.dox L_2nn

        \sa compressed, get_ccs

        \contract
        ensures { get_or result 0 0 ≡ self.nrow }
        ensures { get_or result 1 0 ≡ self.ncol }
        ensures { (canonical ≡ true) → specs.Layout self.ncol self.colind self.row result }
        ensures { (canonical ≡ false) → (length self.row ≡ self.nrow * self.ncol) → ((length result ≡ 3) × (get_or result 2 0 ≡ 1)) }
        ensures { (canonical ≡ false) → (length self.row < self.nrow * self.ncol) → specs.Layout self.ncol self.colind self.row result }
        checks { specs.RoundTrips self.nrow self.ncol self.colind self.row }
        \endcontract

        \identifier{2nn} */
    std::vector<casadi_int> compress(bool canonical=true) const;

#ifndef SWIG
    /// Access a member function or object
    const SparsityInternal* operator->() const;

    /// Reference to internal structure
    const SparsityInternal& operator*() const;
#endif // SWIG
    /** \brief Check whether two sparsity patterns are identical

        True when the dimensions and the nonzero positions coincide. This is the comparison
        behind the == operator. Shared (cached) patterns are detected in constant time;
        otherwise colind and row are compared. The second overload compares against a
        pattern given in compressed column storage vectors.

        \snippetdoc sparsity.dox L_2no

        \sa is_subset, is_transpose, is_reshape, hash

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ y.nrow) × (self.ncol ≡ y.ncol) × (self.colind ≡ y.colind) × (self.row ≡ y.row)) }
        \endcontract

        \identifier{2no} */
    /// @{
    bool is_equal(const Sparsity& y) const;
    bool is_equal(casadi_int nrow, casadi_int ncol, const std::vector<casadi_int>& colind,
                 const std::vector<casadi_int>& row) const;
#ifndef SWIG
    bool is_equal(casadi_int nrow, casadi_int ncol,
                  const casadi_int* colind, const casadi_int* row) const;
#endif // SWIG

    bool operator==(const Sparsity& y) const { return is_equal(y);}
    /// @}

    /// Check whether two sparsity patterns differ (negation of is_equal)
    bool operator!=(const Sparsity& y) const {return !is_equal(y);}

    /** \brief Check whether the pattern is \p n copies of \p y placed side by side

        True when this pattern equals horzcat(y, ..., y) with \p n repetitions, i.e. the
        pattern of repmat(y, 1, n). The patterns are compared structurally, so a dense
        pattern of the right shape does not count as a stack of a sparse one.

        \snippetdoc sparsity.dox L_2np

        \sa is_equal, horzcat

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ y.nrow) × (self.ncol ≡ n * y.ncol) × (length self.row ≡ n * length y.row) × specs.Stacked n y.ncol y.colind y.row self.colind self.row) }
        \endcontract

        \identifier{2np} */
    bool is_stacked(const Sparsity& y, casadi_int n) const;

#ifndef SWIG
    /** \brief Implicit or explicit type conversion to C representation

        In the C runtime, sparsity patterns are represented as a "const casadi_int*".
        This enables using the C runtime functions using a natural syntax.

        \snippetdoc sparsity.dox L_bn

        \identifier{bn} */
    operator const casadi_int*() const;

    /** \brief Implicit or explicit type conversion to compact representation

    \snippetdoc sparsity.dox L_bo

        \identifier{bo} */
    operator const std::vector<casadi_int>&() const;

    /** \brief Implicit or explicit type conversion to C representation

    \snippetdoc sparsity.dox L_bp

        \identifier{bp} */
    operator SparsityStruct() const;
#endif // SWIG

    /// \name Size and element counting
    /// @{

    /** \brief Number of rows

        \snippetdoc sparsity.dox L_2nq

        \sa size2, size, numel

        \identifier{2nq} */
    casadi_int size1() const;

    /// Number of rows, Octave-style alias of size1
    casadi_int rows() const {return size1();}

    /// Number of columns
    casadi_int size2() const;

    /// Number of columns, Octave-style alias of size2
    casadi_int columns() const {return size2();}

    /** \brief Total number of entries, structural zeros included, i.e. size1()*size2()

        The product may overflow for very large shapes; nnz() never exceeds it.

        \snippetdoc sparsity.dox L_bq

        \sa nnz, size

        \contract
        ensures { result ≡ self.nrow * self.ncol }
        \endcontract

        \identifier{bq} */
    casadi_int numel() const;

    /** \brief Percentage of nonzeros: 100*nnz()/numel()

        Computed in floating point, so it does not overflow for large shapes.
        An empty pattern (numel() == 0) is dense and gives 100.

        \snippetdoc sparsity.dox L_br

        \sa nnz, numel, is_dense

        \identifier{br} */
    double density() const;

    /** \brief Check whether the pattern has a zero dimension

        \param both If false (default), true when the number of rows or the number of
               columns is zero; if true, only when both are zero

        A pattern without nonzeros but with positive dimensions is not empty.

        \snippetdoc sparsity.dox L_bs

        \sa numel, nnz

        \contract
        ensures { (both ≡ false) → ((result ≡ true) ↔ ((self.nrow ≡ 0) ⊎ (self.ncol ≡ 0))) }
        ensures { (both ≡ true) → ((result ≡ true) ↔ ((self.nrow ≡ 0) × (self.ncol ≡ 0))) }
        \endcontract

        \identifier{bs} */
    bool is_empty(bool both=false) const;

    /** \brief Number of structural nonzeros

        Equals colind[size2()] and the length of the row vector. Zero for an empty pattern
        and for a pattern created with Sparsity(nrow, ncol).

        \sa numel, density, nnz_upper, nnz_lower, nnz_diag

        \snippetdoc sparsity.dox L_bt

        \contract
        ensures { result ≡ length self.row }
        \endcontract

        \identifier{bt} */
    casadi_int nnz() const;

    /** \brief Number of nonzeros in the upper triangular part, i.e. entries (i, j) with i <= j

        \param strictly If true, exclude the diagonal (count i < j only)

        Defined for any shape, not only square patterns.

        \snippetdoc sparsity.dox L_bu

        \sa nnz_lower, nnz_diag, get_upper, is_triu

        \contract
        ensures { result ≡ specs.NnzUpper strictly self.ncol self.colind self.row }
        \endcontract

        \identifier{bu} */
    casadi_int nnz_upper(bool strictly=false) const;

    /** \brief Number of nonzeros in the lower triangular part, i.e. entries (i, j) with i >= j

        \param strictly If true, exclude the diagonal (count i > j only)

        \sa nnz_upper, nnz_diag, get_lower, is_tril

        \snippetdoc sparsity.dox L_bv

        \contract
        ensures { result ≡ specs.NnzLower strictly self.ncol self.colind self.row }
        \endcontract

        \identifier{bv} */
    casadi_int nnz_lower(bool strictly=false) const;

    /** \brief Number of nonzeros on the main diagonal, i.e. entries (i, i)

        \sa nnz_upper, nnz_lower, get_diag

        \snippetdoc sparsity.dox L_bw

        \contract
        ensures { result ≡ specs.NnzDiag self.ncol self.colind self.row }
        \endcontract

        \identifier{bw} */
    casadi_int nnz_diag() const;

    /** \brief Upper half-bandwidth: the largest j - i over all nonzeros (i, j) with j > i

        Zero for a diagonal, lower triangular or all-zero pattern.

        \snippetdoc sparsity.dox L_bx

        \sa bw_lower, banded

        \contract
        ensures { result ≡ specs.BwUpper self.ncol self.colind self.row }
        \endcontract

        \identifier{bx} */
    casadi_int bw_upper() const;

    /** \brief Lower half-bandwidth: the largest i - j over all nonzeros (i, j) with i > j

        Zero for a diagonal, upper triangular or all-zero pattern.

        \snippetdoc sparsity.dox L_by

        \sa bw_upper, banded

        \contract
        ensures { result ≡ specs.BwLower self.ncol self.colind self.row }
        \endcontract

        \identifier{by} */
    casadi_int bw_lower() const;

    /** \brief Shape as a pair (number of rows, number of columns)

        \snippetdoc sparsity.dox L_bz

        \sa size1, size2, numel

        \identifier{bz} */
    std::pair<casadi_int, casadi_int> size() const;

    /** \brief Size along one dimension

        \param axis 1 for the number of rows, 2 for the number of columns; any other value
               raises an error

        \snippetdoc sparsity.dox L_c0

        \contract
        ensures { (axis ≡ 1) → (result ≡ self.nrow) }
        ensures { (axis ≡ 2) → (result ≡ self.ncol) }
        \endcontract

        \identifier{c0} */
    casadi_int size(casadi_int axis) const;
    /// @}

    /** \brief The pattern as a dictionary with entries nrow, ncol, colind and row

        An empty dictionary for a null object.

        \snippetdoc sparsity.dox L_2nr

        \sa get_ccs, compress

        \identifier{2nr} */
    Dict info() const;

    /** \brief Write the pattern to a file

        The only supported format is Matrix Market ("mtx", coordinate pattern general),
        with one-based (row, col) pairs. The format is taken from the file extension unless
        \p format_hint is given; an unknown format raises an error. The file is overwritten.

        \param filename Path of the file to write
        \param format_hint Format name, e.g. "mtx", when the extension does not tell

        \snippetdoc sparsity.dox L_2ns

        \sa from_file, DM::to_file

        \identifier{2ns} */
    void to_file(const std::string& filename, const std::string& format_hint="") const;

    /** \brief Read a pattern from a file written by to_file (Matrix Market pattern format)

        \param filename Path of the file to read; a missing file raises an error
        \param format_hint Format name, e.g. "mtx", when the extension does not tell

        \sa to_file

        \snippetdoc sparsity.dox L_2nt

        \identifier{2nt} */
    static Sparsity from_file(const std::string& filename, const std::string& format_hint="");

#ifndef SWIG
    /** \brief Serialize

    \snippetdoc sparsity.dox L_c1

        \identifier{c1} */
    void serialize(std::ostream &stream) const;
#endif

    /** \brief Serialize the pattern to a string

        The string can be stored and turned back into an equal pattern with deserialize().
        A null object serializes and deserializes as a null object. Pickling in Python uses
        this mechanism.

        \snippetdoc sparsity.dox L_c2

        \sa deserialize, compress

        \identifier{c2} */
    std::string serialize() const;

    /** \brief Build a Sparsity from a serialized stream

    \snippetdoc sparsity.dox L_c3

        \identifier{c3} */
    static Sparsity deserialize(std::istream& stream);

    /** \brief Build a Sparsity from a string produced by serialize()

        \sa serialize

        \snippetdoc sparsity.dox L_c4

        \identifier{c4} */
    static Sparsity deserialize(const std::string& s);

    /** \brief Serialize an object

    \snippetdoc sparsity.dox L_c5

        \identifier{c5} */
    void serialize(SerializingStream& s) const;

    /** \brief Deserialize

    \snippetdoc sparsity.dox L_c6

        \identifier{c6} */
    static Sparsity deserialize(DeserializingStream& s);

#ifndef SWIG
    /** \brief Get a reference to row-vector,

     * containing rows for all non-zero elements (see class description)

     \snippetdoc sparsity.dox L_c7

        \identifier{c7} */
    const casadi_int* row() const;

    /** \brief Get a reference to the colindex of all column element (see class description)

    \snippetdoc sparsity.dox L_c8

        \identifier{c8} */
    const casadi_int* colind() const;
#endif

    /** \brief Row index of every nonzero, in nonzero (column-major) order

        Length nnz(). Together with get_colind() this is the compressed column storage of
        the pattern; together with get_col() it is the triplet form. In the target languages
        this method is called row(), the same name as the single-element accessor.

        \snippetdoc sparsity.dox L_c9

        \sa get_colind, get_col, get_ccs, get_triplet

        \identifier{c9} */
    std::vector<casadi_int> get_row() const;

    /** \brief Column offsets of the compressed column storage

        Length size2()+1: entry j is the index of the first nonzero of column j and the last
        entry equals nnz(). In the target languages this method is called colind(), the
        same name as the single-column accessor.

        \sa get_row, get_ccs

        \snippetdoc sparsity.dox L_ca

        \identifier{ca} */
    std::vector<casadi_int> get_colind() const;

    /** \brief Index of the first nonzero of column \p cc

        \param cc Column, in [0, size2()]; colind(size2()) equals nnz(). An index out of
               range raises an error.

        \snippetdoc sparsity.dox L_cb

        \sa row, get_colind

        \contract
        ensures { result ≡ get_or self.colind cc 0 }
        \endcontract

        \identifier{cb} */
    casadi_int colind(casadi_int cc) const;

    /** \brief Row index of nonzero \p el

        \param el Nonzero index, in [0, nnz()); out of range raises an error

        \sa colind, get_row

        \snippetdoc sparsity.dox L_cc

        \contract
        ensures { result ≡ get_or self.row el 0 }
        \endcontract

        \identifier{cc} */
    casadi_int row(casadi_int el) const;

    /** \brief Column index of every nonzero, in nonzero (column-major) order

        Length nnz(). Together with get_row() this gives the pattern in sparse triplet
        format.

        \sa get_row, get_triplet

        \snippetdoc sparsity.dox L_cd

        \contract
        ensures { length result ≡ length self.row }
        ensures { specs.ColOf self.ncol self.colind result }
        \endcontract

        \identifier{cd} */
    std::vector<casadi_int> get_col() const;

    /** \brief Change the shape in place, keeping the nonzeros that still fit

        Nonzeros with row >= \p nrow or column >= \p ncol are dropped; growing adds
        structural zeros. Unlike reshape, the (row, col) position of the kept nonzeros is
        unchanged. The object is rebound to the new pattern; other references to the old
        pattern are unaffected.

        \param nrow New number of rows, nonnegative
        \param ncol New number of columns, nonnegative

        \snippetdoc sparsity.dox L_2nu

        \sa enlarge, reshape

        \identifier{2nu} */
    void resize(casadi_int nrow, casadi_int ncol);

    /** \brief Nonzero index of entry (rr, cc), inserting the entry into the pattern if needed

        Returns the position of the entry among the nonzeros. If the entry is a structural
        zero, the object is rebound to a pattern that includes it (nonzero indices after it
        shift by one). Negative indices count from the end. An index out of bounds raises
        an error.

        \snippetdoc sparsity.dox L_ce

        \sa get_nz, has_nz

        \identifier{ce} */
    casadi_int add_nz(casadi_int rr, casadi_int cc);

    /** \brief Nonzero index of entry (rr, cc), or -1 if it is a structural zero

        Negative indices count from the end. An index out of bounds raises an error.
        For a dense pattern the result is rr + cc*size1(). The returned index addresses
        the nonzeros() vector of a matrix with this pattern.

        \snippetdoc sparsity.dox L_cf

        \sa has_nz, add_nz, find

        \contract
        checks { specs.NzAt self.nrow self.ncol self.colind self.row rr cc result }
        \endcontract

        \identifier{cf} */
    casadi_int get_nz(casadi_int rr, casadi_int cc) const;

    /** \brief Check whether entry (rr, cc) is a structural nonzero

        Same index rules as get_nz.

        \snippetdoc sparsity.dox L_2nv

        \sa get_nz

        \contract
        checks { specs.HasNzAt self.nrow self.ncol self.colind self.row rr cc result }
        \endcontract

        \identifier{2nv} */
    bool has_nz(casadi_int rr, casadi_int cc) const;

    /** \brief Nonzero indices of the block of entries with rows \p rr and columns \p cc

        Returns one index per (row, column) combination, in column-major order over the
        block (all rows of the first column first); -1 marks a structural zero. Indices must
        be in range (no negative indices); otherwise an error is raised.

        \snippetdoc sparsity.dox L_cg

        \sa get_nz(rr, cc), sub

        \contract
        ensures { length result ≡ length rr * length cc }
        checks { specs.NzBlock self.colind self.row rr cc result }
        \endcontract

        \identifier{cg} */
    std::vector<casadi_int> get_nz(const std::vector<casadi_int>& rr,
                                    const std::vector<casadi_int>& cc) const;

    /** \brief Map flat (column-major) element indices to nonzero indices

        Each entry of \p indices is replaced by the nonzero index of that element, or by -1
        if the element is a structural zero. Entries that are already negative are left
        alone. The indices need not be sorted. An index of numel() or more raises an error.

        \snippetdoc sparsity.dox L_ch

        \sa find, nonzeros

        \identifier{ch} */
    void get_nz(std::vector<casadi_int>& SWIG_INOUT(indices)) const;

    /** \brief Nonzero indices of the entries in the lower triangular part (row >= col)

        \snippetdoc sparsity.dox L_2nw

        \sa get_upper, nnz_lower, tril

        \contract
        ensures { result ≡ specs.LowerNz self.ncol self.colind self.row }
        \endcontract

        \identifier{2nw} */
    std::vector<casadi_int> get_lower() const;

    /** \brief Nonzero indices of the entries in the upper triangular part (row <= col)

        \sa get_lower, nnz_upper, triu

        \snippetdoc sparsity.dox L_2nx

        \contract
        ensures { result ≡ specs.UpperNz self.ncol self.colind self.row }
        \endcontract

        \identifier{2nx} */
    std::vector<casadi_int> get_upper() const;

    /** \brief The pattern in compressed column storage: the colind and row vectors

        \snippetdoc sparsity.dox L_2ny

        \sa get_crs, get_triplet, get_colind, get_row

        \identifier{2ny} */
    void get_ccs(std::vector<casadi_int>& SWIG_OUTPUT(colind),
                std::vector<casadi_int>& SWIG_OUTPUT(row)) const;

    /** \brief The pattern in compressed row storage: the rowind and col vectors

        Equivalent to the compressed column storage of the transpose. Note that the
        resulting order of the nonzeros (row-major) differs from the storage order of the
        pattern.

        \snippetdoc sparsity.dox L_2nz

        \sa get_ccs, T

        \identifier{2nz} */
    void get_crs(std::vector<casadi_int>& SWIG_OUTPUT(rowind),
                std::vector<casadi_int>& SWIG_OUTPUT(col)) const;

    /** \brief The pattern in sparse triplet format: the row and column of every nonzero

        Inverse of triplet(): Sparsity.triplet(nrow, ncol, row, col) rebuilds the pattern.

        \snippetdoc sparsity.dox L_2o0

        \sa triplet, get_row, get_col

        \identifier{2o0} */
    void get_triplet(std::vector<casadi_int>& SWIG_OUTPUT(row),
                    std::vector<casadi_int>& SWIG_OUTPUT(col)) const;

    /** \brief Pattern of the submatrix with rows \p rr and columns \p cc

        This is the sparsity counterpart of slicing a matrix as A[rr, cc]. Indices may
        repeat and may be negative (counting from the end); an index out of range raises an
        error.

        \param rr Row indices of the submatrix
        \param cc Column indices of the submatrix
        \param ind1 If true, indices are one-based
        \return The len(rr)-by-len(cc) pattern and a mapping with one entry per nonzero
                of the result: nonzero k of the submatrix is nonzero mapping[k] of this
                pattern

        \snippetdoc sparsity.dox L_ci

        \sa get_nz, erase, pmult

        \identifier{ci} */
    Sparsity sub(const std::vector<casadi_int>& rr,
                 const std::vector<casadi_int>& cc,
                 std::vector<casadi_int>& SWIG_OUTPUT(mapping), bool ind1=false) const;

    /** \brief Pattern of a set of elements, arranged according to a given pattern

        \p rr lists one flat (column-major) element index per nonzero of \p sp. The result
        has the shape of \p sp and keeps the nonzeros of \p sp whose element in this
        pattern is a structural nonzero. This is the sparsity counterpart of indexing a
        matrix with a Sparsity or with a list of element indices.

        \param rr Flat element indices, length sp.nnz(); negative indices count from the
               end, out of range raises an error
        \param sp Pattern that lays out the result
        \param ind1 If true, indices are one-based
        \return The pattern and a mapping: nonzero k of the result is nonzero mapping[k]
                of this pattern

        \snippetdoc sparsity.dox L_cj

        \sa get_nz, find

        \identifier{cj} */
    Sparsity sub(const std::vector<casadi_int>& rr, const Sparsity& sp,
                 std::vector<casadi_int>& SWIG_OUTPUT(mapping), bool ind1=false) const;

    /** \brief Transposed pattern

        In Python, T is a property (sp.T); the method transpose() also returns the nonzero
        reordering.

        \snippetdoc sparsity.dox L_2o1

        \sa transpose, is_transpose, get_crs

        \contract
        ensures { result.nrow ≡ self.ncol }
        ensures { result.ncol ≡ self.nrow }
        ensures { length result.row ≡ length self.row }
        ensures { specs.Transposed self.colind self.row result.colind result.row }
        \endcontract

        \identifier{2o1} */
    Sparsity T() const;

    /** \brief Transposed pattern together with the reordering of the nonzeros

        \param invert_mapping Direction of the mapping
        \return The transposed pattern and a mapping of length nnz(). By default
                mapping[k] is the nonzero of the original pattern that becomes nonzero k
                of the transpose; with \p invert_mapping true, mapping[k] is the nonzero of
                the transpose that original nonzero k becomes.

        \snippetdoc sparsity.dox L_ck

        \sa T

        \identifier{ck} */
    Sparsity transpose(std::vector<casadi_int>& SWIG_OUTPUT(mapping),
                        bool invert_mapping=false) const;

    /** \brief Check whether \p y is the transpose of this pattern

        \snippetdoc sparsity.dox L_2o2

        \sa T, is_symmetric

        \contract
        ensures { (result ≡ true) → ((self.nrow ≡ y.ncol) × (self.ncol ≡ y.nrow) × (length self.row ≡ length y.row)) }
        \endcontract

        \identifier{2o2} */
    bool is_transpose(const Sparsity& y) const;

    /** \brief Check whether \p y is a reshape of this pattern

        True when both have the same number of elements and the same flat (column-major)
        nonzero positions, i.e. reshape(A, y.size()) has pattern \p y.

        \snippetdoc sparsity.dox L_2o3

        \sa reshape, find

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow * self.ncol ≡ y.nrow * y.ncol) × (length self.row ≡ length y.row) × specs.Reshaped self.nrow self.colind self.row y.nrow y.colind y.row) }
        \endcontract

        \identifier{2o3} */
    bool is_reshape(const Sparsity& y) const;

    /** \brief Check if the nonzero pattern is the Cartesian product of a row and a column subset

        If true, returns the (sorted) row and column index sets such that
        nz(i, j) <-> i in row and j in col. The nonzero buffer of a compactible
        matrix in CCS is laid out exactly as a column-major dense
        row.size() x col.size() matrix, so it can be consumed by dense kernels
        without gather/scatter. The index sets are returned in either case
        (the nonempty rows and columns); a pattern without nonzeros is compactible.

        \snippetdoc sparsity.dox L_2gf

        \sa rowcol

        \identifier{2gf} */
    bool is_compactible(std::vector<casadi_int>& SWIG_OUTPUT(row),
                        std::vector<casadi_int>& SWIG_OUTPUT(col)) const;

    /// @{
    /** \brief Combine two patterns of the same shape, as the result of a binary operation

        Models the pattern of f(x, y) applied elementwise, where \p y has this pattern's
        shape. An entry is kept in the result when both arguments are nonzero; an entry
        where only y is nonzero is kept unless \p f0x_is_zero (f(0, y) == 0) and an entry
        where only x is nonzero is kept unless \p function0_is_zero (f(x, 0) == 0).
        So combine(y, False, False) is the union (unite) and combine(y, True, True) is the
        intersection (intersect). A shape mismatch raises an error.

        The C++ overload with \p mapping returns, per nonzero of the union, bit 1 if the
        first argument is nonzero, bit 2 if the second is and bit 4 if the entry was
        dropped from the result.

        \param y Pattern with the same shape
        \param f0x_is_zero True if entries where only \p y is nonzero are structural zeros
        \param function0_is_zero True if entries where only this pattern is nonzero are
               structural zeros

        \snippetdoc sparsity.dox L_cl

        \sa unite, intersect

        \contract
        ensures { (self.nrow ≡ y.nrow) × (self.ncol ≡ y.ncol) }
        ensures { result.nrow ≡ self.nrow }
        ensures { result.ncol ≡ self.ncol }
        ensures { specs.Combined f0x_is_zero function0_is_zero self.colind self.row y.colind y.row result.colind result.row }
        \endcontract

        \identifier{cl} */
#ifndef SWIG
    Sparsity combine(const Sparsity& y, bool f0x_is_zero, bool function0_is_zero,
                            std::vector<unsigned char>& mapping) const;
#endif // SWIG
    Sparsity combine(const Sparsity& y, bool f0x_is_zero, bool function0_is_zero) const;
    /// @}

    /// @{
    /** \brief Union of two sparsity patterns of the same shape (also available as the + operator)

        The pattern of x + y for matrices with these patterns. A shape mismatch raises an
        error.

        \snippetdoc sparsity.dox L_cm

        \sa intersect, combine, is_subset

        \contract
        ensures { result.nrow ≡ self.nrow }
        ensures { result.ncol ≡ self.ncol }
        ensures { max (length self.row) (length y.row) ≤ length result.row }
        ensures { length result.row ≤ length self.row + length y.row }
        ensures { specs.Union self.colind self.row y.colind y.row result.colind result.row }
        \endcontract

        \identifier{cm} */
#ifndef SWIG
    Sparsity unite(const Sparsity& y, std::vector<unsigned char>& mapping) const;
#endif // SWIG
    Sparsity unite(const Sparsity& y) const;
    Sparsity operator+(const Sparsity& b) const;
    /// @}

    /// @{
    /** \brief Intersection of two sparsity patterns of the same shape (also the * operator)

        The pattern of the elementwise product x * y for matrices with these patterns.
        A shape mismatch raises an error. In MATLAB this is the .* operator; * and mtimes
        give the pattern of the matrix product.

        \snippetdoc sparsity.dox L_cn

        \sa unite, combine

        \contract
        ensures { result.nrow ≡ self.nrow }
        ensures { result.ncol ≡ self.ncol }
        ensures { length result.row ≤ min (length self.row) (length y.row) }
        ensures { specs.Intersection self.colind self.row y.colind y.row result.colind result.row }
        \endcontract

        \identifier{cn} */
#ifndef SWIG
    Sparsity intersect(const Sparsity& y,
                       std::vector<unsigned char>& mapping) const;
#endif // SWIG
    Sparsity intersect(const Sparsity& y) const;
    Sparsity operator*(const Sparsity& b) const;
    /// @}

    /** \brief Check whether every nonzero of this pattern is also a nonzero of \p rhs

        Both patterns must have the same shape, otherwise an error is raised. A pattern is
        a subset of itself and an all-zero pattern is a subset of any pattern of its shape.

        \snippetdoc sparsity.dox L_2o4

        \sa unite, intersect, is_equal

        \contract
        ensures { (result ≡ true) → (length self.row ≤ length rhs.row) }
        ensures { (result ≡ true) ↔ ((self.nrow ≡ rhs.nrow) × (self.ncol ≡ rhs.ncol) × specs.Subset self.colind self.row rhs.colind rhs.row) }
        \endcontract

        \identifier{2o4} */
    bool is_subset(const Sparsity& rhs) const;

    /** \brief Propagate a subset of a pattern through a sparsity cast

        \p X and \p Y have the same number of nonzeros and sparsity_cast(X, Y) maps nonzero k
        of X to nonzero k of Y. Given that this pattern is a subset of \p X, the result is
        the subset of \p Y made of the nonzeros of \p Y whose counterpart in \p X is in this
        pattern.

        \snippetdoc sparsity.dox L_246

        \sa sparsity_cast, is_subset

        \identifier{246} */
    Sparsity sparsity_cast_mod(const Sparsity& X, const Sparsity& Y) const;

    /** \brief Complement of the pattern: structural zeros become nonzeros and vice versa

        The result has the same shape; a dense pattern becomes all-zero and an all-zero
        pattern becomes dense.

        \snippetdoc sparsity.dox L_2o5

        \sa unite, intersect

        \contract
        ensures { result.nrow ≡ self.nrow }
        ensures { result.ncol ≡ self.ncol }
        ensures { length result.row + length self.row ≡ self.nrow * self.ncol }
        ensures { specs.Complement self.nrow self.ncol self.colind self.row result.colind result.row }
        \endcontract

        \identifier{2o5} */
    Sparsity pattern_inverse() const;

#ifndef SWIG
    /** \brief Propagate sparsity using 0-1 logic through a matrix product,

     * no memory allocation: <tt>z = mul(x, y)</tt> with work vector
     * Forward mode.

     \snippetdoc sparsity.dox L_co

        \identifier{co} */
    static void mul_sparsityF(const bvec_t* x, const Sparsity& x_sp,
                              const bvec_t* y, const Sparsity& y_sp,
                              bvec_t* z, const Sparsity& z_sp,
                              bvec_t* w);

    /** \brief Propagate signal activity through a matrix product, forward mode
     *
     * Like mul_sparsityF, but combines the two factors of each term with AND rather
     * than OR (an inactive factor annihilates that term), so an output is active only
     * where some term has both factors active. No memory allocation; work vector w.

     \snippetdoc sparsity.dox L_2in

        \identifier{2in} */
    static void mul_activityF(const bvec_t* x, const Sparsity& x_sp,
                              const bvec_t* y, const Sparsity& y_sp,
                              bvec_t* z, const Sparsity& z_sp,
                              bvec_t* w);

    /** \brief Propagate sparsity using 0-1 logic through a matrix product,

     * no memory allocation: <tt>z = mul(x, y)</tt> with work vector
     * Reverse mode.

     \snippetdoc sparsity.dox L_cp

        \identifier{cp} */
    static void mul_sparsityR(bvec_t* x, const Sparsity& x_sp,
                              bvec_t* y, const Sparsity& y_sp,
                              bvec_t* z, const Sparsity& z_sp,
                              bvec_t* w);
#endif //SWIG

#if !defined(SWIG) || defined(SWIGRATTLE)
    /// \cond INTERNAL
    /// @{
    /** \brief Accessed by SparsityInterface

        \identifier{cq} */
    static Sparsity horzcat(const std::vector<Sparsity> & sp);
    static Sparsity vertcat(const std::vector<Sparsity> & sp);
    static Sparsity blockcat(const std::vector< std::vector< Sparsity > > &v);
    static Sparsity diagcat(const std::vector< Sparsity > &v);
    static std::vector<Sparsity>
      horzsplit(const Sparsity& x, const std::vector<casadi_int>& offset);
    static std::vector<Sparsity>
      vertsplit(const Sparsity& x, const std::vector<casadi_int>& offset);
    static std::vector<Sparsity>
      diagsplit(const Sparsity& x,
                const std::vector<casadi_int>& offset1,
                const std::vector<casadi_int>& offset2);
    /** \brief Pattern of the matrix product x*y

        \contract
        ensures { x.ncol ≡ y.nrow }
        ensures { result.nrow ≡ x.nrow }
        ensures { result.ncol ≡ y.ncol }
        ensures { specs.Product x.ncol x.colind x.row y.colind y.row result.colind result.row }
        \endcontract
    */
    static Sparsity mtimes(const Sparsity& x, const Sparsity& y,
                           const std::string& blas = "reference");
    static Sparsity mac(const Sparsity& x, const Sparsity& y, const Sparsity& z,
                        const std::string& /*blas*/ = "reference") { return z;}
    /** \brief Pattern of x with its entries, in column-major order, laid out nrow by ncol

        \contract
        ensures { result.nrow ≡ nrow }
        ensures { result.ncol ≡ ncol }
        ensures { nrow * ncol ≡ x.nrow * x.ncol }
        ensures { length result.row ≡ length x.row }
        ensures { specs.Reshaped x.nrow x.colind x.row nrow result.colind result.row }
        \endcontract
    */
    static Sparsity reshape(const Sparsity& x, casadi_int nrow, casadi_int ncol);
    /** \brief Pattern sp, of which x is a reshape

        \contract
        ensures { (x.nrow * x.ncol ≡ sp.nrow * sp.ncol) × (length x.row ≡ length sp.row) × specs.Reshaped x.nrow x.colind x.row sp.nrow sp.colind sp.row }
        ensures { (result.nrow ≡ sp.nrow) × (result.ncol ≡ sp.ncol) × (result.colind ≡ sp.colind) × (result.row ≡ sp.row) }
        \endcontract
    */
    static Sparsity reshape(const Sparsity& x, const Sparsity& sp);
    /** \brief Pattern sp, with as many nonzeros as x

        \contract
        ensures { length x.row ≡ length sp.row }
        ensures { (result.nrow ≡ sp.nrow) × (result.ncol ≡ sp.ncol) × (result.colind ≡ sp.colind) × (result.row ≡ sp.row) }
        \endcontract
    */
    static Sparsity sparsity_cast(const Sparsity& x, const Sparsity& sp);
    /** \brief Structural rank

        \contract
        ensures { result ≤ min x.nrow x.ncol }
        ensures { result ≤ length x.row }
        ensures { 0 < length x.row → 1 ≤ result }
        checks { specs.SprankIs x.nrow x.ncol x.colind x.row result }
        \endcontract
    */
    static casadi_int sprank(const Sparsity& x);
    /** \brief Number of nonzeros of the matrix product x*A

        \contract
        ensures { x.ncol ≡ A.nrow }
        checks { specs.ProductNnz x.ncol x.colind x.row A.colind A.row result }
        \endcontract
    */
    static casadi_int norm_0_mul(const Sparsity& x, const Sparsity& A);
    /** \brief Pattern of the Kronecker product

        \contract
        ensures { result.nrow ≡ a.nrow * b.nrow }
        ensures { result.ncol ≡ a.ncol * b.ncol }
        ensures { length result.row ≡ length a.row * length b.row }
        ensures { specs.Kron b.nrow b.ncol a.colind a.row b.colind b.row result.colind result.row }
        \endcontract
    */
    static Sparsity kron(const Sparsity& a, const Sparsity& b);

    /** \brief Output sparsity of casadi::KronContract
     *
     * Given an (mA*mB, nA*nB) pattern `sp_m` and an (xrow, xcol) pattern
     * `sp_x`, computes the output sparsity. Both modes share the same
     * `(yrow, ycol) = sp_m.size() / sp_x.size()` shape; what differs is
     * which axis pair indexes the output:
     *
     * - `inner = true`:  (i, j) ∈ y iff ∃ (r, s) ∈ sp_x with
     *                    (i*xrow + r, j*xcol + s) ∈ sp_m;
     *                    output indexed by the outer block of M.
     * - `inner = false`: (r, s) ∈ y iff ∃ (i, j) ∈ sp_x with
     *                    (i*yrow + r, j*ycol + s) ∈ sp_m;
     *                    output indexed by the inner block of M.

        \identifier{2hn} */
    static Sparsity kron_contract(const Sparsity& sp_m, const Sparsity& sp_x, bool inner);
    /** \brief The entries of x with i ≤ j, or i < j without the diagonal

        \contract
        ensures { result.nrow ≡ x.nrow }
        ensures { result.ncol ≡ x.ncol }
        ensures { specs.TriuOf includeDiagonal x.colind x.row result.colind result.row }
        \endcontract
    */
    static Sparsity triu(const Sparsity& x, bool includeDiagonal=true);

    /** \brief The entries of x with i ≥ j, or i > j without the diagonal

        \contract
        ensures { result.nrow ≡ x.nrow }
        ensures { result.ncol ≡ x.ncol }
        ensures { specs.TrilOf includeDiagonal x.colind x.row result.colind result.row }
        \endcontract
    */
    static Sparsity tril(const Sparsity& x, bool includeDiagonal=true);

    /** \brief Pattern of the row sums: entry i iff row i of x has an entry

        \contract
        ensures { result.nrow ≡ x.nrow }
        ensures { result.ncol ≡ 1 }
        ensures { specs.RowsUsed x.ncol x.colind x.row result.colind result.row }
        \endcontract
    */
    static Sparsity sum2(const Sparsity &x);

    /** \brief Pattern of the column sums: entry j iff column j of x has an entry

        \contract
        ensures { result.nrow ≡ 1 }
        ensures { result.ncol ≡ x.ncol }
        ensures { specs.ColsUsed x.nrow x.colind x.row result.colind result.row }
        \endcontract
    */
    static Sparsity sum1(const Sparsity &x);
    /// @}
    /// \endcond
#endif // !SWIG || SWIGRATTLE

    /** \brief Enlarge the pattern in place by inserting empty rows and columns

        The existing nonzeros are kept and scattered: row i of the old pattern becomes row
        rr[i] and column j becomes column cc[j] of the new nrow-by-ncol pattern, so that
        B[rr, cc] has the old pattern. The new rows and columns are structural zeros.
        Nonzero indices are unchanged. The object is rebound to the new pattern.

        \param nrow New number of rows
        \param ncol New number of columns
        \param rr New row of every old row: length size1(), strictly increasing, entries
               in [0, nrow); negative entries count from the end
        \param cc New column of every old column: length size2(), strictly increasing,
               entries in [0, ncol)
        \param ind1 If true, indices are one-based

        A wrong length or an index out of range raises an error.

        \snippetdoc sparsity.dox L_cr

        \sa enlargeRows, enlargeColumns, resize, erase

        \identifier{cr} */
    void enlarge(casadi_int nrow, casadi_int ncol,
                  const std::vector<casadi_int>& rr,
                  const std::vector<casadi_int>& cc, bool ind1=false);

    /** \brief Enlarge the pattern in place by inserting empty rows

        Same as enlarge with the columns left unchanged.

        \param nrow New number of rows
        \param rr New row of every old row, length size1(), strictly increasing
        \param ind1 If true, indices are one-based

        \snippetdoc sparsity.dox L_cs

        \sa enlarge, enlargeColumns

        \identifier{cs} */
    void enlargeRows(casadi_int nrow, const std::vector<casadi_int>& rr, bool ind1=false);

    /** \brief Enlarge the pattern in place by inserting empty columns

        Same as enlarge with the rows left unchanged.

        \param ncol New number of columns
        \param cc New column of every old column, length size2(), strictly increasing
        \param ind1 If true, indices are one-based

        \snippetdoc sparsity.dox L_ct

        \sa enlarge, enlargeRows

        \identifier{ct} */
    void enlargeColumns(casadi_int ncol, const std::vector<casadi_int>& cc, bool ind1=false);

    /** \brief Dense pattern of the same shape, with the flat index of every nonzero

        \return The dense pattern and a mapping of length nnz(): mapping[k] is the flat
                (column-major) element index of nonzero k, as returned by find()

        \snippetdoc sparsity.dox L_cu

        \sa find, dense

        \identifier{cu} */
    Sparsity makeDense(std::vector<casadi_int>& SWIG_OUTPUT(mapping)) const;

    /** \brief Turn the entries with rows \p rr and columns \p cc into structural zeros, in place

        The shape is unchanged: only the nonzeros in the block rr x cc are removed. An
        entry is removed when its row is in \p rr and its column is in \p cc, so an empty
        \p rr or \p cc removes nothing. Indices may be unsorted and negative (counting from
        the end); out of range raises an error. The object is rebound to the new pattern.

        \param rr Rows of the block to clear
        \param cc Columns of the block to clear
        \param ind1 If true, indices are one-based
        \return Mapping of length nnz() of the result: nonzero k of the result was nonzero
                mapping[k] of the original pattern

        \snippetdoc sparsity.dox L_cv

        \sa erase(rr), sub, enlarge

        \identifier{cv} */
    std::vector<casadi_int> erase(const std::vector<casadi_int>& rr,
                                  const std::vector<casadi_int>& cc, bool ind1=false);

    /** \brief Turn the entries with flat (column-major) indices \p rr into structural zeros

        The shape is unchanged. Indices may be unsorted and negative; out of range raises an
        error. The object is rebound to the new pattern.

        \param rr Flat element indices, in [0, numel())
        \param ind1 If true, indices are one-based
        \return Mapping of length nnz() of the result: nonzero k of the result was nonzero
                mapping[k] of the original pattern

        \snippetdoc sparsity.dox L_cw

        \sa erase(rr, cc), find

        \identifier{cw} */
    std::vector<casadi_int> erase(const std::vector<casadi_int>& rr, bool ind1=false);

    /** \brief Append a pattern below this one, in place (vertical concatenation)

        The number of columns must match, otherwise an error is raised; a 0-by-0 pattern on
        either side is ignored. Equivalent to rebinding to vertcat(self, sp); only cheap
        when both are column vectors.

        \snippetdoc sparsity.dox L_2o6

        \sa appendColumns, vertcat

        \identifier{2o6} */
    void append(const Sparsity& sp);

    /** \brief Append a pattern to the right of this one, in place (horizontal concatenation)

        The number of rows must match, otherwise an error is raised; a 0-by-0 pattern on
        either side is ignored. Equivalent to rebinding to horzcat(self, sp).

        \snippetdoc sparsity.dox L_2o7

        \sa append, horzcat

        \identifier{2o7} */
    void appendColumns(const Sparsity& sp);

    /** \brief Check whether the pattern is 1-by-1

        \param scalar_and_dense If true, additionally require the single entry to be a
               nonzero (a 1-by-1 pattern with zero nonzeros is a structural zero)

        \snippetdoc sparsity.dox L_2o8

        \sa scalar, is_dense

        \contract
        ensures { (scalar_and_dense ≡ false) → ((result ≡ true) ↔ ((self.nrow ≡ 1) × (self.ncol ≡ 1))) }
        ensures { (scalar_and_dense ≡ true) → ((result ≡ true) ↔ ((self.nrow ≡ 1) × (self.ncol ≡ 1) × (length self.row ≡ 1))) }
        \endcontract

        \identifier{2o8} */
    bool is_scalar(bool scalar_and_dense=false) const;

    /** \brief Check whether every entry is a structural nonzero, i.e. nnz() == numel()

        An empty pattern (a zero dimension) is dense. Note that a DM built from a nested
        list is dense even if it holds numerical zeros.

        \snippetdoc sparsity.dox L_2o9

        \sa dense, density, makeDense

        \contract
        ensures { (result ≡ true) ↔ (length self.row ≡ self.nrow * self.ncol) }
        \endcontract

        \identifier{2o9} */
    bool is_dense() const;

    /** \brief Check whether the pattern is a row vector, i.e. size1() == 1

        The number of columns (including zero) and the nonzeros play no role.

        \snippetdoc sparsity.dox L_cx

        \sa is_column, is_vector

        \contract
        ensures { (result ≡ true) ↔ (self.nrow ≡ 1) }
        \endcontract

        \identifier{cx} */
    bool is_row() const;

    /** \brief Check whether the pattern is a column vector, i.e. size2() == 1

        \snippetdoc sparsity.dox L_cy

        \sa is_row, is_vector

        \contract
        ensures { (result ≡ true) ↔ (self.ncol ≡ 1) }
        \endcontract

        \identifier{cy} */
    bool is_column() const;

    /** \brief Check whether the pattern is a row or a column vector

        A 1-by-1 pattern is a vector; a 0-by-3 pattern is not.

        \snippetdoc sparsity.dox L_cz

        \sa is_row, is_column

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ 1) ⊎ (self.ncol ≡ 1)) }
        \endcontract

        \identifier{cz} */
    bool is_vector() const;

    /** \brief Check whether the pattern is square with exactly the full diagonal as nonzeros

        True only for Sparsity.diag(n) (including n == 0); a rectangular diagonal pattern,
        an all-zero square pattern or a pattern with off-diagonal entries is not diagonal.

        \snippetdoc sparsity.dox L_247

        \sa diag, nnz_diag

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ self.ncol) × (specs.NnzDiag self.ncol self.colind self.row ≡ self.nrow) × (length self.row ≡ self.nrow)) }
        \endcontract

        \identifier{247} */
    bool is_diag() const;

    /** \brief Check whether the number of rows equals the number of columns

        \snippetdoc sparsity.dox L_248

        \contract
        ensures { (result ≡ true) ↔ (self.nrow ≡ self.ncol) }
        \endcontract

        \identifier{248} */
    bool is_square() const;

    /** \brief Check whether the pattern equals its transpose

        Structural symmetry only: (i, j) is a nonzero if and only if (j, i) is. Required by
        amd, ldl and the star colorings. A rectangular pattern is never symmetric.

        \snippetdoc sparsity.dox L_249

        \sa is_transpose, T

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ self.ncol) × specs.Transposed self.colind self.row self.colind self.row) }
        \endcontract

        \identifier{249} */
    bool is_symmetric() const;

    /** \brief Check whether all nonzeros are on or above the diagonal (row <= col)

        \param strictly If true, require row < col (no diagonal entries)

        Defined for any shape; a pattern without nonzeros is upper triangular.

        \snippetdoc sparsity.dox L_24a

        \sa is_tril, upper, triu, nnz_upper

        \contract
        ensures { (result ≡ true) ↔ (specs.NnzUpper strictly self.ncol self.colind self.row ≡ length self.row) }
        \endcontract

        \identifier{24a} */
    bool is_triu(bool strictly = false) const;

    /** \brief Check whether all nonzeros are on or below the diagonal (row >= col)

        \param strictly If true, require row > col (no diagonal entries)

        \snippetdoc sparsity.dox L_24b

        \sa is_triu, lower, tril, nnz_lower

        \contract
        ensures { (result ≡ true) ↔ (specs.NnzLower strictly self.ncol self.colind self.row ≡ length self.row) }
        \endcontract

        \identifier{24b} */
    bool is_tril(bool strictly = false) const;

    /** \brief Check whether a square pattern is structurally singular

        True when the structural rank (sprank) is smaller than the size, i.e. no choice
        of nonzero values can make a matrix with this pattern invertible. A non-square
        pattern raises an error.

        \snippetdoc sparsity.dox L_24c

        \sa sprank, btf

        \contract
        ensures { self.nrow ≡ self.ncol }
        checks { specs.SingularIs self.nrow self.ncol self.colind self.row result }
        \endcontract

        \identifier{24c} */
    bool is_singular() const;

    /** \brief Check whether the pattern is that of a permutation matrix

        A square pattern with exactly one nonzero in every row and every column, so that
        multiplying a dense vector permutes its entries. Equivalent to is_orthonormal().

        \snippetdoc sparsity.dox L_24d

        \sa permutation, permutation_vector, is_selection, is_orthonormal

        \contract
        ensures { (result ≡ true) ↔ ((self.nrow ≡ self.ncol) × specs.RowsExactly 1 self.nrow self.ncol self.colind self.row × specs.ColsExactly 1 self.ncol self.colind) }
        \endcontract

        \identifier{24d} */
    bool is_permutation() const;

    /** \brief Check whether the pattern is that of a selection matrix

        A selection matrix S picks a subset of the entries of a dense vector: S @ v is a
        vector of distinct entries of v. The pattern has at most one nonzero per column and
        exactly one per row. Equivalent to is_orthonormal_rows(allow_empty).

        \param allow_empty If true, rows without nonzeros are allowed (the result may
               contain structural zeros)

        \snippetdoc sparsity.dox L_24e

        \sa is_permutation, is_orthonormal_rows

        \contract
        ensures { (allow_empty ≡ false) → ((result ≡ true) ↔ (specs.RowsExactly 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        ensures { (allow_empty ≡ true) → ((result ≡ true) ↔ (specs.RowsAtMost 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        \endcontract

        \identifier{24e} */
    bool is_selection(bool allow_empty=false) const;

    /** \brief Check whether every row and every column has at most one nonzero

        Without \p allow_empty the pattern must also be square with exactly one nonzero
        per row and column (a permutation pattern). With \p allow_empty, rows and columns
        without nonzeros are disregarded and the shape may be rectangular.

        \param allow_empty Disregard empty rows and columns in the analysis

        \snippetdoc sparsity.dox L_24f

        \sa is_orthonormal_rows, is_orthonormal_columns, is_permutation

        \contract
        ensures { (allow_empty ≡ false) → ((result ≡ true) ↔ ((self.nrow ≡ self.ncol) × specs.RowsExactly 1 self.nrow self.ncol self.colind self.row × specs.ColsExactly 1 self.ncol self.colind)) }
        ensures { (allow_empty ≡ true) → ((result ≡ true) ↔ (specs.RowsAtMost 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        \endcontract

        \identifier{24f} */
    bool is_orthonormal(bool allow_empty=false) const;

    /** \brief Check whether the rows are orthonormal: one nonzero per row, at most one per column

        Without \p allow_empty the pattern must have at most as many rows as columns and
        exactly one nonzero per row. With \p allow_empty, rows without nonzeros are
        disregarded.

        \param allow_empty Disregard empty rows in the analysis

        \snippetdoc sparsity.dox L_24g

        \sa is_orthonormal_columns, is_selection

        \contract
        ensures { (allow_empty ≡ false) → ((result ≡ true) ↔ (specs.RowsExactly 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        ensures { (allow_empty ≡ true) → ((result ≡ true) ↔ (specs.RowsAtMost 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        \endcontract

        \identifier{24g} */
    bool is_orthonormal_rows(bool allow_empty=false) const;

    /** \brief Check whether the columns are orthonormal (see is_orthonormal_rows)

        Without \p allow_empty the pattern must have at most as many columns as rows and
        exactly one nonzero per column. With \p allow_empty, columns without nonzeros are
        disregarded.

        \param allow_empty Disregard empty columns in the analysis

        \sa is_orthonormal_rows, is_orthonormal

        \snippetdoc sparsity.dox L_24h

        \contract
        ensures { (allow_empty ≡ false) → ((result ≡ true) ↔ (specs.RowsAtMost 1 self.nrow self.ncol self.colind self.row × specs.ColsExactly 1 self.ncol self.colind)) }
        ensures { (allow_empty ≡ true) → ((result ≡ true) ↔ (specs.RowsAtMost 1 self.nrow self.ncol self.colind self.row × specs.ColsAtMost 1 self.ncol self.colind)) }
        \endcontract

        \identifier{24h} */
    bool is_orthonormal_columns(bool allow_empty=false) const;

    /** \brief Check whether the row indices are increasing within every column

        A pattern constructed through the public interface always satisfies this: row
        indices are sorted and unique within a column.

        \param strictly If true (default), duplicate rows within a column are not allowed

        \snippetdoc sparsity.dox L_d0

        \sa removeDuplicates

        \contract
        ensures { result ≡ true }
        \endcontract

        \identifier{d0} */
    bool rowsSequential(bool strictly=true) const;

    /** \brief Remove duplicate entries, in place

        Patterns created through the public interface have no duplicates, so this is a
        no-op for them. The entries of \p mapping (one per nonzero) corresponding to the
        removed duplicates are removed as well.

        \param mapping Vector of length nnz(), filtered in the same way as the nonzeros

        \snippetdoc sparsity.dox L_d1

        \sa rowsSequential, triplet

        \identifier{d1} */
    void removeDuplicates(std::vector<casadi_int>& SWIG_INOUT(mapping));

#ifndef SWIG
    typedef std::unordered_multimap<std::size_t, WeakRef> CachingMap;

    /// Cached sparsity patterns
    static CachingMap& getCache();

#ifdef CASADI_WITH_THREADSAFE_SYMBOLICS
    // Safe access to CachingMap
    static std::mutex cachingmap_mtx;
#endif //CASADI_WITH_THREADSAFE_SYMBOLICS

    /// (Dense) scalar
    static const Sparsity& getScalar();

    /// (Sparse) scalar
    static const Sparsity& getScalarSparse();

    /// Empty zero-by-zero
    static const Sparsity& getEmpty();

#endif //SWIG

    /** \brief Elimination tree of the pattern

        Returns, for every column, the index of its parent in the elimination tree, or -1
        for a root. See Direct Methods for Sparse Linear Systems by Davis (2006).
        With \p ata false the result matches MATLAB's etree(A) with zero-based indices
        (the pattern is treated as symmetric, only the upper triangular part is used);
        with \p ata true it matches etree(A, 'col'), the tree of A'*A.

        The implementation is a modified version of cs_etree in CSparse
        Copyright(c) Timothy A. Davis, 2006-2009
        Licensed as a derivative work under the GNU LGPL

        \snippetdoc sparsity.dox L_d2

        \sa ldl, qr_sparse, amd

        \contract
        ensures { length result ≡ self.ncol }
        checks { specs.EtreeOf self.nrow self.ncol self.colind self.row ata result }
        \endcontract

        \identifier{d2} */
    std::vector<casadi_int> etree(bool ata=false) const;

    /** \brief Symbolic LDL factorization of a symmetric pattern

        Computes the pattern of the factor in A[p, p] = L*D*L^T, where L is unit lower
        triangular. Returns the pattern of the strictly upper triangular L^T (the unit
        diagonal is not stored) and the ordering p. A non-symmetric pattern raises an error.
        The numerical counterpart is ldl() applied to a matrix.

        \param amd If true (default), a fill-reducing AMD ordering is computed and returned
               in p; if false, p is the identity
        \return Pattern of L^T and the permutation vector p

        \snippetdoc sparsity.dox L_d3

        The implementation is a modified version of LDL
        Copyright(c) Timothy A. Davis, 2005-2013
        Licensed as a derivative work under the GNU LGPL

        \sa amd, etree, qr_sparse

        \identifier{d3} */
    Sparsity ldl(std::vector<casadi_int>& SWIG_OUTPUT(p), bool amd=true) const;

    /** \brief Symbolic QR factorization

        Computes the patterns of V (the Householder vectors, a compact representation of Q)
        and R for the factorization of this pattern with its columns permuted by pc, plus
        the row permutation prinv used by the numerical factorization (qr_sparse on a
        matrix) and solution. V and R may have more rows than the pattern (the matrix is
        extended with zero rows when it has fewer rows than columns in the structural sense).

        \param amd If true (default), the columns are reordered with the AMD ordering of
               A^T*A, returned in pc; if false, pc is the identity
        \return V, R, prinv, pc

        \snippetdoc sparsity.dox L_d4

        The implementation is a modified version of CSparse
        Copyright(c) Timothy A. Davis, 2006-2009
        Licensed as a derivative work under the GNU LGPL

        \sa ldl, amd, etree

        \identifier{d4} */
    void qr_sparse(Sparsity& SWIG_OUTPUT(V), Sparsity& SWIG_OUTPUT(R),
                   std::vector<casadi_int>& SWIG_OUTPUT(prinv),
                   std::vector<casadi_int>& SWIG_OUTPUT(pc), bool amd=true) const;

    /** \brief Depth-first search on the adjacency graph of the sparsity

        Low-level building block of scc (cs_dfs in CSparse). Starting from column \p j, it
        visits the columns reachable through the nonzeros and writes them, in reverse
        finishing order, into \p xi below position \p top. See Direct Methods for Sparse
        Linear Systems by Davis (2006).

        \param j Start node (column)
        \param top Current top of the output stack in \p xi
        \param xi Output stack, length at least size2(); the visited nodes are stored in
               xi[new_top:top]
        \param pstack Work vector, length at least size2()
        \param pinv Inverse row permutation, or an empty vector for none
        \param marked Visited flags per node, updated in place
        \return The new top of the stack, with the updated xi, pstack and marked vectors

        \snippetdoc sparsity.dox L_d5

        \sa scc

        \identifier{d5} */
    casadi_int dfs(casadi_int j, casadi_int top, std::vector<casadi_int>& SWIG_INOUT1(xi),
            std::vector<casadi_int>& SWIG_INOUT2(pstack),
            const std::vector<casadi_int>& pinv, std::vector<bool>& SWIG_INOUT3(marked)) const;

    /** \brief Strongly connected components of the directed graph of a square pattern

        Node j is the j-th row/column and nonzero (i, j) is an edge from j to i.
        See Direct Methods for Sparse Linear Systems by Davis (2006).

        \return The number of components n, the node indices grouped by component, and the
                offsets (length n+1): component i consists of the nodes
                index[offset[i]], ..., index[offset[i+1]-1], in increasing order.

        The components are ordered so that the symmetric permutation A[index, index] is
        block upper triangular with n diagonal blocks; for a symmetric pattern it is block
        diagonal, with the block boundaries given by offset.

        The implementation is a modified version of cs_scc in CSparse
        Copyright(c) Timothy A. Davis, 2006-2009
        Licensed as a derivative work under the GNU LGPL

        \snippetdoc sparsity.dox L_d6

        \sa btf, dfs

        \identifier{d6} */
    casadi_int scc(std::vector<casadi_int>& SWIG_OUTPUT(index),
            std::vector<casadi_int>& SWIG_OUTPUT(offset)) const;

    /** \brief Block triangular form (BTF) through the Dulmage-Mendelsohn decomposition

        Computes a row permutation and a column permutation that bring the pattern into
        block lower triangular form, see Direct Methods for Sparse Linear Systems by
        Davis (2006). The pattern may be rectangular.

        \return
          - the number of fine blocks nb
          - rowperm, colperm: row and column permutation vectors, so that
            A[rowperm, colperm] is in block lower triangular form
          - rowblock, colblock (length nb+1): block k spans rows rowblock[k] to
            rowblock[k+1]-1 and columns colblock[k] to colblock[k+1]-1 of the permuted
            matrix
          - coarse_rowblock, coarse_colblock (length 5): boundaries of the coarse
            decomposition into the underdetermined, square (well-determined) and
            overdetermined parts; coarse_colblock[3] is the structural rank (sprank)

        Only structure is used: the distance of entries to the diagonal plays no role, so
        a randomly permuted block-diagonal matrix is not necessarily brought back to block
        diagonal form, and the row and column permutations differ in general, which
        destroys symmetry. The result is cached in the pattern.

        The implementation is a modified version of cs_dmperm in CSparse
        Copyright(c) Timothy A. Davis, 2006-2009
        Licensed as a derivative work under the GNU LGPL

        \snippetdoc sparsity.dox L_d7

        \sa scc, sprank, is_singular

        \identifier{d7} */
    casadi_int btf(std::vector<casadi_int>& SWIG_OUTPUT(rowperm),
            std::vector<casadi_int>& SWIG_OUTPUT(colperm),
            std::vector<casadi_int>& SWIG_OUTPUT(rowblock),
            std::vector<casadi_int>& SWIG_OUTPUT(colblock),
            std::vector<casadi_int>& SWIG_OUTPUT(coarse_rowblock),
            std::vector<casadi_int>& SWIG_OUTPUT(coarse_colblock)) const;

    /** \brief Approximate minimum degree (AMD) ordering of a symmetric pattern

        Fill-reducing ordering p to apply to a symmetric linear system before factorization:
        factorize A[p, p] instead of A. The pattern must be symmetric, otherwise an error is
        raised; for an unsymmetric A, order the pattern of A^T*A (as qr_sparse does).
        Used by ldl and qr_sparse when their \p amd argument is true.

        The implementation is a modified version of cs_amd in CSparse
        Copyright(c) Timothy A. Davis, 2006-2009
        Licensed as a derivative work under the GNU LGPL

        \snippetdoc sparsity.dox L_d8

        \sa ldl, qr_sparse, etree, is_symmetric

        \contract
        ensures { self.nrow ≡ self.ncol }
        ensures { length result ≡ self.ncol }
        ensures { specs.IsPerm result }
        \endcontract

        \identifier{d8} */
    std::vector<casadi_int> amd() const;

#ifndef SWIG
    /** \brief Propagate sparsity through a linear solve

    \snippetdoc sparsity.dox L_d9

        \identifier{d9} */
    void spsolve(bvec_t* X, bvec_t* B, bool tr) const;
#endif // SWIG

    /** \brief Flat (column-major) element index of every nonzero

        Returns, in nonzero order, the position each nonzero would have in a dense
        column-major matrix of the same shape: row + col*size1(). Indexing a dense matrix
        A of this shape with the result picks the entries that are nonzeros of the pattern.
        Inverse of nonzeros(). For a dense pattern this is 0, ..., numel()-1.

        \param ind1 If true, the indices are one-based

        \snippetdoc sparsity.dox L_da

        \sa nonzeros, get_nz, makeDense

        \contract
        ensures { length result ≡ length self.row }
        ensures { specs.FindOf ind1 self.nrow self.ncol self.colind self.row result }
        \endcontract

        \identifier{da} */
    std::vector<casadi_int> find(bool ind1=SWIG_IND1) const;

#ifndef SWIG
    /// Get the location of all nonzero elements (inplace version)
    void find(std::vector<casadi_int>& loc, bool ind1=false) const;
#endif // SWIG

    /** \brief Unidirectional (column) coloring for compressed Jacobian evaluation

        Greedy distance-2 coloring (Algorithm 3.1 in Gebremedhin, Manne and Pothen,
        What Color Is Your Jacobian?, SIAM Rev. 47(4), 2006): columns that have no row in
        common may share a color, so that one directional derivative per color recovers
        all nonzeros. This is the coloring used for forward-mode Jacobians (and, applied
        to the transpose, for reverse mode).

        \param AT The transpose of this pattern, if already available; a null Sparsity
               (default) computes it
        \param cutoff If more than this many colors are needed, a null Sparsity is
               returned instead
        \return A size2()-by-ncolors pattern: column c lists the columns of this pattern
                that received color c

        \snippetdoc sparsity.dox L_db

        \sa star_coloring, star_coloring_new

        \identifier{db} */
    Sparsity uni_coloring(const Sparsity& AT=Sparsity(),
                          casadi_int cutoff = std::numeric_limits<casadi_int>::max()) const;

    /** \brief Star coloring of a symmetric pattern, with the color that recovers each nonzero

        Front end to star_coloring and star_coloring2 for compressed Hessian evaluation.
        A non-symmetric pattern raises an error.

        \param opts Options: "new_algo" (bool, default false) selects star_coloring2
               instead of star_coloring; "largest_first" (bool, default true) selects the
               largest-first ordering; "cutoff" (int) returns a null pattern when more
               colors are needed
        \return The coloring (a size2()-by-ncolors pattern as in uni_coloring) and
                which_color, one entry per nonzero: the color whose directional derivative
                yields that nonzero, or -1 when the nonzero is obtained from its symmetric
                counterpart instead (the lowest color index is preferred)

        \snippetdoc sparsity.dox L_2jz

        \sa star_coloring, star_coloring2, uni_coloring

        \identifier{2jz} */
    Sparsity star_coloring_new(std::vector<casadi_int>& SWIG_OUTPUT(which_color),
        const Dict& opts=Dict()) const;

    /** \brief Star coloring of a symmetric pattern (greedy distance-2 coloring)

        Algorithm 4.1 in Gebremedhin, Manne and Pothen, What Color Is Your Jacobian?,
        SIAM Rev. 47(4), 2006. Exploits symmetry so that fewer colors than uni_coloring
        are needed to recover all nonzeros of a Hessian. A non-symmetric pattern raises an
        error.

        \param ordering 0 for the natural column order, 1 (default) to color in
               largest_first() order
        \param cutoff If more than this many colors are needed, a null Sparsity is
               returned
        \return A size2()-by-ncolors pattern: column c lists the columns with color c

        \snippetdoc sparsity.dox L_dc

        \sa star_coloring_new, star_coloring2, uni_coloring, largest_first

        \identifier{dc} */
    Sparsity star_coloring(casadi_int ordering = 1,
                            casadi_int cutoff = std::numeric_limits<casadi_int>::max()) const;

    /** \brief Star coloring of a symmetric pattern with the newer algorithm

        Algorithm 4.1 in Gebremedhin, Tarafdar, Manne and Pothen, New Acyclic and Star
        Coloring Algorithms with Application to Computing Hessians, SIAM J. Sci. Comput.
        29(3), 2007. Same arguments and return value as star_coloring.

        \snippetdoc sparsity.dox L_dd

        \sa star_coloring, star_coloring_new

        \identifier{dd} */
    Sparsity star_coloring2(casadi_int ordering = 1,
                            casadi_int cutoff = std::numeric_limits<casadi_int>::max()) const;

    /** \brief Column indices ordered by decreasing number of nonzeros

        Columns with the same number of nonzeros keep their relative order. Used as the
        ordering of the star colorings.

        \snippetdoc sparsity.dox L_de

        \sa star_coloring

        \contract
        ensures { length result ≡ self.ncol }
        ensures { specs.IsPerm result }
        ensures { specs.LargestFirst self.colind result }
        \endcontract

        \identifier{de} */
    std::vector<casadi_int> largest_first() const;

    /** \brief Permute the rows and/or columns of the pattern

        Nonzero (i, j) moves to (p[i], p[j]) when both rows and columns are permuted, to
        (p[i], j) for rows only and to (i, p[j]) for columns only. In matrix terms this is
        P^T*A*P, P^T*A or A*P with P the matrix of Sparsity.permutation(p). With
        \p invert_permutation the inverse of p is used instead, so that
        pmult(p, True, True, True) is the pattern of A[p, p].

        \param p Permutation vector; its length must equal the number of rows
               (if \p permute_rows) and the number of columns (if \p permute_columns)
        \param permute_rows Permute the rows
        \param permute_columns Permute the columns
        \param invert_permutation Use the inverse permutation

        \snippetdoc sparsity.dox L_df

        \sa permutation, sub

        \contract
        ensures { result.nrow ≡ self.nrow }
        ensures { result.ncol ≡ self.ncol }
        ensures { length result.row ≡ length self.row }
        ensures { (permute_rows ≡ true) → (length p ≡ self.nrow) }
        ensures { (permute_columns ≡ true) → (length p ≡ self.ncol) }
        ensures { (invert_permutation ≡ false) → specs.PermutedFwd permute_rows permute_columns p self.colind self.row result.colind result.row }
        ensures { (invert_permutation ≡ true) → specs.PermutedInv permute_rows permute_columns p self.colind self.row result.colind result.row }
        \endcontract

        \identifier{df} */
    Sparsity pmult(const std::vector<casadi_int>& p,
                    bool permute_rows=true, bool permute_columns=true,
                    bool invert_permutation=false) const;

    /** \brief Dimensions as a string "nrow x ncol", optionally with the number of nonzeros

        \param with_nz If true, append ",<nnz>nz"

        This is the string printed for a Sparsity: with the nonzero count when the pattern
        is not dense.

        \snippetdoc sparsity.dox L_2oa

        \sa postfix_dim, repr_el

        \identifier{2oa} */
    std::string dim(bool with_nz=false) const;

    /** \brief Dimension string to append to a name, as used when printing symbolic primitives

        Rules:
        1. Dense scalar: ""
        2. 0-by-0: "[]"
        3. Dense column vector: "[5]"
        4. Other dense pattern: "[5x10]"
        5. Otherwise: "[5x10,3nz]"

        \snippetdoc sparsity.dox L_dg

        \sa dim

        \identifier{dg} */
    std::string postfix_dim() const;

    /** \brief Describe the position of nonzero \p k as a string

        Gives "(row i, col j)", prefixed with "nonzero index k " when the pattern is not
        dense. Indices follow the global start_index option (zero-based by default).
        \p k must be in [0, nnz()); it is not checked.

        \snippetdoc sparsity.dox L_2ob

        \sa dim, get_nz

        \identifier{2ob} */
    std::string repr_el(casadi_int k) const;

    /** \brief Print a textual picture of the pattern

        Writes one line per row, with "*" for a structural nonzero and "." for a structural
        zero, to the standard output (or the given stream). Large patterns produce
        nrow lines of ncol characters.

        \sa spy_matlab, export_code

        \snippetdoc sparsity.dox L_dh

        \identifier{dh} */
    void spy(std::ostream &stream=casadi::uout()) const;

    /** \brief Write a MATLAB/Octave script that builds the pattern as a sparse matrix and calls spy

        The file is overwritten. The script defines a sparse matrix A of ones with this
        pattern (see export_code) and ends with spy(A).

        \param mfile Path of the .m file to write

        \snippetdoc sparsity.dox L_di

        \sa spy, export_code

        \identifier{di} */
    void spy_matlab(const std::string& mfile) const;

    /** \brief Write code that reconstructs the pattern in another language

        Only "matlab" is supported: the code defines the dimensions, one-based column and
        row indices and the nonzero values of a sparse matrix. The code is written to the
        standard output or to the given stream.

        \param lang Target language, must be "matlab"
        \param options Dictionary with
          - "name": name of the generated variable (default "sp")
          - "as_matrix": also emit "<name> = sparse(...)" (default true)
          - "nonzeros": list of strings used as the nonzero values (default: ones)
          - "indent_level": number of two-space indents (default 0)
          - "inline": not supported, true raises an error

        An unknown option raises an error.

        \snippetdoc sparsity.dox L_dj

        \sa spy_matlab, compress

        \identifier{dj} */
    void export_code(const std::string& lang, std::ostream &stream=casadi::uout(),
       const Dict& options=Dict()) const;

    /// Readable name of the public class
    static std::string type_name() {return "Sparsity";}

    /** \brief Hash of the pattern (dimensions, colind and row)

        Equal patterns have equal hashes; the hash is used for the pattern cache.
        In Python, Sparsity objects are not hashable with the built-in hash(); use this
        method.

        \snippetdoc sparsity.dox L_2oc

        \sa is_equal

        \identifier{2oc} */
    std::size_t hash() const;

    /// Check if a particular cast is allowed
    static bool test_cast(const SharedObjectInternal* ptr);

    /** \brief Pattern of a KKT system [H + I1, J'; J, I2]

        Block pattern of the KKT matrix of an NLP with Hessian \p H (square, n-by-n) and
        constraint Jacobian \p J (m-by-n), where I1 and I2 are the n-by-n and m-by-m
        diagonal patterns that are included on request. Shape (n+m)-by-(n+m).

        \param H Hessian pattern, must be square
        \param J Jacobian pattern, its number of columns must equal the size of \p H
        \param with_x_diag Add the diagonal to the H block
        \param with_lam_g_diag Make the lower right block diagonal instead of all-zero

        \snippetdoc sparsity.dox L_dk

        \sa blockcat

        \contract
        ensures { H.nrow ≡ H.ncol }
        ensures { J.ncol ≡ H.nrow }
        ensures { result.nrow ≡ H.nrow + J.nrow }
        ensures { result.ncol ≡ H.nrow + J.nrow }
        ensures { specs.KktOf with_x_diag with_lam_g_diag H.nrow J.nrow H.colind H.row J.colind J.row result.colind result.row }
        \endcontract

        \identifier{dk} */
    static Sparsity kkt(const Sparsity& H, const Sparsity& J,
                        bool with_x_diag=true, bool with_lam_g_diag=true);

#ifndef SWIG
    /** \brief Assign the nonzero entries of one sparsity pattern to the nonzero

     * entries of another sparsity pattern

     \snippetdoc sparsity.dox L_dl

        \identifier{dl} */
    template<typename T>
    void set(T* data, const T* val_data, const Sparsity& val_sp) const;

    /** \brief Add the nonzero entries of one sparsity pattern to the nonzero entries

     * of another sparsity pattern

     \snippetdoc sparsity.dox L_dm

        \identifier{dm} */
    template<typename T>
    void add(T* data, const T* val_data, const Sparsity& val_sp) const;

    /** \brief Bitwise or of the nonzero entries of one sparsity pattern and the nonzero

     * entries of another sparsity pattern

     \snippetdoc sparsity.dox L_dn

        \identifier{dn} */
    template<typename T>
    void bor(T* data, const T* val_data, const Sparsity& val_sp) const;

    static std::string file_format(const std::string& filename,
      const std::string& format_hint, const std::set<std::string>& file_formats);
    static std::set<std::string> file_formats;
  private:

    /// Construct a sparsity pattern from vectors, reuse cached pattern if possible
    void assign_cached(casadi_int nrow, casadi_int ncol, const std::vector<casadi_int>& colind,
                      const std::vector<casadi_int>& row, bool order_rows=false);

    /// Construct a sparsity pattern from vectors, reuse cached pattern if possible
    void assign_cached(casadi_int nrow, casadi_int ncol,
                        const casadi_int* colind, const casadi_int* row, bool order_rows=false);

#endif //SWIG
  };

  /** \brief Hash a sparsity pattern

  \snippetdoc sparsity.dox L_ds

      \identifier{ds} */
  CASADI_EXPORT std::size_t hash_sparsity(casadi_int nrow, casadi_int ncol,
                                          const std::vector<casadi_int>& colind,
                                          const std::vector<casadi_int>& row);

  CASADI_EXPORT std::size_t hash_sparsity(casadi_int nrow, casadi_int ncol,
                                          const casadi_int* colind,
                                          const casadi_int* row);

#ifndef SWIG
  // Template instantiations
  template<typename DataType>
  void Sparsity::set(DataType* data, const DataType* val_data, const Sparsity& val_sp) const {
    // Get dimensions of this
    const casadi_int sz = nnz();
    const casadi_int sz1 = size1();
    const casadi_int sz2 = size2();

    // Get dimensions of assigning matrix
    const casadi_int val_sz = val_sp.nnz();
    const casadi_int val_sz1 = val_sp.size1();
    const casadi_int val_sz2 = val_sp.size2();
    const casadi_int val_nel = val_sz1*val_sz2;

    // Check if sparsity matches
    if (val_sp==*this) {
      std::copy(val_data, val_data+sz, data);
    } else if (this->is_empty()) {
      // Quick return
      return;
    } else if (val_sp.is_empty()) {
      // Quick return
      return;
    } else if (val_nel==1) { // if scalar
      std::fill(data, data+sz, val_sz==0 ? DataType(0) : val_data[0]);
    } else if (sz2==val_sz2 && sz1==val_sz1) {
      // Matching dimensions
      // Sparsity
      const casadi_int* c = row();
      const casadi_int* rind = colind();
      const casadi_int* v_c = val_sp.row();
      const casadi_int* v_rind = val_sp.colind();

      // For all columns
      for (casadi_int i=0; i<sz2; ++i) {

        // Nonzero of the assigning matrix
        casadi_int v_el = v_rind[i];

        // First nonzero of the following column
        casadi_int v_el_end = v_rind[i+1];

        // Next row of the assigning matrix
        casadi_int v_j = v_el<v_el_end ? v_c[v_el] : sz1;

        // Assign all nonzeros
        for (casadi_int el=rind[i]; el!=rind[i+1]; ++el) {

          //  Get row
          casadi_int j=c[el];

          // Forward the assigning nonzero
          while (v_j<j) {
            v_el++;
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          }

          // Assign nonzero
          if (v_j==j) {
            data[el] = val_data[v_el++];
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          } else {
            data[el] = 0;
          }
        }
      }
    } else if (sz1==val_sz2 && sz2==val_sz1 && sz2 == 1) {
      // Assign transposed (this is column)
      const casadi_int* v_cind = val_sp.colind();
      const casadi_int* r = row();
      for (casadi_int el=0; el<sz; ++el) {
        casadi_int rr=r[el];
        data[el] = v_cind[rr]==v_cind[rr+1] ? 0 : val_data[v_cind[rr]];
      }
    } else if (sz1==val_sz2 && sz2==val_sz1 && sz1 == 1) {
      // Assign transposed (this is row)
      for (casadi_int el=0; el<sz; ++el) data[el] = 0;
      const casadi_int* cind = colind();
      const casadi_int* v_r = val_sp.row();
      for (casadi_int el=0; el<val_sz; ++el) {
        casadi_int rr=v_r[el];
        if (cind[rr]!=cind[rr+1]) {
          data[cind[rr]] = val_data[el];
        }
      }
    } else {
      // Make sure that dimension matches
      casadi_error("Sparsity::set<DataType>: shape mismatch. lhs is "
                   + dim() + ", while rhs is " + val_sp.dim() + ".");
    }
  }

  template<typename DataType>
  void Sparsity::add(DataType* data, const DataType* val_data, const Sparsity& val_sp) const {
    // Get dimensions of this
    const casadi_int sz = nnz();
    const casadi_int sz1 = size1();
    const casadi_int sz2 = size2();
    const casadi_int nel = sz1*sz2;

    // Get dimensions of assigning matrix
    const casadi_int val_sz = val_sp.nnz();
    const casadi_int val_sz1 = val_sp.size1();
    const casadi_int val_sz2 = val_sp.size2();
    const casadi_int val_nel = val_sz1*val_sz2;

    // Check if sparsity matches
    if (val_sp==*this) {
      for (casadi_int k=0; k<sz; ++k) {
        data[k] += val_data[k];
      }
    } else if (this->is_empty()) {
      // Quick return
      return;
    } else if (val_sp.is_empty()) {
      // Quick return
      return;
    }  else if (val_nel==1) { // if scalar
      if (val_sz!=0) {
        for (casadi_int k=0; k<sz; ++k) {
          data[k] += val_data[0];
        }
      }
    } else {
      // Quick return if empty
      if (nel==0 && val_nel==0) return;

      // Make sure that dimension matches
      casadi_assert(sz2==val_sz2 && sz1==val_sz1,
                            "Sparsity::add<DataType>: shape mismatch. lhs is "
                            + dim() + ", while rhs is " + val_sp.dim() + ".");

      // Sparsity
      const casadi_int* c = row();
      const casadi_int* rind = colind();
      const casadi_int* v_c = val_sp.row();
      const casadi_int* v_rind = val_sp.colind();

      // For all columns
      for (casadi_int i=0; i<sz2; ++i) {

        // Nonzero of the assigning matrix
        casadi_int v_el = v_rind[i];

        // First nonzero of the following column
        casadi_int v_el_end = v_rind[i+1];

        // Next row of the assigning matrix
        casadi_int v_j = v_el<v_el_end ? v_c[v_el] : sz1;

        // Assign all nonzeros
        for (casadi_int el=rind[i]; el!=rind[i+1]; ++el) {

          //  Get row
          casadi_int j=c[el];

          // Forward the assigning nonzero
          while (v_j<j) {
            v_el++;
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          }

          // Assign nonzero
          if (v_j==j) {
            data[el] += val_data[v_el++];
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          }
        }
      }
    }
  }

  template<typename DataType>
  void Sparsity::bor(DataType* data, const DataType* val_data, const Sparsity& val_sp) const {
    // Get dimensions of this
    const casadi_int sz = nnz();
    const casadi_int sz1 = size1();
    const casadi_int sz2 = size2();
    const casadi_int nel = sz1*sz2;

    // Get dimensions of assigning matrix
    const casadi_int val_sz = val_sp.nnz();
    const casadi_int val_sz1 = val_sp.size1();
    const casadi_int val_sz2 = val_sp.size2();
    const casadi_int val_nel = val_sz1*val_sz2;

    // Check if sparsity matches
    if (val_sp==*this) {
      for (casadi_int k=0; k<sz; ++k) {
        data[k] |= val_data[k];
      }
    } else if (this->is_empty()) {
      // Quick return
      return;
    } else if (val_sp.is_empty()) {
      // Quick return
      return;
    }  else if (val_nel==1) { // if scalar
      if (val_sz!=0) {
        for (casadi_int k=0; k<sz; ++k) {
          data[k] |= val_data[0];
        }
      }
    } else {
      // Quick return if empty
      if (nel==0 && val_nel==0) return;

      // Make sure that dimension matches
      casadi_assert(sz2==val_sz2 && sz1==val_sz1,
                            "Sparsity::add<DataType>: shape mismatch. lhs is "
                            + dim() + ", while rhs is " + val_sp.dim() + ".");

      // Sparsity
      const casadi_int* c = row();
      const casadi_int* rind = colind();
      const casadi_int* v_c = val_sp.row();
      const casadi_int* v_rind = val_sp.colind();

      // For all columns
      for (casadi_int i=0; i<sz2; ++i) {

        // Nonzero of the assigning matrix
        casadi_int v_el = v_rind[i];

        // First nonzero of the following column
        casadi_int v_el_end = v_rind[i+1];

        // Next row of the assigning matrix
        casadi_int v_j = v_el<v_el_end ? v_c[v_el] : sz1;

        // Assign all nonzeros
        for (casadi_int el=rind[i]; el!=rind[i+1]; ++el) {

          //  Get row
          casadi_int j=c[el];

          // Forward the assigning nonzero
          while (v_j<j) {
            v_el++;
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          }

          // Assign nonzero
          if (v_j==j) {
            data[el] |= val_data[v_el++];
            v_j = v_el<v_el_end ? v_c[v_el] : sz1;
          }
        }
      }
    }
  }

#endif //SWIG

  ///@{
  /// Readability typedefs
  typedef std::map<std::string, Sparsity> SpDict;
  ///@}

} // namespace casadi

#endif // CASADI_SPARSITY_HPP
