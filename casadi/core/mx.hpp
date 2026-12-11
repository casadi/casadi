/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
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


#ifndef CASADI_MX_HPP
#define CASADI_MX_HPP
#include "shared_object.hpp"
#include "matrix_fwd.hpp"
#include "sx_fwd.hpp"
#include "dm.hpp"
#include "generic_matrix.hpp"
#include "generic_expression.hpp"
#include "generic_type.hpp"
#include "printable.hpp"
#include <vector>
#ifdef CASADI_WITH_THREAD
#ifdef CASADI_WITH_THREAD_MINGW
#include <mingw.mutex.h>
#else // CASADI_WITH_THREAD_MINGW
#include <mutex>
#endif // CASADI_WITH_THREAD_MINGW
#endif //CASADI_WITH_THREAD

namespace casadi {

  /** \brief  Forward declaration

      \identifier{px} */
  class MXNode;
  class Function;
  class SerializingStream;
  class DeserializingStream;

#ifndef SWIG
  struct ConvexifyData {
    std::vector<casadi_int> scc_offset, scc_mapping;
    Sparsity scc_sp;
    Sparsity Hrsp;
    Sparsity Hsp;
    casadi_convexify_config<double> config;
    casadi_int sz_iw;
    casadi_int sz_w;
    casadi_int *iw;
    double* w;
  };
#endif

  /** \brief MX - Matrix expression

      The MX class is used to build up trees made up from MXNodes. It is a more general
      graph representation than the scalar expression, SX, and much less efficient for small
      objects. On the other hand, the class allows much more general operations than does SX,
      in particular matrix valued operations and calls to arbitrary differentiable functions.

      The MX class is designed to have identical syntax with the Matrix<> template class,
      and uses DM (i.e. Matrix<double>) as its internal representation of the values at a node. By keeping
      the syntaxes identical, it is possible to switch from one class to the other,
      as well as inlining MX functions to SXElem functions.

      Note that an operation is always "lazy", making a matrix multiplication will create a
      matrix multiplication node, not perform the actual multiplication.

      Each node is a matrix-valued operation (symbolic primitive, constant, binary operation,
      concatenation, matrix product, call to a Function, ...), so an expression such as
      A@b+1 is a small number of nodes regardless of the matrix sizes. The graph is immutable:
      every operation creates new nodes. Symbolic primitives are created with MX.sym;
      MX(...) creates constants.

      \snippetdoc mx.dox L_py

      \sa SX, DM, Function

      \author Joel Andersson
      \date 2010-2011

      \identifier{py} */
  class CASADI_EXPORT MX :
    public SWIG_IF_ELSE(GenericExpressionCommon, GenericExpression<MX>),
    public SWIG_IF_ELSE(PrintableCommon, Printable<MX>),
    public GenericMatrix<MX>,
    public SharedObject {
  public:
    /** \brief Get type name

        \identifier{pz} */
    static std::string type_name() {return "MX";}

    /** \brief  Default constructor: a 0-by-0 constant

        The result is an empty constant, not a symbolic primitive (use MX.sym for that).

        \snippetdoc mx.dox L_q0

        \identifier{q0} */
    MX();

    /** \brief Create a sparse matrix with all structural zeros

        The result is a constant of shape \p nrow-by-\p ncol without any nonzeros.
        It is the usual starting point for building a matrix by assignment: assigning to
        an element grows the sparsity pattern.

        \snippetdoc mx.dox L_q1

        \sa MX.zeros, MX.sym

        \identifier{q1} */
    MX(casadi_int nrow, casadi_int ncol);

#ifndef SWIG
    /** \brief Create a sparse matrix with all structural zeros

        \identifier{q2} */
    explicit MX(const std::pair<casadi_int, casadi_int>& rc);
#endif // SWIG

    /** \brief Create a constant with a given sparsity pattern and all nonzeros equal to one

        Same as MX::ones(sp).

        \snippetdoc mx.dox L_q3

        \sa MX.ones

        \identifier{q3} */
    explicit MX(const Sparsity& sp);

    /** \brief Construct a matrix with a given sparsity pattern and given nonzeros

        \param sp Sparsity pattern of the result
        \param val Either a scalar, which is repeated over all nonzeros of \p sp, or a
               column vector with exactly sp.nnz() entries, which become the nonzeros of the
               result in column-major order. A matrix whose shape is a reshape of \p sp is
               reshaped. Anything else is an error.

        \p val may be symbolic; the result is then an expression, not a constant.

        \snippetdoc mx.dox L_q4

        \sa MX.sym, sparsity_cast

        \identifier{q4} */
    MX(const Sparsity& sp, const MX& val);

    /** \brief Construct a constant whose nonzeros are read from a text file

        The file must contain exactly sp.nnz() whitespace-separated numbers, giving the
        nonzeros in column-major order; otherwise an error is raised. In generated C code
        the file is read at initialization time rather than embedded in the source.
        The node cannot be converted with to_DM.

        \param fname Path of the file, read when the constructor runs

        \snippetdoc mx.dox L_q5

        \identifier{q5} */
    MX(const Sparsity& sp, const std::string& fname);


    /** \brief Construct a named constant that generated code exposes as a modifiable pool

        Behaves like the constant \p val during evaluation. In generated C code the
        nonzeros are placed in a named double pool so that they can be changed after
        compilation. The node cannot be converted with to_DM.

        \snippetdoc mx.dox L_2aa

        \sa CodeGenerator

        \identifier{2aa} */
    MX(const Matrix<double>& val, const std::string& name);

    /** \brief  Create a 1-by-1 constant (also used for implicit conversion from a number)

        \snippetdoc mx.dox L_q6

        \identifier{q6} */
    MX(double x);

#ifndef SWIG
    /** \brief  Create vector constant (also implicit type conversion)

        \identifier{q7} */
    MX(const std::vector<double> &x);
#endif

    /** \brief  Create a constant from a DM (also used for implicit conversion)

        The sparsity pattern of \p x is kept. Numbers and numeric arrays are accepted through
        the DM conversion. SX cannot be converted to MX this way.

        \snippetdoc mx.dox L_q8

        \sa to_DM, evalf

        \identifier{q8} */
    MX(const Matrix<double> &x);

/// \cond INTERNAL
    /** \brief  Destructor

        \identifier{q9} */
    ~MX();
/// \endcond

#ifndef SWIG
/// \cond INTERNAL
    /** \brief  Create from node

        \identifier{qa} */
    static MX create(MXNode* node);

    /** \brief  Create from node (multiple-outputs)

        \identifier{qb} */
    static std::vector<MX> createMultipleOutput(MXNode* node);
/// \endcond

    /** \brief Get the sparsity pattern

        Every node has a fixed sparsity pattern, known at construction time.

        \snippetdoc mx.dox L_qc

        \identifier{qc} */
    const Sparsity& sparsity() const;

    /// \cond INTERNAL
    /// Scalar type
    typedef MX ScalarType;
    /// \endcond

    /// Base class
    typedef GenericMatrix<MX> B;

    /// Expose base class functions
    using B::horzsplit;
    using B::diagsplit;
    using B::vertsplit;
    using B::mtimes;
    using B::repmat;
#endif // SWIG

    /** \brief Truth value of a 1-by-1 constant

        Nonzero constants are true, zero is false. Symbolic expressions and non-scalar
        constants raise an error: use a Function or evalf to evaluate first.

        \snippetdoc mx.dox L_2pp

        \identifier{2pp} */
    bool __nonzero__() const;

    /** \brief Get an owning reference to the sparsity pattern

        \identifier{qd} */
    Sparsity get_sparsity() const { return sparsity();}

    /** \brief Get the nonzeros as a list of 1-by-1 expressions

        Since an MX is not a container, each entry is an expression that selects one nonzero
        of this expression. When the expression satisfies is_valid_input, the entries are
        the scalar primitives themselves: for vertcat(x, y) with scalar symbols x and y the
        result is [x, y]. The list has nnz() entries, in column-major order.

        \sa x.nz[:], primitives

        \identifier{2bh} */
    std::vector<MX> get_nonzeros() const;

    /** \brief Erase a submatrix (leaving structural zeros in its place)

        Removes the nonzeros at the intersection of rows \p rr and columns \p cc from the
        sparsity pattern. The shape is unchanged. Modifies the expression in place by
        replacing it with a new node that references the remaining nonzeros.

        \param rr Row indices to erase; out-of-range values raise an error
        \param cc Column indices to erase
        \param ind1 True for 1-based indices (MATLAB), default 0-based

        \snippetdoc mx.dox L_qe

        \sa enlarge, Sparsity.erase

        \identifier{qe} */
    void erase(const std::vector<casadi_int>& rr, const std::vector<casadi_int>& cc,
                bool ind1=false);

    /** \brief Erase elements (leaving structural zeros in their place)

        Same as the two-index overload, but \p rr holds linear (column-major) element
        indices.

        \snippetdoc mx.dox L_qf

        \identifier{qf} */
    void erase(const std::vector<casadi_int>& rr, bool ind1=false);

    /** \brief Enlarge matrix

        Makes the matrix \p nrow-by-\p ncol by inserting empty rows and columns, keeping
        the existing nonzeros. Modifies the expression in place.

        \param nrow New number of rows
        \param ncol New number of columns
        \param rr Rows of the new matrix that receive the existing rows; one entry per
               existing row
        \param cc Columns of the new matrix that receive the existing columns; one entry
               per existing column
        \param ind1 True for 1-based indices (MATLAB), default 0-based

        \snippetdoc mx.dox L_qg

        \sa erase, Sparsity.enlarge

        \identifier{qg} */
    void enlarge(casadi_int nrow, casadi_int ncol,
                  const std::vector<casadi_int>& rr, const std::vector<casadi_int>& cc,
                  bool ind1=false);

    /** \brief Unary minus

        Negating a negation returns the original node.

        \snippetdoc mx.dox L_2pq

        \identifier{2pq} */
    MX operator-() const;

    /// Unary plus: returns the expression itself
    MX operator+() const { return *this; }

    /** \brief Element-wise inverse, 1/x

        Not the matrix inverse: use inv or inv_node for that. Applied twice it returns
        the original node. Not available in MATLAB and Julia, where inv is the matrix
        inverse; use 1./x there.

        \snippetdoc mx.dox L_2dz

        \sa inv, inv_node

        \identifier{2dz} */
    MX inv() const;

#ifndef SWIG
    /// \cond INTERNAL
    ///@{
    /** \brief  Access a member of the node

        \identifier{qh} */
    MXNode* operator->();

    /** \brief  Const access a member of the node

        \identifier{qi} */
    const MXNode* operator->() const;
    ///@}
    /// \endcond
#endif // SWIG

    /** \brief Get the \p ch-th dependency (child node) of this node

        Together with n_dep, op and is_op this allows walking the expression graph.
        Symbolic primitives and constants have no dependencies.

        \param ch Index in [0, n_dep()); out of range raises an error

        \snippetdoc mx.dox L_qj

        \sa n_dep, op, is_op

        \identifier{qj} */
    MX dep(casadi_int ch=0) const;

    /** \brief  Number of outputs of this node

        Greater than one only for multiple-output nodes, i.e. a call to a Function with
        several outputs. Every other node, including the OutputNode that selects one
        output of such a call, reports 1.

        \snippetdoc mx.dox L_qk

        \sa get_output, has_output, is_output

        \identifier{qk} */
    casadi_int n_out() const;

    /** \brief  Get an output of a multiple-output node

        For a multiple-output node (a Function call), returns the OutputNode selecting
        output \p oind. For any other node only \p oind == 0 is valid and the node itself is
        returned.

        \snippetdoc mx.dox L_ql

        \sa n_out, which_output

        \identifier{ql} */
    MX get_output(casadi_int oind) const;

    /** \brief Get the number of dependencies (child nodes) of this node

        Zero for symbolic primitives and constants, one for unary operations and
        projections, two for binary operations, the number of arguments for
        concatenations and Function calls.

        \snippetdoc mx.dox L_qm

        \sa dep

        \identifier{qm} */
    casadi_int n_dep() const;

    /** \brief Get the name of a symbolic primitive

        Only defined for nodes created by MX.sym; any other node raises an error.
        Check with is_symbolic first.

        \snippetdoc mx.dox L_2pr

        \sa is_symbolic, symvar

        \identifier{2pr} */
    std::string name() const;

    /** \brief Get the value of a 1-by-1 constant node (float conversion)

        Raises an error for symbolic nodes and for constants that are not 1-by-1.

        \snippetdoc mx.dox L_2ps

        \sa to_DM, evalf

        \identifier{2ps} */
    explicit operator double() const;

    /** \brief Get the value of a constant node as a DM

        Only defined for constant nodes (is_constant). For a general expression without
        free symbols use evalf instead. Not defined for constants created from a file or
        with a pool name.

        \snippetdoc mx.dox L_2pt

        \sa evalf, is_constant

        \identifier{2pt} */
    explicit operator Matrix<double>() const;

    /** \brief Check if the node is a symbolic primitive (created by MX.sym)

        False for any expression built from primitives, including concatenations of
        primitives (use is_valid_input for those). A symbol without nonzeros, e.g.
        MX.sym("x", 2, 0), is stored as an empty constant and is not symbolic.

        \snippetdoc mx.dox L_2pu

        \sa is_constant, is_valid_input, name

        \identifier{2pu} */
    bool is_symbolic() const;

    /** \brief Check if the node is a constant

        True only for constant nodes. Operations between constants are folded into a new
        constant where possible, but an expression without symbols is not constant in
        general (e.g. a Function call with constant arguments); use evalf to evaluate it.

        \snippetdoc mx.dox L_2pv

        \sa is_symbolic, to_DM, evalf

        \identifier{2pv} */
    bool is_constant() const;

    /** \brief Check if the node is a constant with integer-valued nonzeros

        False for non-constant nodes.

        \snippetdoc mx.dox L_2pw

        \identifier{2pw} */
    bool is_integer() const;

    /** \brief Check if the node is the sum of two equal expressions, or 2*x

        True for x + x (which is stored as a doubling node) and for 2*x, and for a sum
        whose two operands compare equal up to get_max_depth.

        \snippetdoc mx.dox L_2e0

        \identifier{2e0} */
    bool is_doubled() const;

    /** \brief Check if the node is a call to a Function

        A call to a Function with several outputs is a single call node; the values you get
        back from calling the Function are OutputNodes that reference it (see is_output).
        MX Functions are inlined when called with MX arguments unless never_inline is set,
        so no call node appears in that case.

        \snippetdoc mx.dox L_2px

        \sa which_function, is_output, which_output, n_out

        \identifier{2px} */
    bool is_call() const;

    /** \brief Get the Function of a call node

        Only valid when is_call() is true; raises an error otherwise, also for the
        OutputNode of a call (use dep(0) to reach the call node).

        \snippetdoc mx.dox L_2py

        \sa is_call

        \identifier{2py} */
    Function which_function() const;

    /** \brief Check if the node selects one output of a multiple-output node

        The expressions obtained by calling a Function with several outputs are OutputNodes:
        they have one dependency, the call node, and which_output gives the index.

        \snippetdoc mx.dox L_2pz

        \sa which_output, is_call, has_output

        \identifier{2pz} */
    bool is_output() const;

    /** \brief  Check if this is a multiple-output node

        True for the call node of a Function with several outputs. Such a node cannot be
        used directly in expressions; select an output with get_output.

        \snippetdoc mx.dox L_284

        \sa n_out, get_output, is_output

        \identifier{284} */
    bool has_output() const;

    /** \brief Get the output index of an OutputNode

        Only valid when is_output() is true; raises an error otherwise.

        \snippetdoc mx.dox L_2q0

        \sa is_output

        \identifier{2q0} */
    casadi_int which_output() const;

    /** \brief Check if the node is a certain operation

        \param op One of the OP_* constants (OP_ADD, OP_SIN, OP_CALL, OP_GETNONZEROS, ...)

        \snippetdoc mx.dox L_2q1

        \sa op

        \identifier{2q1} */
    bool is_op(casadi_int op) const;

    /** \brief Check if the node is a matrix product (mtimes)

        Elementwise multiplication does not count.

        \snippetdoc mx.dox L_2q2

        \identifier{2q2} */
    bool is_multiplication() const;

    /** \brief Check if a binary operation is commutative

        Unary operations count as commutative. Any other node raises an error.

        \snippetdoc mx.dox L_2q3

        \sa is_binary, is_unary

        \identifier{2q3} */
    bool is_commutative() const;

    /** \brief Check if the node is a norm (norm_1, norm_2, norm_inf or norm_fro)

        \snippetdoc mx.dox L_2q4

        \identifier{2q4} */
    bool is_norm() const;

    /** \brief Check if the expression can be used as a Function input

        Valid inputs are symbolic primitives, reshapes and transposes of them, and
        (nested) concatenations of valid inputs. Constants without nonzeros are also
        accepted. An expression that is not a valid input raises an error when passed as a
        Function input.

        \snippetdoc mx.dox L_qn

        \sa primitives, n_primitives, is_symbolic

        \identifier{qn} */
    bool is_valid_input() const;

    /** \brief Get the number of symbolic primitives in a valid Function input

        For an expression that is not a valid input the count is 1 (the expression
        itself); check is_valid_input first.

        \snippetdoc mx.dox L_qo

        \sa primitives, is_valid_input

        \identifier{qo} */
    casadi_int n_primitives() const;

    /** \brief Get the symbolic primitives of a valid Function input

        Returns the symbolic primitives in the order in which they appear in the
        concatenation. For an expression that is not a valid input, the expression itself
        is returned.

        \snippetdoc mx.dox L_qp

        \sa n_primitives, split_primitives, join_primitives, is_valid_input

        \identifier{qp} */
    std::vector<MX> primitives() const;

    /// @{
    /** \brief Split a value along the symbolic primitives of this expression

        Uses this expression (a valid Function input, see is_valid_input) as a template:
        \p x must have the same shape and is cut into one piece per primitive, each with the
        shape of that primitive. The typical use is to split a solver result back into the
        variables it was concatenated from. Works with numeric (DM), SX and MX values.
        A shape mismatch raises an error.

        \snippetdoc mx.dox L_qq

        \sa join_primitives, primitives

        \identifier{qq} */
    std::vector<MX> split_primitives(const MX& x) const;
    std::vector<SX> split_primitives(const SX& x) const;
    std::vector<DM> split_primitives(const DM& x) const;
    /// @}

    /// @{
    /** \brief Join values along the symbolic primitives of this expression

        Inverse of split_primitives: \p v holds one value per primitive, with the shape of
        that primitive, and the result has the shape of this expression. A wrong number of
        pieces raises an error.

        \snippetdoc mx.dox L_qr

        \sa split_primitives, primitives

        \identifier{qr} */
    MX join_primitives(const std::vector<MX>& v) const;
    SX join_primitives(const std::vector<SX>& v) const;
    DM join_primitives(const std::vector<DM>& v) const;
    /// @}

    /// \cond INTERNAL
    /** \brief Detect duplicate symbolic primitives in a Function input

        If a symbolic primitive appears more than once in this expression (a valid Function
        input), returns true and warns with the name of the duplicate. Only defined for
        valid inputs; other nodes raise an error.
        Note: marks the visited primitives using MX::set_temp; call reset_input()
        afterwards.

        \snippetdoc mx.dox L_qs

        \sa reset_input, is_valid_input

        \identifier{qs} */
    bool has_duplicates() const;

    /** \brief Reset the marker set by has_duplicates on an input expression

        \identifier{qt} */
    void reset_input() const;
  /// \endcond

    /** \brief  Check if the node is a constant identity matrix

        Only recognizes constants created as an identity (MX.eye, DM.eye); a dense
        constant that happens to equal the identity is not detected. A 1-by-1 constant one
        counts.

        \snippetdoc mx.dox L_qu

        \identifier{qu} */
    bool is_eye() const;

    /** \brief  Check if the node is a constant zero (false negatives are possible)

        True for constants with all nonzeros zero and for any matrix without nonzeros,
        whether symbolic or not. Expressions that simplify to zero (x - x, 0*x) are folded
        to a constant at construction and therefore report true.

        \snippetdoc mx.dox L_qv

        \identifier{qv} */
    bool is_zero() const;

    /** \brief  Check if the node is a constant with all nonzeros one (false negatives possible)

        Structural zeros are ignored: MX(Sparsity.lower(2)) is not "one" because it has
        structural zeros that would be zero when densified.

        \snippetdoc mx.dox L_qw

        \identifier{qw} */
    bool is_one() const;

    /** \brief  Check if the node is a constant with all nonzeros -1 (false negatives possible)

        \snippetdoc mx.dox L_qx

        \identifier{qx} */
    bool is_minus_one() const;

    /** \brief  Check if the node is a constant with all nonzeros 0.5 (false negatives possible)

        \identifier{2ep} */
    bool is_half() const;

    /** \brief  Check if the node is a constant with all nonzeros equal to \p val

        False negatives are possible: only constant nodes are inspected; symbolic
        expressions always give false.

        \snippetdoc mx.dox L_2eq

        \identifier{2eq} */
    bool is_value(double val) const;

    /** \brief  Check if the node is a constant with all nonzeros +inf (false negatives possible)

        \snippetdoc mx.dox L_2e1

        \sa is_minus_inf, MX.inf

        \identifier{2e1} */
    bool is_inf() const;

    /** \brief  Check if the node is a constant with all nonzeros -inf (false negatives possible)

        \snippetdoc mx.dox L_2e2

        \identifier{2e2} */
    bool is_minus_inf() const;

    /** \brief  Check if the node is a transpose operation

        The transpose of a scalar is the scalar itself and that of a vector is a reshape,
        so only transposes of genuine matrices create a transpose node.

        \snippetdoc mx.dox L_qy

        \sa T

        \identifier{qy} */
    bool is_transpose() const;

    /** \brief Check that a constant node contains neither NaN nor Inf

        Only defined for constant nodes; a symbolic expression raises an error.

        \snippetdoc mx.dox L_2q5

        \identifier{2q5} */
    bool is_regular() const;

    /** \brief Check if the node is an elementwise binary operation

        Elementwise operations with two operands (OP_ADD, OP_MUL, OP_POW, comparisons, ...).
        Matrix products, concatenations and calls are not binary nodes. Note that x + x
        and x*x are stored as unary nodes (doubling, square).

        \snippetdoc mx.dox L_2q6

        \sa is_unary, op

        \identifier{2q6} */
    bool is_binary() const;

    /** \brief Check if a value is always nonnegative (false negatives are allowed)

        Recognizes nonnegative constants and operations with a nonnegative range such as
        squares, absolute values, exponentials and square roots.

        \snippetdoc mx.dox L_2e3

        \identifier{2e3} */
    bool is_nonnegative() const;

    /** \brief Check if the node is an elementwise unary operation

        OP_SIN, OP_NEG, OP_SQ, ... Transposes, reshapes and projections are not unary
        nodes even though they have one dependency.

        \snippetdoc mx.dox L_2q7

        \sa is_binary, op

        \identifier{2q7} */
    bool is_unary() const;

    /** \brief Get the operation type of the node

        Returns one of the OP_* constants. Every node, not only elementwise operations,
        has an operation code (OP_PARAMETER, OP_CONST, OP_CALL, OP_MTIMES,
        OP_GETNONZEROS, ...). Function print_operator shows the symbol of an operation.

        \snippetdoc mx.dox L_2q8

        \sa is_op, print_operator

        \identifier{2q8} */
    casadi_int op() const;

    /** \brief Obtain information about the node as a dictionary

        The contents depend on the node type; most nodes return an empty dictionary.
        For example, a slicing node reports the slice it takes.

        \snippetdoc mx.dox L_2q9

        \identifier{2q9} */
    Dict info() const;

    /** \brief Serialize the expression to a stream

        From Python, serialize through StringSerializer, FileSerializer or pickle
        within a pickle context; the stream object is not constructed directly.

        \snippetdoc mx.dox L_qz

        \sa deserialize, StringSerializer

        \identifier{qz} */
    void serialize(SerializingStream& s) const;

    /** \brief Deserialize an expression from a stream, with type disambiguation

        Counterpart of serialize; use StringDeserializer.unpack from Python.

        \identifier{r0} */
    static MX deserialize(DeserializingStream& s);

    /// \cond INTERNAL
    /// Get the temporary variable
    casadi_int get_temp() const;

    /// Set the temporary variable
    void set_temp(casadi_int t) const;
    /// \endcond

    ///@{
    /** \brief  Create an elementwise binary or unary node from an operation code

        Low-level constructors behind the operators: MX.binary(OP_ADD, x, y) is x + y.
        Operands must have the same shape, or one of them is a scalar, or one is a
        horizontal repetition of the other (which is repmat-ed). The usual
        simplifications are applied. An invalid operation code is not checked.

        \param op One of the OP_* constants
        \param unique_x,unique_y Internal hints for in-place simplification; leave false

        \snippetdoc mx.dox L_r1

        \sa op

        \identifier{r1} */
    static MX binary(casadi_int op, const MX &x, const MX &y,
        bool unique_x=false, bool unique_y=false);
    static MX unary(casadi_int op, const MX &x, bool unique=false);
    ///@}

    ///@{
    /** \brief  Create a constant with all nonzeros +inf

        Dense \p nrow-by-\p ncol (default 1-by-1), or with the given sparsity pattern.

        \snippetdoc mx.dox L_r2

        \sa is_inf, nan

        \identifier{r2} */
    static MX inf(const Sparsity& sp);
    static MX inf(casadi_int nrow=1, casadi_int ncol=1);
    static MX inf(const std::pair<casadi_int, casadi_int>& rc);
    ///@}

    ///@{
    /** \brief  Create a constant with all nonzeros NaN

        Dense \p nrow-by-\p ncol (default 1-by-1), or with the given sparsity pattern.

        \snippetdoc mx.dox L_r3

        \sa inf

        \identifier{r3} */
    static MX nan(const Sparsity& sp);
    static MX nan(casadi_int nrow=1, casadi_int ncol=1);
    static MX nan(const std::pair<casadi_int, casadi_int>& rc);
    ///@}

    /** \brief  Identity matrix constant of size \p n-by-\p n, with a diagonal sparsity pattern

        \snippetdoc mx.dox L_r4

        \identifier{r4} */
    static MX eye(casadi_int n);

#ifndef SWIG
    /// Get a const pointer to the node
    MXNode* get() const;
#endif // SWIG

    /// \cond INTERNAL
    /** \brief Low-level access to get_nzref
    *
    * Intended for writing unittests

        \identifier{2er} */
    MX nzref(const Sparsity& sp, const std::vector<casadi_int>& nz) const;
    /// \endcond

    ///@{
    /** \brief Get a submatrix by linear index (what x[k] does)

        Backs single-index subscripting. Elements are addressed in column-major order over
        all numel() entries, including structural zeros. Indices may be negative (counted
        from the end); out-of-range indices raise an error. The result is a new
        GetNonzeros node referencing the selected nonzeros of this expression; a structural
        zero is returned as an empty-sparsity constant. Accepted index types: integer,
        slice, list of integers, list of booleans (mask), integer DM, Sparsity pattern of
        the same shape (returns the projection on that pattern) and MX (a symbolic index
        into the nonzeros of a dense expression, evaluated at run time with truncation and
        NaN for out-of-range values).

        \param ind1 True for 1-based indices (MATLAB), false for 0-based
        \param rr Element indices

        \snippetdoc mx.dox L_2qa

        \sa set, get_nz, nz

        \identifier{2qa} */
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Slice& rr) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Matrix<casadi_int>& rr) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Sparsity& sp) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const MX& rr) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const casadi_int rr) const {
      get(m, ind1, Matrix<casadi_int>(rr));
    }
    ///@}

    ///@{
    /** \brief Get a submatrix by row and column index (what x[i, j] does)

        Backs two-index subscripting. \p rr and \p cc select rows and columns (integer,
        slice, list, integer DM); the result has shape len(rr)-by-len(cc) and the
        corresponding part of the sparsity pattern. Out-of-range indices raise an error.
        An MX index is only allowed for dense expressions and selects at run time.

        \snippetdoc mx.dox L_2qb

        \sa set

        \identifier{2qb} */
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Slice& rr, const Slice& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Slice& rr, const Matrix<casadi_int>& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Slice& rr, casadi_int cc) const {
      get(m, ind1, rr, Matrix<casadi_int>(cc));
    }
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Matrix<casadi_int>& rr, const Slice& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, casadi_int rr, const Slice& cc) const {
      get(m, ind1, Matrix<casadi_int>(rr), cc);
    }
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Matrix<casadi_int>& rr,
                                            const Matrix<casadi_int>& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, casadi_int rr,
                                            casadi_int cc) const {
      get(m, ind1, Matrix<casadi_int>(rr), Matrix<casadi_int>(cc));
    }
    void get(MX& SWIG_OUTPUT(m), bool ind1, const MX& rr, const Slice& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const Slice& rr, const MX& cc) const;
    void get(MX& SWIG_OUTPUT(m), bool ind1, const MX& rr, const MX& cc) const;
    ///@}

    ///@{
    /** \brief Assign to a submatrix by linear index (what x[k] = m does)

        Expressions are immutable: assignment rebinds this object to a new SetNonzeros
        node whose dependencies are the old expression and \p m. Expressions built earlier
        from the old value are unaffected, but a second name bound to the same object
        (Y0 = Y) sees the new node; copy the handle with MX(Y) to keep the old value.
        The sparsity pattern grows to include the assigned
        elements; assigning a sparse \p m first erases the targeted elements. \p m must have
        the shape of the index set, be a scalar (broadcast), or be its transpose when the
        index set is a vector; anything else raises a dimension mismatch error. A Sparsity
        index assigns to the nonzero positions of that pattern. An MX index is only
        supported for the nonzero (x.nz[k]) form.

        \snippetdoc mx.dox L_2qc

        \sa get, set_nz

        \identifier{2qc} */
    void set(const MX& m, bool ind1, const Slice& rr);
    void set(const MX& m, bool ind1, const Matrix<casadi_int>& rr);
    void set(const MX& m, bool ind1, const Sparsity& sp);
    ///@}

    ///@{
    /** \brief Assign to a submatrix by row and column index (what x[i, j] = m does)

        Same semantics as the single-index form. \p m must be len(rr)-by-len(cc), a
        scalar, or the transpose of a vector block.

        \snippetdoc mx.dox L_2qd

        \sa get

        \identifier{2qd} */
    void set(const MX& m, bool ind1, const Slice& rr, const Slice& cc);
    void set(const MX& m, bool ind1, const Slice& rr, const Matrix<casadi_int>& cc);
    void set(const MX& m, bool ind1, const Matrix<casadi_int>& rr, const Slice& cc);
    void set(const MX& m, bool ind1, const Matrix<casadi_int>& rr, const Matrix<casadi_int>& cc);
    ///@}

    ///@{
    /** \brief Get a set of nonzeros (what x.nz[k] does)

        Indexes the nnz() nonzeros directly, skipping structural zeros, in column-major
        order. Negative indices count from the end; out-of-range indices raise an error.
        An MX index (or an inner/outer pair of indices) creates a parametric lookup that
        is resolved at evaluation time; such a node has no derivative with respect to the
        index. For dense expressions x[k] and x.nz[k] coincide.

        \snippetdoc mx.dox L_2qe

        \sa set_nz, get

        \identifier{2qe} */
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const Slice& kk) const;
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const Matrix<casadi_int>& kk) const;
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const MX& kk) const;
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, casadi_int kk) const {
      get_nz(m, ind1, Matrix<casadi_int>(kk));
    }
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const MX& inner, const Slice& outer) const;
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const Slice& inner, const MX& outer) const;
    void get_nz(MX& SWIG_OUTPUT(m), bool ind1, const MX& inner, const MX& outer) const;
    ///@}

    ///@{
    /** \brief Assign to a set of nonzeros (what x.nz[k] = m does)

        Rebinds this object to a SetNonzeros node; the sparsity pattern is unchanged.
        \p m must have as many nonzeros as the index set or be a scalar. With an MX index
        the assignment is parametric and resolved at evaluation time.

        \snippetdoc mx.dox L_2qf

        \sa get_nz, set

        \identifier{2qf} */
    void set_nz(const MX& m, bool ind1, const Slice& kk);
    void set_nz(const MX& m, bool ind1, const Matrix<casadi_int>& kk);
    void set_nz(const MX& m, bool ind1, const MX& kk);
    void set_nz(const MX& m, bool ind1, casadi_int kk) { set_nz(m, ind1, Matrix<casadi_int>(kk)); }
    ///@}

    ///@{
    /** \brief Compute a dense tensor contraction in Einstein notation

        Computes C_c += A_a * B_b, where a, b and c are index labels in Einstein notation:
        a label appearing in both \p a and \p b is summed over, the remaining labels index
        the result. Tensors are passed as flat column vectors in column-major (Fortran)
        order together with their dimensions. Labels are encoded as strictly negative
        integers. For the matrix product C_ij = A_ik B_kj one writes
        a = [-1, -3], b = [-3, -2], c = [-1, -2].

        \param A,B Dense column vectors with product(dim_a), product(dim_b) entries
        \param C Optional accumulator with product(dim_c) entries, added to the result;
               when omitted the result starts from zero
        \param dim_a,dim_b,dim_c Tensor dimensions
        \param a,b,c Negative labels, one per dimension
        \return Column vector with product(dim_c) entries

        Inconsistent dimensions or labels are not validated with a user-facing message.
        Also available for SX and DM.

        \snippetdoc mx.dox L_r5

        \identifier{r5} */
    static MX einstein(const MX& A, const MX& B, const MX& C,
      const std::vector<casadi_int>& dim_a, const std::vector<casadi_int>& dim_b,
      const std::vector<casadi_int>& dim_c,
      const std::vector<casadi_int>& a, const std::vector<casadi_int>& b,
      const std::vector<casadi_int>& c);

    static MX einstein(const MX& A, const MX& B,
      const std::vector<casadi_int>& dim_a, const std::vector<casadi_int>& dim_b,
      const std::vector<casadi_int>& dim_c,
      const std::vector<casadi_int>& a, const std::vector<casadi_int>& b,
      const std::vector<casadi_int>& c);
    ///@}

#ifndef SWIG
    /// \cond CLUTTER
    ///@{
    /// Functions called by friend functions defined for GenericExpression
    static bool is_equal(const MX& x, const MX& y, casadi_int depth=0);
    static MX mmin(const MX &x);
    static MX mmax(const MX &x);
    ///@}

    ///@{
    /// Functions called by friend functions defined for SparsityInterface
    static MX horzcat(const std::vector<MX>& x);
    static MX diagcat(const std::vector<MX>& x);
    static MX vertcat(const std::vector<MX>& x);
    static std::vector<MX> horzsplit(const MX& x, const std::vector<casadi_int>& offset);
    static std::vector<MX> diagsplit(const MX& x, const std::vector<casadi_int>& offset1,
                                     const std::vector<casadi_int>& offset2);
    static std::vector<MX> vertsplit(const MX& x, const std::vector<casadi_int>& offset);
    static MX blockcat(const std::vector< std::vector<MX > > &v);
    static MX mtimes(const MX& x, const MX& y,
                     const std::string& blas = "reference");
    static MX mac(const MX& x, const MX& y, const MX& z,
                  const std::string& blas = "reference");
    static MX reshape(const MX& x, casadi_int nrow, casadi_int ncol);
    static MX reshape(const MX& x, const Sparsity& sp);
    static MX sparsity_cast(const MX& x, const Sparsity& sp);
    static MX kron(const MX& x, const MX& b);
    static MX kron_contract(const MX& m, const MX& x, bool inner);
    static MX repmat(const MX& x, casadi_int n, casadi_int m=1);
    ///@}

    ///@{
    /// Functions called by friend functions defined for GenericMatrix
    static MX linspace(const MX& a, const MX& b, casadi_int nsteps);
    static MX jacobian(const MX& f, const MX& x, const Dict& opts = Dict());
    static MX hessian(const MX& f, const MX& x, const Dict& opts = Dict());
    static MX hessian(const MX& f, const MX& x, MX& g, const Dict& opts = Dict());
    static std::vector<std::vector<MX> >
    forward(const std::vector<MX> &ex,
            const std::vector<MX> &arg,
            const std::vector<std::vector<MX> > &v,
            const Dict& opts = Dict());
    static std::vector<std::vector<MX> >
    reverse(const std::vector<MX> &ex,
            const std::vector<MX> &arg,
            const std::vector<std::vector<MX> > &v,
            const Dict& opts = Dict());
    static std::vector<bool> which_depends(const MX &expr, const MX &var,
        casadi_int order=1, bool tr=false);
    static std::vector<bool> which_jump(const MX &expr, const MX &var, bool tr=false);
    static Sparsity jacobian_sparsity(const MX& f, const MX& x);
    static MX substitute(const MX& ex, const MX& v, const MX& vdef);
    static std::vector<MX> substitute(const std::vector<MX> &ex,
                                         const std::vector<MX> &v,
                                         const std::vector<MX> &vdef);
    static void substitute_inplace(const std::vector<MX>& v,
                                  std::vector<MX>& vdef,
                                  std::vector<MX>& ex, bool reverse);
    static MX solve(const MX& a, const MX& b);
    static MX solve(const MX& a, const MX& b, const std::string& lsolver,
                    const Dict& dict = Dict());
    static MX inv_minor(const MX& A);
    static MX inv_node(const MX& A);
    static MX inv(const MX& A, const std::string& lsolver="qr", const Dict& dict = Dict());
    static MX pinv(const MX& A, const std::string& lsolver="qr",
               const Dict& dict = Dict());
    static MX expm_const(const MX& A, const MX& t);
    static MX expm(const MX& A);
    static casadi_int n_nodes(const MX& x);
    static std::string print_operator(const MX& x, const std::vector<std::string>& args);
    static void extract(std::vector<MX>& ex, std::vector<MX>& v,
      std::vector<MX>& vdef, const Dict& opts = Dict());
    static void shared(std::vector<MX>& ex, std::vector<MX>& v,
      std::vector<MX>& vdef, const std::string& v_prefix, const std::string& v_suffix);
    static MX if_else(const MX& cond, const MX& if_true,
                      const MX& if_false, bool short_circuit=false);
    static MX conditional(const MX& ind, const std::vector<MX> &x, const MX& x_default,
                          bool short_circuit=false);
    static bool depends_on(const MX& x, const MX& arg);
    static bool contains_all(const std::vector<MX>& v, const std::vector<MX> &n);
    static bool contains_any(const std::vector<MX>& v, const std::vector<MX> &n);
    static MX simplify(const MX& x);
    static MX transform(const MX& x, const Dict& opts = Dict());
    static MX transform(const MX& x,
        const std::vector<std::vector<GenericType> >& passes, const Dict& opts = Dict());
    static std::vector<MX> transform(const std::vector<MX>& x, const Dict& opts = Dict());
    static std::vector<MX> transform(const std::vector<MX>& x,
        const std::vector<std::vector<GenericType> >& passes, const Dict& opts = Dict());
    static MX dot(const MX& x, const MX& y);
    static MX mrdivide(const MX& a, const MX& b);
    static MX mldivide(const MX& a, const MX& b);
    static MX norm_2(const MX& x);
    static MX norm_fro(const MX& x);
    static MX norm_1(const MX& x);
    static MX norm_inf(const MX& x);
    static MX unite(const MX& A, const MX& B);
    static MX trace(const MX& x);
    static MX diag(const MX& x);
    static MX sum2(const MX& x);
    static MX sum1(const MX& x);
    static MX polyval(const MX& p, const MX& x);
    static MX det(const MX& x);
    static MX det(const MX& x, const std::string& lsolver, const Dict& opts=Dict());
    static std::vector<MX> symvar(const MX& x);
    static MX nullspace(const MX& A);
    static MX repsum(const MX& x, casadi_int n, casadi_int m=1);
    static MX densify(const MX& x, const MX& val=0);
    static MX _bilin(const MX& A, const MX& x, const MX& y);
    static MX _rank1(const MX& A, const MX& alpha, const MX& x, const MX& y);
    static MX project(const MX& x, const Sparsity& sp, bool intersect=false);
    static MX cumsum(const MX &x, casadi_int axis=-1);
    static MX _logsumexp(const MX& x);
    static std::vector<MX> cse(const std::vector<MX>& e);
    static void extract_parametric(const MX &expr, const MX& par,
            MX& expr_ret, std::vector<MX>& symbols, std::vector<MX>& parametric, const Dict& opts);
    static void separate_linear(const MX &expr,
      const MX &sym_lin, const MX &sym_const,
      MX& expr_const, MX& expr_lin, MX& expr_nonlin);
    ///@}

    ///@{
    /// Functions called by friend functions defined for this class
    static MX find(const MX& x);
    static MX low(const MX& v, const MX& p, const Dict& options = Dict());
    static MX graph_substitute(const MX& x, const std::vector<MX> &v,
                               const std::vector<MX> &vdef);
    static MX graph_substitute(const MX& x, const std::vector<MX> &v,
                               const std::vector<MX> &vdef, bool& updated);
    static std::vector<MX> graph_substitute(const std::vector<MX> &ex,
                                            const std::vector<MX> &v,
                                            const std::vector<MX> &vdef);
    static std::vector<MX> graph_substitute(const std::vector<MX> &ex,
                                            const std::vector<MX> &v,
                                            const std::vector<MX> &vdef,
                                            bool& updated);
    static MX matrix_expand(const MX& e, const std::vector<MX> &boundary,
                            const Dict& options);
    static std::vector<MX> matrix_expand(const std::vector<MX>& e,
                                         const std::vector<MX>& boundary,
                                         const Dict& options);
    static MX lift(const MX& x, const MX& x_guess);
    static DM evalf(const MX& m);
    static MX bspline(const MX& x,
            const DM& coeffs,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict());
    static MX bspline(const MX& x, const MX& coeffs,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict());
    static MX bspline(const MX& x, const MX& coeffs,
            const std::vector<MX>& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict());
    static MX convexify(const MX& H, const Dict& opts = Dict());
    static MX stop_diff(const MX& expr, casadi_int order);
    static MX stop_diff(const MX& expr, const MX& var, casadi_int order);
    static std::vector<MX> difference(const std::vector<MX>& a, const std::vector<MX>& b);
    ///@}
    /// \endcond

#endif // SWIG

    // Simplification with reference counting awareness
    static bool simplify_ref_count(std::vector<MX>& arg,
                                   std::vector<MX>& res,
                                   const Dict& opts = Dict());

    // Simplification with constant folding
    static bool simplify_const_folding(std::vector<MX>& arg,
                                   std::vector<MX>& res,
                                   const Dict& opts = Dict());

    // Simplification by combining like terms in linear combinations
    static bool simplify_combine_terms(std::vector<MX>& arg,
                                   std::vector<MX>& res,
                                   const Dict& opts = Dict());

    /** \brief Evaluate the B-spline basis functions at given points

        Returns the sparse matrix of basis function values such that
        bspline_dual(x, knots, degree) @ coeffs equals bspline(x, coeffs, knots, degree, 1)
        at the same points. Each row corresponds to one evaluation point and each row sums
        to one inside the knot range. Used to fit coefficients to data.

        \param x Evaluation points, flattened: n_points * n_dims numbers, point by point
        \param knots One knot vector per dimension
        \param degree Degree per dimension
        \param opts "lookup_mode": list with one of "linear", "exact", "binary" per dimension
        \return n_points-by-n_coeffs DM

        \snippetdoc mx.dox L_2qg

        \sa bspline

        \identifier{2qg} */
    static DM bspline_dual(const std::vector<double>& x,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            const Dict& opts = Dict());

    /** \brief Low-level inlined multilinear interpolation

        Builds the interpolation as explicit MX operations (low, nonzero lookups and
        arithmetic) instead of an interpolant Function, so that the grid and values can be
        symbolic. Usually you want interpolant('name', 'linear', ...) instead.
        Extrapolates linearly outside the grid.

        \param x Grid points, one vector per dimension
        \param v Values on the grid, flattened in column-major order over the grid; its
               length must be an integer multiple m of the number of grid points, giving
               m outputs per query point
        \param xq Query coordinates, one vector per dimension, all of the same length nq
        \param opts "lookup_mode": list with one of "linear", "exact", "binary", "auto"
               (default) per dimension, see low
        \return nq-by-m matrix

        \snippetdoc mx.dox L_r6

        \sa interpolant, low

        \identifier{r6} */
    static MX interpn_linear(const std::vector<MX>& x, const MX& v, const std::vector<MX>& xq,
      const Dict& opts=Dict());

    /** \brief Return the expression with the side effect of printing its value with a tag

        Returns an expression equal to this one; when it is evaluated, every nonzero is
        printed to standard output as "|> b : value", where \p b is a scalar expression
        evaluated alongside it (an identifier for the print). Useful to trace values
        inside a Function. The printing is not part of the returned value and not seen by
        the doctest runner's output capture.

        \snippetdoc mx.dox L_2qh

        \sa monitor, attachAssert

        \identifier{2qh} */
    MX printme(const MX& b) const;

#if !defined(SWIG) || defined(DOXYGEN)
/**
\addtogroup expression_tools
@{
*/
    /** \brief Find the index of the first nonzero entry of a vector

        Returns a 1-by-1 expression that evaluates to the index of the first entry of \p x
        whose value is not zero, or to the length of \p x when all entries are zero.
        Structural zeros are skipped. The result is piecewise constant, so its derivative
        is zero. \p x must be a column or row vector; matrices raise an error.

        \snippetdoc mx.dox L_r7

        \sa low

        \identifier{r7} */
    inline friend MX find(const MX& x) {
      return MX::find(x);
    }

    /** \brief Find the interval of a sorted grid that contains each query value

        For each entry p_i of \p p, returns the index k such that v[k] <= p_i < v[k+1]
        for the ascending grid \p v, clipped to [0, len(v)-2] so that values outside the
        grid map to the first or last interval. This is the lookup step of linear
        interpolation. The result has the shape of \p p and is piecewise constant, so its
        derivative is zero.

        \param v Dense ascending grid, vector
        \param p Query values, dense vector
        \param options "lookup_mode": "linear" (scan), "binary" (bisection), "exact"
               (assumes an equidistant grid and computes the index arithmetically) or
               "auto" (default: "binary" for grids longer than 100 entries, else "linear").
               Any other key or mode raises an error.

        \lang{python}
        \doctest
        >>> g = MX.sym("g", 4)
        >>> p = MX.sym("p", 5)
        >>> f = Function("f", [g, p], [low(g, p)])
        >>> f(DM([0, 1, 2, 3]), DM([-1, 0, 1.5, 3, 4]))
        DM([0, 0, 1, 2, 2])
        >>> jacobian(low(g, p), p).nnz()
        0
        >>> try:
        ...   low(g, p, {"lookup_mode": "foo"})
        ... except Exception as e:
        ...   print("Invalid lookup mode" in str(e))
        True
        \enddoctest
        \endlang

        \lang{matlab}
        \doctest
        >> g = MX.sym('g', 4); p = MX.sym('p', 5);
        >> f = Function('f', {g, p}, {low(g, p)});
        >> f(DM([0; 1; 2; 3]), DM([-1; 0; 1.5; 3; 4]))
        [0, 0, 1, 2, 2]
        >> J = jacobian(low(g, p), p);
        >> J.nnz()
        0
        >> try, low(g, p, struct('lookup_mode', 'foo')); catch e, disp('invalid lookup mode'); end
        invalid lookup mode
        \enddoctest
        \endlang

        \lang{julia}
        \doctest
        julia> g = ca.MX.sym("g", 4); p = ca.MX.sym("p", 5);
        julia> f = ca.Function("f", [g, p], [ca.low(g, p)]);
        julia> f([0, 1, 2, 3], [-1, 0, 1.5, 3, 4])
        DM([0, 0, 1, 2, 2])
        julia> ca.nnz(ca.jacobian(ca.low(g, p), p))
        0
        julia> try
                   ca.low(g, p, Dict("lookup_mode" => "foo"))
               catch e
                   println(occursin("Invalid lookup mode", sprint(showerror, e)))
               end
        true
        \enddoctest
        \endlang

        \lang{java}
        \doctest
        jshell> MX g = MX.sym("g", 4);
        jshell> MX p = MX.sym("p", 5);
        jshell> Function f = ca.Function("f", List.of(g, p), List.of(ca.low(g, p)));
        jshell> f.invoke(ca.DM(List.of(0, 1, 2, 3)), ca.DM(List.of(-1, 0, 1.5, 3, 4)))
        [0, 0, 1, 2, 2]
        jshell> ca.jacobian(ca.low(g, p), p).nnz()
        0
        jshell> try {
           ...>   ca.low(g, p, Map.of("lookup_mode", "foo"));
           ...> } catch (CasadiException e) {
           ...>   System.out.println(e.getMessage().contains("Invalid lookup mode"));
           ...> }
        true
        \enddoctest
        \endlang

        \lang{javascript}
        \doctest
        > const g = ca.MX.sym("g", 4), p = ca.MX.sym("p", 5);
        > const f = ca.Function("f", [g, p], [ca.low(g, p)]);
        > f(ca.DM([0, 1, 2, 3]), ca.DM([-1, 0, 1.5, 3, 4]))
        [0, 0, 1, 2, 2]
        > ca.jacobian(ca.low(g, p), p).nnz()
        0
        > ca.low(g, p, {lookup_mode: "foo"})
        Uncaught Error: ...Invalid lookup mode...
        \enddoctest
        \endlang

        \lang{csharp}
        \doctest
        > MX g = MX.sym("g", 4), p = MX.sym("p", 5);
        > var f = ca.Function("f", new[] { g, p }, new[] { ca.low(g, p) });
        > f.eval<DM>(ca.DM([0, 1, 2, 3]), ca.DM([-1, 0, 1.5, 3, 4]))
        [0, 0, 1, 2, 2]
        > ca.jacobian(ca.low(g, p), p).nnz()
        0
        > ca.low(g, p, new Dict { ["lookup_mode"] = "foo" })
        CasADi.SwigException: ...Invalid lookup mode...
        \enddoctest
        \endlang

        \lang{rust}
        \doctest
        let g = ca::MX::sym_vec("g", 4);
        let p = ca::MX::sym_vec("p", 5);
        let f = ca::Function::new("f", vec![&g, &p], vec![ca::low(&g, &p)]);
        let r: ca::DM = f.eval((vec![0.0, 1.0, 2.0, 3.0], vec![-1.0, 0.0, 1.5, 3.0, 4.0]));
        println!("{r}");
        //> [0, 0, 1, 2, 2]
        println!("{}", ca::jacobian(ca::low(&g, &p), &p).nnz());
        //> 0
        let e = ca::catch(|| ca::low_with(&g, &p, dict! {"lookup_mode" => "foo"})).unwrap_err();
        println!("{}", e.message.contains("Invalid lookup mode"));
        //> true
        \enddoctest
        \endlang

        \sa find, interpn_linear, interpolant

        \identifier{r8} */
    inline friend MX low(const MX& v, const MX& p, const Dict& options=Dict()) {
      return MX::low(v, p, options);
    }

    /** \brief Substitute nodes in the expression graph, by node identity

        Replaces every occurrence of the node v[i] in \p ex by vdef[i]. Unlike substitute,
        which only accepts symbolic primitives for \p v, graph_substitute matches any
        node, so intermediate results and Function call results can be replaced. Matching
        is by identity: an expression that was rebuilt (x + y created twice) is a different
        node and is not matched. Nodes that do not depend on any substituted node are
        reused, not copied. Shapes of v[i] and vdef[i] must agree.

        \param ex Expression to substitute in
        \param v Nodes to replace
        \param vdef Replacements, same length as \p v
        \param updated Set to true if any substitution took place (C++ only)

        \snippetdoc mx.dox L_r9

        \sa substitute

        \identifier{r9} */
    inline friend MX graph_substitute(const MX& ex, const std::vector<MX> &v,
                                      const std::vector<MX> &vdef) {
      return MX::graph_substitute(ex, v, vdef);
    }

    inline friend MX graph_substitute(const MX& ex, const std::vector<MX> &v,
                                      const std::vector<MX> &vdef, bool& updated) {
      return MX::graph_substitute(ex, v, vdef, updated);
    }

    /** \brief Substitute nodes in several expressions at once, by node identity

        Same as the single-expression overload, applied to a list of expressions sharing
        one traversal.

        \snippetdoc mx.dox L_ra

        \identifier{ra} */
    inline friend std::vector<MX>
      graph_substitute(const std::vector<MX> &ex,
                       const std::vector<MX> &v,
                       const std::vector<MX> &vdef) {
      return MX::graph_substitute(ex, v, vdef);
    }

    inline friend std::vector<MX>
      graph_substitute(const std::vector<MX> &ex,
                       const std::vector<MX> &v,
                       const std::vector<MX> &vdef,
                       bool& updated) {
      return MX::graph_substitute(ex, v, vdef, updated);
    }

    /** \brief Expand an MX expression into a call to an SX Function

        Converts the whole matrix graph of \p e to scalar SX operations (including inlined
        Function calls, as Function.expand does) and returns a call to the resulting
        SXFunction, with the free symbols of \p e as arguments. Expressions listed in
        \p boundary are not expanded: they stay as MX inputs of the call.

        \param e Expression to expand
        \param boundary Sub-expressions at which the expansion stops
        \param options Options for the SXFunction, forwarded to Function.expand
        \return An OutputNode of the SXFunction call

        \snippetdoc mx.dox L_rb

        \sa Function.expand

        \identifier{rb} */
    inline friend MX
      matrix_expand(const MX& e, const std::vector<MX> &boundary = std::vector<MX>(),
        const Dict& options = Dict()) {
      return MX::matrix_expand(e, boundary, options);
    }

    /** \brief Expand several MX expressions into one call to an SX Function

        Same as the single-expression overload; the result is one output per expression.

        \identifier{rc} */
    inline friend std::vector<MX>
      matrix_expand(const std::vector<MX>& e,
                    const std::vector<MX> &boundary = std::vector<MX>(),
                    const Dict& options = Dict()) {
      return MX::matrix_expand(e, boundary, options);
    }


    /** \brief Evaluate a tensor-product B-spline with fixed coefficients

        Returns an \p m-by-1 expression with the spline values at \p x. The spline is
        defined by one knot vector and one degree per dimension; the number of basis
        functions per dimension is len(knots[i]) - degree[i] - 1 and the coefficient
        vector must hold m times the product of these counts, in column-major order.
        Outside the knot range the spline is zero. Derivatives are available.

        \param x Column vector with one entry per dimension
        \param coeffs Coefficient vector; its length is not validated
        \param knots One knot vector per dimension, numeric
        \param degree Degree per dimension; must have as many entries as \p knots
        \param m Number of outputs per evaluation
        \param opts "lookup_mode" (see low) and "inline" (bool, default false: build an
               explicit expression instead of a BSpline node). Unknown keys are ignored.

        \lang{python}
        \doctest
        >>> x = MX.sym("x")
        >>> knots = [[0, 0, 0, 0, 1, 2, 3, 3, 3, 3]]
        >>> c = DM(range(6))
        >>> y = bspline(x, c, knots, [3], 1)
        >>> f = Function("f", [x], [y])
        >>> y, f(1.5), f(4)
        (MX(BSpline(x)), DM(2.5), DM(0))
        >>> Function("df", [x], [jacobian(y, x)])(1.5)
        DM(1.125)
        >>> try:
        ...   bspline(MX.sym("v", 2), c, knots, [3], 1)
        ... except Exception as e:
        ...   print("must match" in str(e))
        True
        \enddoctest
        \endlang

        \lang{matlab}
        \doctest
        >> x = MX.sym('x');
        >> knots = {[0 0 0 0 1 2 3 3 3 3]};
        >> c = DM((0:5)');
        >> y = bspline(x, c, knots, 3, 1);
        >> f = Function('f', {x}, {y});
        >> y, f(1.5), f(4)
        BSpline(x)
        2.5
        0
        >> df = Function('df', {x}, {jacobian(y, x)});
        >> df(1.5)
        1.125
        >> try, bspline(MX.sym('v', 2), c, knots, 3, 1); catch e, disp('must match'); end
        must match
        \enddoctest
        \endlang

        \lang{julia}
        \doctest
        julia> x = ca.MX.sym("x");
        julia> knots = [[0, 0, 0, 0, 1, 2, 3, 3, 3, 3]];
        julia> c = ca.DM(0:5);
        julia> y = ca.bspline(x, c, knots, [3], 1);
        julia> f = ca.Function("f", [x], [y]);
        julia> y, f(1.5), f(4)
        (BSpline(x), 2.5, 0)
        julia> ca.Function("df", [x], [ca.jacobian(y, x)])(1.5)
        DM(1.125)
        julia> try
                   ca.bspline(ca.MX.sym("v", 2), c, knots, [3], 1)
               catch e
                   println(occursin("must match", sprint(showerror, e)))
               end
        true
        \enddoctest
        \endlang

        \lang{java}
        \doctest
        jshell> MX x = MX.sym("x");
        jshell> double[][] knots = {{0, 0, 0, 0, 1, 2, 3, 3, 3, 3}};
        jshell> DM c = ca.DM(List.of(0, 1, 2, 3, 4, 5));
        jshell> MX y = ca.bspline(x, c, knots, new long[] {3}, 1);
        jshell> Function f = ca.Function("f", List.of(x), List.of(y));
        jshell> List.of(y, f.invoke(1.5), f.invoke(4.0))
        [BSpline(x), 2.5, 0]
        jshell> ca.Function("df", List.of(x), List.of(ca.jacobian(y, x))).invoke(1.5)
        1.125
        jshell> try {
           ...>   ca.bspline(MX.sym("v", 2), c, knots, new long[] {3}, 1);
           ...> } catch (CasadiException e) {
           ...>   System.out.println(e.getMessage().contains("must match"));
           ...> }
        true
        \enddoctest
        \endlang

        \lang{javascript}
        \doctest
        > const x = ca.MX.sym("x");
        > const knots = [[0, 0, 0, 0, 1, 2, 3, 3, 3, 3]];
        > const c = ca.DM([0, 1, 2, 3, 4, 5]);
        > const y = ca.bspline(x, c, knots, [3], 1);
        > const f = ca.Function("f", [x], [y]);
        > [y, f(1.5), f(4)]
        [ BSpline(x), 2.5, 0 ]
        > ca.Function("df", [x], [ca.jacobian(y, x)])(1.5)
        1.125
        > ca.bspline(ca.MX.sym("v", 2), c, knots, [3], 1)
        Uncaught Error: ...must match...
        \enddoctest
        \endlang

        \lang{csharp}
        \doctest
        > MX x = MX.sym("x");
        > var knots = new[] { new double[] { 0, 0, 0, 0, 1, 2, 3, 3, 3, 3 } };
        > DM c = ca.DM([0, 1, 2, 3, 4, 5]);
        > MX y = ca.bspline(x, c, knots, new long[] { 3 }, 1);
        > var f = ca.Function("f", new[] { x }, new[] { y });
        > (y, f.eval<DM>(1.5), f.eval<DM>(4))
        (BSpline(x), 2.5, 0)
        > ca.Function("df", new[] { x }, new[] { ca.jacobian(y, x) }).eval<DM>(1.5)
        1.125
        > ca.bspline(MX.sym("v", 2), c, knots, new long[] { 3 }, 1)
        CasADi.SwigException: ...must match...
        \enddoctest
        \endlang

        \lang{rust}
        \doctest
        let x = ca::MX::sym("x");
        let knots = vec![vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]];
        let c = ca::DM::new(vec![0, 1, 2, 3, 4, 5]);
        let y = ca::bspline(&x, &c, &knots, vec![3], 1);
        let f = ca::Function::new("f", vec![&x], vec![&y]);
        let (r1, r2): (ca::DM, ca::DM) = (f.eval([1.5]), f.eval([4.0]));
        println!("{:?}", (&y, r1, r2));
        //> (BSpline(x), 2.5, 0)
        let r: ca::DM = ca::Function::new("df", vec![&x], vec![ca::jacobian(&y, &x)]).eval([1.5]);
        println!("{r}");
        //> 1.125
        let e = ca::catch(|| ca::bspline(ca::MX::sym_vec("v", 2), &c, &knots, vec![3], 1)).unwrap_err();
        println!("{}", e.message.contains("must match"));
        //> true
        \enddoctest
        \endlang

        \sa bspline_dual, interpolant

        \identifier{2qi} */
    inline friend MX bspline(const MX& x,
            const DM& coeffs,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict()) {
      return MX::bspline(x, coeffs, knots, degree, m, opts);
    }

    /** \brief Evaluate a B-spline whose coefficients are an expression

        Same as the fixed-coefficient overload, but \p coeffs may be symbolic, so the
        spline is differentiable with respect to its coefficients as well.

        \snippetdoc mx.dox L_2qj

        \identifier{2qj} */
    inline friend MX bspline(const MX& x, const MX& coeffs,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict()) {
      return MX::bspline(x, coeffs, knots, degree, m, opts);
    }

    /** \brief Evaluate a B-spline whose knots and coefficients are expressions

        With symbolic knots the evaluation is always inlined into explicit MX operations.

        \snippetdoc mx.dox L_2qk

        \identifier{2qk} */
    inline friend MX bspline(const MX& x, const MX& coeffs,
            const std::vector<MX>& knots,
            const std::vector<casadi_int>& degree,
            casadi_int m,
            const Dict& opts = Dict()) {
      return MX::bspline(x, coeffs, knots, degree, m, opts);
    }

    /// Evaluate the B-spline basis functions at given points, see MX::bspline_dual
    inline friend DM bspline_dual(const std::vector<double>& x,
            const std::vector< std::vector<double> >& knots,
            const std::vector<casadi_int>& degree,
            const Dict& opts = Dict()) {
      return MX::bspline_dual(x, knots, degree, opts);
    }

    /** \brief Make a symmetric matrix positive definite at evaluation time

        Returns an expression with the sparsity pattern of \p H that, when evaluated,
        modifies the value of \p H so that it is positive definite. Intended for Hessians
        in SQP-type methods. \p H must be square and symmetric or triangular (a triangular
        pattern is interpreted as one half of a symmetric matrix); other patterns raise an
        error. The node has no derivatives.

        \param H Square expression with a symmetric or triangular sparsity pattern
        \param opts Options:
               "strategy": "eigen-clip" (default, eigenvalues below the margin are set to
               the margin), "eigen-reflect" (their absolute value is taken) or
               "regularize" (a multiple of the identity is added; symmetric patterns only);
               "margin": smallest allowed eigenvalue, default 1e-7, must be nonnegative;
               "max_iter_eig": iteration limit of the eigenvalue computation, default 200;
               "verbose": print the block structure found.
               Unknown keys raise an error.

        \lang{python}
        \doctest
        >>> H = MX.sym("H", 2, 2)
        >>> f = Function("f", [H], [convexify(H)])
        >>> f(DM([[1, 0], [0, -2]]))
        DM(
        [[1, 0],
         [0, 1e-07]])
        >>> f = Function("f", [H], [convexify(H, {"strategy": "eigen-reflect"})])
        >>> f(DM([[1, 0], [0, -2]]))
        DM(
        [[1, 0],
         [0, 2]])
        >>> f = Function("f", [H], [convexify(H, {"strategy": "regularize", "margin": 0.5})])
        >>> f(DM([[1, 0], [0, -2]]))
        DM(
        [[3.5, 0],
         [0, 0.5]])
        >>> try:
        ...   convexify(H, {"strategy": "foo"})
        ... except Exception as e:
        ...   print("Invalid convexify strategy" in str(e))
        True
        \enddoctest
        \endlang

        \lang{matlab}
        \doctest
        >> H = MX.sym('H', 2, 2);
        >> f = Function('f', {H}, {convexify(H)});
        >> f(DM([1 0; 0 -2]))
        [[1, 0],
         [0, 1e-07]]
        >> f = Function('f', {H}, {convexify(H, struct('strategy', 'eigen-reflect'))});
        >> f(DM([1 0; 0 -2]))
        [[1, 0],
         [0, 2]]
        >> f = Function('f', {H}, {convexify(H, struct('strategy', 'regularize', 'margin', 0.5))});
        >> f(DM([1 0; 0 -2]))
        [[3.5, 0],
         [0, 0.5]]
        >> try, convexify(H, struct('strategy', 'foo')); catch e, disp('invalid strategy'); end
        invalid strategy
        \enddoctest
        \endlang

        \lang{julia}
        \doctest
        julia> H = ca.MX.sym("H", 2, 2);
        julia> f = ca.Function("f", [H], [ca.convexify(H)]);
        julia> print(f([1 0; 0 -2]))
        [[1, 0],
         [0, 1e-07]]
        julia> f = ca.Function("f", [H], [ca.convexify(H, Dict("strategy" => "eigen-reflect"))]);
        julia> f([1 0; 0 -2])
        DM(
        [[1, 0],
         [0, 2]])
        julia> opts = Dict("strategy" => "regularize", "margin" => 0.5);
        julia> f = ca.Function("f", [H], [ca.convexify(H, opts)]);
        julia> f([1 0; 0 -2])
        DM(
        [[3.5, 0],
         [0, 0.5]])
        julia> try
                   ca.convexify(H, Dict("strategy" => "foo"))
               catch e
                   println(occursin("Invalid convexify strategy", sprint(showerror, e)))
               end
        true
        \enddoctest
        \endlang

        \lang{java}
        \doctest
        jshell> MX H = MX.sym("H", 2, 2);
        jshell> Function f = ca.Function("f", List.of(H), List.of(ca.convexify(H)));
        jshell> f.invoke(ca.DM(new double[][] {{1, 0}, {0, -2}}))
        [[1, 0],
         [0, 1e-07]]
        jshell> f = ca.Function("f", List.of(H), List.of(ca.convexify(H, Map.of("strategy", "eigen-reflect"))));
        jshell> f.invoke(ca.DM(new double[][] {{1, 0}, {0, -2}}))
        [[1, 0],
         [0, 2]]
        jshell> f = ca.Function("f", List.of(H), List.of(ca.convexify(H, Map.of("strategy", "regularize", "margin", 0.5))));
        jshell> f.invoke(ca.DM(new double[][] {{1, 0}, {0, -2}}))
        [[3.5, 0],
         [0, 0.5]]
        jshell> try {
           ...>   ca.convexify(H, Map.of("strategy", "foo"));
           ...> } catch (CasadiException e) {
           ...>   System.out.println(e.getMessage().contains("Invalid convexify strategy"));
           ...> }
        true
        \enddoctest
        \endlang

        \lang{javascript}
        \doctest
        > const H = ca.MX.sym("H", 2, 2);
        > let f = ca.Function("f", [H], [ca.convexify(H)]);
        > f(ca.DM([[1, 0], [0, -2]]))
        [[1, 0],
         [0, 1e-07]]
        > f = ca.Function("f", [H], [ca.convexify(H, {strategy: "eigen-reflect"})]);
        f:(i0[2x2])->(o0[2x2]) MXFunction
        > f(ca.DM([[1, 0], [0, -2]]))
        [[1, 0],
         [0, 2]]
        > f = ca.Function("f", [H], [ca.convexify(H, {strategy: "regularize", margin: 0.5})]);
        f:(i0[2x2])->(o0[2x2]) MXFunction
        > f(ca.DM([[1, 0], [0, -2]]))
        [[3.5, 0],
         [0, 0.5]]
        > ca.convexify(H, {strategy: "foo"})
        Uncaught Error: ...Invalid convexify strategy...
        \enddoctest
        \endlang

        \lang{csharp}
        \doctest
        > MX H = MX.sym("H", 2, 2);
        > var f = ca.Function("f", new[] { H }, new[] { ca.convexify(H) });
        > f.eval<DM>(ca.DM([[1, 0], [0, -2]]))
        [[1, 0],
         [0, 1e-07]]
        > f = ca.Function("f", new[] { H }, new[] { ca.convexify(H, new Dict { ["strategy"] = "eigen-reflect" }) });
        > f.eval<DM>(ca.DM([[1, 0], [0, -2]]))
        [[1, 0],
         [0, 2]]
        > f = ca.Function("f", new[] { H }, new[] { ca.convexify(H, new Dict { ["strategy"] = "regularize", ["margin"] = 0.5 }) });
        > f.eval<DM>(ca.DM([[1, 0], [0, -2]]))
        [[3.5, 0],
         [0, 0.5]]
        > ca.convexify(H, new Dict { ["strategy"] = "foo" })
        CasADi.SwigException: ...Invalid convexify strategy...
        \enddoctest
        \endlang

        \lang{rust}
        \doctest
        let h = ca::MX::sym_mat("H", 2, 2);
        let hv = ca::DM::new(vec![vec![1.0, 0.0], vec![0.0, -2.0]]);
        let f = ca::Function::new("f", vec![&h], vec![ca::convexify(&h)]);
        let r: ca::DM = f.eval([&hv]);
        println!("{r}");
        //>
        //> [[1, 0],
        //> [0, 1e-07]]
        let f = ca::Function::new("f", vec![&h], vec![ca::convexify_with(&h, dict! {"strategy" => "eigen-reflect"})]);
        let r: ca::DM = f.eval([&hv]);
        println!("{r}");
        //>
        //> [[1, 0],
        //> [0, 2]]
        let f = ca::Function::new("f", vec![&h], vec![ca::convexify_with(&h, dict! {"strategy" => "regularize", "margin" => 0.5})]);
        let r: ca::DM = f.eval([&hv]);
        println!("{r}");
        //>
        //> [[3.5, 0],
        //> [0, 0.5]]
        let e = ca::catch(|| ca::convexify_with(&h, dict! {"strategy" => "foo"})).unwrap_err();
        println!("{}", e.message.contains("Invalid convexify strategy"));
        //> true
        \enddoctest
        \endlang

        \sa nlpsol

        \identifier{2ql} */
    inline friend MX convexify(const MX& H,
            const Dict& opts = Dict()) {
      return MX::convexify(H, opts);
    }

    /** \brief Lift the expression

        Experimental feature. Marks \p x as a lifted intermediate variable with initial
        guess \p x_guess, for use by lifted Newton-type methods. Evaluates to \p x.
        Both arguments must have the same sparsity pattern.

        \identifier{rd} */
    inline friend MX lift(const MX& x, const MX& x_guess) {
      return MX::lift(x, x_guess);
    }

    /** \brief Symbolic matrix inverse node

        Creates a single node representing the inverse of the square matrix \p x. The node
        defines its derivatives (via -inv(x) dx inv(x)) but cannot be evaluated
        numerically or expanded to SX; it is meant as a placeholder in symbolic
        manipulations. For an inverse that can be evaluated use inv or solve.

        \snippetdoc mx.dox L_re

        \sa inv, solve

        \identifier{re} */
    inline friend MX inv_node(const MX& x) {
      return MX::inv_node(x);
    }

    /** \brief Evaluate an expression without free symbols numerically

        Builds a Function without inputs around \p expr and evaluates it. Function
        calls, solver calls and sparse constants are handled. An error is raised when the
        expression depends on a symbolic primitive.

        \snippetdoc mx.dox L_rf

        \sa to_DM, Function

        \identifier{rf} */
    inline friend DM evalf(const MX& expr) {
      return MX::evalf(expr);
    }

    /** \brief Stop derivatives of an expression with respect to all its symbolic variables

        Wraps \p expr in a non-inlined Function call whose derivatives of the given order
        are declared zero. The value is unchanged. With \p order 1 the expression is
        treated as a constant by all differentiation; with \p order 2 first derivatives
        are propagated normally but second derivatives are zero. Other orders raise an
        error.

        \snippetdoc mx.dox L_25l

        \sa no_grad, no_hess

        \identifier{25l} */
    inline friend MX stop_diff(const MX& expr, casadi_int order) {
      return MX::stop_diff(expr, order);
    }

    /** \brief Treat an expression as constant for differentiation (stop first derivatives)

        Same as stop_diff(expr, 1): the value is unchanged but all derivatives with
        respect to the symbols in \p expr are zero.

        \snippetdoc mx.dox L_25m

        \sa stop_diff, no_hess

        \identifier{25m} */
    inline friend MX no_grad(const MX& expr) {
      return MX::stop_diff(expr, 1);
    }

    /** \brief Stop second derivatives of an expression wrt all its symbolic variables

        Same as stop_diff(expr, 2): first derivatives are exact, the Hessian contribution
        is zero. Useful for Gauss-Newton-type Hessians.

        \snippetdoc mx.dox L_25n

        \sa stop_diff, no_grad

        \identifier{25n} */
    inline friend MX no_hess(const MX& expr) {
      return MX::stop_diff(expr, 2);
    }


    /** \brief Stop derivatives of an expression wrt a selected set of symbolic variables

        Like stop_diff(expr, order), but only the derivatives with respect to the symbols
        occurring in \p var are stopped; derivatives with respect to the other symbols are
        propagated. Emits a warning that this variant is not well tested.

        \snippetdoc mx.dox L_25o

        \identifier{25o} */
    inline friend MX stop_diff(const MX& expr, const MX& var, casadi_int order) {
      return MX::stop_diff(expr, var, order);
    }

    /** \brief Return all elements of \p a that do not occur in \p b, preserving order

        Comparison is by node identity, not by value: two separately built expressions
        with the same formula are different nodes. Duplicates in \p a are kept.

        \snippetdoc mx.dox L_2qm

        \sa symvar

        \identifier{2qm} */
    inline friend std::vector<MX> difference(const std::vector<MX>& a, const std::vector<MX>& b) {
      return MX::difference(a, b);
    }

/** @} */
#endif // SWIG

    /** \brief Return the expression with a run-time assertion attached

        The result is equal to this expression, but when it is evaluated the scalar
        expression \p y is evaluated too and a runtime error with \p fail_message is
        raised unless \p y equals 1. Useful to check preconditions inside a Function.
        A non-scalar \p y raises an error at construction.

        \snippetdoc mx.dox L_rg

        \sa monitor, printme

        \identifier{rg} */
    MX attachAssert(const MX& y, const std::string& fail_message="") const;

    /** \brief Return the expression with the side effect of printing its value

        When the returned expression is evaluated, \p comment followed by the nonzeros is
        printed to standard output. The value is unchanged. A matrix without nonzeros is
        returned as is.

        \snippetdoc mx.dox L_rh

        \sa printme, dump, attachAssert

        \identifier{rh} */
    MX monitor(const std::string& comment) const;

    /** \brief Return the expression with the side effect of writing its value to a file

        Each evaluation writes the value to a new file named after \p base_filename and a
        running counter. The value is unchanged. A matrix without nonzeros is returned as
        is.

        \param base_filename Prefix of the file names
        \param opts "dir" (directory, default "."), "format" (file format, default
               "mtx", Matrix Market), "verbose" (print the file name on each dump, default
               false). Unknown keys raise an error.

        \sa monitor, reset_dump_count

        \identifier{2f9} */
    MX dump(const std::string& base_filename, const Dict& opts=Dict()) const;

    /// Reset the file counter of a dump node; raises an error on any other node
    void reset_dump_count();

    /** \brief Transpose the matrix

        In Python use the property x.T. Scalars are returned as is, vectors become a
        reshape node and matrices a transpose node. Transposing twice returns the
        original node.

        \snippetdoc mx.dox L_2qn

        \sa is_transpose, transpose

        \identifier{2qn} */
    MX T() const;

    /** \brief Get the nonzero mapping of a GetNonzeros or SetNonzeros node

        For a slicing node (x[...], x.nz[...]) returns the indices of the nonzeros of the
        dependency that make up the result; for an assignment node, the target indices.
        Any other node raises an error.

        \snippetdoc mx.dox L_ri

        \sa info

        \identifier{ri} */
    Matrix<casadi_int> mapping() const;

    /** \brief Set the depth to which equalities are checked for simplifications

        Global setting (default 1) used when building expressions: operations such as
        x - y or x/y test whether their operands are equal up to this depth with is_equal
        and simplify to 0 or 1 when they are. Depth 0 compares node identity only; each
        extra level compares the operation and recurses into the dependencies. Larger
        depths find more simplifications at a cost per created node. Calling without an
        argument restores the default.

        \snippetdoc mx.dox L_rj

        \sa get_max_depth, is_equal

        \identifier{rj} */
    static void set_max_depth(casadi_int eq_depth=1);

    /** \brief Get the depth to which equalities are checked for simplifications

        \sa set_max_depth

        \identifier{rk} */
    static casadi_int get_max_depth();

    /// Check if a SharedObjectInternal pointer refers to an MX node (C++ only)
    static bool test_cast(const SharedObjectInternal* ptr);

    /** \brief Get the symbolic inputs of a Function, as MX

        Same as f.mx_in(). For an MX Function these are the original input expressions;
        for other Functions fresh symbols with the input names and sparsities.

        \snippetdoc mx.dox L_rl

        \sa Function.mx_in, get_free

        \identifier{rl} */
    static std::vector<MX> get_input(const Function& f);

    /** \brief Get the free variables of a Function

        Same as f.free_mx(): the symbolic primitives that occur in the outputs of an MX
        Function without being an input. Such a Function can only be created with the
        option "allow_free" and cannot be evaluated until the free variables are bound.

        \snippetdoc mx.dox L_rm

        \sa Function.free_mx, symvar

        \identifier{rm} */
    static std::vector<MX> get_free(const Function& f);

    /// Readability typedef
    typedef std::map<std::string, MX> MXDict;

    /** \brief Re-apply the operation of this node to new dependencies

        Creates the same operation as this node, applied to \p arg instead of the node's
        own dependencies, with the usual simplifications. \p arg must have exactly
        n_dep() entries of matching shapes; a mismatch is a developer error. Symbolic
        primitives and constants return the node itself. Call nodes are re-called with
        the new arguments; OutputNodes cannot be evaluated this way. Mainly useful for
        writing graph transformations.

        \param arg New dependencies
        \param unique Internal hints that the arguments are not referenced elsewhere;
               leave empty
        \return List with n_out() results

        \snippetdoc mx.dox L_rn

        \sa dep, n_dep, graph_substitute

        \identifier{rn} */
    void eval_mx(const std::vector<MX>& arg, std::vector<MX>& SWIG_OUTPUT(res),
        const std::vector<bool>& unique=std::vector<bool>()) const;

#ifndef SWIG
    ///@{
    /** \brief Called from MXFunction

        \identifier{ro} */
    void ad_forward(const std::vector<std::vector<MX> >& fseed,
                    std::vector<std::vector<MX> >& fsens) const;
    void ad_reverse(const std::vector<std::vector<MX> >& aseed,
                    std::vector<std::vector<MX> >& asens) const;
    ///@}

    /// Construct constant matrix with a given sparsity and values
    MX(const Sparsity& sp, double val, bool dummy);

    // Create matrix symbolic primitive
    static MX _sym(const std::string& name, const Sparsity& sp);

#ifdef CASADI_WITH_THREADSAFE_SYMBOLICS
    static std::mutex& get_mutex_temp() { return mutex_temp; }
    static std::mutex mutex_temp;
#endif //CASADI_WITH_THREADSAFE_SYMBOLICS
  private:

    /// Create an expression from a node: extra dummy arguments to avoid ambiguity for 0/NULL
    MX(MXNode* node, bool dummy1, bool dummy2, bool dummy3, bool dummy4);

    // Depth when checking equalities
    static casadi_int eq_depth_;

#endif // SWIG
  };


  ///@{
  /// Readability typedefs
  typedef std::vector<MX> MXVector;
  typedef std::initializer_list<MX> MXIList;
  typedef std::vector<MXVector> MXVectorVector;
  typedef std::map<std::string, MX> MXDict;
  ///@}

  /** \brief Kronecker contraction, the adjoint of kron

      Contracts a matrix \p m whose dimensions are multiples of those of \p x
      (as produced by kron) against \p x. With mB-by-nB the shape of \p x and blocks
      M[i*mB+r, j*nB+s] of \p m:

      - \p inner true: Y[i, j] = sum over (r, s) of M[i*mB+r, j*nB+s] * X[r, s]
      - \p inner false: Y[r, s] = sum over (i, j) of X[i, j] * M[i*mB+r, j*nB+s]

      Closes the AD algebra of kron under arbitrary-order differentiation. A shape that
      is not a multiple raises an error.

      \snippetdoc mx.dox L_2ho

      \sa kron

      \identifier{2ho} */
  inline MX kron_contract(const MX& m, const MX& x, bool inner) {
    return MX::kron_contract(m, x, inner);
  }

#ifndef SWIG
  /** \brief Export expressions as .html, .dot, or .casadi_viz, defaulting to expression view.

   * Options are forwarded to Function::export_graph.

      \identifier{2k6} */
  ///@{
  /// Without a filename, return the .casadi_viz JSON bundle.
  CASADI_EXPORT std::string export_graph(const MX& expression, const Dict& opts=Dict());
  CASADI_EXPORT std::string export_graph(const std::vector<MX>& expressions,
    const Dict& opts=Dict());
  CASADI_EXPORT void export_graph(const MX& expression, const std::string& fname,
    const Dict& opts=Dict());
  CASADI_EXPORT void export_graph(const std::vector<MX>& expressions, const std::string& fname,
    const Dict& opts=Dict());
  ///@}
#endif // SWIG

} // namespace casadi

#endif // CASADI_MX_HPP
