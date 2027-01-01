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


#ifndef CASADI_SUM_HPP
#define CASADI_SUM_HPP

#include "mx_node.hpp"

/// \cond INTERNAL

namespace casadi {

  /** \brief Sum of the n-by-m grid of equal blocks of x

      repsum(x, n, m); sum1, sum2 and the sum of all entries are the grids of single rows,
      single columns and single entries.

      \author Joris Gillis
      \date 2026

      \identifier{2rt} */
  class CASADI_EXPORT Sum : public MXNode {
  public:

    /// Constructor
    Sum(const MX& x, casadi_int n, casadi_int m);

    /// Sum the n-by-m grid of blocks of x
    static MX create(const MX& x, casadi_int n, casadi_int m);

    /// Destructor
    ~Sum() override {}

    /// Evaluate the function (template)
    template<typename T>
    int eval_gen(const T** arg, T** res, casadi_int* iw, T* w) const;

    /** \brief  Evaluate numerically

        \identifier{2ru} */
    int eval(const double** arg, double** res, casadi_int* iw, double* w) const override;

    /** \brief  Evaluate symbolically (SX)

        \identifier{2rv} */
    int eval_sx(const SXElem** arg, SXElem** res, casadi_int* iw, SXElem* w) const override;

    /** \brief  Evaluate symbolically (MX)

        \identifier{2rw} */
    void eval_mx(const std::vector<MX>& arg, std::vector<MX>& res,
        const std::vector<bool>& unique={}) const override;

    /** \brief Evaluate the MX node on a const/linear/nonlinear partition

        \identifier{2rx} */
    void eval_linear(const std::vector<std::array<MX, 3> >& arg,
        std::vector<std::array<MX, 3> >& res) const override {
        eval_linear_rearrange(arg, res);
    }

    /** \brief Propagate signal activity forward (bit set = active)

        \identifier{2ry} */
    int eval_activity(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override {
      return sp_forward(arg, res, iw, w);
    }

    /** \brief  Propagate sparsity forward

        \identifier{2rz} */
    int sp_forward(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override;

    /** \brief  Propagate sparsity backwards

        \identifier{2s0} */
    int sp_reverse(bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override;

    /** \brief Calculate forward mode directional derivatives

        \identifier{2s1} */
    void ad_forward(const std::vector<std::vector<MX> >& fseed,
                    std::vector<std::vector<MX> >& fsens) const override;

    /** \brief Calculate reverse mode directional derivatives

        \identifier{2s2} */
    void ad_reverse(const std::vector<std::vector<MX> >& aseed,
                    std::vector<std::vector<MX> >& asens) const override;

    /** \brief Generate code for the operation

        \identifier{2s3} */
    void generate(CodeGenerator& g,
                  const std::vector<casadi_int>& arg,
                  const std::vector<casadi_int>& res,
                  const std::vector<bool>& arg_is_ref,
                  std::vector<bool>& res_is_ref) const override;

    /** \brief  Print expression

        \identifier{2s4} */
    std::string disp(const std::vector<std::string>& arg) const override;

    /** \brief Get required length of w field

        \identifier{2s5} */
    size_t sz_w() const override;

    /** \brief Serialize an object without type information

        \identifier{2s6} */
    void serialize_body(SerializingStream& s) const override;

    /** \brief Get the operation

        \identifier{2s7} */
    casadi_int op() const override { return OP_SUM;}

    /// Summing a sum sums over the product grid
    MX get_repsum(casadi_int n, casadi_int m) const override;

    /// Pattern of the sum of the n-by-m grid of blocks of sp
    static Sparsity block_sum(const Sparsity& sp, casadi_int n, casadi_int m);

    /// Sparse pattern of the blocks of sp if each has the pattern sp_b, else null
    static Sparsity block_pattern(const Sparsity& sp, const Sparsity& sp_b,
        casadi_int n, casadi_int m);

    /// OR the nonzeros of x (pattern sp) into their block sum y (pattern sp_y)
    static void sp_reduce(const bvec_t* x, const Sparsity& sp, bvec_t* y, const Sparsity& sp_y,
        bvec_t* w);

    /// Value of a Sum or Broadcast node e of the constant operand x
    static MX fold(const MX& e, const DM& x);

    /** \brief Deserialize without type information

        \identifier{2s8} */
    static MXNode* deserialize(DeserializingStream& s) { return new Sum(s); }

  protected:
    /** \brief Deserializing constructor

        \identifier{2s9} */
    explicit Sum(DeserializingStream& s);

    /// Deserializing constructor for a horizontal grid of n_field blocks
    Sum(DeserializingStream& s, const std::string& n_field);

    /// Number of blocks vertically, horizontally
    casadi_int n_, m_;

    /// Sparsity of sum2(x), for the sum of all entries
    Sparsity sp_sum2_;

    /// Pattern of the blocks of x, when they repeat the pattern of the sum
    Sparsity sp_blocks_;

  private:
    /// Set sp_sum2_ and sp_blocks_
    void init();
  };

  /** \brief Horizontal repsum as serialized before 3.9, read back as a Sum

      \author Joris Gillis
      \date 2026

      \identifier{2sa} */
  class CASADI_EXPORT HorzRepsum : public Sum {
  public:
    /** \brief Serialize type information

        \identifier{2sb} */
    void serialize_type(SerializingStream& s) const override;

    /** \brief Serialize an object without type information

        \identifier{2sc} */
    void serialize_body(SerializingStream& s) const override;

    /** \brief Deserialize without type information

        \identifier{2sd} */
    static MXNode* deserialize(DeserializingStream& s) { return new HorzRepsum(s); }

  protected:
    /** \brief Deserializing constructor

        \identifier{2se} */
    explicit HorzRepsum(DeserializingStream& s) : Sum(s, "HorzRepsum::n") {}
  };

} // namespace casadi

/// \endcond

#endif // CASADI_SUM_HPP
