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


#ifndef CASADI_BROADCAST_HPP
#define CASADI_BROADCAST_HPP

#include "mx_node.hpp"

/// \cond INTERNAL

namespace casadi {
  /** \brief Tile y n-by-m times over the nonzeros of sp: the adjoint of Sum

      repmat(y, n, m) when sp is the full tiled pattern.

      \author Joris Gillis
      \date 2026

      \identifier{2sf} */
  class CASADI_EXPORT Broadcast : public MXNode {
  public:

    /// Constructor
    Broadcast(const MX& y, const Sparsity& sp, casadi_int n, casadi_int m);

    /// Tile y n-by-m times over the nonzeros of sp
    static MX create(const MX& y, const Sparsity& sp, casadi_int n, casadi_int m);

    /// Tile y n-by-m times, keeping all its nonzeros
    static MX tile(const MX& y, casadi_int n, casadi_int m);

    /// Destructor
    ~Broadcast() override {}

    /// Evaluate the function (template)
    template<typename T>
    int eval_gen(const T** arg, T** res, casadi_int* iw, T* w) const;

    /** \brief  Evaluate numerically

        \identifier{2sg} */
    int eval(const double** arg, double** res, casadi_int* iw, double* w) const override;

    /** \brief  Evaluate symbolically (SX)

        \identifier{2sh} */
    int eval_sx(const SXElem** arg, SXElem** res, casadi_int* iw, SXElem* w) const override;

    /** \brief  Evaluate symbolically (MX)

        \identifier{2si} */
    void eval_mx(const std::vector<MX>& arg, std::vector<MX>& res,
        const std::vector<bool>& unique={}) const override;

    /** \brief Evaluate the MX node on a const/linear/nonlinear partition

        \identifier{2sj} */
    void eval_linear(const std::vector<std::array<MX, 3> >& arg,
        std::vector<std::array<MX, 3> >& res) const override {
        eval_linear_rearrange(arg, res);
    }

    /** \brief Propagate signal activity forward (bit set = active)

        \identifier{2sk} */
    int eval_activity(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override {
      return sp_forward(arg, res, iw, w);
    }

    /** \brief  Propagate sparsity forward

        \identifier{2sl} */
    int sp_forward(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override;

    /** \brief  Propagate sparsity backwards

        \identifier{2sm} */
    int sp_reverse(bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const override;

    /** \brief Calculate forward mode directional derivatives

        \identifier{2sn} */
    void ad_forward(const std::vector<std::vector<MX> >& fseed,
                    std::vector<std::vector<MX> >& fsens) const override;

    /** \brief Calculate reverse mode directional derivatives

        \identifier{2so} */
    void ad_reverse(const std::vector<std::vector<MX> >& aseed,
                    std::vector<std::vector<MX> >& asens) const override;

    /** \brief Generate code for the operation

        \identifier{2sp} */
    void generate(CodeGenerator& g,
                  const std::vector<casadi_int>& arg,
                  const std::vector<casadi_int>& res,
                  const std::vector<bool>& arg_is_ref,
                  std::vector<bool>& res_is_ref) const override;

    /** \brief  Print expression

        \identifier{2sq} */
    std::string disp(const std::vector<std::string>& arg) const override;

    /** \brief Get required length of w field

        \identifier{2sr} */
    size_t sz_w() const override;

    /** \brief Serialize an object without type information

        \identifier{2ss} */
    void serialize_body(SerializingStream& s) const override;

    /** \brief Get the operation

        \identifier{2st} */
    casadi_int op() const override { return OP_BROADCAST;}

    /// Tiling a tiling tiles over the product grid
    MX get_repmat(casadi_int n, casadi_int m) const override;

    /// Every nonzero is a copy of a nonzero of y
    MX get_nzref(const Sparsity& sp, const std::vector<casadi_int>& nz,
        bool unique=false) const override;

    /** \brief Deserialize without type information

        \identifier{2su} */
    static MXNode* deserialize(DeserializingStream& s) { return new Broadcast(s); }

  protected:
    /** \brief Deserializing constructor

        \identifier{2sv} */
    explicit Broadcast(DeserializingStream& s);

    /// Deserializing constructor for a horizontal grid of n_field blocks
    Broadcast(DeserializingStream& s, const std::string& n_field);

    /// Number of blocks vertically, horizontally
    casadi_int n_, m_;

    /// Pattern of the blocks of the result, when they repeat the pattern of y
    Sparsity sp_blocks_;

  private:
    /// Set sp_blocks_
    void init();
  };

  /** \brief Horizontal repmat as serialized before 3.9, read back as a Broadcast

      \author Joris Gillis
      \date 2026

      \identifier{2sw} */
  class CASADI_EXPORT HorzRepmat : public Broadcast {
  public:
    /** \brief Serialize type information

        \identifier{2sx} */
    void serialize_type(SerializingStream& s) const override;

    /** \brief Serialize an object without type information

        \identifier{2sy} */
    void serialize_body(SerializingStream& s) const override;

    /** \brief Deserialize without type information

        \identifier{2sz} */
    static MXNode* deserialize(DeserializingStream& s) { return new HorzRepmat(s); }

  protected:
    /** \brief Deserializing constructor

        \identifier{2t0} */
    explicit HorzRepmat(DeserializingStream& s) : Broadcast(s, "HorzRepmat::n") {}
  };

} // namespace casadi
/// \endcond

#endif // CASADI_BROADCAST_HPP
