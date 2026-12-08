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


#ifndef CASADI_CONIC_IMPL_HPP
#define CASADI_CONIC_IMPL_HPP

#include "conic.hpp"
#include "function_internal.hpp"
#include "plugin_interface.hpp"
#include "im.hpp"

/// \cond INTERNAL
namespace casadi {

  struct CASADI_EXPORT ConicMemory : public FunctionMemory {
    // Problem data structure
    casadi_qp_data<double> d_qp;

    // Slack expansion data structure
    casadi_qp_slack_data<double> d_slack;
  };

  /// Internal class
  class CASADI_EXPORT Conic : public FunctionInternal, public PluginInterface<Conic> {
  public:
    // Memory structure
    casadi_qp_prob<double> p_qp_;

    // Slack expansion structure
    casadi_qp_slack_prob<double> p_slack_;

    // Constructor
    Conic(const std::string& name, const std::map<std::string, Sparsity> &st);

    // Destructor
    ~Conic() override = 0;

    ///@{
    /** \brief Number of function inputs and outputs

        \identifier{1j6} */
    size_t get_n_in() override { return CONIC_NUM_IN;}
    size_t get_n_out() override { return CONIC_NUM_OUT;}
    ///@}

    /// @{
    /** \brief Sparsities of function inputs and outputs

        \identifier{1j7} */
    Sparsity get_sparsity_in(casadi_int i) override;
    Sparsity get_sparsity_out(casadi_int i) override;
    /// @}

    ///@{
    /** \brief Names of function input and outputs

        \identifier{1j8} */
    std::string get_name_in(casadi_int i) override { return conic_in(i);}
    std::string get_name_out(casadi_int i) override { return conic_out(i);}
    /// @}

    ///@{
    /** \brief Options

        \identifier{1j9} */
    static const Options options_;
    const Options& get_options() const override { return options_;}
    ///@}

    /// Solve the QP
    int eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const final;

    /// Solve the QP as seen by the plugin
    int eval_plugin(const double** arg, double** res,
      casadi_int* iw, double* w, void* mem) const;

    /// Solve the QP
    virtual int solve(const double** arg, double** res,
      casadi_int* iw, double* w, void* mem) const = 0;

    // Initialize
    void init(const Dict& opts) override;

    // Finalize the object creation
    void finalize() override;

    /** \brief Initialize memory block

        \identifier{1ja} */
    int init_mem(void* mem) const override;

    /** \brief Set the (persistent) work vectors

        \identifier{1jb} */
    void set_work(void* mem, const double**& arg, double**& res,
                          casadi_int*& iw, double*& w) const override;

    /// \brief Check if the numerical values of the supplied bounds make sense
    virtual void check_inputs(const double* lbx, const double* ubx,
                             const double* lba, const double* uba) const;

    /** Generate native code in the interfaced language for debugging */
    virtual void generateNativeCode(std::ostream& file) const;

    // Creator function for internal class
    typedef Conic* (*Creator)(const std::string& name,
                              const std::map<std::string, Sparsity>& st);

    // Per-plugin capabilities, consulted before the plugin object is initialized
    struct Exposed{
      /// The plugin implements the slack formulation itself and wants the
      /// structure unexpanded. Flips the default of the 'expand_slacks' option.
      bool handles_slacks = false;
    };

    /// Collection of solvers
    static std::map<std::string, Plugin> solvers_;

#ifdef CASADI_WITH_THREADSAFE_SYMBOLICS
    static std::mutex mutex_solvers_;
#endif // CASADI_WITH_THREADSAFE_SYMBOLICS

    /// Infix
    static const std::string infix_;

    /// Short name
    static std::string shortname() { return "conic";}

    /** \brief Check if the function is of a particular type

        \identifier{1jc} */
    bool is_a(const std::string& type, bool recursive) const override;

    /** \brief Get default input value

        \identifier{1jd} */
    double get_default_in(casadi_int ind) const override;

    /// Can discrete variables be treated
    virtual bool integer_support() const { return false;}

    /// Can psd constraints be treated
    virtual bool psd_support() const { return false;}

    /// Get all statistics
    Dict get_stats(void* mem) const override;

    // KKT matrix for parametric sensitivities, active set given by the multiplier signs
    static MX sens_kkt(const MX& H, const MX& A, const MX& lam_x, const MX& lam_a,
                       const MX& lbx, const MX& ubx, const MX& lba, const MX& uba,
                       double min_lam, bool force_equality,
                       MX& lbIx, MX& ubIx, MX& lbIa, MX& ubIa);

    /** \brief Do the derivative functions need nondifferentiated outputs?

        \identifier{2kl} */
    bool uses_output() const override {return true;}

    ///@{
    /** \brief Generate a function that calculates forward mode derivatives

        \identifier{2km} */
    bool has_forward(casadi_int nfwd) const override { return true;}
    Function get_forward(casadi_int nfwd, const std::string& name,
                         const std::vector<std::string>& inames,
                         const std::vector<std::string>& onames,
                         const Dict& opts) const override;
    ///@}

    ///@{
    /** \brief Generate a function that calculates reverse mode derivatives

        \identifier{2kn} */
    bool has_reverse(casadi_int nadj) const override { return true;}
    Function get_reverse(casadi_int nadj, const std::string& name,
                         const std::vector<std::string>& inames,
                         const std::vector<std::string>& onames,
                         const Dict& opts) const override;
    ///@}

    /** \brief Generate code for the function body

        \identifier{24y} */
    void qp_codegen_body(CodeGenerator& g) const;

    /** \brief Generate code that maps the expanded slack problem back

        Called by plugins after the solution has been written to res,
        before any return statement. No-op without (expanded) slacks. */
    void codegen_slack_exit(CodeGenerator& g) const;

    /** \brief Generate code that expands the slack problem

        Called by qp_codegen_body; plugins that do not use qp_codegen_body
        call it directly. No-op without (expanded) slacks. */
    void codegen_slack_enter(CodeGenerator& g) const;

  protected:
    /// Options
    std::vector<bool> discrete_;
    std::vector<bool> equality_;
    bool print_problem_;
    bool solver_version_check_;
    double sens_min_lam_;
    bool sens_force_equality_;
    std::string sens_linsol_;
    Dict sens_linsol_options_;

    /// Problem structure, as seen by the plugin (augmented when slacks are expanded)
    Sparsity H_, A_, Q_, P_;

    /// User-facing problem structure
    Sparsity Hu_, Au_, Qu_;

    /// Slack structure: Hessian, psd part and incidence [S_lo;S_up]
    Sparsity Hs_, Qs_, slack_S_;

    /// User-facing number of decision variables and constraints
    casadi_int nxu_, nau_;

    /// Number of slacks
    casadi_int ns_;

    /// Is the slack structure handed to the plugin unexpanded?
    bool slack_native_;

    /// Hard and softened constraint rows, softened simple bounds
    std::vector<casadi_int> slack_hard_a_, slack_target_a_, slack_target_x_;

    /// Source of each nonzero of the augmented A, see casadi_qp_slack_prob
    std::vector<casadi_int> slack_amap_;

    /// Number of decision variables
    casadi_int nx_;

    /// The number of constraints (counting both equality and inequality) == A.size1()
    casadi_int na_;

    /// The shape of psd constraint matrix
    casadi_int np_;

    /// SDP to SOCP conversion memory
    struct SDPToSOCPMem {
      // Block partition vector for SOCP (block i runs from r[i] to r[i+1])
      std::vector<casadi_int> r;

      // Transpose of A, and corresponding mapping
      Sparsity AT;
      std::vector<casadi_int> A_mapping;

      // Aggregate SOCP helper constraints (lhs)
      IM map_Q;

      // Aggregate SOCP helper constraints (rhs)
      std::vector<casadi_int> map_P;

      // Nonzero pairs (-1: structural zero) of Q and P that soc() makes equal
      std::vector<casadi_int> chk_Q, chk_P;

      // Maximum size of ind/val vectors
      casadi_int indval_size;
    };

    /// Independent blocks of the psd constraint: aggregate pattern, scc permutation and offsets
    Sparsity sdp_blocks(std::vector<casadi_int>& p, std::vector<casadi_int>& r) const;

    /// Do all blocks of the psd constraint have the sparsity of soc()?
    bool sdp_is_socp() const;

    /// SDP to SOCP conversion initialization
    void sdp_to_socp_init(SDPToSOCPMem& mem) const;

    /// Nonzero pairs that soc() makes equal: constant diagonal, last row == last column
    void sdp_to_socp_check_init(SDPToSOCPMem& mem) const;

    /// Check that Q and P have the values of soc()
    void sdp_to_socp_check(const SDPToSOCPMem& mem, const double* q, const double* p,
      const std::string& remedy="") const;

    /// Set up a casadi_socp_prob, backed by mem
    void set_socp_prob(casadi_socp_prob<double>& p, SDPToSOCPMem& mem) const;
    void set_socp_prob(CodeGenerator& g, const SDPToSOCPMem& mem) const;

    /// Generic psd constraints as F x + g in svec psd cones, one per block
    struct SDPSvecMem {
      // Offsets of the blocks in svec space
      std::vector<casadi_int> r;
      // Sparsity of F
      Sparsity F;
      // Nonzeros of Q -> nonzeros of F, nonzeros of P -> entries of g
      std::vector<casadi_int> map_Q, map_P;
      // Scaling per svec entry, applied after summing over map_Q / map_P
      std::vector<double> scale;
    };

    /// Generic psd constraints initialization
    void sdp_svec_init(SDPSvecMem& mem) const;

    void serialize(SerializingStream &s, const SDPToSOCPMem& m) const;
    void deserialize(DeserializingStream &s, SDPToSOCPMem& m);

  public:
      /** \brief Serialize an object without type information

          \identifier{1je} */
    void serialize_body(SerializingStream &s) const override;
    /** \brief Serialize type information

        \identifier{1jf} */
    void serialize_type(SerializingStream &s) const override;

    /** \brief String used to identify the immediate FunctionInternal subclass

        \identifier{1jg} */
    std::string serialize_base_function() const override { return "Conic"; }
    /** \brief Deserialize with type disambiguation

        \identifier{1jh} */
    static ProtoFunction* deserialize(DeserializingStream& s);

  protected:

    /** \brief Deserializing constructor

        \identifier{1ji} */
    explicit Conic(DeserializingStream& s);
  private:
    void set_qp_prob();
    void set_slack_prob();
    bool slack_expanded() const { return ns_>0 && !slack_native_;}
  };


} // namespace casadi
/// \endcond
#endif // CASADI_CONIC_IMPL_HPP
