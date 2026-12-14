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

#ifndef CASADI_CALLBACK_HPP
#define CASADI_CALLBACK_HPP

#include "function.hpp"

namespace casadi {
  /** Forward declaration of internal class */
  class CallbackInternal;

  /** \brief User-defined Function implemented by subclassing

   A Callback is a Function whose numerical evaluation (and optionally its derivatives) is
   written by the user in Python, MATLAB or C++ by overriding virtual methods. It can be
   called like any Function, embedded in MX graphs, mapped, and used inside NLPs and
   integrators.

   A subclass must call the base constructor and then construct(name, opts) from its own
   constructor; construct() queries the virtual methods below (get_n_in, get_n_out,
   get_sparsity_in/out, get_name_in/out) and calls init() and finalize(), so all data
   those methods need must be set before construct() runs. Only eval() is mandatory. Defaults:
   one scalar input "i0" and one scalar output "o0".

   Object lifetime: the Function side holds a raw pointer to the user object and does not
   own it. The user must keep the Callback object alive (in Python: keep a reference) for
   as long as any Function, expression or solver that uses it exists; otherwise evaluation
   fails with "Callback object has been deleted". The same holds for objects returned from
   get_jacobian/get_forward/get_reverse. Callback objects cannot be copied.

   Derivatives: by default a Callback is not differentiable, so jacobian(), forward/reverse
   sweeps and NLP solvers that need gradients fail with "Derivatives cannot be calculated".
   Either override has_jacobian/get_jacobian, has_forward/get_forward or
   has_reverse/get_reverse, or pass the option "enable_fd": True to construct() to use
   finite differences ("fd_method": "central" (default), "forward", "backward" or
   "smoothing"; "fd_options" such as {"h": 1e-6} tune the step). A user-provided Jacobian
   is itself differentiated with finite differences only when it is a Callback with
   "enable_fd"; a Function built from SX/MX gives exact second derivatives.

   \snippetdoc callback.dox L_o0

   The callback object must outlive every use of the Function:

   \snippetdoc callback.dox L_o0_2

   Use in an NLP with finite differences:

   \snippetdoc callback.dox L_o0_3

   \sa Function, external

   \author Joris Gillis, Joel Andersson
   \date 2015

      \identifier{o0} */
  class CASADI_EXPORT Callback : public Function {
  public:
    /** \brief Get type name

    \snippetdoc callback.dox L_o1

        \identifier{o1} */
    static std::string type_name() {return "Callback";}

    /** \brief Default constructor

        Creates a null Function; construct() must be called before use.

        \snippetdoc callback.dox L_o2

        \identifier{o2} */
    Callback();

    /** \brief Copy constructor (throws an error)

        Callback objects cannot be copied; share the Function instead.

        \snippetdoc callback.dox L_o3

        \identifier{o3} */
    Callback(const Callback& obj);

    /** \brief  Destructor

        Detaches the user object; a Function that still references it fails afterwards.

        \snippetdoc callback.dox L_o4

        \identifier{o4} */
    virtual ~Callback();

    /** \brief Construct the internal Function object

        The class constructor only creates a null pointer; this call creates the Function.
        It must be called once from the subclass constructor, after all data needed by
        get_n_in/get_n_out/get_sparsity_in/get_sparsity_out/get_name_in/get_name_out is set,
        because those methods are evaluated here. init() and finalize() are called at the
        end. Calling it twice raises an error.

        \param name Name of the Function
        \param opts Function options, e.g. "enable_fd", "fd_method", "fd_options",
               "enable_forward", "enable_reverse", "enable_jacobian"

        \snippetdoc callback.dox L_o5

        \identifier{o5} */
    void construct(const std::string& name, const Dict& opts=Dict());

    /** \brief Initialize the object

        Called from construct() after the inputs and outputs are known and the options are
        processed, before finalize(). Override to allocate data; the default does nothing.

        \snippetdoc callback.dox L_o6

        \identifier{o6} */
    virtual void init() {}

    /** \brief Finalize the object

        Called from construct() after init(), as the last step before the Function can be
        evaluated. The default does nothing.

        \snippetdoc callback.dox L_o7

        \identifier{o7} */
    virtual void finalize() {}

    /** \brief Evaluate numerically

        The method a subclass must implement. Receives one DM per input (with the sparsity
        of get_sparsity_in) and must return a list with one entry per output; each entry is
        converted to a DM and must match the shape of get_sparsity_out, otherwise the call
        raises an error. Exceptions raised inside propagate to the caller. The default
        implementation raises an error.

        This signature is not thread-safe. For guaranteed thread-safety, use eval_buffer.

        \param arg Input values
        \return Output values

        \snippetdoc callback.dox L_o8

        \identifier{o8} */
    virtual std::vector<DM> eval(const std::vector<DM>& arg) const;

    /** \brief A copy-free low level interface

        Alternative to eval() that works on the raw nonzero buffers, avoiding DM allocation.
        Override has_eval_buffer() to return true to activate it. In Python the method
        receives two tuples of memoryview objects (inputs and outputs), each holding only
        the structural nonzeros of the corresponding input or output in column-major order;
        write the result into the output buffers and return 0.

        \snippetdoc callback.dox L_o9

        \identifier{o9} */
    virtual int eval_buffer(const double **arg, const std::vector<casadi_int>& sizes_arg,
                              double **res, const std::vector<casadi_int>& sizes_res) const;
    /** \brief Does the Callback class support a copy-free low level interface ?

        Return true to have eval_buffer() called instead of eval(). Default: false.

        \snippetdoc callback.dox L_265

        \identifier{265} */
    virtual bool has_eval_buffer() const;

    /** \brief Get the number of inputs

        Called during construct(). Default: 1.

        \snippetdoc callback.dox L_oa

        \identifier{oa} */
    virtual casadi_int get_n_in();

    /** \brief Get the number of outputs

        Called during construct(). Default: 1.

        \snippetdoc callback.dox L_ob

        \identifier{ob} */
    virtual casadi_int get_n_out();

    /** \brief Get the sparsity of an input

        Called during construct() for i in 0..n_in-1. Default: scalar (1-by-1 dense).
        Inputs are padded or projected to this pattern when the Function is called.

        \snippetdoc callback.dox L_oc

        \identifier{oc} */
    virtual Sparsity get_sparsity_in(casadi_int i);

    /** \brief Get the sparsity of an output

        Called during construct() for i in 0..n_out-1. Default: scalar (1-by-1 dense).
        The value returned by eval() for output i must have this shape.

        \snippetdoc callback.dox L_od

        \identifier{od} */
    virtual Sparsity get_sparsity_out(casadi_int i);

    /** \brief Get the name of an input

        Called during construct(). Default: "i0", "i1", ... Names allow calling the Function
        with keyword arguments.

        \snippetdoc callback.dox L_oe

        \identifier{oe} */
    virtual std::string get_name_in(casadi_int i);

    /** \brief Get the name of an output

        Called during construct(). Default: "o0", "o1", ...

        \snippetdoc callback.dox L_of

        \identifier{of} */
    virtual std::string get_name_out(casadi_int i);

    /** \brief Do the derivative functions need nondifferentiated outputs?

        Derivative functions obtained from get_jacobian/get_forward/get_reverse receive the
        nominal outputs as extra inputs. When this returns false (default) those inputs are
        passed as empty (all-zero sparsity) placeholders; return true to receive the actual
        output values, e.g. to reuse them in the derivative computation.

        \snippetdoc callback.dox L_og

        \identifier{og} */
    virtual bool uses_output() const;

    /** \brief Customize calls to the function factory

        Called when a derived function is requested by name through Function::factory;
        the default delegates to the standard factory.

        \snippetdoc callback.dox L_2de

        \identifier{2de} */
    virtual Function get_factory(const std::string& name,
        const std::vector<std::string>& s_in,
        const std::vector<std::string>& s_out,
        const Function::AuxOut& aux,
        const Dict& opts) const;

    ///@{
    /** \brief Return Jacobian of all input elements with respect to all output elements

        Override has_jacobian() to return true and get_jacobian() to return a Function with
        inputs [all nominal inputs, all nominal outputs] and one output per (output, input)
        pair, each the dense or sparse Jacobian block of that output with respect to that
        input (row-major over the pairs). Use the \p inames, \p onames and \p opts passed
        in: they carry the expected names and the "derivative_of" option. The returned
        Function may be an SX/MX Function (then higher derivatives are exact) or another
        Callback (keep a reference to it).

        \snippetdoc callback.dox L_oh

        \identifier{oh} */
    virtual bool has_jacobian() const;
    virtual Function get_jacobian(const std::string& name,
                                  const std::vector<std::string>& inames,
                                  const std::vector<std::string>& onames,
                                  const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return function that calculates forward derivatives

        Override has_forward(nfwd) to return true for the numbers of directions you support
        (nfwd==1 is enough; CasADi then loops) and get_forward() to return a Function with
        inputs [nominal inputs, nominal outputs, one forward seed per input] and one forward
        sensitivity per output. For nfwd>1 the seeds and sensitivities are horizontally
        stacked (n-by-nfwd*m). forward(nfwd) on the Function caches the result.

        \snippetdoc callback.dox L_oi

        \identifier{oi} */
    virtual bool has_forward(casadi_int nfwd) const;
    virtual Function get_forward(casadi_int nfwd, const std::string& name,
                                 const std::vector<std::string>& inames,
                                 const std::vector<std::string>& onames,
                                 const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return function that calculates adjoint derivatives

        Override has_reverse(nadj) to return true for the numbers of directions you support
        and get_reverse() to return a Function with inputs [nominal inputs, nominal outputs,
        one adjoint seed per output] and one adjoint sensitivity per input. For nadj>1 the
        seeds and sensitivities are horizontally stacked. Reverse mode is what gradient-based
        NLP solvers use for the objective gradient. reverse(nadj) caches the result.

        \snippetdoc callback.dox L_oj

        \identifier{oj} */
    virtual bool has_reverse(casadi_int nadj) const;
    virtual Function get_reverse(casadi_int nadj, const std::string& name,
                                 const std::vector<std::string>& inames,
                                 const std::vector<std::string>& onames,
                                 const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return sparsity of Jacobian of all input elements

        with respect to all output elements. Override has_jac_sparsity(oind, iind) to
        return true and get_jac_sparsity() to return the pattern of the Jacobian block of
        output \p oind with respect to input \p iind. Without it the block is assumed dense.
        Finite differencing exploits the pattern (fewer evaluations) and the result of
        jacobian() carries it.

        \snippetdoc callback.dox L_ok

        \identifier{ok} */
    virtual bool has_jac_sparsity(casadi_int oind, casadi_int iind) const { return false; }
    virtual Sparsity get_jac_sparsity(casadi_int oind, casadi_int iind, bool symmetric) const {
      return Sparsity(); }
    ///@}

    ///@{
    /** \brief Return which input elements may make which output elements jump

        Override has_jump_sparsity(oind, iind) to return true and get_jump_sparsity() to
        return the pattern, laid out as in get_jac_sparsity, of the entries of input \p iind
        in which output \p oind may be discontinuous. An all-zero pattern declares the block
        jump-free. Without it every entry of the output is assumed to jump in every entry of the input.

        \sa which_jump, is_linear

        \snippetdoc callback.dox L_2r7

        \identifier{2r7} */
    virtual bool has_jump_sparsity(casadi_int oind, casadi_int iind) const { return false; }
    virtual Sparsity get_jump_sparsity(casadi_int oind, casadi_int iind) const {
      return Sparsity(); }
    ///@}
  };

} // namespace casadi

#endif // CASADI_CALLBACK_HPP
