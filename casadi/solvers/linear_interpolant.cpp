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


#include "linear_interpolant.hpp"

/// \cond INTERNAL
namespace casadi {

  extern "C"
  int CASADI_INTERPOLANT_LINEAR_EXPORT
  casadi_register_interpolant_linear(Interpolant::Plugin* plugin) {
    plugin->creator = LinearInterpolant::creator;
    plugin->name = "linear";
    plugin->doc = LinearInterpolant::meta_doc.c_str();
    plugin->version = CASADI_VERSION;
    plugin->options = &LinearInterpolant::options_;
    plugin->deserialize = &LinearInterpolant::deserialize;
    plugin->exposed.do_inline = &LinearInterpolant::do_inline;
    return 0;
  }

  extern "C"
  void CASADI_INTERPOLANT_LINEAR_EXPORT casadi_load_interpolant_linear() {
    Interpolant::registerPlugin(casadi_register_interpolant_linear);
  }

  const Options LinearInterpolant::options_
  = {{&Interpolant::options_},
     {{"lookup_mode",
       {OT_STRINGVECTOR,
        "Sets, for each grid dimenion, the lookup algorithm used to find the correct index. "
        "'linear' uses a for-loop + break; "
        "'exact' uses floored division (only for uniform grids)."}}
     }
  };

  LinearInterpolant::
  LinearInterpolant(const std::string& name,
                    const std::vector<double>& grid,
                    const std::vector<casadi_int>& offset,
                    const std::vector<double>& values,
                    casadi_int m)
                    : Interpolant(name, grid, offset, values, m) {
  }

  LinearInterpolant::~LinearInterpolant() {
    clear_mem();
  }

  LinearInterpolantJac::~LinearInterpolantJac() {
    clear_mem();
  }

  void LinearInterpolant::init(const Dict& opts) {
    // Call the base class initializer
    Interpolant::init(opts);

    lookup_mode_ = Interpolant::interpret_lookup_mode(lookup_modes_, grid_, offset_);

    // Needed by casadi_interpn
    alloc_w(ndim_, true);
    alloc_iw(2*ndim_, true);
  }

  int LinearInterpolant::
  eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
    setup(mem, arg, res, iw, w);
    if (res[0]) {
      const double* values = has_parametric_values() ? arg[arg_values()] : get_ptr(values_);
      const double* grid = has_parametric_grid() ? arg[arg_grid()] : get_ptr(grid_);
      for (casadi_int b=0; b<batch_x_; ++b) {
        casadi_interpn(res[0] + b*m_, ndim_, grid, get_ptr(offset_),
                      values, arg[0] + b*ndim_, get_ptr(lookup_mode_), m_, iw, w);
      }
    }
    return 0;
  }

  void LinearInterpolant::codegen_body(CodeGenerator& g) const {
    std::string values = has_parametric_values() ? g.arg(arg_values()) : g.constant(values_);
    std::string grid = has_parametric_grid() ? g.arg(arg_grid()) : g.constant(grid_);
    g << "  if (res[0]) {\n";
    if (batch_x_==1) {
      g << "    " << g.interpn("res[0]", ndim_, grid, g.constant(offset_),
        values, "arg[0]", g.constant(lookup_mode_), m_, "iw", "w") << "\n";
    } else {
      for (casadi_int b=0; b<batch_x_; ++b) {
        g << "    " << g.interpn("res[0]+" + str(b*m_), ndim_, grid, g.constant(offset_),
          values, "arg[0]+" + str(b*ndim_), g.constant(lookup_mode_), m_, "iw", "w") << "\n";
      }
    }
    g << "  }\n";
  }

  Function LinearInterpolant::
  get_jacobian(const std::string& name,
                  const std::vector<std::string>& inames,
                  const std::vector<std::string>& onames,
                  const Dict& opts) const {
    Function ret;
    ret.own(new LinearInterpolantJac(name));
    ret->construct(opts);
    return ret;
  }

  Function LinearInterpolantJac::
  get_jacobian(const std::string& name,
                  const std::vector<std::string>& inames,
                  const std::vector<std::string>& onames,
                  const Dict& opts) const {
    std::vector<MX> args = mx_in();
    std::vector<MX> res(n_out_);
    for (casadi_int i=0;i<n_out_;++i)
      res[i] = DM(size1_out(i), size2_out(i));
    Function f("f", args, res);

    return f->get_jacobian(name, inames, onames, Dict());
  }

  void LinearInterpolantJac::init(const Dict& opts) {
    // Call the base class initializer
    FunctionInternal::init(opts);

    // Needed by casadi_interpn
    auto m = derivative_of_.get<LinearInterpolant>();
    alloc_w(2*m->ndim_ + m->m_ + (m->batch_x_>1 ? m->ndim_*m->m_ : 0), true);
    alloc_iw(2*m->ndim_, true);
  }

  int LinearInterpolantJac::
  eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
    if (!res[0]) return 0;
    auto m = derivative_of_.get<LinearInterpolant>();

    const double* values = has_parametric_values() ? arg[m->arg_values()] : get_ptr(m->values_);
    const double* grid = has_parametric_grid() ? arg[m->arg_grid()] : get_ptr(m->grid_);

    if (m->batch_x_==1) {
      casadi_interpn_grad(res[0], m->ndim_, grid, get_ptr(m->offset_),
                        values, arg[0], get_ptr(m->lookup_mode_), m->m_, iw, w);
    } else {
      casadi_int rows = m->m_*m->batch_x_;
      casadi_clear(res[0], rows*m->ndim_*m->batch_x_);
      double* grad = w + 2*m->ndim_ + m->m_;
      for (casadi_int b=0; b<m->batch_x_; ++b) {
        casadi_interpn_grad(grad, m->ndim_, grid, get_ptr(m->offset_),
                          values, arg[0] + b*m->ndim_, get_ptr(m->lookup_mode_), m->m_, iw, w);
        for (casadi_int j=0; j<m->ndim_; ++j) {
          casadi_copy(grad + j*m->m_, m->m_, res[0] + b*(m->ndim_*rows + m->m_) + j*rows);
        }
      }
    }
    return 0;
  }

  bool LinearInterpolantJac::has_parametric_values() const {
    auto m = derivative_of_.get<LinearInterpolant>();
    return m->has_parametric_values();
  }

  bool LinearInterpolantJac::has_parametric_grid() const {
    auto m = derivative_of_.get<LinearInterpolant>();
    return m->has_parametric_grid();
  }

  void LinearInterpolantJac::codegen_body(CodeGenerator& g) const {

    auto m = derivative_of_.get<LinearInterpolant>();
    std::string values = has_parametric_values() ? g.arg(m->arg_values()) : g.constant(m->values_);
    std::string grid = has_parametric_grid() ? g.arg(m->arg_grid()) : g.constant(m->grid_);

    if (m->batch_x_==1) {
      g << "  " << g.interpn_grad("res[0]", m->ndim_,
        grid, g.constant(m->offset_), values,
        "arg[0]", g.constant(m->lookup_mode_), m->m_, "iw", "w") << "\n";
    } else {
      casadi_int rows = m->m_*m->batch_x_;
      g << "  if (res[0]) {\n"
        << "    " << g.clear("res[0]", rows*m->ndim_*m->batch_x_) << "\n"
        << "    for (casadi_int b=0; b<" << m->batch_x_ << "; ++b) {\n"
        << "      " << g.interpn_grad("w+" + str(2*m->ndim_ + m->m_), m->ndim_,
            grid, g.constant(m->offset_), values,
            "arg[0]+b*" + str(m->ndim_), g.constant(m->lookup_mode_), m->m_, "iw", "w") << "\n"
        << "      for (casadi_int j=0; j<" << m->ndim_ << "; ++j) {\n"
        << "        " << g.copy("w+" + str(2*m->ndim_ + m->m_) + "+j*" + str(m->m_),
            m->m_, "res[0]+b*" + str(m->ndim_*rows + m->m_) + "+j*" + str(rows)) << "\n"
        << "      }\n"
        << "    }\n"
        << "  }\n";
    }
  }


  LinearInterpolant::LinearInterpolant(DeserializingStream& s) : Interpolant(s) {
    s.unpack("LinearInterpolant::lookup_mode", lookup_mode_);
  }

  ProtoFunction* LinearInterpolant::deserialize(DeserializingStream& s) {
    s.version("LinearInterpolant", 1);
    char type;
    s.unpack("LinearInterpolant::type", type);
    switch (type) {
      case 'f': return new LinearInterpolant(s);
      case 'j': return new LinearInterpolantJac(s);
      default:
        casadi_error("LinearInterpolant::deserialize error");
    }
  }

  void LinearInterpolant::serialize_body(SerializingStream &s) const {
    Interpolant::serialize_body(s);
    s.pack("LinearInterpolant::lookup_mode", lookup_mode_);
  }

  void LinearInterpolant::serialize_type(SerializingStream &s) const {
    Interpolant::serialize_type(s);
    s.version("LinearInterpolant", 1);
    s.pack("LinearInterpolant::type", 'f');
  }

  void LinearInterpolantJac::serialize_type(SerializingStream &s) const {
    FunctionInternal::serialize_type(s);
    auto m = derivative_of_.get<LinearInterpolant>();
    m->PluginInterface<Interpolant>::serialize_type(s);
    s.version("LinearInterpolant", 1);
    s.pack("LinearInterpolant::type", 'j');
  }


  Function LinearInterpolant::do_inline(const std::string& name,
                    const std::vector<double>& grid,
                    const std::vector<casadi_int>& offset,
                    const std::vector<double>& values,
                    casadi_int m,
                    const Dict& opts) {

    casadi_int batch_x = 1;
    Dict rem_opts = extract_from_dict(opts, "batch_x", batch_x);
    casadi_assert(batch_x>=0, "batch_x must be non-negative, got " + str(batch_x) + ".");

    // Number of grid points
    casadi_int ndim = offset.size()-1;

    MX x = MX::sym("x", ndim, batch_x);
    MX g;
    if (grid.empty()) {
      g = MX::sym("g", offset.back());
    } else {
      g = MX(DM(grid));
    }
    MX c;
    if (values.empty()) {
      c = MX::sym("c", Interpolant::coeff_size(offset, m));
    } else {
      c = MX(DM(values));
    }

    MX f;
    if (batch_x==0) {
      f = MX::zeros(0, m);
    } else if (batch_x==1) {
      f = MX::interpn_linear(vertsplit(g, offset), c, vertsplit(x), rem_opts);
    } else {
      std::vector<MX> xs = horzsplit(x);
      std::vector<MX> fs;
      fs.reserve(batch_x);
      for (casadi_int b=0; b<batch_x; ++b) {
        fs.push_back(MX::interpn_linear(vertsplit(g, offset), c, vertsplit(xs[b]), rem_opts));
      }
      f = vertcat(fs);
    }

    std::vector<MX> args = {x};
    std::vector<std::string> arg_names = {"x"};
    if (grid.empty()) {
      args.push_back(g);
      arg_names.push_back("g");
    }
    if (values.empty()) {
      args.push_back(c);
      arg_names.push_back("c");
    }

    return Function(name, args, {f.T()}, arg_names, {"f"});
  }

} // namespace casadi
/// \endcond
