// Rust types accepted where casadi converts (see the traits)
%typemap(rsaccept) casadi::Matrix<double> "DM | Sparsity | f64 | i64 | bool | Vec<f64> | Vec<i64> | Vec<Vec<f64>>"
%typemap(rsaccept) casadi::Matrix<casadi::SXElem> "SX | DM | Sparsity | f64 | i64 | bool | Vec<f64> | Vec<i64> | Vec<Vec<f64>>"
%typemap(rsaccept) casadi::MX "MX | DM | Sparsity | f64 | i64 | bool | Vec<f64> | Vec<i64> | Vec<Vec<f64>>"
%typemap(rstype) casadi::Matrix<casadi_int> "DM"
%typemap(rsaccept) casadi::Matrix<casadi_int> "i64 | Vec<i64> | Vec<Vec<i64>> | Sparsity"
%typemap(rstype) casadi::SXElem "SX"
%typemap(rsaccept) casadi::SXElem "SX | f64 | i64"
%typemap(rsaccept) casadi::Slice "Slice | i64"
%typemap(rstype) casadi::GenericType "rt::Value"
%typemap(rsaccept) casadi::GenericType "Any"
// Numeric evaluation returns a Result, symbolic evaluation panics
%feature("rust:result") casadi::Function::call(const std::vector<DM>&, std::vector<DM>&, bool, bool) const;
%feature("rust:result") casadi::Function::call(const DMDict&, DMDict&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const std::vector<SX>&, std::vector<SX>&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const std::vector<MX>&, std::vector<MX>&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const SXDict&, SXDict&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const MXDict&, MXDict&, bool, bool) const;
// (nrow, ncol) pairs duplicate two-integer overloads
%typemap(rsaccept) std::pair<casadi_int, casadi_int> ""
// Opti records the Rust call site in the user dict ("stacktrace"), as Python, C# and Java do
%feature("rust:after") casadi::Opti::variable "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::variable_vec "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::variable_mat "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::parameter "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::parameter_vec "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::parameter_mat "crate::opti::record_caller($self, &$result, $caller);";
%feature("rust:after") casadi::Opti::subject_to(const MX&, const Dict&) "crate::opti::record_caller($self, &$1, $caller);";
%feature("rust:after") casadi::Opti::subject_to(const std::vector<MX>&, const Dict&) "crate::opti::record_caller($self, &$1, $caller);";
%feature("rust:after") casadi::Opti::subject_to(const MX&, const DM&, const Dict&) "crate::opti::record_caller($self, &$1, $caller);";
%feature("rust:after") casadi::Opti::subject_to(const std::vector<MX>&, const DM&, const Dict&) "crate::opti::record_caller($self, &$1, $caller);";
%include "guest/casadi_guest_names.i"
%rename(eval_dm) casadi::Callback::eval;


// Opti values return as DM
%typemap(out, doc="DM", tsstub_out="DM", noblock=1, fragment="casadi_all") casadi::native_DM {
  if(!($result = swig::from< casadi::DM >($1))) SWIG_exception_fail(SWIG_TypeError,"Failed to convert output to type 'DM'.");
}

// Callback eval_buffer: arg and res reach the Rust override as slices over casadi's own storage
// (no copy; empty for an absent input or output), valid while the call runs
%{
namespace casadi {
  SwigRV* rust_buffers(double** p, const std::vector<casadi_int>& sz) {
    SwigRV* r = SWIG_Guest_NewList(sz.size());
    for (size_t i = 0; i < sz.size(); ++i) r->items[i] = SWIG_Guest_NewF64Buffer(p[i], sz[i]);
    return r;
  }
} // namespace casadi
%}
%define %rust_buffers(PTR, SIZES, RSTYPE)
%typemap(rstype) (PTR, SIZES) RSTYPE
%typemap(directorin, noblock=1) (PTR, SIZES) {
  $input = casadi::rust_buffers(const_cast<double**>($1), $2);
}
%enddef
%rust_buffers(const double** arg, const std::vector<casadi_int>& sizes_arg, "Vec<&[f64]>")
%rust_buffers(double** res, const std::vector<casadi_int>& sizes_res, "Vec<&mut [f64]>")

// FunctionBuffer: slices lent for one evaluation (see FunctionBuffer::eval in src/buffer.rs)
%define %rust_lent_buffer(PTR)
%typemap(in, noblock=1) (PTR, casadi_int size) {
  if (!$input || $input->kind != SWIG_RV_BUF) SWIG_exception_fail(SWIG_TypeError, "Expected a buffer");
  $1 = static_cast<double*>($input->ptr);
  $2 = $input->rows * sizeof(double);
}
%enddef
%rust_lent_buffer(const double* a)
%rust_lent_buffer(double* a)
%feature("rust:raw") casadi::FunctionBuffer::set_arg;
%feature("rust:raw") casadi::FunctionBuffer::set_res;
%feature("rust:raw") casadi::FunctionBuffer::_eval;
%ignore casadi::FunctionBuffer::_self;
