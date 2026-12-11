// Names of the guest hosts (Rust, C#, Haskell): Python's names where C++ has none a host can spell
%rename(logic_and) casadi_and;
%rename(logic_or) casadi_or;
%rename(logic_not) casadi_not;
%rename(logic_all) casadi_all;
%rename(logic_any) casadi_any;
// The list forms, as Python's vcat([a, b])
%rename(vcat) casadi_vertcat;
%rename(hcat) casadi_horzcat;
%rename(dcat) casadi_diagcat;
%rename(vvcat) casadi_veccat;
// Truth value and unary minus, as Java
%rename(nonzero) __nonzero__;
%rename(uminus) operator-() const;

#if defined(SWIGRUST) || defined(SWIGHASKELL)
// Hosts without overloading: one name per form; the plain/_with rule names the rest
%ignore casadi::Slice::Slice(casadi_int, bool);
%ignore casadi::Function::Function(const std::string&);
%rename(named) casadi::Function::Function(const std::string&, const std::vector<SX>&, const std::vector<SX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);
%rename(named) casadi::Function::Function(const std::string&, const std::vector<MX>&, const std::vector<MX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);
%rename(from_dict) casadi::Function::Function(const std::string&, const std::map<std::string, SX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);
%rename(from_dict) casadi::Function::Function(const std::string&, const std::map<std::string, MX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);

%rename(from_sparsity) casadi::MX::MX(const Sparsity&);
%rename(from_ccs) casadi::Sparsity::Sparsity(casadi_int, casadi_int, const std::vector<casadi_int>&, const std::vector<casadi_int>&, bool);
%rename(sym_sparsity) sym(const std::string&, const Sparsity&);
%rename(sym_sparsity_list) sym(const std::string&, const Sparsity&, casadi_int);
%rename(sym_mat_list) sym(const std::string&, casadi_int, casadi_int, casadi_int);
%rename(sym_sparsity_list_list) sym(const std::string&, const Sparsity&, casadi_int, casadi_int);
%rename(sym_mat_list_list) sym(const std::string&, casadi_int, casadi_int, casadi_int, casadi_int);
// Column vectors and matrices of symbols, by shape: sym(name, n, m) is sym_vec / sym_mat
%ignore sym(const std::string&, casadi_int, casadi_int);
%extend casadi::GenericMatrix {
  static MatType sym(const std::string& name) { return MatType::sym(name); }
  static MatType sym_vec(const std::string& name, casadi_int n) { return MatType::sym(name, n); }
  static MatType sym_mat(const std::string& name, casadi_int n, casadi_int m) { return MatType::sym(name, n, m); }
  static std::vector<MatType> sym_vec_list(const std::string& name, casadi_int n, casadi_int p) { return MatType::sym(name, n, 1, p); }
  static std::vector<std::vector<MatType> > sym_vec_list_list(const std::string& name, casadi_int n, casadi_int p, casadi_int r) { return MatType::sym(name, n, 1, p, r); }
}
%extend casadi::Opti {
  casadi::MX variable_vec(casadi_int n) { return $self->variable(n); }
  casadi::MX variable_mat(casadi_int n, casadi_int m) { return $self->variable(n, m); }
  casadi::MX parameter_vec(casadi_int n) { return $self->parameter(n); }
  casadi::MX parameter_mat(casadi_int n, casadi_int m) { return $self->parameter(n, m); }
}
// The i-th name of a list: <name>_at(i)
%rename(integrator_in_at) casadi::integrator_in(casadi_int);
%rename(integrator_out_at) casadi::integrator_out(casadi_int);
%rename(dyn_in_at) casadi::dyn_in(casadi_int);
%rename(dyn_out_at) casadi::dyn_out(casadi_int);
%rename(conic_in_at) casadi::conic_in(casadi_int);
%rename(conic_out_at) casadi::conic_out(casadi_int);
%rename(nlpsol_in_at) casadi::nlpsol_in(casadi_int);
%rename(nlpsol_out_at) casadi::nlpsol_out(casadi_int);
%rename(rootfinder_in_at) casadi::rootfinder_in(casadi_int);
%rename(rootfinder_out_at) casadi::rootfinder_out(casadi_int);
%rename(dple_in_at) casadi::dple_in(casadi_int);
%rename(dple_out_at) casadi::dple_out(casadi_int);
%rename(name_in_at) casadi::Function::name_in(casadi_int) const;
%rename(name_out_at) casadi::Function::name_out(casadi_int) const;
%rename(all_len) casadi::Slice::all(casadi_int, bool) const;
%rename(generate_in_read) casadi::Function::generate_in(const std::string&);
%rename(generate_out_read) casadi::Function::generate_out(const std::string&);
%rename(jac_sparsity_block) casadi::Function::jac_sparsity(casadi_int, casadi_int, bool) const;
%rename(map_threads) casadi::Function::map(casadi_int, const std::string&, casadi_int) const;
%rename(map_reduce) casadi::Function::map(casadi_int, const std::vector<bool>&, const std::vector<bool>&, const Dict&) const;
%rename(mapaccum_n) casadi::Function::mapaccum(const std::string&, casadi_int, casadi_int, const Dict&) const;
%rename(variable_sparsity) casadi::Opti::variable(const Sparsity&, const std::string&);
%rename(parameter_sparsity) casadi::Opti::parameter(const Sparsity&, const std::string&);
%rename(to_function_named) casadi::Opti::to_function(const std::string&, const std::vector<MX>&, const std::vector<MX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);
%rename(to_function_dict) casadi::Opti::to_function(const std::string&, const std::map<std::string, MX>&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&);
%rename(add_var) casadi::DaeBuilder::add(const std::string&, const std::string&, const std::string&, const Dict&);
%rename(symvar_of) casadi::OptiAdvanced::symvar(const MX&) const;
%rename(casadi_solver) casadi::OptiAdvanced::casadi_solver;
%rename(set_res) casadi::OptiAdvanced::res(const DMDict&);
%rename(variable_symbol) casadi::Opti::variable(const MX&, const std::string&);
%rename(parameter_symbol) casadi::Opti::parameter(const MX&, const std::string&);
%rename(clear_constraints) casadi::Opti::subject_to();
%rename(zeros_sparsity) zeros(const Sparsity&);
%rename(ones_sparsity) ones(const Sparsity&);
%rename(inf_sparsity) inf(const Sparsity&);
%rename(nan_sparsity) nan(const Sparsity&);
%rename(rand_sparsity) rand(const Sparsity&);
%rename(reshape_sparsity) casadi::casadi_reshape(const Sparsity&, const Sparsity&);
%rename(reshape_sparsity) casadi::casadi_reshape(const MX&, const Sparsity&);
%rename(reshape_sparsity) casadi::casadi_reshape(const Matrix<double>&, const Sparsity&);
%rename(reshape_sparsity) casadi::casadi_reshape(const Matrix<SXElem>&, const Sparsity&);
// Overloads that are not a truncation of the _with form
%rename(transform_passes) casadi::Function::transform(const std::vector<std::vector<GenericType> >&, const Dict&) const;
%rename(transform_passes_named) casadi::Function::transform(const std::string&, const std::vector<std::vector<GenericType> >&, const Dict&) const;
%rename(map_named) casadi::Function::map(const std::string&, const std::string&, casadi_int, const std::vector<casadi_int>&, const std::vector<casadi_int>&, const Dict&) const;
%rename(map_named) casadi::Function::map(const std::string&, const std::string&, casadi_int, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&) const;
%rename(mapaccum_named) casadi::Function::mapaccum(const std::string&, casadi_int, const Dict&) const;
%rename(export_code_file) casadi::Function::export_code(const std::string&, const std::string&, const Dict&) const;
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const SXDict&, double, const std::vector<double>&, const Dict&);
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const MXDict&, double, const std::vector<double>&, const Dict&);
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const Function&, double, const std::vector<double>&, const Dict&);
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const SXDict&, double, double, const Dict&);
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const MXDict&, double, double, const Dict&);
%rename(integrator_grid) casadi::integrator(const std::string&, const std::string&, const Function&, double, double, const Dict&);
// Interpolants by what is parametric: grid (dimensions given), coefficients (output dimension given) or both
%rename(interpolant_param_coeff) casadi::interpolant(const std::string&, const std::string&, const std::vector<std::vector<double> >&, casadi_int, const Dict&);
%rename(shf_spline_param_coeff) casadi::shf_spline(const std::string&, const std::vector< std::vector<double> >&, casadi_int, casadi_int, const Dict&);
%rename(interpolant_param) casadi::interpolant(const std::string&, const std::string&, const std::vector<casadi_int>&, casadi_int, const Dict&);
%rename(interpolant_param_grid) casadi::interpolant(const std::string&, const std::string&, const std::vector<casadi_int>&, const std::vector<double>&, const Dict&);
%rename(sum_axis) casadi::casadi_sum(const MX&, casadi_int);
%rename(sum_axis) casadi::casadi_sum(const Matrix<double>&, casadi_int);
%rename(sum_axis) casadi::casadi_sum(const Matrix<SXElem>&, casadi_int);
%rename(sum_axis) casadi::casadi_sum(const Sparsity&, casadi_int);
%rename(external_opts) casadi::external(const std::string&, const Dict&);
%rename(subject_to_scaled) casadi::Opti::subject_to(const MX&, const DM&, const Dict&);
%rename(subject_to_scaled) casadi::Opti::subject_to(const std::vector<MX>&, const DM&, const Dict&);
%rename(add_causality) casadi::DaeBuilder::add(const std::string&, const std::string&, const Dict&);
%rename(add_expr) casadi::DaeBuilder::add(const std::string&, const std::string&, const std::string&, const MX&, const Dict&);
%rename(create_default) casadi::DaeBuilder::create() const;
%rename(create_default) casadi::GraphBuilder::create() const;
%rename(create_io) casadi::DaeBuilder::create(const std::string&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&) const;
%rename(create_io) casadi::GraphBuilder::create(const std::string&, const std::vector<std::string>&, const std::vector<std::string>&, const Dict&) const;
%rename(erase_linear) erase(const std::vector<casadi_int>&, bool);
%ignore casadi::DaeBuilder::create(const std::string&, const std::vector<std::string>&, const std::vector<std::string>&, bool, bool) const;
// Deprecated (renamed y()); it took the plain name, leaving outputs_with("ode") for outputs("ode")
%ignore casadi::DaeBuilder::outputs() const;
// Overridden from Rust through CallbackImpl::eval; the wrapper calls the C++ implementation
#endif
