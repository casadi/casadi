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

#include "dae_builder_internal.hpp"

#include <cctype>
#include <ctime>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <algorithm>

#include "casadi_misc.hpp"
#include "exception.hpp"
#include "code_generator.hpp"
#include "calculus.hpp"
#include "xml_file.hpp"
#include "external.hpp"
#include "fmu_function.hpp"
#include "integrator.hpp"
#include "filesystem_impl.hpp"
#include "fmu_impl.hpp"
#include "graph_builder.hpp"
#include "resource_internal.hpp"
#include "modelica_parser.hpp"

// Throw informative error message
#define THROW_ERROR_NODE(FNAME, NODE, WHAT) \
throw CasadiException("Error in DaeBuilderInternal::" FNAME " for '" + this->name_ \
  + "', node '" + (NODE).name + "' (line " + str((NODE).line) + ") at " \
  + CASADI_WHERE + ":\n" + std::string(WHAT));

// Throw informative error message
#define THROW_ERROR(FNAME, WHAT) \
throw CasadiException("Error in DaeBuilderInternal::" FNAME " for '" + this->name_ \
  + "' at " \
  + CASADI_WHERE + ":\n" + std::string(WHAT));

/// \cond INTERNAL
namespace casadi {

Type from_fmi2(TypeFmi2 v) {
  switch (v) {
  case TypeFmi2::REAL: return Type::FLOAT64;
  case TypeFmi2::INTEGER: return Type::INT32;
  case TypeFmi2::BOOLEAN: return Type::BOOLEAN;
  case TypeFmi2::STRING: return Type::STRING;
  case TypeFmi2::ENUM: return Type::ENUMERATION;
  default: break;
  }
  return Type::NUMEL;
}

TypeFmi2 to_fmi2(Type v) {
  switch (v) {
  case Type::FLOAT64: return TypeFmi2::REAL;
  case Type::INT32: return TypeFmi2::INTEGER;
  case Type::BOOLEAN: return TypeFmi2::BOOLEAN;
  case Type::STRING: return TypeFmi2::STRING;
  case Type::ENUMERATION: return TypeFmi2::ENUM;
  case Type::FLOAT32:  // fall-through
  case Type::INT8:  // fall-through
  case Type::UINT8:  // fall-through
  case Type::INT16:  // fall-through
  case Type::UINT16:  // fall-through
  case Type::UINT32:  // fall-through
  case Type::INT64:  // fall-through
  case Type::UINT64:  // fall-through
  case Type::BINARY:  // fall-through
  case Type::CLOCK:  // fall-through
    casadi_error(to_string(v) + " cannot be converted to FMI 2");
  default: break;
  }
  return TypeFmi2::NUMEL;
}

std::string to_string(TypeFmi2 v) {
  switch (v) {
  case TypeFmi2::REAL: return "real";
  case TypeFmi2::INTEGER: return "integer";
  case TypeFmi2::BOOLEAN: return "boolean";
  case TypeFmi2::STRING: return "string";
  case TypeFmi2::ENUM: return "enum";
  default: break;
  }
  return "";
}

std::string to_string(Type v) {
  switch (v) {
  case Type::FLOAT32: return "Float32";
  case Type::FLOAT64: return "Float64";
  case Type::INT8: return "Int8";
  case Type::UINT8: return "UInt8";
  case Type::INT16: return "Int16";
  case Type::UINT16: return "UInt16";
  case Type::INT32: return "Int32";
  case Type::UINT32: return "UInt32";
  case Type::INT64: return "Int64";
  case Type::UINT64: return "UInt64";
  case Type::BOOLEAN: return "Boolean";
  case Type::STRING: return "String";
  case Type::BINARY: return "Binary";
  case Type::ENUMERATION: return "Enumeration";
  case Type::CLOCK: return "Clock";
  default: break;
  }
  return "";
}

std::string to_string(Causality v) {
  switch (v) {
  case Causality::PARAMETER: return "parameter";
  case Causality::CALCULATED_PARAMETER: return "calculatedParameter";
  case Causality::INPUT: return "input";
  case Causality::OUTPUT: return "output";
  case Causality::LOCAL: return "local";
  case Causality::INDEPENDENT: return "independent";
  case Causality::STRUCTURAL_PARAMETER: return "structuralParameter";
  default: break;
  }
  return "";
}

std::string to_string(Variability v) {
  switch (v) {
  case Variability::CONSTANT: return "constant";
  case Variability::FIXED: return "fixed";
  case Variability::TUNABLE: return "tunable";
  case Variability::DISCRETE: return "discrete";
  case Variability::CONTINUOUS: return "continuous";
  default: break;
  }
  return "";
}

std::string to_string(Initial v) {
  switch (v) {
  case Initial::EXACT: return "exact";
  case Initial::APPROX: return "approx";
  case Initial::CALCULATED: return "calculated";
  case Initial::NA: return "na";
  default: break;
  }
  return "";
}

CASADI_EXPORT std::string to_string(Attribute v) {
  switch (v) {
  case Attribute::MIN: return "min";
  case Attribute::MAX: return "max";
  case Attribute::NOMINAL: return "nominal";
  case Attribute::START: return "start";
  case Attribute::VALUE: return "value";
  case Attribute::STRINGVALUE: return "stringvalue";
  default: break;
  }
  return "";
}

CASADI_EXPORT std::string to_string(DependenciesKind v) {
  switch (v) {
  case DependenciesKind::DEPENDENT: return "dependent";
  case DependenciesKind::CONSTANT: return "constant";
  case DependenciesKind::FIXED: return "fixed";
  case DependenciesKind::TUNABLE: return "tunable";
  case DependenciesKind::DISCRETE: return "discrete";
  default: break;
  }
  return "";
}

std::string to_string(Category v) {
  switch (v) {
  case Category::T: return "t";
  case Category::P: return "p";
  case Category::U: return "u";
  case Category::X: return "x";
  case Category::Z: return "z";
  case Category::Q: return "q";
  case Category::C: return "c";
  case Category::D: return "d";
  case Category::W: return "w";
  case Category::CALCULATED: return "calculated";
  case Category::ODE: return "ode";
  case Category::ALG: return "alg";
  case Category::QUAD: return "quad";
  case Category::ZERO: return "zero";
  case Category::DDEF: return "ddef";
  case Category::WDEF: return "wdef";
  case Category::Y: return "y";
  default: break;
  }
  return "";
}

std::string description(Category v) {
  switch (v) {
  case Category::T: return "independent variable";
  case Category::P: return "parameter";
  case Category::U: return "control";
  case Category::X: return "differential state";
  case Category::Z: return "algebraic variable";
  case Category::Q: return "quadrature state";
  case Category::C: return "constant";
  case Category::D: return "dependent parameter";
  case Category::W: return "dependent variable";
  case Category::CALCULATED: return "calculated variable";
  default: break;
  }
  return "";
}

bool is_input_category(Category cat) {
  switch (cat) {
    case Category::T:  // Fall-through
    case Category::P:  // Fall-through
    case Category::U:  // Fall-through
    case Category::X:  // Fall-through
    case Category::Z:  // Fall-through
    case Category::Q:  // Fall-through
    case Category::C:  // Fall-through
    case Category::D:  // Fall-through
    case Category::W:
      // Input category
      return true;
    default: break;
  }
  return false;
}

bool is_output_category(Category cat) {
  switch (cat) {
    case Category::ODE:  // Fall-through
    case Category::ALG:  // Fall-through
    case Category::QUAD:  // Fall-through
    case Category::ZERO:  // Fall-through
    case Category::DDEF:  // Fall-through
    case Category::WDEF:  // Fall-through
    case Category::Y:
      // Output category
      return true;
    default: break;
  }
  return false;
}

bool is_acyclic(Category cat) {
  switch (cat) {
    case Category::C:  // Fall-through
    case Category::D:  // Fall-through
    case Category::W:
      // Acyclic category
      return true;
    default:
      return false;
  }
}

Category dependent_definition(Category cat) {
  switch (cat) {
    case Category::D:
      return Category::DDEF;
    case Category::W:
      return Category::WDEF;
    default:
      break;
  }
  casadi_error("No dependent definition category for: " + to_string(cat));
}

std::vector<Category> input_categories() {
  std::vector<Category> ret;
  for (casadi_int i = 0; i != enum_traits<Category>::n_enum; ++i) {
    auto cat = static_cast<Category>(i);
    if (is_input_category(cat)) ret.push_back(cat);
  }
  return ret;
}

std::vector<Category> output_categories() {
  std::vector<Category> ret;
  for (casadi_int i = 0; i != enum_traits<Category>::n_enum; ++i) {
    auto cat = static_cast<Category>(i);
    if (is_output_category(cat)) ret.push_back(cat);
  }
  return ret;
}

casadi_int Variable::size(Attribute a) const {
  switch (a) {
    case Attribute::START:  // Fall-through
    case Attribute::VALUE:
      // Vector-valued attribute
      return numel;
    default:
      break;
  }
  return 1;
}

void Variable::get_attribute(Attribute a, double* val) const {
  // Only if scalar
  casadi_assert(numel == 1, "Variable " + name + " is not scalar");
  // Handle attributes
  switch (a) {
    case Attribute::MIN:
      if (val) *val = min;
      return;
    case Attribute::MAX:
      if (val) *val = max;
      return;
    case Attribute::NOMINAL:
      if (val) *val = nominal;
      return;
    case Attribute::START:
      if (val) *val = start.front();
      return;
    case Attribute::VALUE:
      if (val) *val = value.front();
      return;
    default:
      break;
  }
  casadi_error("Cannot handle: " + to_string(a));
}

void Variable::get_attribute(Attribute a, std::vector<double>* val) const {
  // Resize return
  if (val) val->resize(size(a));
  // Quick return if scalar
  if (size(a) == 1) {
    get_attribute(a, val ? &val->front() : nullptr);
    return;
  }
  // Handle vector attributes
  switch (a) {
    case Attribute::START:
      if (val) std::copy(start.begin(), start.end(), val->begin());
      return;
    case Attribute::VALUE:
      if (val) std::copy(value.begin(), value.end(), val->begin());
      return;
    default:
      break;
  }
  casadi_error("Cannot handle: " + to_string(a));
}

void Variable::get_attribute(Attribute a, std::string* val) const {
  switch (a) {
    case Attribute::STRINGVALUE:
      if (val) *val = stringvalue;
      return;
    default:
      break;
  }
  casadi_error("Cannot handle: " + to_string(a));
}

// A structural parameter can change the structure of the model, which is read once, on import.
// So it stays at its start value, which is what the FMU has if it is not set.
static void check_structural_parameter(const Variable& v, const std::vector<double>& val) {
  for (size_t k = 0; k < v.start.size(); ++k) {
    casadi_assert(val[val.size() == 1 ? 0 : k] == v.start[k], "Cannot change structural parameter "
      + v.name + ": structural parameters are fixed at their start value");
  }
}

void Variable::set_attribute(Attribute a, double val) {
  // A number replaces an expression
  attribute_expr.erase(a);
  if (a == Attribute::MIN || a == Attribute::MAX || a == Attribute::NOMINAL
      || a == Attribute::START) given.insert(a);
  if (causality == Causality::STRUCTURAL_PARAMETER
      && (a == Attribute::START || a == Attribute::VALUE)) {
    check_structural_parameter(*this, {val});
    return;
  }
  // Handle attributes
  switch (a) {
    case Attribute::MIN:
      min = val;
      return;
    case Attribute::MAX:
      max = val;
      return;
    case Attribute::NOMINAL:
      nominal = val;
      return;
    case Attribute::START:
      std::fill(start.begin(), start.end(), val);
      return;
    case Attribute::VALUE:
      std::fill(value.begin(), value.end(), val);
      return;
    default:
      break;
  }
  casadi_error("Cannot handle: " + to_string(a));
}

void Variable::set_attribute(Attribute a, const std::vector<double>& val) {
  attribute_expr.erase(a);
  // Quick return if scalar
  if (val.size() == 1) {
    set_attribute(a, val.front());
    return;
  }
  // If not scalar, size must be number of elements
  casadi_assert(val.size() == numel, "Wrong size for attribute " + to_string(a));
  if (causality == Causality::STRUCTURAL_PARAMETER
      && (a == Attribute::START || a == Attribute::VALUE)) {
    check_structural_parameter(*this, val);
    return;
  }
  // Handle vector attributes
  switch (a) {
    case Attribute::START:
      std::copy(val.begin(), val.end(), start.begin());
      return;
    case Attribute::VALUE:
      std::copy(val.begin(), val.end(), value.begin());
      return;
    default:
      break;
  }
  casadi_error("Cannot handle: " + to_string(a));
}



void Variable::set_attribute(Attribute a, const std::string& val) {
  switch (a) {
    case Attribute::STRINGVALUE:
      stringvalue = val;
      return;
    default:
      break;
  }
}

Variable::Variable(casadi_int index, const std::string& name,
    const std::vector<casadi_int>& dimension, const MX& expr)
    : index(index), name(name), dimension(dimension), v(expr) {
  // Consistency checks
  casadi_assert(dimension.size() > 0, "Variable must have at least one dimension");
  for (casadi_int d : dimension) casadi_assert(d >= 0, "Dimensions must be nonnegative");
  // Number of elements
  numel = 1;
  for (casadi_int d : dimension) numel *= d;
  // Symbolic expression (always flattened)
  if (this->v.is_empty()) this->v = MX::sym(name, numel);
  // Default arguments
  this->value_reference = index;
  this->type = Type::FLOAT64;
  this->causality = Causality::LOCAL;
  this->variability = Variability::CONTINUOUS;
  this->category = Category::NUMEL;
  this->initial = Initial::NUMEL;
  this->min = -inf;
  this->max = inf,
  this->nominal = 1.0;
  this->start.resize(numel, 0.0);
  this->der_of = -1;
  this->parent = -1;
  this->der = -1;
  this->bind = -1;
  this->in_rhs = false;
  this->value.resize(numel, nan);
  this->dependency = false;
}

XmlNode Variable::export_xml(const DaeBuilderInternal& self) const {
  // Create new XmlNode
  XmlNode r;
  r.name = to_string(type);
  // Name of variable
  r.set_attribute("name", name);
  // Value reference
  r.set_attribute("valueReference", static_cast<casadi_int>(value_reference));
  // Description, if any
  if (!description.empty()) r.set_attribute("description", description);
  // Causality
  if (causality != Causality::LOCAL)
    r.set_attribute("causality", to_string(causality));
  // Variability (real variables are continuous by default)
  if (!(is_real() && variability == Variability::CONTINUOUS))
    r.set_attribute("variability", to_string(variability));
  // Initial property
  if (initial != Initial::NA && initial != Initial::NUMEL) {
    r.set_attribute("initial", to_string(initial));
  }
  // Minimum attribute
  if (min != -inf) {
    if (is_real()) {
      r.set_attribute("min", min);
    } else {
      r.set_attribute("min", static_cast<casadi_int>(min));
    }
  }
  // Maximum attribute
  if (max != inf) {
    if (is_real()) {
      r.set_attribute("max", max);
    } else {
      r.set_attribute("max", static_cast<casadi_int>(max));
    }
  }
  // Unit
  if (!unit.empty()) r.set_attribute("unit", unit);
  // Display unit
  if (!display_unit.empty()) r.set_attribute("displayUnit", display_unit);
  // Nominal value, only for floats
  if (is_real() && nominal != 1.) r.set_attribute("nominal", nominal);
  // Start attribute, if any
  if (has_start()) {
    if (type == Type::BINARY || type == Type::STRING) {
      casadi_warning("Start attribute for String, Binary not implemented.");
    } else {
      // Convert to string
      std::stringstream ss;
      for (size_t i = 0; i < start.size(); ++i) {
        if (i > 0) ss << " ";
        if (is_real()) {
          ss << start.at(i);
        } else {
          ss << static_cast<casadi_int>(start.at(i));
        }
      }
      r.set_attribute("start", ss.str());
    }
  }
  // Derivative attribute, if any
  if (der_of >= 0) {
      r.set_attribute("derivative",
        static_cast<casadi_int>(self.variable(der_of).value_reference));
  }
  // Return XML representation
  return r;
}


bool Variable::has_start() const {
  // Rules, according to the FMI 3.0 specification, Section 2.4.7.5.
  if (initial == Initial::EXACT || initial == Initial::APPROX) return true;
  if (initial == Initial::CALCULATED || causality == Causality::INDEPENDENT) return false;
  if (causality == Causality::PARAMETER) return true;
  if (causality == Causality::STRUCTURAL_PARAMETER) return true;
  if (causality == Causality::INPUT) return true;
  if (variability == Variability::CONSTANT) return true;
  return false;
}

bool Variable::needs_der() const {
  // Only continuous variables can have derivatives
  if (variability != Variability::CONTINUOUS) return false;
  // Independent variables have trivial derivatives (1)
  if (causality == Causality::INDEPENDENT) return false;
  // Inputs are assumed piecewise constant
  if (causality == Causality::INPUT) return false;
  // Other variables may have derivatives
  return true;
}

std::vector<Category> Variable::categories() const {
  switch (category) {
    case Category::T:
      if (in_rhs) {
        return {Category::T};
      } else {
        return {Category::T, Category::NUMEL};
      }
    case Category::P:  // Fall-through
    case Category::U:  // Fall-through
    case Category::C:
      return {Category::P, Category::U, Category::C};
    case Category::X:  // Fall-through
    case Category::Q:
      if (in_rhs) {
        return {Category::X};
      } else {
        return {Category::X, Category::Q, Category::NUMEL};
      }
    case Category::NUMEL:
      if (causality == Causality::INDEPENDENT) {
        return {Category::T, Category::NUMEL};
      } else if (has_der()) {
        return {Category::Q, Category::NUMEL};
      } else {
        return {Category::NUMEL};
      }
    case Category::D: return {Category::D};
    case Category::W: return {Category::W};
    case Category::CALCULATED: return {Category::CALCULATED};
    case Category::Z: return {Category::Z};
    default: break;
  }
  // Error
  casadi_error("Cannot handle category: " + to_string(category));
  return {};
}

bool Variable::permitted(Category cat) const {
  for (auto c : categories()) {
    if (c == cat) return true;
  }
  return false;
}

MX Variable::get_der(const DaeBuilderInternal& self) const {
  if (causality == Causality::INDEPENDENT) {
    // Time derivative of independent variable is 1
    return 1;
  } else if (needs_der()) {
    casadi_assert(der >= 0, "Variable " + name + " has no time derivative");
    // Should have a derivative expression
    return self.variable(der).v;
  } else {
    // Constant or piecewise constant variable
    return MX::zeros(v.sparsity());
  }
}

MX Variable::get_der(DaeBuilderInternal& self, bool may_allocate) {
  // Create a new derivative variable, if needed
  if (may_allocate && needs_der() && der < 0) {
    Variable& der_v = self.new_variable("der(" + name + ")", dimension);
    self.categorize(der_v.index, Category::Z);
    der_v.der_of = index;
    der_v.parent = index;
    der = der_v.index;
    // Add to list of derivatives
    self.der_.push_back(der_v.index);
  }
  // Call the const overload
  return get_der(const_cast<const DaeBuilderInternal&>(self));
}

DaeBuilderInternal::~DaeBuilderInternal() {
  for (Variable* v : variables_) {
    if (v) delete v;
  }
}

// Static helper to open a resource from a path
static Resource open_resource(const std::string& path) {
  // Check for .bmo extension (Lace Modelica binary model)
  if (path.size() >= 4 && path.substr(path.size() - 4) == ".bmo") {
    // Create temporary directory resource
    std::string bmo_file = Filesystem::filename(path);
    TemporaryDirResource* res = new TemporaryDirResource(bmo_file, "temp");

    // Use Lace Modelica plugin to process BMO and populate the directory
    ModelicaParser parser("lacemodelica");
    parser.parse(path, res->path());

    return Resource::create(res);
  }

  // Default: treat as FMU (zip file or directory)
  return Resource(path);
}

DaeBuilderInternal::DaeBuilderInternal(const std::string& name, const std::string& path,
    const Dict& opts) : name_(name), resource_(open_resource(path)) {
  clear_cache_ = false;
  nzero_ = 0;
  provides_directional_derivatives_ = false;
  provides_adjoint_derivatives_ = false;
  can_be_instantiated_only_once_per_process_ = false;
  enable_dae_vr_ = -1;
  symbolic_ = true;
  detect_quad_ = false;
  start_time_ = nan;
  stop_time_ = nan;
  tolerance_ = nan;
  step_size_ = nan;
  // Default options
  debug_ = false;
  fmutol_ = 0;
  ignore_time_ = false;
  enable_ls_dae_ = true;
  enable_ls_serialization_ = true;
  explicit_equations_ = true;
  // Read options
  for (auto&& op : opts) {
    if (op.first=="debug") {
      debug_ = op.second;
    } else if (op.first=="fmutol") {
      fmutol_ = op.second;
    } else if (op.first=="ignore_time") {
      ignore_time_ = op.second;
    } else if (op.first=="detect_quad") {
      detect_quad_ = op.second;
    } else if (op.first=="resource_serialize_mode") {
      resource_.change_option("serialize_mode", op.second);
    } else if (op.first=="enable_ls_dae") {
      enable_ls_dae_ = op.second;
    } else if (op.first=="enable_ls_serialization") {
      enable_ls_serialization_ = op.second;
    } else if (op.first=="explicit_equations") {
      explicit_equations_ = op.second;
    } else {
      casadi_error("No such option: " + op.first);
    }
  }
  indices_.resize(enum_traits<Category>::n_enum);
}

// A variable that an imported equation var = expr can define: a dependent or algebraic
// variable without binding equation
static bool is_unbound_dependent(const Variable& v) {
  return (v.category == Category::W || v.category == Category::Z) && !v.has_beq();
}

// Index N of a name such as start[N] or __delay_N, after the first prefix characters, or -1
static casadi_int onnx_name_index(const std::string& name, size_t prefix) {
  size_t close = name.find(']', prefix);
  std::string digits = name.substr(prefix, close == std::string::npos ? close : close - prefix);
  if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos) return -1;
  return std::stoi(digits);
}

void DaeBuilderInternal::onnx_binding_from_names(const Function& oracle, OnnxBinding& b) const {
  for (casadi_int i = 0; i < oracle.n_in(); ++i) {
    std::string name = oracle.name_in(i);
    if (name.rfind("__delay_", 0) == 0) {
      b.in_delay[i] = onnx_name_index(name, 8);
    } else {
      b.in_var[i] = find(name);
    }
  }
  for (casadi_int i = 0; i < oracle.n_out(); ++i) {
    std::string name = oracle.name_out(i);
    size_t open = name.find('[');
    if (open == std::string::npos || name.find(']') == std::string::npos) continue;
    std::string kind = name.substr(0, open);
    casadi_int n = onnx_name_index(name, open + 1);
    if (kind == "eq") {
      b.out_role[i] = OnnxRole::RESIDUAL;
    } else if (kind == "init_eq") {
      b.out_role[i] = OnnxRole::INITIAL_RESIDUAL;
    } else if (kind == "delay_expr" || kind == "delay_time") {
      b.out_role[i] = kind == "delay_expr" ? OnnxRole::DELAY_EXPR : OnnxRole::DELAY_TIME;
      b.out_delay[i] = n;
    } else if (kind == "start" || kind == "min" || kind == "max" || kind == "nominal") {
      // An attribute of the variable at input index N
      if (n < 0 || n >= oracle.n_in() || b.in_delay[n] >= 0) continue;
      b.out_var[i] = b.in_var[n];
      b.out_role[i] = kind == "start" ? OnnxRole::START : kind == "min" ? OnnxRole::MIN
        : kind == "max" ? OnnxRole::MAX : OnnxRole::NOMINAL;
    }
  }
}

size_t DaeBuilderInternal::onnx_manifest_variable(const XmlNode& e,
    const std::string& att) const {
  auto it = vrmap_.find(static_cast<unsigned int>(e.attribute<size_t>(att)));
  casadi_assert(it != vrmap_.end(), "fmi-ls-manifest.xml: " + e.name + " '"
    + e.attribute<std::string>("tensor") + "' has the " + att + " "
    + e.attribute<std::string>(att) + ", which is not a variable of the model description");
  return it->second;
}

casadi_int DaeBuilderInternal::onnx_manifest_output(const XmlNode& e, const std::string& att,
    const Function& oracle, std::vector<bool>& bound) const {
  std::string tensor = e.attribute<std::string>(att);
  casadi_assert(oracle.has_out(tensor), "fmi-ls-manifest.xml: " + e.name + " " + att + " '"
    + tensor + "' is not an output of the ONNX graph");
  casadi_int i = oracle.index_out(tensor);
  casadi_assert(!bound[i], "fmi-ls-manifest.xml names the output '" + tensor + "' twice");
  bound[i] = true;
  return i;
}

void DaeBuilderInternal::onnx_binding_from_manifest(const XmlNode& manifest,
    const Function& oracle, OnnxBinding& b) const {
  // While the major version is 0, a minor version is a version of its own
  std::string version = manifest.attribute<std::string>("fmi-ls:fmi-ls-version");
  casadi_assert(version.rfind("0.2.", 0) == 0, "Version " + version
    + " of the layered standard com.yacoda.fmi-ls-onnx is not supported: expected 0.2");
  casadi_assert(!manifest.has_child("Dimensions"),
    "Symbolic dimensions of an ONNX graph are not supported by DaeBuilder");

  // Inputs; a delay names its outputs
  std::vector<bool> bound(oracle.n_in(), false), out_bound(oracle.n_out(), false);
  casadi_int n_delay = 0;
  for (const XmlNode& e : manifest["Inputs"].children) {
    std::string tensor = e.attribute<std::string>("tensor");
    casadi_assert(oracle.has_in(tensor), "fmi-ls-manifest.xml: " + e.name + " '" + tensor
      + "' is not an input of the ONNX graph");
    casadi_int i = oracle.index_in(tensor);
    casadi_assert(!bound[i], "fmi-ls-manifest.xml names the input '" + tensor + "' twice");
    bound[i] = true;
    if (e.name == "Time") {
      casadi_assert(size(Category::T) == 1, "The model has no independent variable for the "
        "time input '" + tensor + "'");
      b.in_var[i] = indices(Category::T).at(0);
    } else if (e.name == "Variable") {
      b.in_var[i] = onnx_manifest_variable(e, "valueReference");
    } else if (e.name == "Delay") {
      b.in_delay[i] = n_delay;
      casadi_int k = onnx_manifest_output(e, "expression", oracle, out_bound);
      b.out_role[k] = OnnxRole::DELAY_EXPR;
      b.out_delay[k] = n_delay;
      k = onnx_manifest_output(e, "delayTime", oracle, out_bound);
      b.out_role[k] = OnnxRole::DELAY_TIME;
      b.out_delay[k] = n_delay;
      // The largest delay is not used
      if (e.has_attribute("delayMax")) onnx_manifest_output(e, "delayMax", oracle, out_bound);
      n_delay++;
    } else {
      casadi_error("fmi-ls-manifest.xml: unknown input element " + e.name);
    }
  }
  for (casadi_int i = 0; i < oracle.n_in(); ++i) {
    casadi_assert(bound[i], "fmi-ls-manifest.xml does not name the input '"
      + oracle.name_in(i) + "' of the ONNX graph");
  }

  // Outputs
  for (const XmlNode& e : manifest["Outputs"].children) {
    casadi_int i = onnx_manifest_output(e, "tensor", oracle, out_bound);
    if (e.name == "Residual") {
      // solvedFor is a hint: the form variable - expression is recognized from the residual
      b.out_role[i] = OnnxRole::RESIDUAL;
    } else if (e.name == "InitialResidual") {
      b.out_role[i] = OnnxRole::INITIAL_RESIDUAL;
    } else if (e.name == "Assertion") {
      b.out_role[i] = OnnxRole::IGNORED;
    } else {
      // The value of a calculated parameter is its start value, as a start output
      if (e.name == "Value" || e.name == "Start") {
        b.out_role[i] = OnnxRole::START;
      } else if (e.name == "Min") {
        b.out_role[i] = OnnxRole::MIN;
      } else if (e.name == "Max") {
        b.out_role[i] = OnnxRole::MAX;
      } else if (e.name == "Nominal") {
        b.out_role[i] = OnnxRole::NOMINAL;
      } else {
        casadi_error("fmi-ls-manifest.xml: unknown output element " + e.name);
      }
      b.out_var[i] = onnx_manifest_variable(e, "valueReference");
    }
  }
  for (casadi_int i = 0; i < oracle.n_out(); ++i) {
    casadi_assert(out_bound[i], "fmi-ls-manifest.xml does not name the output '"
      + oracle.name_out(i) + "' of the ONNX graph");
  }
}

void DaeBuilderInternal::load_fmi_description(const std::string& filename) {
  // Check if file exists
  if (!Filesystem::exists(filename)) {
    if (Filesystem::is_enabled()) {
      casadi_error("Could not open file '" + filename + "'.");
    } else {
      casadi_error("Could not open file '" + filename + "'. "
        "Note that, since CasADi was compiled without WITH_GHC_FILESYSTEM=ON, "
        "passing fmu files to DaeBuilder is unsupported. "
        "You could manually unzip the FMU file and "
        "pass the path to the unzipped directory instead.");
    }
  }

  // Ensure no variables already
  casadi_assert(n_variables() == 0, "Instance already has variables");

  // Parse XML file
  XmlFile xml_file("tinyxml");
  XmlNode fmi_desc = xml_file.parse(filename)[0];  // One child; fmiModelDescription

  // Read FMU version
  fmi_version_ = fmi_desc.attribute<std::string>("fmiVersion", "");
  if (fmi_version_.rfind("1.", 0) == 0) {
    // FMI 1.0: Only for symbolic FMUs
    fmi_major_ = 1;
  } else if (fmi_version_.rfind("2.", 0) == 0) {
    // FMI 2.0
    fmi_major_ = 2;
  } else if (fmi_version_.rfind("3.", 0) == 0) {
    // FMI 3
    fmi_major_ = 3;
  } else {
    casadi_error("Unknown FMI version: " + fmi_version_);
  }

  // Read attributes
  model_name_ = fmi_desc.attribute<std::string>("modelName", "");
  instantiation_token_ = fmi_desc.attribute<std::string>(
    fmi_major_ >= 3 ? "instantiationToken" : "guid");
  description_ = fmi_desc.attribute<std::string>("description", "");
  author_ = fmi_desc.attribute<std::string>("author", "");
  copyright_ = fmi_desc.attribute<std::string>("copyright", "");
  license_ = fmi_desc.attribute<std::string>("license", "");
  generation_tool_ = fmi_desc.attribute<std::string>("generationTool", "");
  generation_date_and_time_ = fmi_desc.attribute<std::string>("generationDateAndTime", "");
  variable_naming_convention_ = fmi_desc.attribute<std::string>("variableNamingConvention", "");
  if (fmi_major_ >= 3) {
    nzero_ = 0;  // In FMI 3: Obtain from binary
  } else {
    nzero_ = fmi_desc.attribute<casadi_int>("numberOfEventIndicators", 0);
  }

  // Process DefaultExperiment
  if (fmi_desc.has_child("DefaultExperiment")) {
    import_default_experiment(fmi_desc["DefaultExperiment"]);
  }

  // Process ModelExchange
  bool has_model_exchange = false;
  if (fmi_desc.has_child("ModelExchange")) {
    has_model_exchange = true;
    import_model_exchange(fmi_desc["ModelExchange"]);
  }

  // Process ModelVariables
  casadi_assert(fmi_desc.has_child("ModelVariables"), "Missing 'ModelVariables'");
  import_model_variables(fmi_desc["ModelVariables"]);

  // No explicit independent variable (FMI 2): expose the automatically added time variable
  if (orig_time_index_ == -1 && !ignore_time_ && n_variables() > 0) categorize(0, Category::T);

  // Process model structure
  if (fmi_desc.has_child("ModelStructure")) {
    import_model_structure(fmi_desc["ModelStructure"]);
  }

  // Is a symbolic representation available?
  symbolic_ = false;  // use DLL by default

  // Look for serialized CasADi expressions
  if (enable_ls_serialization_) {
    try {
      // Load function oracle from file
      Function oracle = Function::load(resource_.path()
        + "/extra/org.casadi.fmi-ls-serialization/oracle.casadi");
      // Get expressions
      auto oracle_in = oracle.mx_in();
      auto oracle_out = oracle(oracle_in);
      // Get all substitutions
      std::vector<MX> v, vdef;
      for (auto& arg : oracle_in) {
        // Loop over symbolic primitives
        for (auto& vp : arg.primitives()) {
          // Find the variable
          size_t ind = find(vp.name());
          // Add to list of replacements
          v.push_back(vp);
          vdef.push_back(var(ind));
        }
      }
      // Substitute expressions in oracle_in, oracle_out
      oracle_in = substitute(oracle_in, v, vdef);
      oracle_out = substitute(oracle_out, v, vdef);
      // Process dependent variables
      MX w_all = oracle_in.at(oracle.index_in("w"));
      std::vector<MX> w = w_all.primitives();
      std::vector<MX> wdef = w_all.split_primitives(oracle_out.at(oracle.index_out("wdef")));
      // Loop over w
      for (size_t i = 0; i < w.size(); ++i) {
        // Find variable, corresponding assignment variable
        Variable& w_i = variable(w[i].name());
        Variable& assign_w_i = variable("__assign__" + w[i].name() + "__");
        // Reclassify assign_w_i as dependent variable and update expression
        categorize(assign_w_i.index, Category::CALCULATED);
        assign_w_i.parent = w_i.index;
        assign_w_i.v = wdef[i];
        // Map binding equation
        w_i.bind = assign_w_i.index;
      }

      // Substitute expressions for algebraic variables, if any
      if (size(Category::ALG) > 0) {
        std::vector<MX> alg;
        // Collect expressions to be replaced
        for (size_t i : indices(Category::ALG)) {
          alg.push_back(variable(i).v);
        }
        // Substitute expressions
        MX alg_all = vertcat(alg);
        alg = alg_all.split_primitives(oracle_out.at(oracle.index_out("alg")));
        auto alg_it = alg.begin();
        // Update expressions
        for (size_t i : indices(Category::ALG)) {
          // Substitute expression
          Variable& v = variable(i);
          categorize(v.index, Category::CALCULATED);
          v.v = *alg_it++;
        }
      }

      symbolic_ = true;
    } catch (std::exception& e) {
      // May want to output this information
      (void)e;  // unused
    }
  }


  // The equations of the model as an ONNX graph: the layered standard com.yacoda.fmi-ls-onnx,
  // whose manifest binds the inputs and outputs of the graph to the variables, or its legacy
  // form org.lacemodelica.ls-onnx-serialization, which binds them by name
  std::string onnx_dir = resource_.path() + "/extra/com.yacoda.fmi-ls-onnx";
  bool onnx_manifest = Filesystem::exists(onnx_dir + "/model.onnx");
  if (!onnx_manifest) onnx_dir = resource_.path() + "/extra/org.lacemodelica.ls-onnx-serialization";
  std::string onnx_filename = onnx_dir + "/model.onnx";
  if (Filesystem::exists(onnx_filename)) {
    // Load and symbolically import the ONNX model
    GraphBuilder b(onnx_filename);
    Function oracle = b.create("oracle", {{"symbolic", true}});

    // Get expressions
    auto oracle_in = oracle.mx_in();
    auto oracle_out = oracle(oracle_in);

    // What each input and output of the graph is
    OnnxBinding ob;
    ob.in_var.assign(oracle.n_in(), static_cast<size_t>(-1));
    ob.in_delay.assign(oracle.n_in(), -1);
    ob.out_role.assign(oracle.n_out(), OnnxRole::IGNORED);
    ob.out_var.assign(oracle.n_out(), static_cast<size_t>(-1));
    ob.out_delay.assign(oracle.n_out(), -1);
    if (onnx_manifest) {
      XmlNode manifest = xml_file.parse(onnx_dir + "/fmi-ls-manifest.xml")[0];
      onnx_binding_from_manifest(manifest, oracle, ob);
    } else {
      onnx_binding_from_names(oracle, ob);
    }

    // The value of delay(expr, time) number N is an input of the graph: an input variable
    // __delay_N whose value is given by a delayed expression and a delay time, two outputs of
    // the graph, not by the equations
    for (casadi_int i = 0; i < oracle.n_in(); ++i) {
      if (ob.in_delay[i] < 0) continue;
      size_t k = ob.in_delay[i];
      std::string n = "__delay_" + str(k);
      if (k >= delayed_.size()) delayed_.resize(k + 1, -1);
      if (has(n)) {
        // A local variable of the model description
        Variable& v = variable(n);
        v.causality = Causality::INPUT;
        v.initial = Initial::NA;
        categorize(v.index, Category::U);
        delayed_[k] = v.index;
      } else {
        delayed_[k] = add(n, Causality::INPUT, Variability::CONTINUOUS,
          {{"dimension", std::vector<casadi_int>{oracle.numel_in(i)}}}).index;
      }
      ob.in_var[i] = delayed_[k];
    }
    for (casadi_int k : delayed_) {
      casadi_assert(k >= 0, "Delay inputs not numbered 0, 1, ...");
    }
    delay_expr_.resize(delayed_.size());
    delay_time_.resize(delayed_.size());

    // Get all substitutions: map oracle variables to DaeBuilder variables
    std::vector<MX> v, vdef;
    for (casadi_int i = 0; i < oracle.n_in(); ++i) {
      // Loop over symbolic primitives
      for (auto& vp : oracle_in[i].primitives()) {
        // Add to list of replacements. A variable is a vector of its elements in row-major
        // (FMI) order, while the ONNX import takes a tensor [d0, d1, ..., dk] as the matrix
        // with rows d0 and columns d1*...*dk: fill it row by row.
        MX vd = var(ob.in_var[i]);
        if (vd.size() != vp.size()) {
          casadi_assert(vd.numel() == vp.numel(), "Variable '" + variable(ob.in_var[i]).name
            + "' has " + str(vd.numel()) + " elements, but the ONNX graph input '" + vp.name()
            + "' has " + str(vp.numel()));
          vd = reshape(vd, vp.size2(), vp.size1()).T();
        }
        v.push_back(vp);
        vdef.push_back(vd);
      }
    }

    // Substitute expressions in oracle outputs
    oracle_out = substitute(oracle_out, v, vdef);

    // Variables given a start value by an output start[N]
    std::set<size_t> given_start;

    // Process each output by its role
    for (size_t i = 0; i < oracle_out.size(); ++i) {
      std::string out_name = oracle.name_out(i);
      MX expr = oracle_out[i];
      // A residual of array equations is a column of their elements
      if (!expr.is_column()) expr = vec(expr);

      OnnxRole role = ob.out_role[i];
      if (role == OnnxRole::IGNORED) continue;
      bool is_init_eq = role == OnnxRole::INITIAL_RESIDUAL;
      bool is_dyn_eq = role == OnnxRole::RESIDUAL;

      // Delayed expression and delay time of a delay
      if (role == OnnxRole::DELAY_EXPR || role == OnnxRole::DELAY_TIME) {
        size_t k = ob.out_delay[i];
        casadi_assert(k < delayed_.size() && delayed_[k] >= 0,
          "Output " + out_name + " without the input of delay " + str(k));
        (role == OnnxRole::DELAY_EXPR ? delay_expr_ : delay_time_).at(k) = expr;
        continue;
      }

      if ((is_dyn_eq || is_init_eq) && !explicit_equations_) {
        // Keep the residual as it is: an implicit equation, or an initial equation residual
        if (!expr.is_empty()) add_residual(expr, is_init_eq);
      } else if (is_dyn_eq || is_init_eq) {
        // Equation residual: (lhs - rhs) = 0. Read it as var = rhs if that is what it is, keeping
        // in mind that expression simplification has been at work: x - 0 is x, x - (-y) is x + y,
        // and a product or a call with two arguments is no difference at all.
        MX lhs, rhs;
        if (expr.is_symbolic()) {
          lhs = expr;
          rhs = MX::zeros(expr.sparsity());
        } else if (expr.is_op(OP_SUB) && expr.dep(0).is_symbolic()) {
          lhs = expr.dep(0);
          rhs = expr.dep(1);
        } else if (expr.is_op(OP_ADD) && expr.dep(0).is_symbolic()) {
          lhs = expr.dep(0);
          rhs = -expr.dep(1);
        }

        if (is_init_eq) {
          // Initial equation: set initial value for the variable
          casadi_assert(!lhs.is_empty(), "Only an initial equation of the form "
            "variable = expression is supported: " + out_name);
          set_init(lhs.name(), rhs);
        } else if (!lhs.is_empty() && is_unbound_dependent(variable(lhs.name()))) {
          // Simple variable on LHS: var = rhs (binding equation). Only one per variable: in
          // a = b, a = c, the second equation stays a residual.
          Variable& var_ref = variable(lhs.name());
          if (var_ref.category == Category::Z) categorize(var_ref.index, Category::W);
          var_ref.bind = assign(var_ref.name, rhs).index;
        } else {
          // Anything else (e.g., m*c_p*der(T) - h): use implicit residual form
          eq(MX(0), expr, Dict());
        }
      } else {
        // Attribute of a variable: start, min, max or nominal
        Attribute a = role == OnnxRole::START ? Attribute::START
          : role == OnnxRole::MIN ? Attribute::MIN
          : role == OnnxRole::MAX ? Attribute::MAX : Attribute::NOMINAL;
        Variable& var_ref = variable(ob.out_var[i]);
        if (var_ref.numel == 0) continue;
        // The elements in row-major (FMI) order, as the variable keeps them
        expr = vec(oracle_out[i].T());
        // A number if it is one (an expression of constants), as the attribute in the model
        // description would be
        if (symvar(expr).empty()) {
          std::vector<double> val = evalf(densify(expr)).nonzeros();
          bool uniform = std::all_of(val.begin(), val.end(),
            [&](double e) { return e == val.front(); });
          if (a == Attribute::START || uniform) {
            if (uniform) val.resize(1);
            var_ref.set_attribute(a, val);
            if (a == Attribute::START) {
              var_ref.value = var_ref.start;
              given_start.insert(var_ref.index);
            }
            continue;
          }
        }
        // Otherwise an expression of other variables
        set_attribute_expr(a, var_ref.name, expr);
        if (a == Attribute::START) given_start.insert(var_ref.index);
      }
    }

    // A variable without start value in the model has none: not the default 0
    for (const XmlNode& vnode : fmi_desc["ModelVariables"].children) {
      if (vnode.has_attribute("start")) continue;
      auto it = varind_.find(vnode.attribute<std::string>("name"));
      if (it == varind_.end() || given_start.count(it->second)) continue;
      Variable& v = variable(it->second);
      if (v.causality == Causality::INDEPENDENT) continue;
      std::fill(v.start.begin(), v.start.end(), nan);
      std::fill(v.value.begin(), v.value.end(), nan);
    }

    // Residual form: no FMU binary calculates the dependent variables
    if (!explicit_equations_) residual_categories();

    symbolic_ = true;
  }

  // Add symbolic binding equations
  if (fmi_desc.has_child("equ:BindingEquations")) {
    symbolic_ = true;
    import_binding_equations(fmi_desc["equ:BindingEquations"]);
  }

  // Add symbolic initial equations
  if (fmi_desc.has_child("equ:InitialEquations")) {
    symbolic_ = true;
    import_initial_equations(fmi_desc["equ:InitialEquations"]);
  }

  // Add symbolic dynamic equations
  if (fmi_desc.has_child("equ:DynamicEquations")) {
    symbolic_ = true;
    import_dynamic_equations(fmi_desc["equ:DynamicEquations"]);
    // Residual form: no FMU binary calculates the dependent variables
    if (!explicit_equations_) residual_categories();
  }

  // Ensure model equations are available, binary or symbolic
  casadi_assert(symbolic_ || has_model_exchange,
    "FMU must be of ModelExchange type or be symbolic (FMUX)");
}

std::string DaeBuilderInternal::generate_build_description(
    const std::vector<std::string>& cfiles) const {
  // Default arguments
  int fmi_major = 3;
  int fmi_minor = 0;
  std::string model_name = name_;
  // Construct XML file
  XmlNode r;
  // Preamble
  r.name = "fmiBuildDescription";
  r.set_attribute("fmiVersion", std::to_string(fmi_major) + "." + std::to_string(fmi_minor));
  // Set of source files
  XmlNode source_file_set;
  source_file_set.name = "SourceFileSet";
  for (auto&& f : cfiles) {
    XmlNode source_file;
    source_file.name = "SourceFile";
    source_file.set_attribute("name", f);
    source_file_set.children.push_back(source_file);
  }
  // Build configurations
  XmlNode bc;
  bc.name = "BuildConfiguration";
  bc.set_attribute("modelIdentifier", model_name);
  bc.children.push_back(source_file_set);
  r.children.push_back(bc);
  // XML file name
  std::string xml_filename = "buildDescription.xml";
  // Construct ModelDescription
  XmlNode build_description;
  build_description.children.push_back(r);
  // Export to file
  XmlFile xml_file("tinyxml");
  xml_file.dump(xml_filename, build_description);
  return xml_filename;
}

std::string DaeBuilderInternal::generate_model_description(const std::string& guid) const {
  // Default arguments
  int fmi_major = 3;
  int fmi_minor = 0;
  std::string model_name = name_;
  std::string description;  // none
  std::string author;  // none
  std::string version;  // none
  std::string copyright;  // none
  std::string license;  // none
  // Construct XML file
  XmlNode r;
  // Preamble
  r.name = "fmiModelDescription";
  r.set_attribute("fmiVersion", std::to_string(fmi_major) + "." + std::to_string(fmi_minor));
  r.set_attribute("modelName", model_name);
  r.set_attribute(fmi_major >= 3 ? "instantiationToken" : "guid", guid);
  if (!description.empty()) r.set_attribute("description", description);
  if (!author.empty()) r.set_attribute("author", author);
  if (!version.empty()) r.set_attribute("version", version);
  if (!copyright.empty()) r.set_attribute("copyright", copyright);
  if (!license.empty()) r.set_attribute("license", license);
  r.set_attribute("generationTool", "CasADi");
  r.set_attribute("generationDateAndTime", iso_8601_time());
  r.set_attribute("variableNamingConvention", "structured");  // flat better?
  if (fmi_major < 3) r.set_attribute("numberOfEventIndicators", "0");

  // Model exchange marker
  XmlNode me;
  me.name = "ModelExchange";
  me.set_attribute("modelIdentifier", model_name);  // sanitize name?
  me.set_attribute("providesDirectionalDerivatives", "true");
  me.set_attribute("providesAdjointDerivatives", "true");
  r.children.push_back(me);

  // Default experiment
  XmlNode def_exp;
  def_exp.name = "DefaultExperiment";
  if (!std::isnan(start_time_)) def_exp.set_attribute("startTime", start_time_);
  if (!std::isnan(stop_time_)) def_exp.set_attribute("stopTime", stop_time_);
  if (!std::isnan(tolerance_)) def_exp.set_attribute("tolerance", tolerance_);
  if (!std::isnan(step_size_)) def_exp.set_attribute("stepSize", step_size_);
  if (!def_exp.attributes.empty()) r.children.push_back(def_exp);

  // Model variables
  r.children.push_back(generate_model_variables());
  // Model structure
  r.children.push_back(generate_model_structure());
  // XML file name
  std::string xml_filename = "modelDescription.xml";
  // Construct ModelDescription
  XmlNode model_description;
  model_description.children.push_back(r);
  // Export to file
  XmlFile xml_file("tinyxml");
  xml_file.dump(xml_filename, model_description);
  return xml_filename;
}


XmlNode DaeBuilderInternal::generate_model_variables() const {
  XmlNode r;
  r.name = "ModelVariables";
  for (auto&& v : variables_) {
    r.children.push_back(v->export_xml(*this));
  }
  return r;
}

XmlNode DaeBuilderInternal::generate_model_structure(bool dae) const {
  XmlNode r;
  r.name = "ModelStructure";
  // Add outputs
  for (size_t i : indices(Category::Y)) {
    const Variable& y = variable(i);
    XmlNode c;
    c.name = "Output";
    c.set_attribute("valueReference", static_cast<casadi_int>(y.value_reference));
    c.set_attribute("dependencies", y.dependencies);
    r.children.push_back(c);
  }
  // Add state derivatives
  for (size_t i : indices(Category::X)) {
    const Variable& xdot = variable(variable(i).der);
    XmlNode c;
    c.name = "ContinuousStateDerivative";
    c.set_attribute("valueReference", static_cast<casadi_int>(xdot.value_reference));
    c.set_attribute("dependencies", xdot.dependencies);
    r.children.push_back(c);
  }
  if (dae) {
    for (size_t i : indices(Category::ALG)) {
      XmlNode f;
      f.name = "Formulation";
      f.set_attribute("index", "1");
      f.set_attribute("valueReference", static_cast<casadi_int>(variable(i).value_reference));
      f.set_attribute("dependencies", variable(i).dependencies);
      XmlNode c;
      c.name = "Residual";
      c.children.push_back(f);
      r.children.push_back(c);
    }
  } else {
    // Add initial unknowns: Outputs
    for (size_t i : indices(Category::Y)) {
      const Variable& y = variable(i);
      XmlNode c;
      c.name = "InitialUnknown";
      c.set_attribute("valueReference", static_cast<casadi_int>(y.value_reference));
      c.set_attribute("dependencies", y.dependencies);
      r.children.push_back(c);
    }
    // Add initial unknowns: State derivative
    for (size_t i : indices(Category::X)) {
      const Variable& xdot = variable(variable(i).der);
      XmlNode c;
      c.name = "InitialUnknown";
      c.set_attribute("valueReference", static_cast<casadi_int>(xdot.value_reference));
      c.set_attribute("dependencies", xdot.dependencies);
      r.children.push_back(c);
    }
    // Add event indicators
    for (size_t i : indices(Category::ZERO)) {
      const Variable& zero = variable(i);
      XmlNode c;
      c.name = "EventIndicator";
      c.set_attribute("valueReference", static_cast<casadi_int>(zero.value_reference));
      c.set_attribute("dependencies", zero.dependencies);
      r.children.push_back(c);
    }
  }
  return r;
}

void DaeBuilderInternal::update_dependencies() const {
  // Get oracle function
  const Function& oracle = this->oracle(false, true);
  // Dependencies of the ODE right-hand-side
  Sparsity dode_dxT = oracle.jac_sparsity(oracle.index_out("ode"), oracle.index_in("x")).T();
  Sparsity dode_duT = oracle.jac_sparsity(oracle.index_out("ode"), oracle.index_in("u")).T();
  Sparsity dode_dzT = oracle.jac_sparsity(oracle.index_out("ode"), oracle.index_in("z")).T();
  for (casadi_int i = 0; i < size(Category::X); ++i) {
    // Get output variable
    const Variable& xdot = variable(variable(Category::X, i).der);
    // Clear dependencies
    xdot.dependencies.clear();
    // Dependencies on states
    for (casadi_int k = dode_dxT.colind(i); k < dode_dxT.colind(i + 1); ++k) {
      casadi_int j = dode_dxT.row(k);
      xdot.dependencies.push_back(variable(Category::X, j).value_reference);
    }
    // Dependencies on algebraic variables
    for (casadi_int k = dode_dzT.colind(i); k < dode_dzT.colind(i + 1); ++k) {
      casadi_int j = dode_dzT.row(k);
      xdot.dependencies.push_back(variable(Category::Z, j).value_reference);
    }
    // Dependencies on controls
    for (casadi_int k = dode_duT.colind(i); k < dode_duT.colind(i + 1); ++k) {
      casadi_int j = dode_duT.row(k);
      xdot.dependencies.push_back(variable(Category::U, j).value_reference);
    }
  }
  // Dependencies of the outputs and event indicators
  for (Category cat : {Category::ALG, Category::Y, Category::ZERO}) {
    auto catname = to_string(cat);
    const std::vector<size_t>& oind = indices(cat);
    Sparsity dy_dxT = oracle.jac_sparsity(oracle.index_out(catname), oracle.index_in("x")).T();
    Sparsity dy_dzT = oracle.jac_sparsity(oracle.index_out(catname), oracle.index_in("z")).T();
    Sparsity dy_duT = oracle.jac_sparsity(oracle.index_out(catname), oracle.index_in("u")).T();
    for (casadi_int i = 0; i < oind.size(); ++i) {
      // Get output variable
      const Variable& y = variable(oind.at(i));
      // Clear dependencies
      y.dependencies.clear();
      // Dependencies on states
      for (casadi_int k = dy_dxT.colind(i); k < dy_dxT.colind(i + 1); ++k) {
        casadi_int j = dy_dxT.row(k);
        y.dependencies.push_back(variable(Category::X, j).value_reference);
      }
      // Dependencies on algebraic variables
      for (casadi_int k = dy_dzT.colind(i); k < dy_dzT.colind(i + 1); ++k) {
        casadi_int j = dy_dzT.row(k);
        y.dependencies.push_back(variable(Category::Z, j).value_reference);
      }
      // Dependencies on controls
      for (casadi_int k = dy_duT.colind(i); k < dy_duT.colind(i + 1); ++k) {
        casadi_int j = dy_duT.row(k);
        y.dependencies.push_back(variable(Category::U, j).value_reference);
      }
    }
  }
}

Dict DaeBuilderInternal::export_fmu(const Dict& opts) const {
  // Default options
  bool no_warning = false;
  bool with_serialization = true;
  for (auto&& op : opts) {
    if (op.first == "no_warning") {
      no_warning = op.second;
    } else if (op.first == "with_serialization") {
      with_serialization = op.second;
    } else {
      casadi_error("No such option: " + op.first);
    }
  }
  // Feature incomplete
  if (!no_warning) casadi_warning("FMU generation is experimental and incomplete")
  // GUID
  std::string guid = generate_guid();
  // Generate model function
  std::string dae_filename = name_;
  casadi_assert(size(Category::Q) == 0, "Not implemented");
  Function dae = shared_from_this<DaeBuilder>().create(dae_filename,
    {"t", "x", "z", "p", "u"}, {"ode", "alg", "y", "zero"});
  // Event transition function, if needed
  Function tfun;
  if (size(Category::ZERO) > 0) tfun = transition("transition_" + name_);
  // Generate C code for model equations
  Dict codegen_opts;
  codegen_opts["with_header"] = true;
  CodeGenerator gen(dae_filename, codegen_opts);
  gen.add(dae);
  gen.add(dae.forward(1));
  gen.add(dae.reverse(1));
  if (!tfun.is_null()) gen.add(tfun);
  // Source files
  std::vector<std::string> sources;
  sources.push_back(gen.generate());
  sources.push_back(dae_filename + ".h");
  // Make sure dependencies are up-to-date
  update_dependencies();
  // Generate FMU wrapper file
  sources.push_back(generate_wrapper(guid, gen));
  // Generate build description
  sources.push_back(generate_build_description(sources));
  // Return object
  Dict ret;
  for (const std::string& s : sources) ret[s] = "sources/" + s;
  // Generate modelDescription file
  ret[generate_model_description(guid)] = "./modelDescription.xml";

  // Serialize expressions
  if (with_serialization) {
    // Layered standard for serialized CasADi
    std::string serialization_ls = "org.casadi.fmi-ls-serialization";
    // Serialized oracle
    std::string oracle_filename = "oracle.casadi";
    shared_from_this<DaeBuilder>().oracle().save(oracle_filename);
    ret[oracle_filename] = "extra/" + serialization_ls + "/" + oracle_filename;
    // Manifest file for serialized expressions
    XmlNode r;
    r.name = "fmiLayeredStandardManifest";
    r.set_attribute("fmi-ls:fmi-ls-name", serialization_ls);
    r.set_attribute("fmi-ls:fmi-ls-version", "1.0.0");
    r.set_attribute("fmi-ls:fmi-ls-description",
      "Layered standard for serialized CasADi expressions in FMU");
    XmlNode manifest;
    manifest.children.push_back(r);
    // Export and add to return
    XmlFile xml_file("tinyxml");
    std::string manifest_filename = serialization_ls + ".fmi-ls-manifest.xml";
    xml_file.dump(manifest_filename, manifest);
    ret[manifest_filename] = "extra/" + serialization_ls + "/fmi-ls-manifest.xml";
  }
  // LS-DAE
  if (size(Category::Z) > 0) {
    // Layered standard for DAE
    std::string dae_ls = "org.fmi-standard.fmi-ls-dae";
    // Manifest file for serialized expressions
    XmlNode r;
    r.name = "fmiLayeredStandardManifest";
    r.set_attribute("fmi-ls:fmi-ls-name", dae_ls);
    r.set_attribute("fmi-ls:fmi-ls-version", "");
    r.set_attribute("fmi-ls:fmi-ls-description",
      "Layered standard for DAE support in FMU");
    // Algebraic variables
    XmlNode a;
    a.name = "AlgebraicVariables";
    for (size_t i : indices(Category::Z)) {
      XmlNode v;
      v.name = "AlgebraicVariable";
      v.set_attribute("valueReference",
        static_cast<casadi_int>(variable(i).value_reference));
      a.children.push_back(v);
    }
    r.children.push_back(a);
    // Modified model structure
    r.children.push_back(generate_model_structure(true));
    // Finish manifest file
    XmlNode manifest;
    manifest.children.push_back(r);
    // Export and add to return
    XmlFile xml_file("tinyxml");
    std::string manifest_filename = dae_ls + ".fmi-ls-manifest.xml";
    xml_file.dump(manifest_filename, manifest);
    ret[manifest_filename] = "extra/" + dae_ls + "/fmi-ls-manifest.xml";
  }
  // Return list of files
  return ret;
}

Dict DaeBuilderInternal::compile_fmu(const Dict& files, const Dict& opts) const {
  return FmuInternal::compile_fmu(name_, files, opts);
}

std::string DaeBuilderInternal::pack_fmu(const Dict& files, const Dict& opts) const {
  std::string path = name_ + ".fmu";
  for (auto&& op : opts) {
    if (op.first == "path") {
      path = op.second.to_string();
    } else {
      casadi_error("No such option: " + op.first);
    }
  }
  return FmuInternal::pack_fmu(files, path);
}

std::string DaeBuilderInternal::generate(const std::vector<size_t>& v) {
  std::stringstream ss;
  ss << "{";
  bool first = true;
  for (double e : v) {
    // Separator
    if (!first) ss << ", ";
    first = false;
    // Print element
    ss << e;
  }
  ss << "}";
  return ss.str();
}

std::string DaeBuilderInternal::generate(const std::vector<double>& v) {
  std::stringstream ss;
  ss << "{";
  bool first = true;
  for (double e : v) {
    // Separator
    if (!first) ss << ", ";
    first = false;
    // Print element
    ss << std::scientific << std::setprecision(std::numeric_limits<double>::digits10 + 1) << e;
  }
  ss << "}";
  return ss.str();
}

std::vector<double> DaeBuilderInternal::start_all() const {
  std::vector<double> r;
  for (const Variable* v : variables_) {
    for (double s : v->start) r.push_back(s);
  }
  return r;
}

std::string DaeBuilderInternal::generate_wrapper(const std::string& guid,
    const CodeGenerator& gen) const {
  // Create file
  std::string wrapper_filename = name_ + "_wrap.c";

  auto f_ptr = Filesystem::ofstream_ptr(wrapper_filename);
  std::ostream& f = *f_ptr;
  CodeGenerator::stream_open(f, false);

  // Add includes
  f << "#include <fmi3Functions.h>\n"
    << "#include \"" << name_ << ".h\"\n"
    << "\n";

  // Total number of variables
  f << "#define N_VAR " << n_variables() << "\n";

  // Memory size
  f << "#define SZ_MEM " << n_mem() << "\n";

  // Work vectors sizes
  size_t sz_arg, sz_res, sz_iw, sz_w;
  gen.sz_work(sz_arg, sz_res, sz_iw, sz_w);
  f << "#define SZ_ARG " << sz_arg << "\n"
    << "#define SZ_RES " << sz_res << "\n"
    << "#define SZ_IW " << sz_iw << "\n"
    << "#define SZ_W " << sz_w << "\n";

  // Memory offsets
  f << "const size_t var_offset[N_VAR + 1] = {0";
  size_t mem_ind = 0;
  for (const Variable* v : variables_) {
    mem_ind += v->numel;
    f << ", " << mem_ind;
  }
  f << "};\n\n";

  // Start attributes
  f << "casadi_real start[SZ_MEM] = " << generate(start_all()) << ";\n\n";

  // Differential states
  f << "#define N_X " << size(Category::X) << "\n"
    << "fmi3ValueReference x_vr[N_X] = " << generate(indices(Category::X)) << ";\n"
    << "\n";

  // Algebraic variables
  f << "#define N_Z " << size(Category::Z) << "\n"
    << "fmi3ValueReference z_vr[N_Z] = " << generate(indices(Category::Z)) << ";\n"
    << "\n";

  // Controls
  f << "#define N_U " << size(Category::U) << "\n"
    << "fmi3ValueReference u_vr[N_U] = " << generate(indices(Category::U)) << ";\n"
    << "\n";

  // Parameters
  f << "#define N_P " << size(Category::P) << "\n"
    << "fmi3ValueReference p_vr[N_P] = " << generate(indices(Category::P)) << ";\n"
    << "\n";

  // State derivatives
  std::vector<size_t> xdot;
  for (size_t v : indices(Category::X)) xdot.push_back(variable(v).der);
  f << "fmi3ValueReference xdot_vr[N_X] = " << generate(xdot) << ";\n"
    << "\n";

  // Outputs
  f << "fmi3ValueReference alg_vr[N_Z] = " << generate(indices(Category::ALG)) << ";\n"
    << "\n";

    // Outputs
  f << "#define N_Y " << size(Category::Y) << "\n"
    << "fmi3ValueReference y_vr[N_Y] = " << generate(indices(Category::Y)) << ";\n"
    << "\n";

  // Event indicators
  f << "#define N_ZERO " << size(Category::ZERO) << "\n"
  << "fmi3ValueReference zero_vr[N_ZERO] = " << generate(indices(Category::ZERO)) << ";\n"
  << "\n";

  // Memory structure
  f << CodeGenerator::fmu_helpers(name_);

  // Finalize file
  CodeGenerator::stream_close(f, false);
  return wrapper_filename;
}

Variable& DaeBuilderInternal::read_variable(const XmlNode& node, Attribute* att) {
  try {
    // Qualified name
    std::string qn = qualified_name(node, att);

    return variable(qn);
  } catch (std::exception& e) {
    THROW_ERROR_NODE("read_variable", node, e.what());
    //return {};
  }
}

MX DaeBuilderInternal::read_identifier(const XmlNode& node) {
  Attribute att;  // attribute
  Variable& v = read_variable(node, &att);
  if (att == Attribute::VALUE) {
    return v.v;
  } else if (att == Attribute::START) {
    return v.start;
  } else {
    casadi_error("Cannot read attribute " + to_string(att));
    return MX();
  }
}

MX DaeBuilderInternal::read_expr(const XmlNode& node) {
  try {
    const std::string& fullname = node.name;

    if (fullname == "fun:If") {
      // Expression for condition, if and else
      const XmlNode& cond = node["fun:Condition"];
      const XmlNode& then_stmt = node["fun:Statements"];
      const XmlNode& else_stmt = node["fun:Else"];
      // Only scalar expression implemented
      casadi_assert(cond.size() == 1, "Only one condition in if expression supported");
      casadi_assert(then_stmt.size() == 1, "Only one then statement in if expression supported");
      casadi_assert(else_stmt.size() == 1, "Only one else statement in if expression supported");
      return if_else(read_expr(cond[0]), read_expr(then_stmt[0]), read_expr(else_stmt[0]));
    }

    if (fullname.find("exp:")== std::string::npos) {
      casadi_error("DaeBuilderInternal::read_expr: unknown - expression is supposed to "
                  "start with 'exp:' , got " + fullname);
    }

    // Chop the 'exp:'
    std::string name = fullname.substr(4);

    // The switch below is alphabetical, and can be thus made more efficient,
    // for example by using a switch statement of the first three letters,
    // if it would ever become a bottleneck
    if (name=="Add") {
      return read_expr(node[0]) + read_expr(node[1]);
    } else if (name=="Acos") {
      return acos(read_expr(node[0]));
    } else if (name=="Asin") {
      return asin(read_expr(node[0]));
    } else if (name=="Atan") {
      return atan(read_expr(node[0]));
    } else if (name=="Cos") {
      return cos(read_expr(node[0]));
    } else if (name=="Der") {
      return variable(read_variable(node[0]).der_of).v;
    } else if (name=="Div") {
      return read_expr(node[0]) / read_expr(node[1]);
    } else if (name=="Exp") {
      return exp(read_expr(node[0]));
    } else if (name=="Identifier") {
      return read_identifier(node);
    } else if (name=="IntegerLiteral" || name=="BooleanLiteral") {
      casadi_int val;
      node.get(&val);
      return val;
    } else if (name=="Instant") {
      double val;
      node.get(&val);
      return val;
    } else if (name=="Log") {
      return log(read_expr(node[0]));
    } else if (name=="Not") { // Logical not
      return !read_expr(node[0]);
    } else if (name=="LogLeq") { // Logical less than equal
      return read_expr(node[0]) <= read_expr(node[1]);
    } else if (name=="LogGeq") { // Logical greater than equal
      return read_expr(node[0]) >= read_expr(node[1]);
    } else if (name=="LogLt") { // Logical less than
      return read_expr(node[0]) < read_expr(node[1]);
    } else if (name=="LogGt") { // Logical greater than
      return read_expr(node[0]) > read_expr(node[1]);
    } else if (name=="Max") {
      return fmax(read_expr(node[0]), read_expr(node[1]));
    } else if (name=="Min") {
      return fmin(read_expr(node[0]), read_expr(node[1]));
    } else if (name=="Mul") { // Multiplication
      return read_expr(node[0]) * read_expr(node[1]);
    } else if (name=="Neg") {
      return -read_expr(node[0]);
    } else if (name=="NoEvent") {
      // NOTE: This is a workaround, we assume that whenever NoEvent occurs,
      // what is meant is a switch
      casadi_int n = node.size();

      // Default-expression
      MX ex = read_expr(node[n-1]);

      // Evaluate ifs
      for (casadi_int i=n-3; i>=0; i -= 2) {
        ex = if_else(read_expr(node[i]), read_expr(node[i+1]), ex);
      }

      return ex;
    } else if (name=="Pow") {
      return pow(read_expr(node[0]), read_expr(node[1]));
    } else if (name=="Pre") {
      casadi_warning("Ignoring pre attribute");
      return read_expr(node[0]);
    } else if (name=="RealLiteral") {
      double val;
      node.get(&val);
      return val;
    } else if (name=="Sin") {
      return sin(read_expr(node[0]));
    } else if (name=="Sqrt") {
      return sqrt(read_expr(node[0]));
    } else if (name=="StringLiteral") {
      casadi_error(node.text);
    } else if (name=="Sub") {
      return read_expr(node[0]) - read_expr(node[1]);
    } else if (name=="Tan") {
      return tan(read_expr(node[0]));
    } else if (name=="Time") {
      return var(indices(Category::T).at(0));
    } else if (name=="TimedVariable") {
      return read_variable(node[0]).v;
    } else if (name=="FunctionCall") {
      // Get the name of the function
      std::string fname = qualified_name(node["exp:Name"]);
      casadi_warning("Function call to '" + fname + "' incomplete");
      // Collect the arguments
      const XmlNode& args = node["exp:Arguments"];
      std::vector<MX> farg(args.size());
      for (casadi_int i = 0; i < args.size(); ++i) {
        // Lift input arguments
        Variable& v = new_variable("w_" + str(size(Category::W)));
        // Add to list of variables
        indices(Category::W).push_back(v.index);
        // Set binding expression
        Variable& v_beq = assign(v.name, read_expr(args[i]));
        v.bind = v_beq.index;
        // Add to list of function arguments
        farg[i] = v.v;
      }
      // Return argument (scalar for now)
      Variable& r = new_variable("w_" + str(size(Category::W)));
      // Add to list of variables
      indices(Category::W).push_back(r.index);
      // Return output variable
      return r.v;
    } else if (name=="Array") {
      // Array of arguments
      std::vector<MX> v(node.size());
      for (casadi_int i = 0; i < v.size(); ++i) v[i] = read_expr(node[i]);
      return vertcat(v);
    }

    // throw error if reached this point
    casadi_error("Unknown node: " + name);
  } catch (std::exception& e) {
    THROW_ERROR_NODE("read_expr", node, e.what());
    return {};
  }
}

void DaeBuilderInternal::disp(std::ostream& stream, bool more) const {
  // Assert correctness
  if (more) sanity_check();

  // Print dimensions
  stream << "nt = " << size(Category::T) << ", "
         << "nx = " << size(Category::X) << ", "
         << "nz = " << size(Category::Z) << ", "
         << "nq = " << size(Category::Q) << ", "
         << "ny = " << size(Category::Y) << ", "
         << "np = " << size(Category::P) << ", "
         << "nc = " << size(Category::C) << ", "
         << "nd = " << size(Category::D) << ", "
         << "nw = " << size(Category::W) << ", "
         << "nu = " << size(Category::U);

  // Quick return?
  if (!more) return;
  stream << std::endl;

  // Print the functions
  if (!fun_.empty()) {
    stream << "Functions:" << std::endl;
    for (const Function& f : fun_) {
      stream << "  " << f << std::endl;
    }
  }

  // Print the variables, including outputs
  stream << "Model variables:" << std::endl;
  for (Category cat : {Category::T, Category::C, Category::P, Category::D, Category::X,
      Category::Z, Category::Q, Category::W, Category::U}) {
    if (size(cat) > 0) {
      stream << "  " << to_string(cat) << " = " << var(indices(cat)) << std::endl;
    }
  }

  // All variables that can have dependent variables
  for (Category cat : {Category::C, Category::D, Category::W}) {
    if (size(cat) > 0) {
      stream << "List of " << description(cat) << "s (" << to_string(cat) << "):" << std::endl;
      for (size_t c : indices(cat)) {
        const Variable& v = variable(c);
        stream << "  " << v.name;
        if (v.bind >= 0) stream << " := " << variable(v.bind).v;
        stream << std::endl;
      }
    }
  }

  // Print derivatives
  for (Category cat : {Category::T, Category::X, Category::Q}) {
    if (size(cat) > 0) {
      if (cat == Category::T && indices(cat).front() == 0) continue;  // skip if trivial
      stream << "Time derivatives of " << description(cat) << "s (" << to_string(cat) << "):"
        << std::endl;
      for (size_t k : indices(cat)) {
        const Variable& v = variable(k);
        stream << "  " << v.name << ": " << der(v.v) << std::endl;
      }
    }
  }

  // Outputs
  if (size(Category::Y) > 0) {
    stream << "Outputs (y):" << std::endl;
    for (size_t k : indices(Category::Y)) {
      const Variable& v = variable(k);
      stream << "  " << v.name << ": " << v.v << std::endl;
    }
  }

  if (size(Category::ALG) > 0) {
    stream << "Algebraic equations:" << std::endl;
    for (size_t k : indices(Category::ALG)) {
      stream << "  0 == " << variable(k).v << std::endl;
    }
  }

  if (!init_.empty()) {
    stream << "Initial equations:" << std::endl;
    for (size_t k : init_) {
      const Variable& v = variable(k);
      stream << "  " << v.name;
      if (!v.ieq.is_empty()) stream << " := " << v.ieq;
      stream << std::endl;
    }
  }

  if (!when_.empty()) {
    stream << "When equations:" << std::endl;
    for (auto weq : when_) {
      stream << "  when " << variable(weq.first).v << " < 0 : " << std::endl;
      for (size_t eq : weq.second) {
        auto v = variable(eq).parent;
        stream << "    " << variable(v).name << " := " << variable(eq).v << std::endl;
      }
    }
  }
}

void DaeBuilderInternal::sort(Category cat) {
  casadi_assert(is_acyclic(cat), "Sorting not supported for category " + to_string(cat));
  // Find new order based on interdependencies
  std::vector<MX> v = var(indices(cat)), vdef = outputs(dependent_definition(cat));
  sort_dependent(v, vdef);
  // New order
  std::vector<size_t> new_order;
  for (const MX& e : v) new_order.push_back(find(e.name()));
  std::copy(new_order.begin(), new_order.end(), indices(cat).begin());
}

void DaeBuilderInternal::sort_z(const std::vector<std::string>& z_order) {
  // Make sure lengths agree
  casadi_assert(z_order.size() == size(Category::Z), "Dimension mismatch");
  // Mark existing components in z
  std::vector<bool> old_z(n_variables(), false);
  for (size_t i : indices(Category::Z)) old_z.at(i) = true;
  // New vector of z
  std::vector<size_t> new_z;
  new_z.reserve(z_order.size());
  for (const std::string& s : z_order) {
    size_t i = find(s);
    casadi_assert(old_z.at(i), "Variable \"" + s + "\" is not an algebraic variable.");
    new_z.push_back(i);
  }
  // Success: Update z
  std::copy(new_z.begin(), new_z.end(), indices(Category::Z).begin());
}

std::vector<size_t>& DaeBuilderInternal::indices(Category cat) {
  return indices_.at(static_cast<size_t>(cat));
}

const std::vector<size_t>& DaeBuilderInternal::indices(Category cat) const {
  return const_cast<DaeBuilderInternal*>(this)->indices(cat);
}

void DaeBuilderInternal::reorder(Category cat, const std::vector<size_t>& v) {
  reorder(to_string(cat), indices(cat), v);
}

void DaeBuilderInternal::reorder(const std::string& n, std::vector<size_t>& ind,
    const std::vector<size_t>& v) const {
  // Check if the sizes match
  casadi_assert(ind.size() == v.size(), "Cannot reorder " + n + ": "
    + str(v.size()) + " elements provided for " + str(ind.size()) + " components.");
  // Mark elements to be set
  std::vector<bool> set(n_variables(), false);
  for (size_t i : v) set.at(i) = true;
  // Make sure all elements are present
  for (size_t i : ind) casadi_assert(set.at(i), "Cannot reorder " + n + ": "
    + variable(i).name + " is missing.");
  // Set the new order
  std::copy(v.begin(), v.end(), ind.begin());
}

void DaeBuilderInternal::prune(bool prune_p, bool prune_u) {
  // Function inputs and outputs
  std::vector<MX> f_in, f_out, v;
  std::vector<std::string> f_in_name, f_out_name;
  // Collect all DAE input variables with at least one entry, skip u
  for (Category cat : input_categories()) {
    if (prune_p && cat == Category::P) continue;
    if (prune_u && cat == Category::U) continue;
    v = inputs(cat);
    if (!v.empty()) {
      f_in.push_back(vertcat(v));
      f_in_name.push_back(to_string(cat));
    }
  }
  // Collect all DAE output variables with at least one entry
  for (Category cat : output_categories()) {
    v = outputs(cat);
    if (!v.empty()) {
      f_out.push_back(vertcat(v));
      f_out_name.push_back(to_string(cat));
    }
  }
  // Create a function
  Function f("prune_fcn", f_in, f_out, f_in_name, f_out_name);
  // Mark which variables are free
  std::vector<bool> free_variables(n_variables(), false);
  for (const std::string& s : f.get_free()) {
    auto it = varind_.find(s);
    casadi_assert(it != varind_.end(), "No such variable: \"" + s + "\".");
    free_variables.at(it->second) = true;
  }
  // Prune p
  if (prune_p) {
    size_t np = 0;
    for (size_t i = 0; i < size(Category::P); ++i) {
      if (!free_variables.at(indices(Category::P).at(i))) {
        indices(Category::P).at(np++) = indices(Category::P).at(i);
      }
    }
    indices(Category::P).resize(np);
  }
  // Prune u
  if (prune_u) {
    size_t nu = 0;
    std::vector<size_t>& u = indices(Category::U);
    for (size_t i = 0; i < u.size(); ++i) {
      if (!free_variables.at(u.at(i))) u.at(nu++) = u.at(i);
    }
    u.resize(nu);
  }
}

void DaeBuilderInternal::tear() {
  // Get residual variables, iteration variables
  std::vector<std::string> res, iv, iv_on_hold;
  tearing_variables(&res, &iv, &iv_on_hold);
  // All iteration variables
  std::set<std::string> iv_set;
  for (auto& e : iv) iv_set.insert(e);
  for (auto& e : iv_on_hold) iv_set.insert(e);
  // Remove any (held or not held) iteration variables, equations from z and alg
  size_t sz = 0;
  for (size_t k = 0; k < size(Category::Z); ++k) {
    if (!iv_set.count(variable(Category::Z, k).name)) {
      // Non-iteration variable: Keep
      indices(Category::Z).at(k) = indices(Category::Z).at(sz);
      sz++;
    }
  }
  indices(Category::Z).resize(sz);
  // Remove any (held or not held) iteration variables, equations from u
  sz = 0;
  for (size_t k = 0; k < size(Category::U); ++k) {
    if (!iv_set.count(variable(Category::U, k).name)) {
      // Non-iteration variable: Keep
      indices(Category::U).at(k) = indices(Category::U).at(sz++);
    }
  }
  indices(Category::U).resize(sz);
  // Add algebraic variables
  for (auto& e : iv) indices(Category::Z).push_back(find(e));
  // Add output variables
  for (auto& e : iv_on_hold) indices(Category::U).push_back(find(e));
}

void DaeBuilderInternal::tearing_variables(std::vector<std::string>* res,
    std::vector<std::string>* iv, std::vector<std::string>* iv_on_hold) const {
  // Clear output
  if (res) res->clear();
  if (iv) iv->clear();
  if (iv_on_hold) iv_on_hold->clear();
  // Prefix
  const std::string res_prefix = "res__";
  // Collect hold indices
  std::vector<MX> r_hold, iv_hold;
  // Any hold variable?
  bool any_hold = false;
  // Collect residual variables, iteration variables, expression for hold indices, if any
  for (const Variable* v : variables_) {
    // Residual variables are specified with a "res__" prefix
    if (v->name.rfind(res_prefix, 0) == 0) {
      // Process iteration variable name, names of hold markers
      std::string iv_name, res_hold_name, iv_hold_name;
      // Iteration variable, hold markers are contained in the remainder of the name
      try {
        size_t pos = res_prefix.size();
        // Find the next "__", if any
        size_t end = v->name.find("__", pos);
        if (end == std::string::npos) end = v->name.size();
        // Look up iteration variable
        iv_name = v->name.substr(pos, end - pos);
        // Ensure that the variable exists
        casadi_assert(has(iv_name), "No such variable: " + iv_name);
        // Get hold indices, if any
        if (end != v->name.size()) {
          // Find next "__", read hold index for residual variable
          pos = end + 2;
          end = v->name.find("__", pos);
          if (end == std::string::npos) end = v->name.size();
          res_hold_name = v->name.substr(pos, end - pos);
          // Ensure that the variable exists
          casadi_assert(has(res_hold_name), "No such variable: " + res_hold_name);
          // The remainder of the name contains iv_hold_name
          if (end != v->name.size()) {
            iv_hold_name = v->name.substr(end + 2);
            casadi_assert(has(iv_hold_name), "No such variable: " + iv_hold_name);
          }
        }
      } catch (std::exception& e) {
        // Generate warning
        casadi_warning("Cannot process residual variable: " + v->name + ":" +
                       std::string(e.what()));
        continue;
      }
      // Add residual variable, corresponding hold variable
      if (res_hold_name.empty()) {
        r_hold.push_back(false);
      } else {
        any_hold = true;
        r_hold.push_back(variable(res_hold_name).v);
        casadi_assert(r_hold.back().is_scalar(), "Non-scalar hold variable for " + res_hold_name);
      }
      if (res) res->push_back(v->name);
      // Add iteration variable, corresponding hold variable
      if (iv_hold_name.empty()) {
        iv_hold.push_back(false);
      } else {
        any_hold = true;
        iv_hold.push_back(variable(iv_hold_name).v);
        casadi_assert(iv_hold.back().is_scalar(), "Non-scalar hold variable for " + iv_hold_name);
      }
      if (iv) iv->push_back(iv_name);
    }
  }
  // Evaluate hold variables, if needed
  if (any_hold) {
    try {
      // Code below needs to be refactored
      casadi_error("not implemented");
#if 0
      // Get start attributes for p
      Function startfun_p = attribute_fun("startfun_p", {}, {"start_p"});
      if (startfun_p.has_free()) {
        casadi_error("startfun has free variables: " + str(startfun_p.get_free()));
      }
      DM p0 = startfun_p(std::vector<DM>{}).at(0);
      // Create function to evaluate the hold attributes
      Function holdfun("holdfun", {vertcat(var(p_))},
        {vertcat(r_hold), vertcat(iv_hold)}, {"p"}, {"r_hold", "iv_hold"});
      if (holdfun.has_free()) {
        casadi_error("holdfun has free variables: " + str(holdfun.get_free()));
      }
      // Evaluate holdfun to get hold attributes
      std::vector<DM> hold0 = holdfun(std::vector<DM>{p0});
      std::vector<double> r_hold0 = hold0.at(0).nonzeros();
      std::vector<double> iv_hold0 = hold0.at(1).nonzeros();
      casadi_assert_dev(r_hold0.size() == res->size());
      casadi_assert_dev(iv_hold0.size() == iv->size());
      // Remove hold variables from residual variables
      size_t sz = 0;
      if (res) {
        for (size_t k = 0; k < res->size(); ++k) {
          if (!static_cast<bool>(r_hold0.at(k))) {
            res->at(sz++) = res->at(k);
          }
        }
        res->resize(sz);
      }
      // Remove hold variables from iteration variables
      sz = 0;
      for (size_t k = 0; k < iv->size(); ++k) {
        if (!static_cast<bool>(iv_hold0.at(k))) {
          if (iv) iv->at(sz++) = iv->at(k);
        } else {
          if (iv_on_hold) iv_on_hold->push_back(iv->at(k));
        }
      }
      if (iv) iv->resize(sz);
#endif
    } catch (std::exception& e) {
      // Warning instead of error
      casadi_warning("Failed to evaluate hold variables: " + std::string(e.what()));
    }
  }
}

bool DaeBuilderInternal::has(const std::string& name) const {
  return varind_.find(name) != varind_.end();
}

std::vector<std::string> DaeBuilderInternal::all() const {
  std::vector<std::string> r;
  r.reserve(n_variables());
  for (const Variable* v : variables_) r.push_back(v->name);
  return r;
}

std::vector<std::string> DaeBuilderInternal::all(Category cat) const {
  return name(indices(cat));
}

size_t DaeBuilderInternal::n_mem() const {
  size_t n = 0;
  for (const Variable* v : variables_) n += v->numel;
  return n;
}

Variable& DaeBuilderInternal::new_variable(const std::string& name,
    const std::vector<casadi_int>& dimension, const MX& expr) {
  // Name check
  casadi_assert(!name.empty(), "Name is empty string");
  // Try to find the component
  casadi_assert(!has(name), "Variable \"" + name + "\" already exists.");
  // Index of the variable
  size_t ind = n_variables();
  // Add to the map of all variables
  varind_[name] = ind;
  variables_.push_back(new Variable(ind, name, dimension, expr));
  // Clear cache
  clear_cache_ = true;
  // Return reference to new variable
  return *variables_.back();
}

void DaeBuilderInternal::sanity_check() const {
  // Time
  if (size(Category::T) > 0) {
    casadi_assert(size(Category::T) == 1, "At most one time variable allowed");
    casadi_assert(variable(Category::T, 0).v.is_scalar(), "Non-scalar time t");
  }
}

std::string DaeBuilderInternal::qualified_name(const XmlNode& nn, Attribute* att) {
  // std::stringstream to assemble name
  std::stringstream qn;
  bool first_part = true;
  if (att) *att = Attribute::VALUE;  // value attribute by default

  // Loop over name parts
  for (casadi_int i=0; i<nn.size(); ++i) {
    // Get the name part
    std::string np = nn[i].attribute<std::string>("name");

    // Check if an attribute
    if (np == "$START") {
      if (att) {
        *att = Attribute::START;
      } else {
        casadi_error("Ignoring attribute " + np);
      }
      continue;
    } else if (np == "$PRE") {
      casadi_warning("$PRE attribute has not been implemented, ignoring");
      continue;
    }

    // Add the name part to the variable name
    if (!first_part) qn << ".";
    qn << np;

    // Get the index, if any
    if (nn[i].size()>0) {
      casadi_int ind;
      nn[i]["exp:ArraySubscripts"]["exp:IndexExpression"]["exp:IntegerLiteral"].get(&ind);
      qn << "[" << ind << "]";
    }

    // Dot prefix if a additional parts
    first_part = false;
  }

  // Return the name
  return qn.str();
}

const MX& DaeBuilderInternal::var(const std::string& name) const {
  return variable(name).v;
}

MX DaeBuilderInternal::der(const MX& var) const {
  return const_cast<DaeBuilderInternal*>(this)->der(var, false);
}

MX DaeBuilderInternal::der(const MX& var, bool may_allocate) {
  // Must be a vector
  casadi_assert(var.is_column(), "Input expression must be a vector");
  // Quick return if symbolic variable
  if (var.is_symbolic()) return get_der(find(var), may_allocate);
  // If a vertical concatenation
  if (var.is_valid_input()) {
    // Differentiate each primitive
    auto var_split = var.primitives();
    for (MX& s : var_split) s = der(s, may_allocate);
    // Return the concatenation
    return var.join_primitives(var_split);
  }
  // Handle general case: Get dependent symbolic primitives
  std::vector<MX> dep = symvar(var);
  // Get derivatives of dependent symbolic primitives
  std::vector<MX> dep_der;
  for (size_t ind : find(dep)) dep_der.push_back(get_der(ind, may_allocate));
  // Forward directional derivative to get time derivative:
  // dot(var) = d_var/d_dep * dot(dep)
  std::vector<std::vector<MX>> r = {dep_der};
  r = forward(std::vector<MX>{var}, dep, r);
  casadi_assert_dev(r.size() == 1);
  return vertcat(r.at(0));
}

std::string DaeBuilderInternal::unique_name(const std::string& prefix,
    bool allow_no_prefix) const {
  // Check if the variable exists without any prefix
  if (allow_no_prefix && !has(prefix)) return prefix;
  // Find the first available index
  size_t i = 0;
  while (has(prefix + str(i))) i++;
  // Return the unique name
  return prefix + str(i);
}

void DaeBuilderInternal::eliminate(Category cat) {
  // Eliminate quadratures
  if (cat == Category::Q) {
    for (size_t q : indices(cat)) set_category(q, Category::X);
    return;
  }

  // Assume dependent variable (c, d, w)
  casadi_assert(is_acyclic(cat), "Elimination not supported for category " + to_string(cat));

  // Quick return if no dependent variables
  if (size(cat) == 0) return;
  // Clear cache after this
  clear_cache_ = true;
  // Ensure variables are sorted
  sort(cat);
  // Expressions where the variables are also being used
  std::vector<MX> ex;
  for (const Variable* v : variables_) {
    if (!v->v.is_constant()) ex.push_back(v->v);
  }
  // Perform elimination
  std::vector<size_t> ind = indices(cat);
  std::vector<MX> v = var(ind);
  std::vector<MX> vdef = outputs(dependent_definition(cat));
  substitute_inplace(v, vdef, ex);
  // Replace binding equations
  auto it = ex.begin();
  for (Variable* v : variables_) {
    if (!v->v.is_constant()) v->v = *it++;
  }
  // Consistency check
  casadi_assert_dev(it == ex.end());
  // Reclassify as calculated variables
  for (size_t k : ind) {
    categorize(variable(k).index, Category::CALCULATED);
  }
}

void DaeBuilderInternal::lift(bool lift_shared, bool lift_calls) {
  // Not tested if w is non-empty before
  if (size(Category::W) > 0) casadi_warning("'w' already has entries");
  // Expressions where the variables are also being used
  std::vector<MX> ex;
  for (size_t v : indices(Category::X)) ex.push_back(variable(variable(variable(v).der).bind).v);
  for (size_t v : indices(Category::Q)) ex.push_back(variable(variable(variable(v).der).bind).v);
  for (size_t v : indices(Category::ALG)) ex.push_back(variable(v).v);
  // Lift expressions
  std::vector<MX> new_w, new_wdef;
  Dict opts{{"lift_shared", lift_shared}, {"lift_calls", lift_calls},
    {"prefix", "w_"}, {"suffix", ""}, {"offset", static_cast<casadi_int>(size(Category::W))}};
  extract(ex, new_w, new_wdef, opts);
  // Register as dependent variables
  for (size_t i = 0; i < new_w.size(); ++i) {
    Variable& v = new_variable(new_w.at(i).name());
    v.v = new_w.at(i);
    Variable& v_beq = assign(v.name, new_wdef.at(i));
    v.bind = v_beq.index;
    indices(Category::W).push_back(v.index);
  }
  // Get expressions
  auto it = ex.begin();
  for (size_t v : indices(Category::X)) variable(variable(variable(v).der).bind).v = *it++;
  for (size_t v : indices(Category::Q)) variable(variable(variable(v).der).bind).v = *it++;
  for (size_t v : indices(Category::ALG)) variable(v).v = *it++;
  // Consistency check
  casadi_assert_dev(it == ex.end());
}

Category input_category(Category cat) {
  switch (cat) {
    case Category::ODE: return Category::X;
    case Category::QUAD: return Category::Q;
    case Category::DDEF: return Category::D;
    case Category::WDEF: return Category::W;
    default: break;
  }
  casadi_error("No input category for " + to_string(cat));
}

std::vector<MX> DaeBuilderInternal::inputs(Category ind) const {
  // Operation only permitted for input categories
  casadi_assert(is_input_category(ind),
    to_string(ind) + " is not an input category");
  // Get the expressions
  return var(indices(ind));
}

std::vector<MX> DaeBuilderInternal::inputs(const std::vector<Category>& ind) const {
  std::vector<MX> ret(ind.size());
  for (casadi_int i=0; i<ind.size(); ++i) {
    ret[i] = vertcat(inputs(ind[i]));
  }
  return ret;
}

std::vector<MX> DaeBuilderInternal::outputs(Category ind) const {
  // If defined by index set
  switch (ind) {
    case Category::Y:  // fall-through
    case Category::ZERO:  // fall-through
    case Category::ALG:
      return var(indices(ind));
    default: break;
  }
  // Otherwise: Defined by corresponding input category
  Category cat = input_category(ind);

  // Return object
  std::vector<MX> ret;
  ret.reserve(size(cat));
  // Handle different categories
  switch (ind) {
    case Category::ODE:  // fall-through
    case Category::QUAD:
      // Differential state
      for (size_t v : indices(cat)) {
        const Variable& x = variable(v);
        if (x.der >= 0) {
          // Derivative variable: its binding equation, or the variable itself, an algebraic
          // variable of a residual form (explicit_equations false)
          const Variable& xdot = variable(x.der);
          ret.push_back(xdot.has_beq() ? variable(xdot.bind).v : xdot.v);
        } else if (x.variability == Variability::DISCRETE) {
          // Discrete variable - derivative is zero
          ret.push_back(MX::zeros(x.v.sparsity()));
        } else {
          // Missing ODE?
          casadi_error("Missing derivative for " + str(x.name));
        }
      }
      break;
    case Category::DDEF:  // fall-through
    case Category::WDEF:
      // Defined by binding expression
      for (size_t d : indices(cat)) ret.push_back(variable(variable(d).bind).v);
      break;
    default: break;
  }
  return ret;
}

std::vector<MX> DaeBuilderInternal::outputs(const std::vector<Category>& ind) const {
  std::vector<MX> ret(ind.size());
  for (casadi_int i=0; i<ind.size(); ++i) {
    ret[i] = vertcat(outputs(ind[i]));
  }
  return ret;
}

void DaeBuilderInternal::add_lc(const std::string& name, const std::vector<std::string>& f_out) {
  // Make sure object valid
  sanity_check();

  // Make sure name is valid
  casadi_assert(!name.empty(), "DaeBuilderInternal::add_lc: \"name\" is empty");
  for (std::string::const_iterator i=name.begin(); i!=name.end(); ++i) {
    casadi_assert(isalnum(*i),
                          "DaeBuilderInternal::add_lc: \"name\" must be alphanumeric");
  }

  // Consistency checks
  casadi_assert(!f_out.empty(), "DaeBuilderInternal::add_lc: Linear combination is empty");
  std::vector<bool> in_use(enum_traits<Category>::n_enum, false);
  for (casadi_int i=0; i < f_out.size(); ++i) {
    auto oind = static_cast<size_t>(to_enum<Category>(f_out[i]));
    casadi_assert(!in_use[oind], "DaeBuilderInternal::add_lc: Duplicate expression " + f_out[i]);
    in_use[oind] = true;
  }

  std::vector<std::string>& ret1 = lc_[name];
  if (!ret1.empty()) casadi_warning("DaeBuilderInternal::add_lc: Overwriting " << name);
  ret1 = f_out;
}

Function DaeBuilderInternal::create(const std::string& fname,
    const std::vector<std::string>& s_in,
    const std::vector<std::string>& s_out, const Dict& opts, bool sx, bool lifted_calls) const {
  // Are there any '_' in the names?
  bool with_underscore = false;
  for (const auto *s_io : {&s_in, &s_out}) {
    for (const std::string& s : *s_io) {
      with_underscore = with_underscore || std::count(s.begin(), s.end(), '_');
    }
  }
  // Model equations in DLL
  if (!symbolic_) {
    // Cannot lift calls in an FMU
    casadi_assert(!lifted_calls, "Lifting requires a symbolic representation");
    // Cannot convert to SX
    casadi_assert(!sx, "SX expansion requires a symbolic representation");
    // Redirect to FmuFunction creation
    return fmu_fun(fname, s_in, s_out, opts);
  }
  // Replace '_' with ':', if needed
  if (with_underscore) {
    std::vector<std::string> s_in_mod(s_in), s_out_mod(s_out);
    for (auto *s_io : {&s_in_mod, &s_out_mod}) {
      for (std::string& s : *s_io) std::replace(s.begin(), s.end(), '_', ':');
    }
    // Recursive call
    return create(fname, s_in_mod, s_out_mod, opts, sx, lifted_calls);
  }
  // Check if dependent variables are given and needed
  bool elim_w = false;
  if (size(Category::W) > 0) {
    // Dependent variables exists, eliminate unless v is given
    elim_w = true;
    for (const std::string& s : s_in) {
      if (s == "w") {
        // Dependent variables are given
        elim_w = false;
        break;
      }
    }
  }
  // Are lifted calls really needed?
  if (lifted_calls) {
    // Consistency check
    casadi_assert(!elim_w, "Lifted calls cannot be used if dependent variables are eliminated");
    // Only lift calls if really needed
    lifted_calls = false;
    for (const MX& vdef_comp : outputs(Category::WDEF)) {
      if (vdef_comp.is_output()) {
        // There are indeed function calls present
        lifted_calls = true;
        break;
      }
    }
  }
  // Call factory without lifted calls
  std::string fname_nocalls = lifted_calls ? fname + "_nocalls" : fname;
  Function ret = oracle(sx, elim_w, lifted_calls).factory(fname_nocalls, s_in, s_out, lc_);
  // If no lifted calls, done
  if (!lifted_calls) return ret;
  // MX expressions for ret without lifted calls
  std::vector<MX> ret_in = ret.mx_in();
  std::vector<MX> ret_out = ret(ret_in);
  // Offsets in v
  std::vector<casadi_int> h_offsets = offset(var(indices(Category::W)));
  // Split "w", "lam_wdef" into components
  std::vector<MX> v_in, lam_vdef_in;
  for (size_t i = 0; i < s_in.size(); ++i) {
    if (ret.name_in(i) == "w") {
      v_in = vertsplit(ret_in[i], h_offsets);
    } else if (ret.name_in(i) == "lam_wdef") {
      lam_vdef_in = vertsplit(ret_in[i], h_offsets);
    }
  }
  // Map dependent variables into index in vector
  std::map<MXNode*, size_t> v_map;
  for (size_t i = 0; i < size(Category::W); ++i) {
    v_map[var(Category::W, i).get()] = i;
  }
  // Definitions of w
  std::vector<MX> wdef = outputs(Category::WDEF);
  // Collect all the call nodes
  std::map<MXNode*, CallIO> call_nodes;
  for (size_t vdefind = 0; vdefind < wdef.size(); ++vdefind) {
    // Current element handled
    const MX& vdefref = wdef.at(vdefind);
    // Handle function call nodes
    if (vdefref.is_output()) {
      // Get function call node
      MX c = vdefref.dep(0);
      // Find the corresponding call node in the map
      auto call_it = call_nodes.find(c.get());
      // If first time this call node is encountered
      if (call_it == call_nodes.end()) {
        // Create new CallIO struct
        CallIO cio;
        // Save function instance
        cio.f = c.which_function();
        // Expressions for function call inputs
        cio.v.resize(c.n_dep(), -1);
        cio.arg.resize(cio.v.size());
        for (casadi_int i = 0; i < cio.v.size(); ++i) {
          if (c.dep(i).is_constant()) {
            cio.arg.at(i) = c.dep(i);
          } else {
            size_t v_ind = v_map.at(c.dep(i).get());
            cio.v.at(i) = v_ind;
            cio.arg.at(i) = v_in.at(v_ind);
          }
        }
        // Allocate memory for function call outputs
        cio.vdef.resize(c.n_out(), -1);
        cio.res.resize(cio.vdef.size());
        // Allocate memory for adjoint seeds, if any
        if (!lam_vdef_in.empty()) cio.adj1_arg.resize(c.n_out());
        // Save to map and update iterator
        call_it = call_nodes.insert(std::make_pair(c.get(), cio)).first;
      }
      // Which output of the function are we calculating?
      casadi_int oind = vdefref.which_output();
      // Save output expression to structure
      call_it->second.vdef.at(oind) = vdefind;
      call_it->second.res.at(oind) = v_in.at(vdefind);
      // Save adjoint seed to structure, if any
      if (!lam_vdef_in.empty()) call_it->second.adj1_arg.at(oind) = lam_vdef_in.at(vdefind);
    }
  }
  // Additional term in jac_vdef_v
  for (size_t i = 0; i < ret_out.size(); ++i) {
    if (ret.name_out(i) == "jac_wdef_w") {
      ret_out.at(i) += jac_vdef_v_from_calls(call_nodes, h_offsets);
    }
  }
  // Additional term in hess_?_v_v where ? is any linear combination containing vdef
  MX extra_hess_v_v;  // same for all linear combinations, if multiple
  for (auto&& e : lc_) {
    // Find out of vdef is part of the linear combination
    bool has_vdef = false;
    for (const std::string& r : e.second) {
      if (r == "wdef") {
        has_vdef = true;
        break;
      }
    }
    // Skip if linear combination does not depend on vdef
    if (!has_vdef) continue;
    // Search for matching function outputs
    for (size_t i = 0; i < ret_out.size(); ++i) {
      if (ret.name_out(i) == "hess_" + e.first + "_w_w") {
        // Calculate contribution to hess_?_v_v
        if (extra_hess_v_v.is_empty())
          extra_hess_v_v = hess_v_v_from_calls(call_nodes, h_offsets);
        // Add contribution to output
        ret_out.at(i) += extra_hess_v_v;
      }
    }
  }
  // Assemble modified return function and return
  ret = Function(fname, ret_in, ret_out, ret.name_in(), ret.name_out());
  return ret;
}

MX DaeBuilderInternal::jac_vdef_v_from_calls(std::map<MXNode*, CallIO>& call_nodes,
    const std::vector<casadi_int>& h_offsets) const {
  // Calculate all Jacobian expressions
  for (auto call_it = call_nodes.begin(); call_it != call_nodes.end(); ++call_it) {
    call_it->second.calc_jac();
  }
  // Row offsets in jac_vdef_v
  casadi_int voffset_begin = 0, voffset_end = 0, voffset_last = 0;
  // Vertical and horizontal slices of jac_vdef_v
  std::vector<MX> vblocks, hblocks;
  // All blocks for this block row
  std::map<size_t, MX> jac_brow;
  // Definitions of w
  std::vector<MX> wdef = outputs(Category::WDEF);
  // Collect all Jacobian blocks
  for (size_t vdefind = 0; vdefind < wdef.size(); ++vdefind) {
    // Current element handled
    const MX& vdefref = wdef.at(vdefind);
    // Update vertical offset
    voffset_begin = voffset_end;
    voffset_end += vdefref.numel();
    // Handle function call nodes
    if (vdefref.is_output()) {
      // Which output of the function are we calculating?
      casadi_int oind = vdefref.which_output();
      // Get function call node
      MX c = vdefref.dep(0);
      // Find data about inputs and outputs
      auto call_it = call_nodes.find(c.get());
      casadi_assert_dev(call_it != call_nodes.end());
      // Collect all blocks for this block row
      jac_brow.clear();
      for (casadi_int iind = 0; iind < call_it->second.arg.size(); ++iind) {
        size_t vind = call_it->second.v.at(iind);
        if (vind != size_t(-1)) {
          jac_brow[vind] = call_it->second.jac(oind, iind);
        }
      }
      // Add empty rows to vblocks, if any
      if (voffset_last != voffset_begin) {
        vblocks.push_back(MX(voffset_begin - voffset_last, h_offsets.back()));
      }
      // Collect horizontal blocks
      hblocks.clear();
      casadi_int hoffset = 0;
      for (auto e : jac_brow) {
        // Add empty block before Jacobian block, if needed
        if (hoffset < h_offsets.at(e.first))
          hblocks.push_back(MX(vdefref.numel(), h_offsets.at(e.first) - hoffset));
        // Add Jacobian block
        hblocks.push_back(e.second);
        // Update offsets
        hoffset = h_offsets.at(e.first + 1);
      }
      // Add trailing empty block, if needed
      if (hoffset < h_offsets.back())
        hblocks.push_back(MX(vdefref.numel(), h_offsets.back() - hoffset));
      // Add new block row to vblocks
      vblocks.push_back(horzcat(hblocks));
      // Keep track of the offset handled in jac_brow
      voffset_last = voffset_end;
    }
  }
  // Add empty trailing row to vblocks, if any
  if (voffset_last != voffset_end) {
    vblocks.push_back(MX(voffset_end - voffset_last, h_offsets.back()));
  }
  // Return additional term in jac_vdef_v
  return vertcat(vblocks);
}

MX DaeBuilderInternal::hess_v_v_from_calls(std::map<MXNode*, CallIO>& call_nodes,
    const std::vector<casadi_int>& h_offsets) const {
  // Calculate all Hessian expressions
  for (auto&& call_ref : call_nodes) call_ref.second.calc_hess();
  // Row offsets in hess_v_v
  casadi_int voffset_begin = 0, voffset_end = 0, voffset_last = 0;
  // Vertical and horizontal slices of hess_v_v
  std::vector<MX> vblocks, hblocks;
  // All blocks for a block row
  std::map<size_t, MX> hess_brow;
  // Loop over block rows
  for (size_t vind1 = 0; vind1 < size(Category::W); ++vind1) {
    // Current element handled
    const MX& vref = var(Category::W, vind1);
    // Update vertical offset
    voffset_begin = voffset_end;
    voffset_end += vref.numel();
    // Collect all blocks for this block row
    hess_brow.clear();
    for (auto&& call_ref : call_nodes) {
      // Locate the specific index
      for (size_t iind1 = 0; iind1 < call_ref.second.v.size(); ++iind1) {
        if (call_ref.second.v.at(iind1) == vind1) {
          // Add contribution to block row
          for (size_t iind2 = 0; iind2 < call_ref.second.v.size(); ++iind2) {
            // Corresponding index in v
            size_t vind2 = call_ref.second.v[iind2];
            if (vind2 == size_t(-1)) continue;
            // Hessian contribution
            MX H_contr = call_ref.second.hess(iind1, iind2);
            // Insert new block or add to existing one
            auto it = hess_brow.find(vind2);
            if (it != hess_brow.end()) {
              it->second += H_contr;
            } else {
              hess_brow[vind2] = H_contr;
            }
          }
          // An index can only appear once
          break;
        }
      }
    }
    // If no blocks, skip row
    if (hess_brow.empty()) continue;
    // Add empty rows to vblocks, if any
    if (voffset_last != voffset_begin) {
      vblocks.push_back(MX(voffset_begin - voffset_last, h_offsets.back()));
    }
    // Collect horizontal blocks
    hblocks.clear();
    casadi_int hoffset = 0;
    for (auto e : hess_brow) {
      // Add empty block before Jacobian block, if needed
      if (hoffset < h_offsets.at(e.first))
        hblocks.push_back(MX(vref.numel(), h_offsets.at(e.first) - hoffset));
      // Add Jacobian block
      hblocks.push_back(e.second);
      // Update offsets
      hoffset = h_offsets.at(e.first + 1);
    }
    // Add trailing empty block, if needed
    if (hoffset < h_offsets.back())
      hblocks.push_back(MX(vref.numel(), h_offsets.back() - hoffset));
    // Add new block row to vblocks
    vblocks.push_back(horzcat(hblocks));
    // Keep track of the offset handled in jac_brow
    voffset_last = voffset_end;
  }
  // Add empty trailing row to vblocks, if any
  if (voffset_last != voffset_end) {
    vblocks.push_back(MX(voffset_end - voffset_last, h_offsets.back()));
  }
  // Return additional term in jac_vdef_v
  return vertcat(vblocks);
}

void DaeBuilderInternal::clear_cache() const {
  for (bool sx : {false, true}) {
    for (bool elim_w : {false, true}) {
      for (bool lifted_calls : {false, true}) {
        Function& fref = oracle_[sx][elim_w][lifted_calls];
        if (!fref.is_null()) fref = Function();
      }
    }
  }
  clear_cache_ = false;
}

const Function& DaeBuilderInternal::oracle(bool sx, bool elim_w, bool lifted_calls) const {
  casadi_assert(symbolic_, "DaeBuilder oracle only available if symbolic representation");

  // Clear cache now, if necessary
  if (clear_cache_) clear_cache();
  // Create an MX oracle, if needed
  if (oracle_[false][elim_w][lifted_calls].is_null()) {
    // Oracle function inputs and outputs
    std::vector<MX> f_in, f_out, v;
    std::vector<std::string> f_in_name, f_out_name;
    // Index for wdef
    casadi_int wdef_ind = -1;
    // Options consistency check
    casadi_assert(!(elim_w && lifted_calls), "Incompatible options");
    // Do we need to substitute out v
    bool subst_v = false;
    // Do we need to substitute out c
    bool subst_c = false;
    // Collect all DAE input variables
    for (Category cat : input_categories()) {
      v = inputs(cat);
      if (elim_w && cat == Category::W) {
        if (!v.empty()) subst_v = true;
      } else if (cat == Category::C) {
        if (!v.empty()) subst_c = true;
      } else {
        if (v.empty()) {
          f_in.push_back(MX(0, 1));
        } else {
          f_in.push_back(vertcat(v));
        }
        f_in_name.push_back(to_string(cat));
      }
    }

    // Collect all DAE output variables
    for (Category cat : output_categories()) {
      f_out_name.push_back(to_string(cat));
      v = outputs(cat);
      if (v.empty()) {
        f_out.push_back(MX(0, 1));
      } else {
        if (cat == Category::WDEF) wdef_ind = f_out.size();
        f_out.push_back(vertcat(v));
      }
    }
    // Eliminate v from inputs
    if (subst_v) {
      // Dependent variable definitions
      std::vector<MX> wdef = outputs(Category::WDEF);
      // Perform in-place substitution
      substitute_inplace(var(Category::W), wdef, f_out, false);
    } else if (lifted_calls && wdef_ind >= 0) {
      // Dependent variable definitions
      std::vector<MX> wdef = outputs(Category::WDEF);
      // Remove references to call nodes
      for (MX& wdefref : wdef) {
        if (wdefref.is_output()) wdefref = MX::zeros(wdefref.sparsity());
      }
      // Save to oracle outputs
      f_out.at(wdef_ind) = vertcat(wdef);
    }
    // Substitute out c from output expressions
    if (subst_c) {
      // Expression for c and corresponding definition
      auto c = var(Category::C);
      std::vector<casadi::MX> cdef;
      for (size_t i = 0; i < c.size(); ++i) {
        cdef.push_back(variable(Category::C, i).value);
      }
      // Substitute out
      f_out = substitute(f_out, c, cdef);
    }

    // Create oracle
    oracle_[false][elim_w][lifted_calls]
      = Function("mx_oracle", f_in, f_out, f_in_name, f_out_name);
  }
  // Return MX oracle, if requested
  if (!sx) return oracle_[false][elim_w][lifted_calls];
  // Create SX oracle, if needed
  Function& sx_oracle = oracle_[true][elim_w][lifted_calls];
  if (sx_oracle.is_null()) sx_oracle = oracle_[false][elim_w][lifted_calls].expand("sx_oracle");
  // Return SX oracle reference
  return sx_oracle;
}

void DaeBuilderInternal::CallIO::calc_jac() {
  // Consistency checks
  for (casadi_int i = 0; i < this->f.n_in(); ++i) {
    casadi_assert(this->f.size_in(i) == this->arg.at(i).size(), "Call input not provided");
  }
  for (casadi_int i = 0; i < this->f.n_out(); ++i) {
    casadi_assert(this->f.size_out(i) == this->res.at(i).size(), "Call output not provided");
  }
  // Get/generate the (cached) Jacobian function
  // casadi_message("Retrieving the Jacobian of " + str(this->f));
  this->J = this->f.jacobian();
  // casadi_message("Retrieving the Jacobian of " + str(this->f) + " done");
  // Input expressions for the call to J
  std::vector<MX> call_in = this->arg;
  call_in.insert(call_in.end(), this->res.begin(), this->res.end());
  // Create expressions for Jacobian blocks and save to struct
  this->jac_res = this->J(call_in);
}

void DaeBuilderInternal::CallIO::calc_grad() {
  // Consistency checks
  for (casadi_int i = 0; i < this->f.n_in(); ++i) {
    casadi_assert(this->f.size_in(i) == this->arg.at(i).size(), "Call input not provided");
  }
  casadi_assert(this->adj1_arg.size() == this->res.size(), "Input 'lam_vdef' not provided");
  for (casadi_int i = 0; i < this->f.n_out(); ++i) {
    casadi_assert(this->f.size_out(i) == this->res.at(i).size(), "Call output not provided");
    casadi_assert(this->adj1_arg.at(i).size() == this->res.at(i).size(),
      "Call adjoint seed not provided");
  }
  // We should make use of the Jacobian blocks here, if available
  if (!this->jac_res.empty())
    casadi_warning("Jacobian blocks currently not reused for gradient calculation");
  // Get/generate the (cached) adjoint function
  // casadi_message("Retrieving the gradient of " + str(this->f));
  this->adj1_f = this->f.reverse(1);
  // casadi_message("Retrieving the gradient of " + str(this->f) + " done");
  // Input expressions for the call to adj1_f
  std::vector<MX> call_in = this->arg;
  call_in.insert(call_in.end(), this->res.begin(), this->res.end());
  call_in.insert(call_in.end(), this->adj1_arg.begin(), this->adj1_arg.end());
  // Create expressions for adjoint sweep and save to struct
  this->adj1_res = this->adj1_f(call_in);
}

void DaeBuilderInternal::CallIO::calc_hess() {
  // Calculate gradient, if needed
  if (this->adj1_f.is_null()) calc_grad();
  // Get/generate the (cached) Hessian function
  // casadi_message("Retrieving the Hessian of " + str(this->f));
  this->H = this->adj1_f.jacobian();
  // casadi_message("Retrieving the Hessian of " + str(this->f) + " done");
  // Input expressions for the call to H
  std::vector<MX> call_in = this->arg;
  call_in.insert(call_in.end(), this->res.begin(), this->res.end());
  call_in.insert(call_in.end(), this->adj1_arg.begin(), this->adj1_arg.end());
  call_in.insert(call_in.end(), this->adj1_res.begin(), this->adj1_res.end());
  // Create expressions for Hessian blocks and save to struct
  this->hess_res = this->H(call_in);
}

const MX& DaeBuilderInternal::CallIO::jac(casadi_int oind, casadi_int iind) const {
  // Flat index
  casadi_int ind = iind + oind * this->arg.size();
  // Return reference
  return this->jac_res.at(ind);
}

const MX& DaeBuilderInternal::CallIO::hess(casadi_int iind1, casadi_int iind2) const {
  // Flat index
  casadi_int ind = iind1 + iind1 * this->adj1_arg.size();
  // Return reference
  return this->hess_res.at(ind);
}

void DaeBuilderInternal::sort_dependent(std::vector<MX>& v, std::vector<MX>& vdef) {
  // Form function to evaluate dependent variables
  Function vfcn("vfcn", {vertcat(v)}, {vertcat(vdef)}, {"v"}, {"vdef"},
    Dict{{"allow_free", true}});
  // Is any variable vector-valued?
  bool any_vector_valued = false;
  for (const MX& v_i : v) {
    casadi_assert(!v_i.is_empty(), "Cannot have zero-dimension dependent variables");
    if (!v_i.is_scalar()) {
      any_vector_valued = true;
      break;
    }
  }
  // If vector-valued variables exists, collapse them
  if (any_vector_valued) {
    // New v corresponding to one scalar input per v argument
    std::vector<MX> vfcn_in(v), vfcn_arg(v);
    for (size_t i = 0; i < v.size(); ++i) {
      if (!v.at(i).is_scalar()) {
        vfcn_in.at(i) = MX::sym(v.at(i).name());
        vfcn_arg.at(i) = repmat(vfcn_in.at(i), v.at(i).size1());
      }
    }
    // Wrap vfcn
    std::vector<MX> vfcn_out = vfcn(vertcat(vfcn_arg));
    vfcn_out = vertsplit(vfcn_out.at(0), offset(v));
    // Collapse vector-valued outputs
    for (size_t i = 0; i < v.size(); ++i) {
      if (!v.at(i).is_scalar()) {
        vfcn_out.at(i) = dot(vfcn_out.at(i), vfcn_out.at(i));
      }
    }
    // Recreate vfcn with smaller dimensions
    vfcn = Function(vfcn.name(), {vertcat(vfcn_in)}, {vertcat(vfcn_out)},
      vfcn.name_in(), vfcn.name_out(), {{"allow_free", true}});
  }
  // Calculate sparsity pattern of dvdef/dv
  Sparsity Jv = vfcn.jac_sparsity(0, 0);
  // Add diagonal (equation is v-vdef = 0)
  Jv = Jv + Sparsity::diag(Jv.size1());
  // If lower triangular, nothing to do
  if (Jv.is_triu()) return;
  // Perform a Dulmage-Mendelsohn decomposition
  std::vector<casadi_int> rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock;
  (void)Jv.btf(rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock);
  // Reorder the variables
  std::vector<MX> tmp(v.size());
  for (size_t k = 0; k < v.size(); ++k) tmp[k] = v.at(colperm.at(k));
  std::copy(tmp.begin(), tmp.end(), v.begin());
  // Reorder the equations
  for (size_t k = 0; k < v.size(); ++k) tmp[k] = vdef.at(rowperm.at(k));
  std::copy(tmp.begin(), tmp.end(), vdef.begin());
}

Function DaeBuilderInternal::dependent_fun(const std::string& fname,
    const std::vector<std::string>& s_in,
    const std::vector<std::string>& s_out) const {
  // Are we calculating d and/or w
  bool calc_d = false, calc_w = false;
  // Convert outputs to enums
  std::vector<Category> v_out;
  v_out.reserve(v_out.size());
  for (const std::string& s : s_out) {
    Category e = to_enum<Category>(s);
    if (e == Category::D) {
      calc_d = true;
    } else if (e == Category::W) {
      calc_w = true;
    } else {
      casadi_error("Can only calculate d and/or w");
    }
    v_out.push_back(e);
  }
  // Consistency check
  casadi_assert(calc_d || calc_w, "Nothing to calculate");
  // Convert inputs to enums
  std::vector<Category> v_in;
  v_in.reserve(v_in.size());
  for (const std::string& s : s_in) {
    Category e = to_enum<Category>(s);
    if (calc_d && e == Category::D) casadi_error("'d' cannot be both input and output");
    if (calc_w && e == Category::W) casadi_error("'w' cannot be both input and output");
    v_in.push_back(e);
  }
  // Collect input expressions
  std::vector<MX> f_in;
  f_in.reserve(s_in.size());
  for (Category v : v_in) f_in.push_back(vertcat(inputs(v)));
  // Collect output expressions
  std::vector<MX> f_out;
  f_out.reserve(s_out.size());
  for (Category v : v_out) f_out.push_back(vertcat(inputs(v)));
  // Variables to be substituted
  std::vector<MX> dw, dwdef;
  if (calc_d) {
    std::vector<MX> d = var(indices(Category::D));
    dw.insert(dw.end(), d.begin(), d.end());
    std::vector<MX> ddef = outputs(Category::DDEF);
    dwdef.insert(dwdef.end(), ddef.begin(), ddef.end());
  }
  if (calc_w) {
    std::vector<MX> w = var(indices(Category::W));
    dw.insert(dw.end(), w.begin(), w.end());
    std::vector<MX> wdef = outputs(Category::WDEF);
    dwdef.insert(dwdef.end(), wdef.begin(), wdef.end());
  }
  // Perform elimination
  substitute_inplace(dw, dwdef, f_out);
  // Assemble return function
  return Function(fname, f_in, f_out, s_in, s_out);
}

Function DaeBuilderInternal::transition(const std::string& fname, casadi_int index,
    bool dummy_index_input) const {

  // Make sure that the index is valid
  casadi_assert(index >= 0 && index < when_.size(), "Illegal event index");

  // Get input expressions for the oracle
  const Function& oracle = this->oracle();
  std::vector<MX> oracle_in = oracle.mx_in();

  // Input expressions for the event functions, without the index
  std::vector<MX> ret_in(DYN_NUM_IN);
  ret_in[DYN_T] = oracle_in.at(oracle.index_in("t"));
  ret_in[DYN_X] = oracle_in.at(oracle.index_in("x"));
  ret_in[DYN_Z] = oracle_in.at(oracle.index_in("z"));
  ret_in[DYN_P] = oracle_in.at(oracle.index_in("p"));
  ret_in[DYN_U] = oracle_in.at(oracle.index_in("u"));

  // When equation left-hand sides and right-hand sides
  std::vector<MX> when_lhs, when_rhs;
  for (size_t eq : when_.at(index).second) {
    auto v = variable(eq).parent;
    when_lhs.push_back(variable(v).v);
    when_rhs.push_back(variable(eq).v);
  }

  // Expressions for x and z after event
  std::vector<MX> ret_out = {ret_in[DYN_X], ret_in[DYN_Z]};
  ret_out = MX::substitute(ret_out, when_lhs, when_rhs);

  // Remove dependent variables, if any
  if (size(Category::W) > 0) {
    // Dependent variable definitions
    std::vector<MX> wdef = outputs(Category::WDEF);
    // Perform in-place substitution
    substitute_inplace(var(Category::W), wdef, ret_out, false);
  }

  // Check if a dummy index input needes to be included
  if (dummy_index_input) {
    // Create a function with the transition input signature
    ret_in.insert(ret_in.begin(), MX());
    return Function(fname, ret_in, ret_out, event_in(), event_out());
  } else {
    // Create a function with the DAE function input signature
    return Function(fname, ret_in, ret_out, dyn_in(), event_out());
  }
}

Function DaeBuilderInternal::transition(const std::string& fname) const {
  // If no events, return null
  if (when_.empty()) return Function();

  // If just a single event, create an event function with a dummy index input
  if (when_.size() == 1) return transition(fname, 0, true);

  // Create separate transition functions for each event
  std::vector<Function> f_all;
  for (casadi_int i = 0; i < when_.size(); ++i) {
    f_all.push_back(transition(fname + "_" + str(i), i));
  }

  // Make the last function the default value in the switch
  Function f_def = f_all.back();
  f_all.pop_back();

  // Create a switch function
  return Function::conditional(fname, f_all, f_def);
}


Function DaeBuilderInternal::fmu_fun(const std::string& name,
    const std::vector<std::string>& name_in,
    const std::vector<std::string>& name_out,
    const Dict& opts) const {
  // Iterator for options lookup
  Dict::const_iterator it;
  // Scheme inputs
  std::vector<std::string> scheme_in;
  bool has_in = false;
  it = opts.find("scheme_in");
  if (it != opts.end()) {
    try {
      scheme_in = it->second;
    } catch (std::exception& e) {
      casadi_error(std::string("Cannot read 'scheme_in': ") + e.what());
    }
    has_in = true;
  }

  // Scheme outputs
  std::vector<std::string> scheme_out;
  bool has_out = false;
  it = opts.find("scheme_out");
  if (it != opts.end()) {
    try {
      scheme_out = it->second;
      has_out = true;
    } catch (std::exception& e) {
      casadi_error(std::string("Cannot read 'scheme_out': ") + e.what());
    }
  }
  // If scheme_in and/or scheme_out not provided, identify from name_in, name_out
  if (!has_in || !has_out) {
    FmuFunction::identify_io(has_in ? nullptr : &scheme_in,
      has_out ? nullptr : &scheme_out, name_in, name_out);
  }
  // IO scheme
  std::map<std::string, std::vector<size_t>> scheme;
  it = opts.find("scheme");
  if (it != opts.end()) {
    try {
      // Argument is a Dict
      Dict scheme_dict = it->second;
      // Convert indices
      for (auto&& e : scheme_dict) {
        std::vector<std::string> v = e.second;
        scheme[e.first] = find(v);
      }
    } catch (std::exception& e) {
      casadi_error(std::string("Cannot read 'scheme': ") + e.what());
    }
  } else {
    // Initialize all scheme entries
    for (auto&& s : dyn_in()) scheme[s] = std::vector<size_t>();
    for (auto&& s : dyn_out()) scheme[s] = std::vector<size_t>();
    // Default IO scheme
    scheme["t"] = indices(Category::T);
    scheme["x"] = indices(Category::X);
    scheme["u"] = indices(Category::U);
    scheme["z"] = indices(Category::Z);
    scheme["p"] = indices(Category::P);
    scheme["ode"] = indices(Category::X);
    for (size_t& i : scheme["ode"]) i = variable(i).der;
    scheme["quad"] = indices(Category::Q);
    for (size_t& i : scheme["quad"]) i = variable(i).der;
    scheme["alg"] = indices(Category::ALG);
    scheme["ialg"] = ialg_;
    scheme["y"] = indices(Category::Y);
  }
  // Auxiliary variables, if any
  std::vector<std::string> aux;
  it = opts.find("aux");
  if (it != opts.end()) {
    try {
      aux = it->second;
    } catch (std::exception& e) {
      casadi_error(std::string("Cannot read 'aux': ") + e.what());
    }
  }
  // New FMU instance (to be shared between derivative functions)
  Fmu fmu(name, fmi_major_ >= 3 ? FmuApi::FMI3 : FmuApi::FMI2, this,
    scheme_in, scheme_out, scheme, aux);

  // Crete new function
  return Function::create(new FmuFunction(name, fmu, name_in, name_out), opts);
}

std::vector<double> DaeBuilderInternal::get_nominal(const std::vector<std::string>& name) const {
  // The nominal attributes, one entry per element
  std::vector<double> ret;
  for (const std::string& n : name) {
    const Variable& v = variable(n);
    ret.insert(ret.end(), v.numel, v.nominal);
  }
  if (symbolic_) return ret;
  // Offsets in the continuous-state vector of the FMU, ordered as ContinuousStateDerivative
  std::vector<casadi_int> x_offset(n_variables(), -1);
  size_t nx = 0;
  for (size_t d : der_) {
    const Variable& x = variable(variable(d).parent);
    x_offset.at(x.index) = nx;
    nx += x.numel;
  }
  // Requested continuous states
  bool any_x = false;
  for (const std::string& n : name) {
    const Variable& v = variable(n);
    if (x_offset.at(v.index) >= 0) any_x = true;
  }
  if (!any_x) return ret;
  // Nominals reported by a new FMU instance after Initialization Mode
  Fmu fmu(name_ + "_nominal", fmi_major_ >= 3 ? FmuApi::FMI3 : FmuApi::FMI2, this,
    {}, {}, {}, {});
  std::vector<double> nominal_x = fmu->get_nominals_x(nx);
  // The nominal of each element: ret has one entry per element of the variables
  size_t pos = 0;
  for (size_t k = 0; k < name.size(); ++k) {
    const Variable& v = variable(name[k]);
    casadi_int off = x_offset.at(v.index);
    if (off >= 0) {
      for (casadi_int e = 0; e < v.numel; ++e) ret.at(pos + e) = nominal_x.at(off + e);
    }
    pos += v.numel;
  }
  return ret;
}

Function DaeBuilderInternal::gather_eq() const {
  // Output expressions
  std::vector<MX> f_out;
  // Names of outputs
  std::vector<std::string> f_out_name;
  // Get all expressions
  for (Category cat : output_categories()) {
    std::vector<MX> v = outputs(cat);
    if (!v.empty()) {
      f_out.push_back(vertcat(v));
      f_out_name.push_back(to_string(cat));
    }
  }
  // Construct function
  return Function("all_eq", {}, f_out, {}, f_out_name, {{"allow_free", true}});
}

const MX& DaeBuilderInternal::time() const {
  casadi_assert(has_t(), "No explicit time variable");
  return var(indices(Category::T).at(0));
}

casadi_int DaeBuilderInternal::convert_index(casadi_int index) const {
  // XML index is 1-based
  index--;
  // Handle added time variables and time variables in non-first position
  if (orig_time_index_ < 0) {
    // Adjust for added time variable
    index++;
  } else if (index == orig_time_index_) {
    // Time variable position
    index = 0;
  } else if (orig_time_index_ > 0) {
    // Adjust for time variable not in first position
    // Example, orig_time_index_ is 2: [x0:1, x1:2, t:0, x2:3] in XML [t, x0, x1, x2] in variables_
    if (index == orig_time_index_) {
      index = 0;
    } else if (index < orig_time_index_) {
      index++;
    }
  }
  // Return index in variables_
  return index;
}

bool DaeBuilderInternal::has_t() const {
  return size(Category::T) > 0;
}

std::vector<MX> DaeBuilderInternal::cdef() const {
  std::vector<MX> ret;
  ret.reserve(size(Category::C));
  for (size_t c : indices(Category::C)) ret.push_back(variable(variable(c).bind).v);
  return ret;
}

std::vector<MX> DaeBuilderInternal::init_lhs() const {
  std::vector<MX> ret;
  ret.reserve(init_.size());
  for (size_t ind : init_) {
    ret.push_back(variable(ind).v);
  }
  return ret;
}

std::vector<MX> DaeBuilderInternal::init_rhs() const {
  std::vector<MX> ret;
  ret.reserve(init_.size());
  for (size_t ind : init_) {
    ret.push_back(variable(ind).ieq);
  }
  return ret;
}

Variability DaeBuilderInternal::default_variability(Causality causality, Type type) {
  // Default variability per FMI 3.0.2, section 2.4.7.4
  // "The default for variables of causality parameter, structural parameter or
  // calculated parameter is fixed."
  if (causality == Causality::PARAMETER || causality == Causality::CALCULATED_PARAMETER
      || causality == Causality::STRUCTURAL_PARAMETER) {
    return Variability::FIXED;
  }
  // "The default for variables of type Float32 and Float64 and causality other
  // than parameter, structuralParameter or calculatedParameter is continuous"
  if (type == Type::FLOAT32 || type == Type::FLOAT64) {
    return Variability::CONTINUOUS;
  } else {
    return Variability::DISCRETE;
  }
}

Initial DaeBuilderInternal::default_initial(Causality causality, Variability variability) {
  // According to table in FMI 2.0.2 specification, section 2.2.7
  switch (variability) {
  case Variability::CONSTANT:
    if (causality == Causality::OUTPUT || causality == Causality::LOCAL)
      return Initial::EXACT;
    break;
  case Variability::FIXED:
    // Fall-through
  case Variability::TUNABLE:
    if (causality == Causality::PARAMETER || causality == Causality::STRUCTURAL_PARAMETER)
      return Initial::EXACT;
    else if (causality == Causality::CALCULATED_PARAMETER || causality == Causality::LOCAL)
      return Initial::CALCULATED;
    break;
  case Variability::DISCRETE:
  // Fall-through
  case Variability::CONTINUOUS:
    if (causality == Causality::OUTPUT || causality == Causality::LOCAL)
      return Initial::CALCULATED;
    break;
  default: break;
  }
  // Initial value not available
  return Initial::NA;
}

Variable& DaeBuilderInternal::add(const std::string& name, Causality causality,
  Variability variability, const Dict& opts) {
  // No expression provided
  return add(name, causality, variability, MX(), opts);
}

Variable& DaeBuilderInternal::add(const std::string& name, Causality causality,
    Variability variability, const MX& expr, const Dict& opts) {
  // We will require that an independent variable is always added first in the list of variables
  if (causality != Causality::INDEPENDENT && n_variables() == 0) {
    // Add a default time variable before adding other variables
    Variable& t = add("time", Causality::INDEPENDENT, casadi::Dict());
    // Do not categorize in T by default
    categorize(t.index, Category::NUMEL);
    // Max value if automatically added
    t.value_reference = static_cast<unsigned int>(-1);
    // Set index to -1 to indicate that it has not (yet) been encountered
    orig_time_index_ = -1;
  }

  // Default options
  std::string description, type, initial, unit, display_unit;
  std::vector<casadi_int> dimension = {1};
  double min = -casadi::inf, max = casadi::inf, nominal = 1;
  std::vector<double> start;
  std::set<Attribute> given;
  // Read options
  for (auto&& op : opts) {
    if (op.first=="dimension") {
      dimension = op.second.to_int_vector();
    } else if (op.first=="description") {
      description = op.second.to_string();
    } else if (op.first=="unit") {
      unit = op.second.to_string();
    } else if (op.first=="display_unit") {
      display_unit = op.second.to_string();
    } else if (op.first=="min") {
      min = op.second.to_double();
      given.insert(Attribute::MIN);
    } else if (op.first=="max") {
      max = op.second.to_double();
      given.insert(Attribute::MAX);
    } else if (op.first=="nominal") {
      nominal = op.second.to_double();
      given.insert(Attribute::NOMINAL);
    } else if (op.first=="start") {
      given.insert(Attribute::START);
      if (op.second.can_cast_to(OT_DOUBLE)) {
        start.resize(1, op.second.to_double());
      } else {
        start = op.second.to_double_vector();
      }
    } else if (op.first=="type") {
      type = op.second.to_string();
    } else if (op.first=="initial") {
      initial = op.second.to_string();
    } else {
      casadi_error("No such option: " + op.first);
    }
  }

  // Independent variable is handled separately, to ensure it's always the first variable
  Variable* t_var = nullptr;
  if (causality == Causality::INDEPENDENT) {
    if (n_variables() == 0) {
      // Independent variable declared as first model variable
      orig_time_index_ = 0;
    } else {
      // Independent variable already declared automatically
      casadi_assert(orig_time_index_ == -1, "Only one independent variable is permitted");
      orig_time_index_ = n_variables() - 1;
      // Pointer to existing time variable
      t_var = &variable(0);
      // Revert default value reference
      t_var->value_reference = 0;
      // Update its name, if needed
      if (t_var->name != name) {
        // Remove old name from varind_
        varind_.erase(t_var->name);
        // Update Variable instance
        t_var->name = name;
        t_var->v = casadi::MX::sym(name, t_var->v.sparsity());
        // Add new name to varind_
        varind_[t_var->name] = t_var->index;
      }
    }
  }

  // Create a new variable or use existing time variable
  Variable& v = t_var ? *t_var : new_variable(name, dimension, expr);
  v.description = description;
  if (!type.empty()) v.type = to_enum<Type>(type);
  v.causality = causality;
  v.variability = variability;
  if (!start.empty()) {
    // Start attribute length doesn't match variable dimension
    if (start.size() != v.numel) {
      casadi_assert(start.size() == 1, "'start' must be scalar or match the number of elements");
      start.resize(v.numel, start.back());
    }
    v.value = v.start = start;
  }
  if (!initial.empty()) {
    v.initial = to_enum<Initial>(initial);
  } else {
    v.initial = default_initial(causality, variability);
  }
  if (!unit.empty()) v.unit = unit;
  if (!display_unit.empty()) v.display_unit = display_unit;
  if (min != -casadi::inf) v.min = min;
  if (max != casadi::inf) v.max = max;
  v.nominal = nominal;
  v.given = given;
  // Handle different categories
  switch (causality) {
    case Causality::PARAMETER:
      // Parameter
      if (variability == Variability::TUNABLE) {
        if (v.type == Type::FLOAT64 || v.type == Type::FLOAT32) {
          categorize(v.index, Category::P);
        } else {
          categorize(v.index, Category::C);
        }
      } else if (variability == Variability::FIXED) {
        categorize(v.index, Category::C);
      } else {
        casadi_error("'parameter' causality requires 'fixed' or 'tunable' variability");
      }
      break;
    case Causality::STRUCTURAL_PARAMETER:
      // Stays at its start value, so a constant, also if tunable
      casadi_assert(variability == Variability::FIXED || variability == Variability::TUNABLE,
          "'structuralParameter' causality requires 'fixed' or 'tunable' variability");
      categorize(v.index, Category::C);
      break;
    case Causality::CALCULATED_PARAMETER:
      casadi_assert(variability == Variability::FIXED || variability == Variability::TUNABLE,
          "'calculatedParameter' causality requires 'fixed' or 'tunable' variability");
      categorize(v.index, Category::D);
      break;
    case Causality::INPUT:
      // Control
      casadi_assert(variability == Variability::CONTINUOUS
        || variability == Variability::DISCRETE,
        "'input' causality requires 'continuous' or 'discrete' variability");
      categorize(v.index, Category::U);
      break;
    case Causality::OUTPUT:
      // Type determined by providing equation, unless discrete variability
      if (variability == Variability::CONSTANT) {
        // Constant output
        categorize(v.index, Category::C);
      } else if (variability == Variability::DISCRETE) {
        // Discrete variables are considered states with zero derivatives
        categorize(v.index, detect_quad_ ? Category::Q : Category::X);
      } else if (variability == Variability::CONTINUOUS) {
        // Continuous variables are considered algebraic variables until given a defining equation
        categorize(v.index, Category::Z);
      } else {
        casadi_error("'output' causality requires 'constant', 'continuous' or "
          "'discrete' variability");
      }
      break;
    case Causality::LOCAL:
      // Type determined by providing equation, unless discrete variability
      if (variability == Variability::CONSTANT) {
        // Constant local
        categorize(v.index, Category::C);
      } else if (variability == Variability::DISCRETE) {
        // Discrete variables are considered states with zero derivatives
        categorize(v.index, detect_quad_ ? Category::Q : Category::X);
      } else if (variability == Variability::CONTINUOUS) {
        // Continuous variables are considered algebraic variables until given a defining equation
        categorize(v.index, Category::Z);
      } else if (variability == Variability::FIXED || variability == Variability::TUNABLE) {
        // Fixed or tunable local
        categorize(v.index, Category::D);
      } else {
        casadi_error("'output' causality requires 'constant', 'fixed', 'tunable', 'discrete' or "
          "'continuous' variability");
      }
      break;
    case Causality::INDEPENDENT:
      // Independent variable
      casadi_assert(variability == Variability::CONTINUOUS,
        "Independent variable must be continuous");
      categorize(v.index, Category::T);
      // Initialize value to start time
      v.set_attribute(Attribute::VALUE, start_time_);
      break;
    default:
      casadi_error("Unknown causality: " + to_string(causality));
  }
  // If an output, add to list of outputs
  if (causality == Causality::OUTPUT) indices(Category::Y).push_back(v.index);
  // Return variable reference
  return v;
}

Variable& DaeBuilderInternal::add(const std::string& name, Causality causality, const Dict& opts) {
  // Get type
  Type type = Type::FLOAT64;
  if (opts.find("type") != opts.end()) {
    type = to_enum<Type>(opts.at("type").to_string());
  }

  // Default variability per FMI 3.0.2, section 2.4.7.4
  return add(name, causality, default_variability(causality, type), opts);
}

void DaeBuilderInternal::categorize(size_t ind, Category cat) {
  // Get variable reference
  Variable& v = variable(ind);
  // If same category, quick return
  if (v.category == cat) return;
  // Remove from current category, if any
  if (v.category != Category::NUMEL) {
    remove(indices(v.category), ind);
    v.category = Category::NUMEL;
  }
  // Add to new category, if any
  if (cat != Category::NUMEL) {
    std::vector<size_t>& indices = this->indices(cat);
    if (is_acyclic(cat)) {
      indices.push_back(ind);
    } else {
      insert(indices, ind);
    }
    v.category = cat;
  }
}

void DaeBuilderInternal::insert(std::vector<size_t>& v, size_t ind) const {
  // Keep list ordered: Insert at location corresponding to model variable index
  size_t loc = v.size();
  for (size_t i = 0; i < v.size(); ++i) {
    if (variable(v[i]).index >= ind) {
      loc = i;
      break;
    }
  }
  v.insert(v.begin() + loc, ind);
}

void DaeBuilderInternal::remove(std::vector<size_t>& v, size_t ind) const {
  for (auto it = v.begin(); it != v.end(); ++it) {
    if (*it == ind) {
      v.erase(it);
      return;
    }
  }
  casadi_error("Variable not found");
}

Causality DaeBuilderInternal::causality(size_t ind) const {
  return variable(ind).causality;
}

void DaeBuilderInternal::set_causality(size_t ind, Causality causality) {
  // Get variable reference
  Variable& v = variable(ind);
  // Quick return if same causality
  if (v.causality == causality) return;
  // Handle permitted changes
  if (v.causality == Causality::LOCAL && causality == Causality::OUTPUT) {
    // Add to list of outputs
    insert(indices(Category::Y), v.index);
  } else if (v.causality == Causality::OUTPUT && causality == Causality::LOCAL) {
    // Remove from list of outputs
    remove(indices(Category::Y), v.index);
  } else {
    // Not possible
    casadi_error("Cannot change causality of " + v.name + " which is of category '"
      + to_string(v.category) + "'");
  }
  // Success: Update causality
  v.causality = causality;
  // The oracle would need to be regenerated after changes to the categorization
  clear_cache_ = true;
}

Variability DaeBuilderInternal::variability(size_t ind) const {
  return variable(ind).variability;
}

void DaeBuilderInternal::set_variability(size_t ind, Variability variability) {
  // Get variable reference
  Variable& v = variable(ind);
  // Quick return if same variability
  if (v.variability == variability) return;
  // Update category: See comment for public interface
  switch (v.category) {
    case Category::U:
      if (variability == Variability::FIXED) {
        // Make fixed parameter
        categorize(v.index, Category::C);
        v.causality = Causality::PARAMETER;
      } else if (variability == Variability::TUNABLE) {
        // Make tunable parameter
        categorize(v.index, Category::P);
        v.causality = Causality::PARAMETER;
      } else {
        // Not possible
        casadi_error("The variability of " + v.name + ", which is of category 'u', can only be "
          "changed to 'fixed' (for no category) or 'tunable' (for category 'p')");
      }
      break;
    case Category::P:
      if (variability == Variability::CONTINUOUS) {
        // Make input
        categorize(v.index, Category::U);
        v.causality = Causality::INPUT;
      } else if (variability == Variability::FIXED) {
        // Make fixed parameter
        categorize(v.index, Category::C);
        v.causality = Causality::PARAMETER;
      } else {
        // Not possible
        casadi_error("The variability of " + v.name + ", which is of category 'p', can only be "
          "changed to 'continuous' (for category 'u') or 'fixed' (for no category)");
      }
      break;
    case Category::C:
      if (variability == Variability::CONTINUOUS) {
        // Make input
        categorize(v.index, Category::U);
        v.causality = Causality::INPUT;
      } else if (variability == Variability::TUNABLE) {
        // Make tunable parameter
        categorize(v.index, Category::P);
        v.causality = Causality::PARAMETER;
      } else {
        // Not possible
        casadi_error("The variability of " + v.name + ", which is of type 'c', can only be "
          "changed to 'continuous' (for category 'u') or 'tunable' (for category 'p')");
      }
      break;
    default:
      casadi_error("Cannot change variability of " + v.name + ", which is of category '"
        + to_string(v.category) + "'");
  }
  // Success: Update variability
  v.variability = variability;
  // The oracle would need to be regenerated after changes to the categorization
  clear_cache_ = true;
}

Category DaeBuilderInternal::category(size_t ind) const {
  return variable(ind).category;
}

void DaeBuilderInternal::set_category(size_t ind, Category cat) {
  // Get variable reference
  Variable& v = variable(ind);
  // Quick return if same category
  if (v.category == cat) return;
  // Update category: See comment for public interface
  switch (cat) {
    case Category::U:
      if (v.category == Category::P || v.category == Category::C) {
        set_variability(v.index, Variability::CONTINUOUS);
        return;
      }
      break;
    case Category::P:
      if (v.category == Category::U || v.category == Category::C) {
        set_variability(v.index, Variability::TUNABLE);
        return;
      }
      break;
    case Category::C:
      if (v.category == Category::U || v.category == Category::P) {
        set_variability(v.index, Variability::FIXED);
        return;
      }
      break;
    case Category::X:
      // Can convert from Q, T or unused derivative variable
      if (v.category == Category::Q || v.category == Category::T
          || (v.category == Category::NUMEL && v.has_der())) {
        categorize(v.index, Category::X);
        return;
      }
      break;
    case Category::Q:
      // Can convert from X or T, but only if not in right-hand-side, or from unused derivative
      if ((!v.in_rhs && (v.category == Category::X || v.category == Category::T))
          || (v.category == Category::NUMEL && v.has_der())) {
        categorize(v.index, Category::Q);
        return;
      }
      break;
    case Category::T:
      // Can convert from X, Q, or unused derivative, but existing T must be removed first
      if (v.category == Category::X || v.category == Category::Q
        || (v.category == Category::NUMEL && v.has_der())) {
          if (has_t()) {
            // Move existing T variable to X or remove
            Variable& t_old = variable(indices(Category::T).front());
            categorize(t_old.index, t_old.in_rhs ? Category::X : Category::NUMEL);
          }
          categorize(v.index, Category::T);
          return;
      }
      break;
    case Category::NUMEL:
      // If not in right-hand-side, can convert from X, Q, or T
      if (!v.in_rhs && (v.category == Category::X
          || v.category == Category::Q
          || v.category == Category::T)) {
        categorize(v.index, Category::NUMEL);
        return;
      }
    default:
      break;
  }
  // Failure if reached this point
  casadi_error("Cannot change category of " + v.name + " from '"
    + to_string(v.category) + "' to '" + to_string(cat) + "'");
}

void DaeBuilderInternal::eq(const MX& lhs, const MX& rhs, const Dict& opts) {
  // Read options
  for (auto&& op : opts) {
    casadi_error("No such option: " + op.first);
  }
  // Make sure vectors
  casadi_assert(lhs.is_column(), "Left-hand-side must be a column vector");
  casadi_assert(rhs.is_column(), "Right-hand-side must be a column vector");
  // Make sure dense
  if (!lhs.is_dense()) {
    eq(densify(lhs), rhs, opts);
    return;
  }
  if (!rhs.is_dense()) {
    eq(lhs, densify(rhs), opts);
    return;
  }
  // Make sure dimensions agree
  if (lhs.size1() != rhs.size1()) {
    // Handle mismatching dimnensions by recursion
    if (lhs.size1() == 1 && rhs.size1() > 1) {
      eq(repmat(lhs, rhs.size1()), rhs, opts);
      return;
    } else if (lhs.size1() > 1 && rhs.size1() == 1) {
      eq(lhs, repmat(rhs, lhs.size1()), opts);
      return;
    } else {
      casadi_error("Mismatched dimensions: " + str(lhs.size1()) + " vs " + str(rhs.size1()));
    }
  }
  // Keep the equation as written: the residual lhs - rhs, the derivatives in it being
  // algebraic variables and their states differential states
  if (!explicit_equations_) {
    MX res = lhs - rhs;
    for (size_t i : find(symvar(res))) {
      const Variable& v = variable(i);
      if (v.parent < 0) continue;
      const Variable& x = variable(v.parent);
      if (x.der == v.index && x.category == Category::Z) categorize(x.index, Category::X);
    }
    add_residual(res);
    return;
  }
  // Make sure right-hand-side only depends on known model variables
  std::vector<size_t> rhs_vars = find(symvar(rhs));
  // If right-hand-side contains a time derivative that hasn't been defined yet,
  // add a new algebraic variable der_x and the ODE "der(x) = der_x"
  // This ensures that the DAE stays in semi-explicit form
  for (size_t rhs : rhs_vars) {
    Variable& v = variable(rhs);
    if (v.category == Category::Z && v.parent >= 0) {
      // Find the corresponding state variable
      Variable& x = variable(v.parent);
      // The "parent" attribute is used in some other cases, like assignments
      casadi_assert(x.der == v.index, "Cannot handle right-hand-side variable: " + v.name);
      // Create a new algebraic variable der_{name}, to distinguish from der({name})
      Variable& der_x = add(unique_name("der_" + x.name, true),
        Causality::LOCAL, Variability::CONTINUOUS,
        {{"dimension", {x.dimension}}});
      // Add the trivial ODE
      eq(x.get_der(*this), der_x.v, Dict());
    }
  }
  // Try to honor a == b as an explicit equation
  if (lhs.is_valid_input()) {
    // Explicit equation
    if (lhs.is_symbolic()) {
      // Regular symbolic: Find the variable
      Variable& v = variable(lhs);
      // Set the binding equation
      if (v.has_beq()) {
        // Treat as implicit equation via recursion
        eq(MX::zeros(lhs.sparsity()), lhs - rhs, opts);
        return;
      } else {
        // Set the binding equation
        Variable& beq = assign(v.name, rhs);
        v.bind = beq.index;
      }
      // (Re)classify variables
      if (v.parent >= 0) {
        // Derivative variable is being set - find the corresponding state variable
        Variable& x = variable(v.parent);
        // The "parent" attribute is used in some other cases, like assignments
        casadi_assert(x.der == v.index, "Cannot handle left-hand-side: " + str(lhs));
        // Reclassify as a differential state and derivative as a dependent variable
        if (x.category == Category::Z) {
          // Not previously used: Reclassify as differential state
          categorize(x.index, detect_quad_ && !x.in_rhs ? Category::Q : Category::X);
          categorize(v.index, Category::W);
        } else if (x.category == Category::W) {
          // Already given a defining equation: Create a new dependent variable and use this
          // for the previous definition
          Variable& def_x = add(unique_name("def_" + x.name, true),
            Causality::LOCAL, Variability::CONTINUOUS,
            {{"dimension", {x.dimension}}});
          categorize(def_x.index, Category::W);
          def_x.bind = x.bind;
          // We can now reclassify x as a differential state
          x.bind = -1;
          categorize(x.index, Category::X);
          categorize(v.index, Category::W);
          // Add a new implicit equation: 0 == x - def_x
          Variable& alg = add(unique_name("__alg__"), Causality::LOCAL, Variability::CONTINUOUS,
            x.v - def_x.v, {{"dimension", x.dimension}});
          categorize(alg.index, Category::CALCULATED);
          indices(Category::ALG).push_back(alg.index);
        } else {
          casadi_error("Unexpected category for " + x.name + ": " + to_string(x.category));
        }
      } else if (v.category == Category::Z) {
        // Reclassify as dependent variable
        categorize(v.index, Category::W);
      } else {
        casadi_error("Cannot handle left-hand-side: " + str(lhs) + " of category '"
          + to_string(v.category) + "'");
      }
    } else {
      // Concatenation: Split into primitives
      auto lhs_split = lhs.primitives();
      std::vector<MX> rhs_split = lhs.split_primitives(rhs);
      // Call recursively
      for (size_t k = 0; k < lhs_split.size(); ++k) {
        eq(lhs_split.at(k), rhs_split.at(k), opts);
      }
      return;
    }
  } else {
    // Implicit equation: Create residual variable
    add_residual(lhs - rhs);
  }
  // Do not allow any quadrature states in the right-hand-sides
  for (size_t rhs : rhs_vars) {
    Variable& v = variable(rhs);
    if (!v.in_rhs) {
      v.in_rhs = true;
      if (v.category == Category::Q) categorize(v.index, Category::X);
    }
  }
}

void DaeBuilderInternal::when(const MX& cond, const std::vector<std::string>& eqs,
    const Dict& opts) {
  // Read options
  for (auto&& op : opts) {
    casadi_error("No such option: " + op.first);
  }
  // Convert condition into a smooth zero crossing condition
  MX zero;
  if (cond.is_op(OP_LT)) {
    zero = cond.dep(0) - cond.dep(1);  // Reformulate a < b to a - b < 0
  } else if (cond.is_op(OP_LE)) {
    casadi_error("Only strict inequality in zero-crossing conditions permitted, got: "
      + str(cond));
  } else {
    casadi_error("Cannot parse zero-crossing condition: " + str(cond));
  }
  // Create a new dependent variable for the event indicator
  Variable& e = add(unique_name("__when__"), Causality::LOCAL, Variability::CONTINUOUS,
    zero, Dict());
  indices(Category::ZERO).push_back(e.index);
  categorize(e.index, Category::CALCULATED);
  // Convert to legacy format, pending refactoring
  std::vector<MX> all_lhs, all_rhs;
  std::vector<size_t> all_eqs;
  for (auto&& eq : eqs) {
    Variable& ee = variable(eq);
    casadi_assert_dev(ee.category == Category::CALCULATED);
    all_lhs.push_back(var(ee.parent));
    all_rhs.push_back(ee.v);
    all_eqs.push_back(ee.index);
  }
  when_.push_back(std::make_pair(e.index, all_eqs));
}

Variable& DaeBuilderInternal::assign(const std::string& name, const MX& val) {
  // Create a unique name for the reinit variable
  std::string assign_name = unique_name("__assign__" + name + "__", true);
  // Add a new dependent variable defined by val
  Variable& v = add(assign_name, Causality::LOCAL, Variability::CONTINUOUS,
    val, Dict());
  // Classify as assign variable
  categorize(v.index, Category::CALCULATED);
  v.parent = variable(name).index;
  // Return the variable name
  return v;
}

Variable& DaeBuilderInternal::reinit(const std::string& name, const MX& val) {
  // Create a unique name for the reinit variable
  std::string reinit_name = unique_name("__reinit__" + name + "__");
  // Add a new dependent variable defined by val
  Variable& v = add(reinit_name, Causality::LOCAL, Variability::CONTINUOUS, val, Dict());
  // Classify as a defined variable
  categorize(v.index, Category::CALCULATED);
  v.parent = variable(name).index;
  // Return the variable name
  return v;
}

Variable& DaeBuilderInternal::add_residual(const MX& res, bool initial) {
  Variable& r = add(unique_name(initial ? "__ialg__" : "__alg__"), Causality::LOCAL,
    Variability::CONTINUOUS, vec(res), {{"dimension", std::vector<casadi_int>{res.numel()}}});
  categorize(r.index, Category::CALCULATED);
  (initial ? ialg_ : indices(Category::ALG)).push_back(r.index);
  return r;
}

void DaeBuilderInternal::residual_categories() {
  // What no equation defines is an algebraic variable (z), the derivatives of the states
  // included, as in the DAE layered standard
  for (size_t i = 0; i < n_variables(); ++i) {
    Variable& v = variable(i);
    if (v.category == Category::W && !v.has_beq()) categorize(v.index, Category::Z);
  }
}

void DaeBuilderInternal::set_init(const std::string& name, const MX& init_rhs) {
  // Find the algebraic variable
  Variable& v = variable(name);
  // If variable already has an initial binding equation, remove it
  if (!v.ieq.is_empty()) {
    // Remove from list of initial equations
    auto old_loc = std::find(init_.begin(), init_.end(), v.index);
    if (old_loc == init_.end()) casadi_error("Corrupted list of initial equations");
    init_.erase(old_loc);
    v.ieq = MX();
  }
  // If right-hand-side is empty, just erase
  if (init_rhs.is_empty()) return;

  // Make sure not already in list of initial equations
  if (std::find(init_.begin(), init_.end(), v.index) != init_.end()) {
    casadi_error("Initial equation for " + name + " has already been set");
  }
  // Add to list of initial equations
  init_.push_back(v.index);
  v.ieq = init_rhs;
}

template<typename T>
std::vector<T> read_list(const XmlNode& n) {
  // Number of elements
  size_t sz = n.size();
  // Read the elements
  std::vector<T> r;
  r.reserve(sz);
  for (size_t i = 0; i < sz; ++i) {
    r.push_back(T(n[i]));
  }
  return r;
}

void DaeBuilderInternal::import_default_experiment(const XmlNode& n) {
  start_time_ = n.attribute<double>("startTime", nan);
  stop_time_ = n.attribute<double>("stopTime", nan);
  tolerance_ = n.attribute<double>("tolerance", nan);
  step_size_ = n.attribute<double>("stepSize", nan);
}

void DaeBuilderInternal::import_model_exchange(const XmlNode& n) {
  // Read attributes
  provides_directional_derivatives_ = n.attribute<bool>(
    fmi_major_ >= 3 ? "providesDirectionalDerivatives" : "providesDirectionalDerivative", false);
  provides_adjoint_derivatives_
    = n.attribute<bool>("providesAdjointDerivatives", false);
  model_identifier_ = n.attribute<std::string>("modelIdentifier");
  can_be_instantiated_only_once_per_process_ =
    n.attribute<bool>("canBeInstantiatedOnlyOncePerProcess", false);
  // Get list of source files
  if (n.has_child("SourceFiles")) {
    for (const XmlNode& sf : n["SourceFiles"].children) {
      source_files_.push_back(sf.attribute<std::string>("name"));
    }
  }
}

// Start value(s) of a Boolean, integer or enumeration variable, as doubles: whitespace separated
// numbers, or 'true' and 'false'. Empty if the node has no start attribute.
static std::vector<double> read_discrete_start(const XmlNode& n) {
  std::vector<double> r;
  if (!n.has_attribute("start")) return r;
  std::istringstream ss(n.attribute<std::string>("start"));
  std::string s;
  while (ss >> s) {
    if (s == "true") {
      r.push_back(1);
    } else if (s == "false") {
      r.push_back(0);
    } else {
      double v;
      XmlNode::read(s, &v);
      r.push_back(v);
    }
  }
  return r;
}

// The content of an XML element as in DaeBuilder::annotations: its attributes (strings) and,
// recursively, its child elements (Dicts), by name
static Dict annotation_content(const XmlNode& n) {
  Dict r;
  for (auto& a : n.attributes) r[a.first] = a.second;
  for (const XmlNode& c : n.children) r[c.name] = annotation_content(c);
  return r;
}

void DaeBuilderInternal::import_model_variables(const XmlNode& modvars) {
  // Mapping from derivative variables to corresponding state variables, FMUX only
  std::vector<std::pair<std::string, std::string>> fmi1_der;

  // Add variables
  for (casadi_int i = 0; i < modvars.size(); ++i) {
    // Get a reference to the variable
    const XmlNode& vnode = modvars[i];

    // Name of variable
    std::string name = vnode.attribute<std::string>("name");

    // Handle variable categories (FMUX)
    if (fmi_major_ == 1 && vnode.has_child("VariableCategory")) {
      std::string variable_category = vnode["VariableCategory"].text;
      if (variable_category == "derivative") {
        // Create a new derivative variable
        std::string x_name = vnode["QualifiedName"][0].attribute<std::string>("name");
        fmi1_der.push_back(std::make_pair(x_name, name));
      }
    }

    // When conditions are reformulated into continuous zero-crossing functions
    if (fmi_major_ == 1 && name.rfind("$whenCondition", 0) == 0) continue;

    // Time always occupies internal index 0, regardless of its position in the FMU.
    // Allow an explicit independent variable to replace the automatically added
    // placeholder, including when their names match. Processing this declaration
    // records its original FMU position so convert_index can translate FMI indices.
    auto existing = varind_.find(name);
    bool replaces_time = existing != varind_.end() && existing->second == 0
      && orig_time_index_ == -1
      && vnode.attribute<std::string>("causality", "") == "independent";
    // Ignore duplicate variables
    if (existing != varind_.end() && !replaces_time) {
      casadi_warning("Duplicate variable '" + name + "' ignored");
      continue;
    }

    // Dimension of the variable
    std::vector<casadi_int> dimension;

    // FMI 3.0 alias names
    std::vector<std::string> aliases;

    // Vendor annotations
    Dict annotations;

    // Type specific properties
    Dict opts;
    Type type = Type::NUMEL;
    casadi_int derivative = -1;
    if (fmi_major_ >= 3) {
      // FMI 3.0: Type information in the same node
      type = to_enum<Type>(vnode.name);
      // Loop over children
      for (casadi_int i = 0; i < vnode.size(); ++i) {
        const XmlNode& c = vnode[i];
        if (c.name == "Dimension") {
          bool has_start = c.has_attribute("start");
          bool has_vr = c.has_attribute("valueReference");
          casadi_assert(has_start ^ has_vr, "Inconsistent attributes");
          casadi_assert(!has_vr, "Structural parameter dimensions not implemented");
          auto dim = c.attribute<casadi_int>("start");
          dimension.push_back(dim);
        } else if (c.name == "Alias") {
          aliases.push_back(c.attribute<std::string>("name"));
        } else if (c.name == "Annotations") {
          // By type, the child elements of each annotation
          for (const XmlNode& an : c.children) {
            Dict content;
            for (const XmlNode& e : an.children) content[e.name] = annotation_content(e);
            annotations[an.attribute<std::string>("type")] = content;
          }
        } else if (c.name == "Start") {
          // Start currently ignored
        } else {
          casadi_error("Cannot handle: " + c.name);
        }
      }
      // Type specific attributes
      switch (type) {
      case Type::FLOAT32:  // fall-through
      case Type::FLOAT64:
        // Floating point valued variables
        opts["unit"] = vnode.attribute<std::string>("unit", "");
        opts["display_unit"] = vnode.attribute<std::string>("displayUnit", "");
        // Only attributes given, which has_attribute tells
        for (const char* a : {"min", "max", "nominal"}) {
          if (vnode.has_attribute(a)) opts[a] = vnode.attribute<double>(a);
        }
        if (vnode.has_attribute("start")) {
          opts["start"] = vnode.attribute<std::vector<double>>("start");
        }
        derivative = vnode.attribute<casadi_int>("derivative", -1);
        break;
      case Type::INT8:  // fall-through
      case Type::UINT8:  // fall-through
      case Type::INT16:  // fall-through
      case Type::UINT16:  // fall-through
      case Type::INT32:  // fall-through
      case Type::UINT32:  // fall-through
      case Type::INT64:  // fall-through
      case Type::UINT64:  // fall-through
        // Integer valued variables
        for (const char* a : {"min", "max"}) {
          if (vnode.has_attribute(a)) opts[a] = vnode.attribute<double>(a);
        }
        break;
      default:
        break;
      }
      // Start values of Boolean, integer and enumeration variables
      if (type != Type::FLOAT32 && type != Type::FLOAT64 && type != Type::STRING
          && type != Type::BINARY && type != Type::CLOCK) {
        std::vector<double> start = read_discrete_start(vnode);
        if (!start.empty()) opts["start"] = start;
      }
    } else {
      // FMI 1.0 / 2.0: Type information in a separate node
      if (vnode.has_child("Real")) {
        type = Type::FLOAT64;
        const XmlNode& props = vnode["Real"];
        opts["unit"] = props.attribute<std::string>("unit", "");
        opts["display_unit"] = props.attribute<std::string>("displayUnit", "");
        for (const char* a : {"min", "max", "nominal", "start"}) {
          if (props.has_attribute(a)) opts[a] = props.attribute<double>(a);
        }
        derivative = props.attribute<casadi_int>("derivative", -1);
      } else if (vnode.has_child("Integer")) {
        type = Type::INT32;
        const XmlNode& props = vnode["Integer"];
        for (const char* a : {"min", "max"}) {
          if (props.has_attribute(a)) opts[a] = props.attribute<double>(a);
        }
        std::vector<double> start = read_discrete_start(props);
        if (!start.empty()) opts["start"] = start;
      } else if (vnode.has_child("Boolean")) {
        type = Type::BOOLEAN;
        std::vector<double> start = read_discrete_start(vnode["Boolean"]);
        if (!start.empty()) opts["start"] = start;
      } else if (vnode.has_child("String")) {
        type = Type::STRING;
      } else if (vnode.has_child("Enumeration")) {
        type = Type::ENUMERATION;
        std::vector<double> start = read_discrete_start(vnode["Enumeration"]);
        if (!start.empty()) opts["start"] = start;
      } else {
        casadi_warning("Unknown type for " + name);
      }
    }

    // Scalar dimension by default
    if (dimension.empty()) dimension.push_back(1);

    // Description
    std::string description = vnode.attribute<std::string>("description", "");

    // Causality (FMI 1.0 -> FMI 2.0+)
    std::string causality_str = vnode.attribute<std::string>("causality", "local");
    if (fmi_major_ == 1 && causality_str == "internal") causality_str = "local";
    Causality causality = to_enum<Causality>(causality_str);
    casadi_assert(causality != Causality::STRUCTURAL_PARAMETER || fmi_major_ >= 3,
      "Causality 'structuralParameter' requires FMI 3.0 or newer");

    // Variability (FMI 1.0 -> FMI 2.0+)
    std::string variability_str = vnode.attribute<std::string>("variability",
      to_string(default_variability(causality, type)));
    if (fmi_major_ == 1 && variability_str == "parameter") variability_str = "fixed";
    Variability variability = to_enum<Variability>(variability_str);

    // Initial property
    Initial initial = default_initial(causality, variability);
    std::string initial_str = vnode.attribute<std::string>("initial", "");
    if (!initial_str.empty()) {
      // Consistency check
      casadi_assert(causality != Causality::INPUT && causality != Causality::INDEPENDENT,
        "The combination causality = '" + to_string(causality) + "', "
        "initial = '" + initial_str + "' is not allowed per the FMI specification.");
      initial = to_enum<Initial>(initial_str);
    }

    // If an input has a description that starts with "PARAMETER:",
    // treat it as a tunable parameter
    if (causality == Causality::INPUT && description.rfind("PARAMETER:", 0) == 0) {
      // Make tunable parameter
      causality = Causality::PARAMETER;
      variability = Variability::TUNABLE;
    }

    // Create the new variable
    opts["type"] = to_string(type);
    opts["initial"] = to_string(initial);
    opts["description"] = description;
    opts["dimension"] = dimension;
    Variable& var = add(name, causality, variability, opts);
    if (debug_) uout() << "Added variable: " << var.name << std::endl;

    // Ignore time variable?
    if (causality == Causality::INDEPENDENT && ignore_time_) {
      categorize(var.index, Category::NUMEL);
    }

    // Do not permit discrete variables in x, for now
    if (variability == Variability::DISCRETE) {
      categorize(var.index, Category::NUMEL);
    }

    // A discrete start value is what the FMU has already: not a value to set on instantiation
    if (!var.is_real()) std::fill(var.value.begin(), var.value.end(), nan);

    // Alias names
    var.aliases = aliases;

    // Vendor annotations
    var.annotations = annotations;

    // Derivative attribute
    var.der_of = derivative;

    // Unless detect_quad has been set, assume all variables in the right-hand-sides
    // Prevents changing X to Q
    var.in_rhs = !detect_quad_ && fmi_major_ >= 2;
    var.value_reference = static_cast<unsigned int>(vnode.attribute<casadi_int>("valueReference"));

    // Add to variable reference map
    vrmap_[var.value_reference] = var.index;
  }

  // Set "parent" property using "derivative" attribute
  for (size_t i = 0; i < n_variables(); ++i) {
    Variable& v = variable(i);
    if (v.der_of >= 0) {
      if (fmi_major_ >= 3) {
        // Value reference is given: Find corresponding variable
        v.parent = vrmap_.at(static_cast<unsigned int>(v.der_of));
      } else if (fmi_major_ > 1) {
        // Variable given with index-1, make index 0
        v.parent = convert_index(v.der_of);
      }
      // TODO(@jaeandersson): Remove this redefinition of der_of
      v.der_of = v.parent;
    }
  }

  // Attributes given by attribute variables (layered standard prototype
  // com.yacoda.fmi-ls-param-attr): the annotation of a target variable names,
  // per attribute, the parameter, calculated parameter or constant that holds
  // its value, which becomes the attribute expression
  for (size_t i = 0; i < n_variables(); ++i) {
    const Variable& v = variable(i);
    auto annotation = v.annotations.find("com.yacoda.fmi-ls-param-attr");
    if (annotation == v.annotations.end()) continue;
    for (auto&& e : annotation->second.to_dict()) {
      Attribute a;
      if (e.first == "Min") {
        a = Attribute::MIN;
      } else if (e.first == "Max") {
        a = Attribute::MAX;
      } else if (e.first == "Nominal") {
        a = Attribute::NOMINAL;
      } else if (e.first == "Start") {
        a = Attribute::START;
      } else {
        continue;
      }
      auto vr = static_cast<unsigned int>(
        std::stoul(e.second.to_dict().at("valueReference").to_string()));
      set_attribute_expr(a, v.name, variable(vrmap_.at(vr)).v);
    }
  }

  // Map derivative variables to corresponding state variables, FMUX only
  for (auto& p : fmi1_der) {
    // Add to list of derivatives
    Variable& v = variable(p.first);
    Variable& der_v = variable(p.second);
    categorize(der_v.index, Category::Z);
    der_v.der_of = der_v.parent = v.index;
    v.der = der_v.index;
    der_.push_back(der_v.index);
  }
}

std::vector<casadi_int> DaeBuilderInternal::read_dependencies(const XmlNode& n) {
  // A missing attribute means dependent on all knowns: signalled by a single entry -1, which
  // import_model_structure replaces by the knowns. An empty attribute means no dependencies.
  if (!n.has_attribute("dependencies")) return {-1};
  // Read list of dependencies
  std::vector<casadi_int> r = n.attribute<std::vector<casadi_int>>("dependencies", {});
  // Get corresponding variable index
  for (casadi_int& e : r) {
    if (fmi_major_ >= 3) {
      // Value reference is given
      e = vrmap_.at(static_cast<unsigned int>(e));
    } else {
      // Convert XML index to variable index
      e = convert_index(e);
    }
  }
  // Return list of dependencies
  return r;
}

std::vector<DependenciesKind> DaeBuilderInternal::read_dependencies_kind(
    const XmlNode& n, size_t ndep) {
  // Quick return if node not provided
  if (!n.has_attribute("dependenciesKind")) {
    // No structure known, assume general dependency
    return std::vector<DependenciesKind>(ndep, DependenciesKind::DEPENDENT);
  } else {
    // Read list of strings
    auto dk_str = n.attribute<std::vector<std::string>>("dependenciesKind");
    // Make sure expected length
    casadi_assert(dk_str.size() == ndep, "Mismatching 'dependenciesKind'");
    // Convert to enums
    std::vector<DependenciesKind> r(ndep);
    for (size_t i = 0; i < ndep; ++i) {
      r[i] = to_enum<DependenciesKind>(dk_str[i]);
    }
    return r;
  }
}

void DaeBuilderInternal::import_model_structure(const XmlNode& n) {
  // Variables with a ModelStructure element that gives their dependencies
  std::vector<bool> listed(n_variables(), false);
  // Do not use the automatic selection of outputs based on output causality
  indices(Category::Y).clear();

  // Algebraic variables are handled internally in the FMU by default
  for (size_t i = 0; i < n_variables(); ++i) {
    Variable& v = variable(i);
    if (v.category == Category::Z) {
      // Mark as dependent variable, no need for an algebraic equation anymore
      categorize(v.index, Category::W);
    }
  }

  // Read structure
  if (fmi_major_ >= 3) {
    // LS-DAE
    bool has_lsdae = false;  // use ModelStructure from LS-DAE manifest
    std::string lsdae = resource_.path() + "/extra/org.fmi-standard.fmi-ls-dae/fmi-ls-manifest.xml";
    XmlNode lsdae_ms;
    if (enable_ls_dae_ && Filesystem::exists(lsdae)) {
      try {
        // Import replacement ModelStructure
        lsdae_ms = import_ls_dae(lsdae);
        // Append unchanged elements, unless restated in the manifest
        std::set<std::string> restated = {"ContinuousStateDerivative", "Output"};
        for (casadi_int i = 0; i < lsdae_ms.size(); ++i) restated.insert(lsdae_ms[i].name);
        for (casadi_int i = 0; i < n.size(); ++i) {
          const XmlNode& e = n[i];
          if (restated.count(e.name) == 0) {
            lsdae_ms.children.push_back(e);
          }
        }
        // Use instead of original ModelStructure
        has_lsdae = true;
      } catch (const std::exception& e) {
        enable_dae_vr_ = -1;
        ialg_.clear();
        casadi_warning("Failed to load LS-DAE manifest: " + std::string(e.what()));
      }
    }

    // Loop over ModelStructure elements
    const XmlNode& ms = has_lsdae ? lsdae_ms : n;
    // An element that depends on all knowns: marked after the loop, when the states are known
    bool dependency_all = false, in_rhs_all = false;
    for (casadi_int i = 0; i < ms.size(); ++i) {
      const XmlNode& e = ms[i];
      try {
        // Get a reference to the variable
        if (e.name == "Output") {
          // Get index
          indices(Category::Y).push_back(vrmap_.at(e.attribute<size_t>("valueReference")));
          // Corresponding variable
          Variable& v = variable(indices(Category::Y).back());
          // Get dependencies
          v.dependencies = read_dependencies(e);
          v.dependenciesKind = read_dependencies_kind(e, v.dependencies.size());
          listed.at(v.index) = true;
          // Mark interdependencies
          if (all_knowns(v.dependencies)) {
            dependency_all = in_rhs_all = true;
          } else {
            for (casadi_int d : v.dependencies) variable(d).dependency = true;
            for (casadi_int d : v.dependencies) variable(d).in_rhs = true;
          }
        } else if (e.name == "ContinuousStateDerivative") {
          // Get index
          der_.push_back(vrmap_.at(e.attribute<size_t>("valueReference")));
          // Corresponding variable
          Variable& v = variable(der_.back());
          // Add to list of states and derivative to list of dependent variables
          casadi_assert(v.parent >= 0, "Error processing derivative info for " + v.name);
          // Keep as algebraic variable if so classified by the LS-DAE manifest
          if (v.category != Category::Z) categorize(v.index, Category::W);
          categorize(v.parent, Category::X);
          // Map der field to derivative variable
          variable(v.parent).der = der_.back();
          // Get dependencies
          v.dependencies = read_dependencies(e);
          v.dependenciesKind = read_dependencies_kind(e, v.dependencies.size());
          listed.at(v.index) = true;
          // Mark interdependencies
          if (all_knowns(v.dependencies)) {
            dependency_all = in_rhs_all = true;
          } else {
            for (casadi_int d : v.dependencies) variable(d).dependency = true;
            for (casadi_int d : v.dependencies) variable(d).in_rhs = true;
          }
        } else if (e.name == "ClockedState") {
          // Clocked state
          casadi_message("ClockedState not implemented, ignoring");
        } else if (e.name == "InitialUnknown") {
          // Get index
          initial_unknowns_.push_back(vrmap_.at(e.attribute<size_t>("valueReference")));
          // Get dependencies
          std::vector<casadi_int> dependencies = read_dependencies(e);
          if (all_knowns(dependencies)) {
            dependency_all = true;
          } else {
            for (casadi_int d : dependencies) variable(d).dependency = true;
          }
        } else if (e.name == "EventIndicator") {
          // Event indicator
          indices(Category::ZERO).push_back(vrmap_.at(e.attribute<size_t>("valueReference")));
          nzero_++;
        } else if (e.name == "Residual") {
          // Loop over formulations
          bool found = false;
          // fmi-ls-dae 1.0.0-alpha.1: attributes given directly in the Residual element
          bool flat = e.has_attribute("valueReference");
          for (casadi_int form = 0; form < (flat ? 1 : e.size()); ++form) {
            const XmlNode& f = flat ? e : e[form];
            auto form_index = flat ? 1 : f.attribute<size_t>("index");
            if (form_index == 1) {
              // Index-1 formulation
              casadi_assert(!found, "Duplicate index-1 formulations");
              found = true;
              // Get index
              indices(Category::ALG).push_back(vrmap_.at(
                f.attribute<size_t>("valueReference")));
              // Corresponding variable
              Variable& v = variable(indices(Category::ALG).back());
              // Get dependencies
              v.dependencies = read_dependencies(f);
              v.dependenciesKind = read_dependencies_kind(f, v.dependencies.size());
              listed.at(v.index) = true;
            }
          }
          casadi_assert(found, "Missing index-1 formulation");
        } else if (e.name == "InitialResidual") {
          // Initial equation residual
          ialg_.push_back(vrmap_.at(e.attribute<size_t>("valueReference")));
          // Corresponding variable
          Variable& v = variable(ialg_.back());
          // Get dependencies
          v.dependencies = read_dependencies(e);
          listed.at(v.index) = true;
          v.dependenciesKind = read_dependencies_kind(e, v.dependencies.size());
        } else {
          // Unknown
          casadi_error("Unknown ModelStructure element: " + e.name);
        }
      } catch (const std::exception& ex) {
        casadi_error("Error processing ModelStructure element: " + e.name + ": " + ex.what());
      }
    }
    // Replace the signal for a dependency on all knowns by the knowns themselves
    std::vector<casadi_int> k = knowns();
    for (Variable* v : variables_) {
      if (all_knowns(v->dependencies)) {
        v->dependencies = k;
        v->dependenciesKind.assign(k.size(), DependenciesKind::DEPENDENT);
      }
    }
    if (dependency_all) {
      for (casadi_int d : k) {
        variable(d).dependency = true;
        if (in_rhs_all) variable(d).in_rhs = true;
      }
    }
  } else {
    // Derivatives
    if (n.has_child("Derivatives")) {
      for (const auto& e : n["Derivatives"].children) {
        // Get index
        der_.push_back(convert_index(e.attribute<casadi_int>("index", 0)));
        // Corresponding variable
        Variable& v = variable(der_.back());
        // Add to list of states and derivative to list of dependent variables
        casadi_assert(v.parent >= 0, "Error processing derivative info for " + v.name);
        categorize(v.index, Category::W);
        categorize(v.parent, Category::X);
        // Map der field to derivative variable
        variable(v.parent).der = der_.back();
      }
    }

    // What if dependencies attributed is missing from Outputs,Derivatives?
    // Depends on x_ having been populated
    std::vector<casadi_int> default_dependencies;
    default_dependencies.insert(default_dependencies.begin(),
      indices(Category::T).begin(), indices(Category::T).end());
    default_dependencies.insert(default_dependencies.begin(),
      indices(Category::X).begin(), indices(Category::X).end());
    default_dependencies.insert(default_dependencies.begin(),
      indices(Category::U).begin(), indices(Category::U).end());
    std::sort(default_dependencies.begin(), default_dependencies.end());

    // FMI2 standard does not allow parameters to be included in dependencies attribute
    //  (Table in section 2.2.8)
    // FMI3 standard does (Table in section 2.4.8)
    //
    // A uniform treatment is unconditionally add dense dependencies to all parameters
    // when loading FMI2

    std::vector<casadi_int> additional_dependencies;
    additional_dependencies.insert(additional_dependencies.begin(),
      indices(Category::P).begin(), indices(Category::P).end());
    std::vector<DependenciesKind> additional_dependencies_kind(size(Category::P),
                                                               DependenciesKind::DEPENDENT);

    // Derivatives
    if (n.has_child("Derivatives")) {
      // Separate pass for dependencies
      for (const auto& e : n["Derivatives"].children) {
        casadi_int index = convert_index(e.attribute<casadi_int>("index", 0));

        // Corresponding variable
        Variable& v = variable(index);

        // Get dependencies
        if (e.has_attribute("dependencies")) {
          v.dependencies = read_dependencies(e);
        } else {
          v.dependencies = default_dependencies;
        }
        v.dependenciesKind = read_dependencies_kind(e, v.dependencies.size());
        listed.at(v.index) = true;

        v.dependencies.insert(v.dependencies.end(),
          additional_dependencies.begin(), additional_dependencies.end());
        v.dependenciesKind.insert(v.dependenciesKind.end(),
          additional_dependencies_kind.begin(), additional_dependencies_kind.end());

        // Mark interdependencies
        for (casadi_int d : v.dependencies) variable(d).dependency = true;
        for (casadi_int d : v.dependencies) variable(d).in_rhs = true;
      }
    }
    // Outputs
    if (n.has_child("Outputs")) {
      for (const auto& e : n["Outputs"].children) {
        // Get index
        indices(Category::Y).push_back(convert_index(e.attribute<casadi_int>("index", 0)));
        // Corresponding variable
        Variable& v = variable(indices(Category::Y).back());

        // Get dependencies
        if (e.has_attribute("dependencies")) {
          v.dependencies = read_dependencies(e);
        } else {
          v.dependencies = default_dependencies;
        }
        v.dependenciesKind = read_dependencies_kind(e, v.dependencies.size());
        listed.at(v.index) = true;

        v.dependencies.insert(v.dependencies.end(),
          additional_dependencies.begin(), additional_dependencies.end());
        v.dependenciesKind.insert(v.dependenciesKind.end(),
          additional_dependencies_kind.begin(), additional_dependencies_kind.end());

        // Mark interdependencies
        for (casadi_int d : v.dependencies) variable(d).dependency = true;
        for (casadi_int d : v.dependencies) variable(d).in_rhs = true;
      }
    }
    // What if dependencies is missing from InitialUnknowns?
    // Depends on x_ having been populated
    default_dependencies.clear();
    default_dependencies.insert(default_dependencies.begin(),
      indices(Category::T).begin(), indices(Category::T).end());
    for (const Variable* v : variables_) {
      if (v->initial == Initial::EXACT) default_dependencies.push_back(v->index);
    }
    default_dependencies.insert(default_dependencies.begin(),
      indices(Category::U).begin(), indices(Category::U).end());
    std::sort(default_dependencies.begin(), default_dependencies.end());

    // Initial unknowns
    if (n.has_child("InitialUnknowns")) {
      for (const auto& e : n["InitialUnknowns"].children) {
        // Get index
        initial_unknowns_.push_back(convert_index(e.attribute<casadi_int>("index", 0)));

        std::vector<casadi_int> dependencies;
        // Get dependencies
        if (e.has_attribute("dependencies")) {
          dependencies = read_dependencies(e);
        } else {
          dependencies = default_dependencies;
        }

        dependencies.insert(dependencies.end(),
          additional_dependencies.begin(), additional_dependencies.end());

        // Get dependencies
        for (casadi_int d : dependencies) variable(d).dependency = true;
      }
    }
  }

  // An unknown without such an element, e.g. a local variable: dependent on all knowns, which
  // then all appear in a right-hand side. A constant is not an unknown.
  std::vector<casadi_int> k = knowns();
  bool any_unlisted = false;
  for (Variable* v : variables_) {
    if (!listed.at(v->index) && !is_known(v->category) && v->category != Category::C) {
      v->dependencies = k;
      v->dependenciesKind.assign(k.size(), DependenciesKind::DEPENDENT);
      any_unlisted = true;
    }
  }
  if (any_unlisted) {
    for (casadi_int d : k) {
      variable(d).dependency = true;
      variable(d).in_rhs = true;
    }
  }

  // Reclassify some states as quadratures
  if (detect_quad_ && fmi_major_ >= 2) {
    for (size_t i : der_) {
      size_t x = variable(i).parent;
      if (!variable(x).in_rhs) categorize(x, Category::Q);
    }
  }
}

XmlNode DaeBuilderInternal::import_ls_dae(const std::string& lsdae) {
  // Load function oracle from file
  XmlFile xml_file("tinyxml");
  XmlNode ls_manifest = xml_file.parse(lsdae)[0];  // One child; fmiLayeredStandardManifest

  // Read attributes
  auto ls_version = ls_manifest.attribute<std::string>("fmi-ls:fmi-ls-version", "");
  casadi_assert(ls_version.empty() || ls_version == "1.0" || ls_version.rfind("1.0.", 0) == 0,
    "Unsupported LS-DAE version: " + ls_version);

  // Parameter that enables DAE mode, to be set in Configuration Mode
  if (ls_manifest.has_child("EnableDAEParameter")) {
    enable_dae_vr_ = ls_manifest["EnableDAEParameter"].attribute<casadi_int>("valueReference");
  }

  // Process algebraic variables
  casadi_assert(ls_manifest.has_child("AlgebraicVariables"), "Missing 'AlgebraicVariables'");
  for (const XmlNode& e : ls_manifest["AlgebraicVariables"].children) {
    auto vr = static_cast<unsigned int>(e.attribute<casadi_int>("valueReference"));
    categorize(vrmap_.at(vr), Category::Z);
  }

  // Replacement ModelStructure
  casadi_assert(ls_manifest.has_child("ModelStructure"), "Missing 'ModelStructure'");
  XmlNode ms = ls_manifest["ModelStructure"];

  // Initial equation residuals, cf. the OpenModelica fmi-ls-dae annotation:
  // <Annotation type="org.openmodelica.fmi-ls-dae.initial-residuals"><InitialResiduals>
  // <Residual valueReference=".." dependencies=".." dependenciesKind=".."/>..
  if (ls_manifest.has_child("Annotations")) {
    for (const XmlNode& a : ls_manifest["Annotations"].children) {
      if (a.attribute<std::string>("type", "") != "org.openmodelica.fmi-ls-dae.initial-residuals"
          || !a.has_child("InitialResiduals")) continue;
      for (const XmlNode& r : a["InitialResiduals"].children) {
        XmlNode e = r;
        e.name = "InitialResidual";
        ms.children.push_back(e);
      }
    }
  }
  return ms;
}

void DaeBuilderInternal::import_binding_equations(const XmlNode& eqs) {
  if (debug_) {
    uout() << "== Structure before importing binding equations ==" << std::endl;
    disp(uout(), true);
  }

  // Loop over binding equations
  for (casadi_int i = 0; i < eqs.size(); ++i) {
    const XmlNode& eq = eqs[i];
    std::string eq_name = "beq_" + str(i);
    // Try to read the node
    try {
      // Get the variable and binding expression
      Variable& var = read_variable(eq[0]);
      if (eq[1].size() == 1) {
        // Set the binding equation
        var.bind = assign(var.name, read_expr(eq[1][0])).index;
      } else {
        // OpenModelica 1.17 occasionally generates integer values without type specifier (bug?)
        casadi_assert(eq[1].size() == 0, "Not implemented");
        casadi_int val;
        eq[1].get(&val);
        casadi_warning(var.name + " has binding equation without type specifier: " + str(val));
        // Set the binding equation
        var.bind = assign(var.name, val).index;
      }
      // Add to list of dependent parameters
      indices(Category::D).push_back(var.index);
    } catch (std::exception& e) {
      casadi_error("Failed to read " + eq_name + ":" + str(e.what()));
    }
  }
}

void DaeBuilderInternal::import_dynamic_equations(const XmlNode& eqs) {
  if (debug_) {
    uout() << "== Structure before importing dynamic equations ==" << std::endl;
    disp(uout(), true);
  }
  // Add discrete states to x_
  // Note: Make generic, should also apply to regular FMUs
  for (Variable* v : variables_) {
    if (v->variability == Variability::DISCRETE) {
      categorize(v->index, Category::X);
    }
  }
  // Add equations
  for (casadi_int i = 0; i < eqs.size(); ++i) {
    const XmlNode& eq = eqs[i];
    std::string eq_name = "dyneq_" + str(i);
    // Try to read the node
    try {
      if (eq.name == "equ:When") {  // When equation
        // Nodes for condition, equations
        const XmlNode& n_cond = eq["equ:Condition"];
        const XmlNode& n_equ = eq["equ:Equation"];
        // Consistency checks - only working for very simple expressions
        casadi_assert(n_cond.size() == 1, "Only one condition in when equation supported");
        casadi_assert(n_equ.size() == 1, "Only one equation in when equation supported");
        // Get expression for condition
        std::string cond_name = n_cond[0][0].attribute<std::string>("name");
        std::string when_prefix = "$whenCondition";
        cond_name = cond_name.substr(when_prefix.size());
        casadi_int ind = std::stoi(cond_name) - 1;
        // Left-hand-side and right-hand-side
        MX lhs, rhs;
        // Handle different types of equations
        if (n_equ[0].name == "exp:Sub") {
          // Assume equation is an assignment
          lhs = read_identifier(n_equ[0][0]);
          rhs = read_expr(n_equ[0][1]);
          when_.at(ind).second.push_back(assign(lhs.name(), rhs).index);
        } else if (n_equ[0].name == "exp:Reinit") {
          // Reinitialization
          lhs = read_identifier(n_equ[0][0]);
          rhs = read_expr(n_equ[0][1]);
          when_.at(ind).second.push_back(reinit(lhs.name(), rhs).index);
        } else {
          // Not implemented
          casadi_error(n_equ[0].name + " in when equation not supported");
        }
      } else if (eq.name == "equ:Equation") {  // Residual equation
        // Consistency checks
        casadi_assert_dev(eq.size() == 1 && eq[0].name == "exp:Sub");
        // Skip if empty
        if (eq[0].size() == 0) {
          casadi_warning(eq_name + " is empty, ignored.");
          continue;
        }
        // Get the left-hand-sides and right-hand-sides
        const XmlNode& lhs = eq[0][0];
        const XmlNode& rhs = eq[0][1];
        // Right-hand-side is the binding equation
        MX beq = read_expr(rhs);
        // Left-hand-side is a variable or derivative
        std::string when_prefix = "$whenCondition";
        if (lhs.name == "exp:Der") {
          // Differential equation
          Variable& v = read_variable(lhs[0]);
          this->eq(der(v.v), beq, Dict());
        } else if (lhs.size() > 0
            && lhs[0].attribute<std::string>("name").rfind(when_prefix, 0) == 0) {
          // Get the index
          std::string cond_name = lhs[0].attribute<std::string>("name");
          if (debug_) {
            uout() << "Reading event indicator: " << cond_name << " := " << beq << std::endl;
          }
          cond_name = cond_name.substr(when_prefix.size());
          casadi_int ind = std::stoi(cond_name) - 1;
          // Ensure consecutive for now
          casadi_assert(ind == when_.size(), "Non-consequitive when conditions");
          // Create a when equation with no equations
          when(beq, {}, Dict());
        } else {
          // Regular equation
          Variable& v = read_variable(lhs);
          if (debug_) uout() << "Reading equation: " << v.name << " == " << beq << std::endl;
          this->eq(v.v, beq, Dict());
        }
      } else {
        casadi_error("Unknown dynamic equation type, got:" + eq.name);
      }
    } catch (std::exception& e) {
      casadi_error("Failed to read " + eq_name + ":" + str(e.what()));
    }
  }
}

void DaeBuilderInternal::import_initial_equations(const XmlNode& eqs) {
  if (debug_) {
    uout() << "== Structure before importing initial equations ==" << std::endl;
    disp(uout(), true);
  }

  // Hack: OpenModelica XML may contain duplicate expressions, ignore these
  std::set<std::string> already_added;
  // Add equations
  for (casadi_int i = 0; i < eqs.size(); ++i) {
    const XmlNode& eq = eqs[i];
    // Try to read the node
    std::string eq_name = "initeq_" + str(i);
    try {
      if (eq.name == "equ:Equation") {  // Residual equation
        // Consistency checks
        casadi_assert_dev(eq.size() == 1 && eq[0].name == "exp:Sub");
        // Ensure not empty
        if (eq[0].size() == 0) {
          casadi_warning(eq_name + " is empty, ignored.");
          continue;
        }
        // Get the left-hand-sides and right-hand-sides
        const XmlNode& lhs = eq[0][0];
        const XmlNode& rhs = eq[0][1];

        // Ignore initializations of when equation indicators
        if (lhs.size() > 0
            && lhs[0].attribute<std::string>("name").rfind("$whenCondition", 0) == 0) {
          continue;
        }

        // Hack: Ignore expressions that just set a $PRE variable
        if (lhs.size() > 0 && lhs[0].attribute<std::string>("name") == "$PRE") {
          casadi_warning(eq_name + " defines a pre-variable, ignored");
          continue;
        }
        // Right-hand-side is the binding equation
        MX beq = read_expr(rhs);
        // Left-hand-side is a variable
        Variable& v = read_variable(lhs);
        // Hack: ignore initial equations for tunable parameters
        if (v.variability == Variability::TUNABLE) {
          casadi_warning(eq_name + " defines a tunable parameter, ignored")
          continue;
        }
        // Hack: avoid duplicate equations
        std::string eq_str = str(v.v) + " == " + str(beq);
        auto it = already_added.insert(eq_str);
        if (!it.second) {
          casadi_warning(eq_name + " duplicate of previous equation " + eq_str + ", ignored")
          continue;
        }
        // Set initial condition
        set_init(v.name, beq);
      } else {
        casadi_error("Unknown initial equation type, got:" + eq.name);
      }
    } catch (std::exception& e) {
      casadi_error("Failed to read " + eq_name + ":" + str(e.what()));
    }
  }
}

const MX& DaeBuilderInternal::var(size_t ind) const {
  return variable(ind).v;
}

std::vector<MX> DaeBuilderInternal::var(const std::vector<size_t>& ind) const {
  std::vector<MX> ret;
  ret.reserve(ind.size());
  for (size_t i : ind) ret.push_back(var(i));
  return ret;
}

size_t DaeBuilderInternal::find(const std::string& name) const {
  auto it = varind_.find(name);
  casadi_assert(it != varind_.end(), "No such variable: \"" + name + "\".");
  return it->second;
}

size_t DaeBuilderInternal::find(const MX& v) const {
  // Make sure it is a valid input
  casadi_assert(v.is_symbolic(), "Variable must be symbolic");
  // Find the prospective variable
  size_t ind = find(v.name());
  // Make sure that the expression (not just the name) is correct
  casadi_assert(is_equal(v, variables_.at(ind)->v),
    "Variable \"" + v.name() + "\" has mismatching symbolic expression");
  // Return index
  return ind;
}

std::vector<size_t> DaeBuilderInternal::find(const std::vector<std::string>& name) const {
  std::vector<size_t> r(name.size());
  for (size_t i = 0; i < r.size(); ++i) r[i] = find(name[i]);
  return r;
}

std::vector<size_t> DaeBuilderInternal::find(const std::vector<MX>& v) const {
  std::vector<size_t> r(v.size());
  for (size_t i = 0; i < r.size(); ++i) r[i] = find(v[i]);
  return r;
}

const std::string& DaeBuilderInternal::name(size_t ind) const {
  return variable(ind).name;
}

std::vector<std::string> DaeBuilderInternal::name(const std::vector<size_t>& ind) const {
  std::vector<std::string> r(ind.size());
  for (size_t i = 0; i < r.size(); ++i) r[i] = name(ind[i]);
  return r;
}

Function DaeBuilderInternal::add_fun(const Function& f) {
  casadi_assert(!has_fun(f.name()), "Function '" + f.name() + "' already exists");
  fun_.push_back(f);
  return f;
}

Function DaeBuilderInternal::add_fun(const std::string& name,
    const std::vector<std::string>& arg,
    const std::vector<std::string>& res, const Dict& opts) {
  casadi_assert(!has_fun(name), "Function '" + name + "' already exists");

  // Dependent variable definitions
  std::vector<MX> wdef = outputs(Category::WDEF);
  // Get inputs
  std::vector<MX> arg_ex, res_ex;
  for (auto&& s : arg) arg_ex.push_back(var(s));
  for (auto&& s : res) {
    // Find the binding expression FIXME(@jaeandersson)
    casadi_int v_ind;
    for (v_ind = 0; v_ind < size(Category::W); ++v_ind) {
      if (s == variable(indices(Category::W).at(v_ind)).name) {
        res_ex.push_back(wdef.at(v_ind));
        break;
      }
    }
    casadi_assert(v_ind < size(Category::W), "Cannot find dependent '" + s + "'");
  }
  Function ret(name, arg_ex, res_ex, arg, res, opts);
  return add_fun(ret);
}

bool DaeBuilderInternal::has_fun(const std::string& name) const {
  for (const Function& f : fun_) {
    if (f.name()==name) return true;
  }
  return false;
}

Function DaeBuilderInternal::fun(const std::string& name) const {
  casadi_assert(has_fun(name), "No such function: '" + name + "'");
  for (const Function& f : fun_) {
    if (f.name()==name) return f;
  }
  return Function();
}

void DaeBuilderInternal::reset() {
  for (Variable* v : variables_) {
    std::fill(v->value.begin(), v->value.end(), nan);
    v->stringvalue = std::string();
  }
}

double DaeBuilderInternal::attribute(Attribute a, const std::string& name) const {
  double ret;
  variable(name).get_attribute(a, &ret);
  return ret;
}

std::vector<double> DaeBuilderInternal::attribute(Attribute a,
    const std::vector<std::string>& name) const {
  // Allocate return
  std::vector<double> r;
  r.reserve(size(a, name));
  // Get contribution from each variable
  std::vector<double> r1;
  for (const auto& n : name) {
    variable(n).get_attribute(a, &r1);
    r.insert(r.end(), r1.begin(), r1.end());
  }
  return r;
}

MX DaeBuilderInternal::attribute_expr(Attribute a, const std::string& name) const {
  const Variable& v = variable(name);
  auto it = v.attribute_expr.find(a);
  return it == v.attribute_expr.end() ? MX() : it->second;
}

void DaeBuilderInternal::set_attribute_expr(Attribute a, const std::string& name,
    const MX& val) {
  casadi_assert(a == Attribute::MIN || a == Attribute::MAX || a == Attribute::NOMINAL
    || a == Attribute::START, "No expression for attribute " + to_string(a));
  Variable& v = variable(name);
  if (val.is_empty()) {
    v.attribute_expr.erase(a);
    return;
  }
  casadi_assert(val.is_scalar() || val.numel() == v.numel, "Attribute " + to_string(a)
    + " of " + name + " must be scalar or have " + str(v.numel) + " elements");
  // Only model variables in the expression
  (void)find(symvar(val));
  v.given.insert(a);
  v.attribute_expr[a] = val.is_scalar() ? repmat(val, v.numel, 1) : vec(val);
}

bool DaeBuilderInternal::has_attribute(Attribute a, const std::string& name) const {
  casadi_assert(a == Attribute::MIN || a == Attribute::MAX || a == Attribute::NOMINAL
    || a == Attribute::START, "has_attribute not available for " + to_string(a));
  return variable(name).given.count(a) > 0;
}

void DaeBuilderInternal::set_attribute(Attribute a, const std::string& name, double val) {
  variable(name).set_attribute(a, val);
}

void DaeBuilderInternal::set_attribute(Attribute a, const std::vector<std::string>& name,
    const std::vector<double>& val) {
  if (name.size() == val.size()) {
    // One scalar value per variable
    for (size_t k = 0; k < name.size(); ++k) variable(name[k]).set_attribute(a, val[k]);
  } else if (val.size() == size(a, name)) {
    // One vector slice per variable
    auto val_it = val.begin();
    for (size_t k = 0; k < name.size(); ++k) {
      Variable& v = variable(name[k]);
      auto val_next = val_it + v.size(a);
      v.set_attribute(a, std::vector<double>(val_it, val_next));
      val_it = val_next;
    }
  } else {
    casadi_error("Cannot set attribute " + to_string(a) + ": Argument is of length " +
      str(val.size()) + ", expected number of elements (" + str(size(a, name))
      + ") or number of variables (" + str(name.size()) + ")");
  }
}

std::string DaeBuilderInternal::string_attribute(Attribute a,
    const std::string& name) const {
  std::string r;
  variable(name).get_attribute(a, &r);
  return r;
}

std::vector<std::string> DaeBuilderInternal::string_attribute(Attribute a,
    const std::vector<std::string>& name) const {
  // Allocate return
  std::vector<std::string> r;
  r.reserve(size(a, name));
  // Get contribution from each variable
  std::string r1;
  for (const auto& n : name) {
    variable(n).get_attribute(a, &r1);
    r.push_back(r1);
  }
  return r;
}

void DaeBuilderInternal::set_string_attribute(Attribute a, const std::string& name,
    const std::string& val) {
  variable(name).set_attribute(a, val);
}

void DaeBuilderInternal::set_string_attribute(Attribute a,
    const std::vector<std::string>& name, const std::vector<std::string>& val) {
  casadi_assert(name.size() == val.size(), "Dimension mismatch");
  for (size_t k = 0; k < name.size(); ++k) variable(name[k]).set_attribute(a, val[k]);
}

casadi_int DaeBuilderInternal::size(Attribute a, const std::vector<std::string>& name) const {
  casadi_int r = 0;
  for (const auto& n : name) r += variable(n).size(a);
  return r;
}

Sparsity DaeBuilderInternal::jac_sparsity(const std::vector<size_t>& oind,
    const std::vector<size_t>& iind) const {
  // Mark inputs
  std::vector<casadi_int> lookup(n_variables(), -1);
  for (size_t i = 0; i < iind.size(); ++i)
    lookup.at(iind[i]) = i;
  // Sparsity pattern for the Jacobian block
  std::vector<casadi_int> row, col;
  // Loop over output nonzeros
  for (casadi_int j = 0; j < oind.size(); ++j) {
    for (casadi_int d : variable(oind[j]).dependencies) {
      casadi_int i = lookup.at(d);
      if (i >= 0) {
        row.push_back(j);  // Note: May not be sorted in ascending order
        col.push_back(i);
      }
    }
  }
  // Assemble sparsity in triplet format
  return Sparsity::triplet(oind.size(), iind.size(), row, col);
}

bool DaeBuilderInternal::all_knowns(const std::vector<casadi_int>& dependencies) {
  return dependencies.size() == 1 && dependencies.front() == -1;
}

std::vector<casadi_int> DaeBuilderInternal::knowns() const {
  std::vector<casadi_int> r;
  for (const Variable* v : variables_) {
    if (is_known(v->category)) r.push_back(v->index);
  }
  return r;
}

bool DaeBuilderInternal::is_known(Category c) {
  switch (c) {
    case Category::T:  // Fall-through
    case Category::X:  // Fall-through
    case Category::Q:  // Fall-through
    case Category::U:  // Fall-through
    case Category::P:  // Fall-through
    case Category::Z:
      return true;
    default:
      return false;
  }
}

Sparsity DaeBuilderInternal::hess_sparsity(const std::vector<size_t>& oind,
    const std::vector<size_t>& iind) const {
  // Mark inputs
  std::vector<casadi_int> lookup(n_variables(), -1);
  for (size_t i = 0; i < iind.size(); ++i) lookup.at(iind[i]) = i;
  // Which variables enter as a nonlinear dependency in any variable in oind
  std::vector<bool> nonlin(iind.size(), false);
  // List of nonlinearly entering variables for the specific output
  std::vector<casadi_int> nonlin_list;
  // Rows and columns of the Hessian
  std::vector<casadi_int> row, col;
  // Loop over output variables
  for (casadi_int j = 0; j < oind.size(); ++j) {
    const Variable& v = variable(oind[j]);
    // Loop over dependencies
    for (size_t k = 0; k < v.dependencies.size(); ++k) {
      if (v.dependenciesKind.empty() || v.dependenciesKind.at(k) == DependenciesKind::DEPENDENT) {
        casadi_int i = lookup.at(v.dependencies[k]);
        if (i >= 0 && !nonlin.at(i)) {
          // Add to list
          nonlin_list.push_back(i);
          nonlin.at(i) = true;
        }
      }
    }
    // Add all combinations to sparsity pattern
    for (casadi_int k1 : nonlin_list) {
      for (casadi_int k2 : nonlin_list) {
        row.push_back(k1);
        col.push_back(k2);
      }
    }
    // If row/col vectors grow too large, remove duplicates
    if (col.size() > 2 * iind.size() * iind.size()) {
      Sparsity r = Sparsity::triplet(iind.size(), iind.size(), row, col);
      row = r.get_row();
      col = r.get_col();
    }
    // Reset nonlin, nonlin_list for next iteration
    for (casadi_int k : nonlin_list) nonlin[k] = false;
    nonlin_list.clear();
  }
  // Create sparsity pattern
  return Sparsity::triplet(iind.size(), iind.size(), row, col);
}

std::string DaeBuilderInternal::iso_8601_time() {
  // Get current time
  auto now = std::chrono::system_clock::now();
  std::time_t tt = std::chrono::system_clock::to_time_t(now);
  auto local_tm = *std::localtime(&tt);  // NOLINT(runtime/threadsafe_fn)
  // Convert to ISO 8601 (YYYY-MM-DDThh:mm:ssZ) format and return
  std::stringstream ss;
  ss << local_tm.tm_year + 1900 << '-';  // YYYY-
  ss << std::setfill('0') << std::setw(2) << local_tm.tm_mon + 1 << '-';  // MM-
  ss << std::setfill('0') << std::setw(2) << local_tm.tm_mday << 'T';  // DDT
  ss << std::setfill('0') << std::setw(2) << local_tm.tm_hour << ':';  // hh:
  ss << std::setfill('0') << std::setw(2) << local_tm.tm_min << ':';  // mm:
  ss << std::setfill('0') << std::setw(2) << local_tm.tm_sec << 'Z'; // ssZ
  return ss.str();
}

std::string DaeBuilderInternal::generate_guid() {
  // Initialize random seed
  static bool initialized = false;
  if (!initialized) {
      srand(::time(nullptr));  // NOLINT(runtime/threadsafe_fn)
    initialized = true;
  }
  // Possible characters
  const char h[] = "0123456789abcdef";
  // Length of GUID
  const size_t len = 32;
  // Generate random hex string
  std::vector<char> buf(len);
  for (size_t i = 0; i < len; ++i)
    buf[i] = h[rand() % 16];  // NOLINT(runtime/threadsafe_fn)
  return std::string(&buf.front(), len);
}

} // namespace casadi
/// \endcond
