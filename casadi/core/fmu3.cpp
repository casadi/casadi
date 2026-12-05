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


#include "fmu3.hpp"
#include "fmu_function.hpp"
#include "dae_builder_internal.hpp"

/// \cond INTERNAL
namespace casadi {

// Memory object
struct CASADI_EXPORT Fmu3Memory : public FmuMemory {
  Fmu3::Value aux_value;
  // Constructor
  explicit Fmu3Memory(const FmuFunction& self) : FmuMemory(self) {}
};

int Fmu3::init_mem(FmuMemory* mem) const {
  if (FmuInternal::init_mem(mem)) return 1;
  auto *m = static_cast<Fmu3Memory*>(mem);
  /// Allocate numerical values for initial auxiliary variables
  m->aux_value.v_real.resize(off_aux_real_.back());
  m->aux_value.v_integer.resize(off_aux_integer_.back());
  m->aux_value.v_int64.resize(off_aux_int64_.back());
  m->aux_value.v_boolean.resize(off_aux_boolean_.back());
  m->aux_value.v_string.resize(off_aux_string_.back());
  return 0;
}

FmuMemory* Fmu3::alloc_mem(const FmuFunction& f) const {
  return new Fmu3Memory(f);
}

void Fmu3::free_mem(void *mem) const {
  delete static_cast<Fmu3Memory*>(mem);
}

Fmu3::~Fmu3() {
}

std::string Fmu3::dll_infix() {
  return FmuInternal::fmi3_dll_infix();
}

void Fmu3::init(const DaeBuilderInternal* dae) {
  // Initialize base classes
  FmuInternal::init(dae);

  // Collect input and parameter values
  vr_real_.clear();
  vr_integer_.clear();
  vr_int64_.clear();
  vr_boolean_.clear();
  vr_string_.clear();
  init_real_.clear();
  init_integer_.clear();
  init_int64_.clear();
  init_boolean_.clear();
  init_string_.clear();
  vr_enable_dae_.clear();
  if (dae->enable_dae_vr_ >= 0) {
    vr_enable_dae_.push_back(static_cast<fmi3ValueReference>(dae->enable_dae_vr_));
  }
  for (size_t i = 0; i < dae->n_variables(); ++i) {
    const Variable& v = dae->variable(i);
    // Consistency check
    casadi_assert(v.numel == v.value.size(), "Size mismatch for " + v.name);
    // Skip if the wrong type: parameters, inputs or variables with an initial value
    if (v.causality != Causality::PARAMETER && v.causality != Causality::INPUT
      && v.initial != Initial::EXACT && v.initial != Initial::APPROX) continue;
    // Variable has not been set - keep default value
    if (!v.is_set()) continue;
    // FMI 3: a constant cannot be set, its value is its start value
    if (v.variability == Variability::CONSTANT) continue;
    // Value reference
    fmi3ValueReference vr = v.value_reference;
    if (v.type == Type::INT64) {
      init_int64_.insert(init_int64_.end(), v.value.begin(), v.value.end());
      vr_int64_.push_back(vr);
      continue;
    }
    // Get value
    switch (to_fmi2(v.type)) {
      case TypeFmi2::REAL:
        init_real_.insert(init_real_.end(), v.value.begin(), v.value.end());
        vr_real_.push_back(vr);
        break;
      case TypeFmi2::INTEGER:
      case TypeFmi2::ENUM:
        init_integer_.insert(init_integer_.end(), v.value.begin(), v.value.end());
        vr_integer_.push_back(vr);
        break;
      case TypeFmi2::BOOLEAN:
        for (double e : v.value) init_boolean_.push_back(e != 0);
        vr_boolean_.push_back(vr);
        break;
      case TypeFmi2::STRING:
        casadi_assert(v.numel == 1, "Vector variable support for strings not implemented");
        init_string_.push_back(v.stringvalue);
        vr_string_.push_back(vr);
        break;
      default:
        casadi_warning("Ignoring " + v.name + ", type: " + to_string(v.type));
    }
  }

  // Collect auxiliary variables
  vn_aux_real_.clear();
  vn_aux_integer_.clear();
  vn_aux_boolean_.clear();
  vn_aux_string_.clear();
  vr_aux_real_.clear();
  vr_aux_integer_.clear();
  vr_aux_boolean_.clear();
  vr_aux_string_.clear();
  off_aux_real_ = {0};
  off_aux_integer_ = {0};
  off_aux_boolean_ = {0};
  off_aux_string_ = {0};
  vn_aux_int64_.clear();
  vr_aux_int64_.clear();
  off_aux_int64_ = {0};
  for (auto&& s : aux_) {
    const Variable& v = dae->variable(s);
    // Convert to expected type
    fmi3ValueReference vr = v.value_reference;
    if (v.type == Type::INT64) {
      vn_aux_int64_.push_back(v.name);
      vr_aux_int64_.push_back(vr);
      off_aux_int64_.push_back(off_aux_int64_.back() + v.numel);
      continue;
    }
    // Sort by type
    switch (to_fmi2(v.type)) {
      case TypeFmi2::REAL:
        // Real
        vn_aux_real_.push_back(v.name);
        vr_aux_real_.push_back(vr);
        off_aux_real_.push_back(off_aux_real_.back() + v.numel);
        break;
      case TypeFmi2::INTEGER:
      case TypeFmi2::ENUM:
        // Integer or enum
        vn_aux_integer_.push_back(v.name);
        vr_aux_integer_.push_back(vr);
        off_aux_integer_.push_back(off_aux_integer_.back() + v.numel);
        break;
      case TypeFmi2::BOOLEAN:
        // Boolean
        vn_aux_boolean_.push_back(v.name);
        vr_aux_boolean_.push_back(vr);
        off_aux_boolean_.push_back(off_aux_boolean_.back() + v.numel);
        break;
      case TypeFmi2::STRING:
        // String
        vn_aux_string_.push_back(v.name);
        vr_aux_string_.push_back(vr);
        off_aux_string_.push_back(off_aux_string_.back() + v.numel);
        break;
      default:
        casadi_warning("Ignoring " + v.name + ", type: " + to_string(v.type));
    }
  }
}

void Fmu3::finalize() {
  /// Allocate numerical values for initial auxiliary variables
  aux_value_.v_real.resize(off_aux_real_.back());
  aux_value_.v_integer.resize(off_aux_integer_.back());
  aux_value_.v_int64.resize(off_aux_int64_.back());
  aux_value_.v_boolean.resize(off_aux_boolean_.back());
  aux_value_.v_string.resize(off_aux_string_.back());

  // Recursive call
  FmuInternal::finalize();
}

void Fmu3::load_functions() {
  instantiate_model_exchange_ = load_function<fmi3InstantiateModelExchangeTYPE>(
    "fmi3InstantiateModelExchange");
  free_instance_ = load_function<fmi3FreeInstanceTYPE>("fmi3FreeInstance");
  reset_ = load_function<fmi3ResetTYPE>("fmi3Reset");
  if (!vr_enable_dae_.empty()) {
    enter_configuration_mode_ = load_function<fmi3EnterConfigurationModeTYPE>(
      "fmi3EnterConfigurationMode");
    exit_configuration_mode_ = load_function<fmi3ExitConfigurationModeTYPE>(
      "fmi3ExitConfigurationMode");
  }
  enter_initialization_mode_ = load_function<fmi3EnterInitializationModeTYPE>(
    "fmi3EnterInitializationMode");
  exit_initialization_mode_ = load_function<fmi3ExitInitializationModeTYPE>(
    "fmi3ExitInitializationMode");
  get_nominals_of_continuous_states_ = load_function<fmi3GetNominalsOfContinuousStatesTYPE>(
    "fmi3GetNominalsOfContinuousStates");
  enter_continuous_time_mode_ = load_function<fmi3EnterContinuousTimeModeTYPE>(
    "fmi3EnterContinuousTimeMode");
  set_time_ = load_function<fmi3SetTimeTYPE>("fmi3SetTime");
  get_float64_ = load_function<fmi3GetFloat64TYPE>("fmi3GetFloat64");
  set_float64_ = load_function<fmi3SetFloat64TYPE>("fmi3SetFloat64");
  get_int32_ = load_function<fmi3GetInt32TYPE>("fmi3GetInt32");
  set_int32_ = load_function<fmi3SetInt32TYPE>("fmi3SetInt32");
  // Only needed (and so only required) for Int64 variables
  if (!vr_int64_.empty() || !vr_aux_int64_.empty()) {
    get_int64_ = load_function<fmi3GetInt64TYPE>("fmi3GetInt64");
    set_int64_ = load_function<fmi3SetInt64TYPE>("fmi3SetInt64");
  }
  get_boolean_ = load_function<fmi3GetBooleanTYPE>("fmi3GetBoolean");
  set_boolean_ = load_function<fmi3SetBooleanTYPE>("fmi3SetBoolean");
  get_string_ = load_function<fmi3GetStringTYPE>("fmi3GetString");
  set_string_ = load_function<fmi3SetStringTYPE>("fmi3SetString");
  if (provides_directional_derivatives_) {
    get_directional_derivative_ =
      load_function<fmi3GetDirectionalDerivativeTYPE>("fmi3GetDirectionalDerivative");
  }
  if (provides_adjoint_derivatives_) {
    get_adjoint_derivative_ =
      load_function<fmi3GetAdjointDerivativeTYPE>("fmi3GetAdjointDerivative");
  }
  update_discrete_states_ =
    load_function<fmi3UpdateDiscreteStatesTYPE>("fmi3UpdateDiscreteStates");
}

void Fmu3::log_message_callback(fmi3InstanceEnvironment instanceEnvironment,
    fmi3Status status, fmi3String category, fmi3String message) {
  // Print message content
  uout() << "[" << category << "] " << message << std::endl;
}

void* Fmu3::instantiate() const {
  // Instantiate FMU
  fmi3String instanceName = instance_name_.c_str();
  fmi3String instantiationToken = instantiation_token_.c_str();
  fmi3String resourcePath = resource_loc_.c_str();
  fmi3Boolean visible = fmi3False;
  fmi3InstanceEnvironment instanceEnvironment = nullptr;
  fmi3Instance c = instantiate_model_exchange_(instanceName, instantiationToken, resourcePath,
    visible, logging_on_, instanceEnvironment, log_message_callback);
  if (c == nullptr) casadi_error("fmi3Instantiate failed");
  // fmi-ls-dae: Enable DAE mode in Configuration Mode
  if (!vr_enable_dae_.empty()) {
    fmi3Boolean enable = fmi3True;
    if (enter_configuration_mode_(c) != fmi3OK) {
      casadi_error("fmi3EnterConfigurationMode failed");
    }
    if (set_boolean_(c, get_ptr(vr_enable_dae_), 1, &enable, 1) != fmi3OK) {
      casadi_error("fmi3SetBoolean failed for the DAE mode parameter");
    }
    if (exit_configuration_mode_(c) != fmi3OK) {
      casadi_error("fmi3ExitConfigurationMode failed");
    }
  }
  return c;
}

void Fmu3::free_instance(void* instance) const {
  if (free_instance_) {
    auto *c = static_cast<fmi3Instance>(instance);
    free_instance_(c);
  } else {
    casadi_warning("No free_instance function pointer available");
  }
}

int Fmu3::reset(void* instance) {
  auto *c = static_cast<fmi3Instance>(instance);
  fmi3Status status = reset_(c);
  if (status != fmi3OK) {
    casadi_warning("fmi3Reset failed");
    return 1;
  }
  return 0;
}

int Fmu3::enter_initialization_mode(void* instance) const {
  auto *c = static_cast<fmi3Instance>(instance);
  fmi3Status status = enter_initialization_mode_(c, fmutol_ > 0, fmutol_, 0., fmi3True, 1.);
  if (status != fmi3OK) {
    casadi_warning("fmi3EnterInitializationMode failed: " + str(status));
    return 1;
  }
  return 0;
}

int Fmu3::exit_initialization_mode(void* instance) const {
  auto *c = static_cast<fmi3Instance>(instance);
  fmi3Status status = exit_initialization_mode_(c);
  if (status != fmi3OK) {
    casadi_warning("fmi3ExitInitializationMode failed");
    return 1;
  }
  return 0;
}

int Fmu3::enter_continuous_time_mode(void* instance) const {
  auto *c = static_cast<fmi3Instance>(instance);
  fmi3Status status = enter_continuous_time_mode_(c);
  if (status != fmi3OK) {
    casadi_warning("fmi3EnterContinuousTimeMode failed");
    return 1;
  }
  return 0;
}

int Fmu3::update_discrete_states(void* instance, EventMemory* eventmem) const {
  auto *c = static_cast<fmi3Instance>(instance);
  // Return arguments in FMI types
  fmi3Boolean discreteStatesNeedUpdate, terminateSimulation, nominalsOfContinuousStatesChanged,
    valuesOfContinuousStatesChanged, nextEventTimeDefined;
  fmi3Float64 nextEventTime;
  // Call FMU
  fmi3Status status = update_discrete_states_(c, &discreteStatesNeedUpdate, &terminateSimulation,
    &nominalsOfContinuousStatesChanged, &valuesOfContinuousStatesChanged, &nextEventTimeDefined,
    &nextEventTime);
  // Pass to event iteration memory
  eventmem->discrete_states_need_update = discreteStatesNeedUpdate;
  eventmem->terminate_simulation = terminateSimulation;
  eventmem->nominals_of_continuous_states_changed = nominalsOfContinuousStatesChanged;
  eventmem->values_of_continuous_states_changed = valuesOfContinuousStatesChanged;
  eventmem->next_event_time_defined = nextEventTimeDefined;
  eventmem->next_event_time = nextEventTime;
  return status != fmi3OK;
}

int Fmu3::get_derivatives(void* instance, double* derivatives, size_t nx) const {
  return 0;
}

int Fmu3::get_nominals_of_continuous_states(void* instance, double* nominals,
    size_t nx) const {
  auto *c = static_cast<fmi3Instance>(instance);
  fmi3Status status = get_nominals_of_continuous_states_(c, nominals, nx);
  if (status != fmi3OK) {
    casadi_warning("fmi3GetNominalsOfContinuousStates failed");
    return 1;
  }
  return 0;
}

int Fmu3::set_time(void* instance, double t) const {
  fmi3Status status = set_time_(instance, t);
  return status != fmi3OK;
}

// FmuInternal lists an FMI 3 array variable as consecutive copies of its value
// reference, one per element, always complete; FMI 3 takes it once with all
// its values
static std::vector<fmi3ValueReference> array_runs(const unsigned int* vr, size_t n_vr) {
  std::vector<fmi3ValueReference> r;
  r.reserve(n_vr);
  for (size_t k = 0; k < n_vr; ++k) {
    if (k == 0 || vr[k] != vr[k - 1]) r.push_back(vr[k]);
  }
  return r;
}

int Fmu3::set_real(void* instance, const unsigned int* vr, size_t n_vr,
    const double* values, size_t n_values) const {
  // Set time variable, if any
  if (has_independent_ && n_vr > 0 && *vr == vr_in_[0]) {
    // Update FMU time
    fmi3Status status = set_time_(instance, *values);
    if (status != fmi3OK) return 1;
    // Skip when setting remaining variables
    vr++;
    n_vr--;
    values++;
    n_values--;
  }
  // Set remaining variables
  std::vector<fmi3ValueReference> runs = array_runs(vr, n_vr);
  fmi3Status status = set_float64_(instance, get_ptr(runs), runs.size(), values, n_values);
  return status != fmi3OK;
}

int Fmu3::get_real(void* instance, const unsigned int* vr, size_t n_vr,
    double* values, size_t n_values, FmuMemory* m) const {
  (void)m;  // unused
  std::vector<fmi3ValueReference> runs = array_runs(vr, n_vr);
  fmi3Status status = get_float64_(instance, get_ptr(runs), runs.size(), values, n_values);
  return status != fmi3OK;
}

int Fmu3::get_directional_derivative(void* instance, const unsigned int* vr_out, size_t n_out,
    const unsigned int* vr_in, size_t n_in, const double* seed, size_t n_seed,
    double* sensitivity, size_t n_sensitivity) const {
  std::vector<fmi3ValueReference> out = array_runs(vr_out, n_out), in = array_runs(vr_in, n_in);
  fmi3Status status = get_directional_derivative_(instance, get_ptr(out), out.size(),
    get_ptr(in), in.size(), seed, n_seed, sensitivity, n_sensitivity);
  return status != fmi3OK;
}

int Fmu3::get_adjoint_derivative(void* instance, const unsigned int* vr_out, size_t n_out,
    const unsigned int* vr_in, size_t n_in, const double* seed, size_t n_seed,
    double* sensitivity, size_t n_sensitivity) const {
  std::vector<fmi3ValueReference> out = array_runs(vr_out, n_out), in = array_runs(vr_in, n_in);
  fmi3Status status = get_adjoint_derivative_(instance, get_ptr(out), out.size(),
    get_ptr(in), in.size(), seed, n_seed, sensitivity, n_sensitivity);
  return status != fmi3OK;
}

int Fmu3::set_values(void* instance) const {
  auto *c = static_cast<fmi3Instance>(instance);
  // Pass real values before initialization
  if (!vr_real_.empty()) {
    fmi3Status status = set_float64_(c, get_ptr(vr_real_), vr_real_.size(),
      get_ptr(init_real_), init_real_.size());
    if (status != fmi3OK) {
      casadi_warning("fmi3SetFloat64 failed");
      return 1;
    }
  }

  // Pass integer values before initialization (also enums)
  if (!vr_integer_.empty()) {
    fmi3Status status = set_int32_(c, get_ptr(vr_integer_), vr_integer_.size(),
      get_ptr(init_integer_), init_integer_.size());
    if (status != fmi3OK) {
      casadi_warning("fmi3SetInt32 failed");
      return 1;
    }
  }
  if (!vr_int64_.empty()) {
    fmi3Status status = set_int64_(c, get_ptr(vr_int64_), vr_int64_.size(),
      get_ptr(init_int64_), init_int64_.size());
    if (status != fmi3OK) {
      casadi_warning("fmi3SetInt64 failed");
      return 1;
    }
  }
  // Pass boolean values before initialization
  if (!vr_boolean_.empty()) {
    static_assert(sizeof(fmi3Boolean) == sizeof(unsigned char),
      "fmi3Boolean must have the size of unsigned char");
    fmi3Status status = set_boolean_(c, get_ptr(vr_boolean_), vr_boolean_.size(),
      reinterpret_cast<const fmi3Boolean*>(get_ptr(init_boolean_)), init_boolean_.size());
    if (status != fmi3OK) {
      casadi_warning("fmi3SetBoolean failed");
      return 1;
    }
  }
  // Pass string values before initialization
  for (size_t k = 0; k < vr_string_.size(); ++k) {
    fmi3ValueReference vr = vr_string_[k];
    fmi3String value = init_string_[k].c_str();
    fmi3Status status = set_string_(c, &vr, 1, &value, 1);
    if (status != fmi3OK) {
      casadi_error("fmi3SetString failed for value reference " + str(vr));
    }
  }
  // Successful return
  return 0;
}

int Fmu3::get_aux(void* instance) {
  return get_aux_impl(instance, aux_value_);
}

int Fmu3::get_aux_impl(void* instance, Value& aux_value) const {
  auto *c = static_cast<fmi3Instance>(instance);
  // Get real auxiliary variables
  if (!vr_aux_real_.empty()) {
    fmi3Status status = get_float64_(c, get_ptr(vr_aux_real_), vr_aux_real_.size(),
      get_ptr(aux_value.v_real), off_aux_real_.back());
    if (status != fmi3OK) {
      casadi_warning("fmi3GetFloat64 failed");
      return 1;
    }
  }

  // Get integer/enum auxiliary variables
  if (!vr_aux_integer_.empty()) {
    fmi3Status status = get_int32_(c, get_ptr(vr_aux_integer_), vr_aux_integer_.size(),
      get_ptr(aux_value.v_integer), off_aux_integer_.back());
    if (status != fmi3OK) {
      casadi_warning("fmi3GetInt32 failed");
      return 1;
    }
  }
  if (!vr_aux_int64_.empty()) {
    fmi3Status status = get_int64_(c, get_ptr(vr_aux_int64_), vr_aux_int64_.size(),
      get_ptr(aux_value.v_int64), off_aux_int64_.back());
    if (status != fmi3OK) {
      casadi_warning("fmi3GetInt64 failed");
      return 1;
    }
  }

  // Get boolean auxiliary variables
  if (!vr_aux_boolean_.empty()) {
    static_assert(sizeof(fmi3Boolean) == sizeof(unsigned char),
      "fmi3Boolean must have the size of unsigned char");
    fmi3Status status = get_boolean_(c, get_ptr(vr_aux_boolean_), vr_aux_boolean_.size(),
      reinterpret_cast<fmi3Boolean*>(get_ptr(aux_value.v_boolean)), off_aux_boolean_.back());
    if (status != fmi3OK) {
      casadi_warning("fmi3GetBoolean failed");
      return 1;
    }
  }

  // Get string auxiliary variables
  for (size_t k = 0; k < vr_aux_string_.size(); ++k) {
    fmi3ValueReference vr = vr_aux_string_[k];
    fmi3String value = aux_value.v_string.at(k).c_str();
    fmi3Status status = set_string_(c, &vr, 1, &value, 1);
    if (status != fmi3OK) {
      casadi_error("fmi3GetString failed for value reference " + str(vr));
    }
  }
  // Successful return
  return 0;
}

void Fmu3::get_stats(FmuMemory* m, Dict* stats,
    const std::vector<std::string>& name_in, const InputStruct* in) const {
  Value& v = static_cast<Fmu3Memory*>(m)->aux_value;
  get_aux_impl(m->instance, v);
  // Collect auxiliary variables
  Dict aux;
  // Real
  for (size_t k = 0; k < vn_aux_real_.size(); ++k) {
    auto& n = vn_aux_real_[k];
    casadi_int begin = off_aux_real_[k], end = off_aux_real_[k + 1];
    if (end == begin + 1) {
      aux[n] = static_cast<double>(v.v_real[begin]);
    } else {
      aux[n] = std::vector<double>(v.v_real.begin() + begin, v.v_real.begin() + end);
    }
  }
  // Integer
  for (size_t k = 0; k < vn_aux_integer_.size(); ++k) {
    auto& n = vn_aux_integer_[k];
    casadi_int begin = off_aux_integer_[k], end = off_aux_integer_[k + 1];
    if (end == begin + 1) {
      aux[n] = static_cast<casadi_int>(v.v_integer[begin]);
    } else {
      aux[n] = std::vector<casadi_int>(v.v_integer.begin() + begin, v.v_integer.begin() + end);
    }
  }
  for (size_t k = 0; k < vn_aux_int64_.size(); ++k) {
    auto& n = vn_aux_int64_[k];
    casadi_int begin = off_aux_int64_[k], end = off_aux_int64_[k + 1];
    if (end == begin + 1) {
      aux[n] = static_cast<casadi_int>(v.v_int64[begin]);
    } else {
      aux[n] = std::vector<casadi_int>(v.v_int64.begin() + begin, v.v_int64.begin() + end);
    }
  }
  // Boolean
  for (size_t k = 0; k < vn_aux_boolean_.size(); ++k) {
    auto& n = vn_aux_boolean_[k];
    casadi_int begin = off_aux_boolean_[k], end = off_aux_boolean_[k + 1];
    if (end == begin + 1) {
      aux[n] = static_cast<bool>(v.v_boolean[begin]);
    } else {
      aux[n] = std::vector<bool>(v.v_boolean.begin() + begin, v.v_boolean.begin() + end);
    }
  }
  // String
  for (size_t k = 0; k < vn_aux_string_.size(); ++k) {
    aux[vn_aux_string_[k]] = v.v_string[k];
  }
  // Copy to stats
  (*stats)["aux"] = aux;
  // Loop over input variables
  for (size_t k = 0; k < name_in.size(); ++k) {
    // Only consider regular inputs
    if (in[k].type == InputType::REG) {
      // Get the indices
      const std::vector<size_t>& iind = ired_.at(in[k].ind);
      // Collect values
      std::vector<double> v(iind.size());
      for (size_t i = 0; i < v.size(); ++i) v[i] = value_in_.at(iind[i]);
      // Save to stats
      (*stats)[name_in[k]] = v;
    }
  }
}

Fmu3::Fmu3(const std::string& name,
    const std::vector<std::string>& scheme_in,
    const std::vector<std::string>& scheme_out,
    const std::map<std::string, std::vector<size_t>>& scheme,
    const std::vector<std::string>& aux)
    : FmuInternal(name, scheme_in, scheme_out, scheme, aux) {
  instantiate_model_exchange_ = nullptr;
  free_instance_ = nullptr;
  reset_ = nullptr;
  enter_configuration_mode_ = nullptr;
  exit_configuration_mode_ = nullptr;
  enter_initialization_mode_ = nullptr;
  exit_initialization_mode_ = nullptr;
  get_nominals_of_continuous_states_ = nullptr;
  enter_continuous_time_mode_ = nullptr;
  set_time_ = nullptr;
  set_float64_ = nullptr;
  get_int64_ = nullptr;
  set_int64_ = nullptr;
  set_boolean_ = nullptr;
  get_float64_ = nullptr;
  get_directional_derivative_ = nullptr;
  get_adjoint_derivative_ = nullptr;
  update_discrete_states_ = nullptr;
}


Fmu3* Fmu3::deserialize(DeserializingStream& s) {
  Fmu3* ret = new Fmu3(s);
  ret->finalize();
  return ret;
}

Fmu3::Fmu3(DeserializingStream& s) : FmuInternal(s) {
  instantiate_model_exchange_ = nullptr;
  free_instance_ = nullptr;
  reset_ = nullptr;
  enter_configuration_mode_ = nullptr;
  exit_configuration_mode_ = nullptr;
  enter_initialization_mode_ = nullptr;
  exit_initialization_mode_ = nullptr;
  get_nominals_of_continuous_states_ = nullptr;
  enter_continuous_time_mode_ = nullptr;
  set_time_ = nullptr;
  set_float64_ = nullptr;
  get_int64_ = nullptr;
  set_int64_ = nullptr;
  set_boolean_ = nullptr;
  get_float64_ = nullptr;
  get_directional_derivative_ = nullptr;
  get_adjoint_derivative_ = nullptr;
  update_discrete_states_ = nullptr;

  int version = s.version("Fmu3", 1, 4);
  s.unpack("Fmu3::vr_real", vr_real_);
  s.unpack("Fmu3::vr_integer", vr_integer_);
  s.unpack("Fmu3::vr_boolean", vr_boolean_);
  s.unpack("Fmu3::vr_string", vr_string_);
  s.unpack("Fmu3::init_real", init_real_);
  s.unpack("Fmu3::init_integer", init_integer_);
  std::vector<bool> init_boolean;
  s.unpack("Fmu3::init_boolean", init_boolean);
  assign_vector(init_boolean, init_boolean_);
  s.unpack("Fmu3::init_string", init_string_);

  s.unpack("Fmu3::vn_aux_real", vn_aux_real_);
  s.unpack("Fmu3::vn_aux_integer", vn_aux_integer_);
  s.unpack("Fmu3::vn_aux_boolean", vn_aux_boolean_);
  s.unpack("Fmu3::vn_aux_string", vn_aux_string_);
  s.unpack("Fmu3::vr_aux_real", vr_aux_real_);
  s.unpack("Fmu3::vr_aux_integer", vr_aux_integer_);
  s.unpack("Fmu3::vr_aux_boolean", vr_aux_boolean_);
  s.unpack("Fmu3::vr_aux_string", vr_aux_string_);
  if (version >= 2) {
    s.unpack("Fmu3::off_aux_real", off_aux_real_);
    s.unpack("Fmu3::off_aux_integer", off_aux_integer_);
    s.unpack("Fmu3::off_aux_boolean", off_aux_boolean_);
    s.unpack("Fmu3::off_aux_string", off_aux_string_);
  } else {
    // Version 1 only had scalar auxiliary variables
    off_aux_real_ = range(vr_aux_real_.size() + 1);
    off_aux_integer_ = range(vr_aux_integer_.size() + 1);
    off_aux_boolean_ = range(vr_aux_boolean_.size() + 1);
    off_aux_string_ = range(vr_aux_string_.size() + 1);
  }
  if (version >= 3) {
    s.unpack("Fmu3::vr_enable_dae", vr_enable_dae_);
  }
  off_aux_int64_ = {0};
  if (version >= 4) {
    s.unpack("Fmu3::vr_int64", vr_int64_);
    std::vector<casadi_int> init_int64;
    s.unpack("Fmu3::init_int64", init_int64);
    init_int64_.assign(init_int64.begin(), init_int64.end());
    s.unpack("Fmu3::vn_aux_int64", vn_aux_int64_);
    s.unpack("Fmu3::vr_aux_int64", vr_aux_int64_);
    s.unpack("Fmu3::off_aux_int64", off_aux_int64_);
  }
}


void Fmu3::serialize_body(SerializingStream &s) const {
  FmuInternal::serialize_body(s);

  s.version("Fmu3", 4);
  s.pack("Fmu3::vr_real", vr_real_);
  s.pack("Fmu3::vr_integer", vr_integer_);
  s.pack("Fmu3::vr_boolean", vr_boolean_);
  s.pack("Fmu3::vr_string", vr_string_);
  s.pack("Fmu3::init_real", init_real_);
  s.pack("Fmu3::init_integer", init_integer_);
  std::vector<bool> init_boolean;
  assign_vector(init_boolean_, init_boolean);
  s.pack("Fmu3::init_boolean", init_boolean);
  s.pack("Fmu3::init_string", init_string_);

  s.pack("Fmu3::vn_aux_real", vn_aux_real_);
  s.pack("Fmu3::vn_aux_integer", vn_aux_integer_);
  s.pack("Fmu3::vn_aux_boolean", vn_aux_boolean_);
  s.pack("Fmu3::vn_aux_string", vn_aux_string_);
  s.pack("Fmu3::vr_aux_real", vr_aux_real_);
  s.pack("Fmu3::vr_aux_integer", vr_aux_integer_);
  s.pack("Fmu3::vr_aux_boolean", vr_aux_boolean_);
  s.pack("Fmu3::vr_aux_string", vr_aux_string_);
  s.pack("Fmu3::off_aux_real", off_aux_real_);
  s.pack("Fmu3::off_aux_integer", off_aux_integer_);
  s.pack("Fmu3::off_aux_boolean", off_aux_boolean_);
  s.pack("Fmu3::off_aux_string", off_aux_string_);
  s.pack("Fmu3::vr_enable_dae", vr_enable_dae_);
  s.pack("Fmu3::vr_int64", vr_int64_);
  s.pack("Fmu3::init_int64", std::vector<casadi_int>(init_int64_.begin(), init_int64_.end()));
  s.pack("Fmu3::vn_aux_int64", vn_aux_int64_);
  s.pack("Fmu3::vr_aux_int64", vr_aux_int64_);
  s.pack("Fmu3::off_aux_int64", off_aux_int64_);
}

} // namespace casadi
/// \endcond
