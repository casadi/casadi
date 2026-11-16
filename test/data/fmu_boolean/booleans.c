/* Minimal FMI 3.0 Model Exchange FMU with Boolean parameters, one of them an array d[3]:
     der(x) = (b ? 2 : 1)*u + (c ? 10 : 0) + 100*d[1] + 200*d[2] + 400*d[3]
   fmi3SetBoolean and fmi3GetBoolean take any number of value references in one call, with
   three values for d. */
#include <stdlib.h>
#include "fmi3Functions.h"

enum {VR_TIME, VR_X, VR_DX, VR_U, VR_B, VR_C, VR_D, N_VR};

typedef struct {
  double v[N_VR];
  fmi3Boolean d[3];
} Model;

static void update(Model* m) {
  m->v[VR_DX] = (m->v[VR_B] ? 2 : 1)*m->v[VR_U] + (m->v[VR_C] ? 10 : 0)
    + 100*m->d[0] + 200*m->d[1] + 400*m->d[2];
}

fmi3Instance fmi3InstantiateModelExchange(fmi3String instanceName,
    fmi3String instantiationToken, fmi3String resourcePath, fmi3Boolean visible,
    fmi3Boolean loggingOn, fmi3InstanceEnvironment instanceEnvironment,
    fmi3LogMessageCallback logMessage) {
  Model* m = (Model*)calloc(1, sizeof(Model));
  m->v[VR_X] = 1;
  m->v[VR_B] = 1;
  m->d[1] = fmi3True;
  return m;
}

void fmi3FreeInstance(fmi3Instance instance) { free(instance); }

fmi3Status fmi3Reset(fmi3Instance instance) { return fmi3Error; }

fmi3Status fmi3EnterInitializationMode(fmi3Instance instance, fmi3Boolean toleranceDefined,
    fmi3Float64 tolerance, fmi3Float64 startTime, fmi3Boolean stopTimeDefined,
    fmi3Float64 stopTime) {
  ((Model*)instance)->v[VR_TIME] = startTime;
  return fmi3OK;
}

fmi3Status fmi3ExitInitializationMode(fmi3Instance instance) { return fmi3OK; }

fmi3Status fmi3EnterContinuousTimeMode(fmi3Instance instance) { return fmi3OK; }

fmi3Status fmi3UpdateDiscreteStates(fmi3Instance instance,
    fmi3Boolean* discreteStatesNeedUpdate, fmi3Boolean* terminateSimulation,
    fmi3Boolean* nominalsOfContinuousStatesChanged, fmi3Boolean* valuesOfContinuousStatesChanged,
    fmi3Boolean* nextEventTimeDefined, fmi3Float64* nextEventTime) {
  *discreteStatesNeedUpdate = fmi3False;
  *terminateSimulation = fmi3False;
  *nominalsOfContinuousStatesChanged = fmi3False;
  *valuesOfContinuousStatesChanged = fmi3False;
  *nextEventTimeDefined = fmi3False;
  return fmi3OK;
}

fmi3Status fmi3GetNominalsOfContinuousStates(fmi3Instance instance, fmi3Float64 nominals[],
    size_t nContinuousStates) { return fmi3Error; }

fmi3Status fmi3SetTime(fmi3Instance instance, fmi3Float64 time) {
  ((Model*)instance)->v[VR_TIME] = time;
  return fmi3OK;
}

fmi3Status fmi3SetFloat64(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    const fmi3Float64 values[], size_t nValues) {
  Model* m = (Model*)instance;
  size_t k;
  for (k = 0; k < nvr; ++k) {
    if (vr[k] != VR_X && vr[k] != VR_U) return fmi3Error;
    m->v[vr[k]] = values[k];
  }
  return fmi3OK;
}

fmi3Status fmi3GetFloat64(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    fmi3Float64 values[], size_t nValues) {
  Model* m = (Model*)instance;
  size_t k;
  update(m);
  for (k = 0; k < nvr; ++k) {
    if (vr[k] > VR_U) return fmi3Error;
    values[k] = m->v[vr[k]];
  }
  return fmi3OK;
}

fmi3Status fmi3SetBoolean(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    const fmi3Boolean values[], size_t nValues) {
  Model* m = (Model*)instance;
  size_t k, i = 0, j;
  for (k = 0; k < nvr; ++k) {
    if (vr[k] == VR_D) {
      for (j = 0; j < 3 && i < nValues; ++j) m->d[j] = values[i++];
      if (j < 3) return fmi3Error;
    } else if ((vr[k] == VR_B || vr[k] == VR_C) && i < nValues) {
      m->v[vr[k]] = values[i++];
    } else {
      return fmi3Error;
    }
  }
  return i == nValues ? fmi3OK : fmi3Error;
}

fmi3Status fmi3GetBoolean(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    fmi3Boolean values[], size_t nValues) {
  Model* m = (Model*)instance;
  size_t k, i = 0, j;
  for (k = 0; k < nvr; ++k) {
    if (vr[k] == VR_D) {
      for (j = 0; j < 3 && i < nValues; ++j) values[i++] = m->d[j];
      if (j < 3) return fmi3Error;
    } else if ((vr[k] == VR_B || vr[k] == VR_C) && i < nValues) {
      values[i++] = m->v[vr[k]] != 0;
    } else {
      return fmi3Error;
    }
  }
  return i == nValues ? fmi3OK : fmi3Error;
}

fmi3Status fmi3GetDirectionalDerivative(fmi3Instance instance,
    const fmi3ValueReference unknowns[], size_t nUnknowns,
    const fmi3ValueReference knowns[], size_t nKnowns, const fmi3Float64 seed[], size_t nSeed,
    fmi3Float64 sensitivity[], size_t nSensitivity) { return fmi3Error; }

fmi3Status fmi3GetAdjointDerivative(fmi3Instance instance,
    const fmi3ValueReference unknowns[], size_t nUnknowns,
    const fmi3ValueReference knowns[], size_t nKnowns, const fmi3Float64 seed[], size_t nSeed,
    fmi3Float64 sensitivity[], size_t nSensitivity) { return fmi3Error; }

fmi3Status fmi3SetInt32(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    const fmi3Int32 values[], size_t nValues) { return fmi3Error; }

fmi3Status fmi3GetInt32(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    fmi3Int32 values[], size_t nValues) { return fmi3Error; }

fmi3Status fmi3SetString(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    const fmi3String values[], size_t nValues) { return fmi3Error; }

fmi3Status fmi3GetString(fmi3Instance instance, const fmi3ValueReference vr[], size_t nvr,
    fmi3String values[], size_t nValues) { return fmi3Error; }
